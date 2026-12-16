"""Look up recorded launches. Never rebuild a past run from current form defaults."""
import json
from pathlib import Path
import shlex
import zipfile


def command(args, executable=None):
    if not isinstance(args, list) or not args or not all(isinstance(a, str) and '\0' not in a for a in args):
        return None
    if args[0].startswith('-'):
        if not isinstance(executable, str) or not executable or '\0' in executable:
            return None
        args = [executable, *args]
    return shlex.join(args) if args[0] else None


def zip_record(z, name):
    try:
        info = z.getinfo(name)
        if info.file_size < 2**20:
            data = json.loads(z.read(info))
            if isinstance(data, dict):
                return data
    except (ValueError, KeyError, zipfile.BadZipFile):
        pass
    return {}


def run_commands(z):
    """Read only command vectors, never the controller environment."""
    result = {}
    request = zip_record(z, 'request.json')
    if request.get('pip'):
        result['pip_command'] = command(request['pip'])
    for name in ('controller_command', 'controller_resume_command'):
        saved = zip_record(z, 'result/'+name+'.json')
        text = command(saved.get('argv'), saved.get('executable'))
        if text and text != result.get('command'):
            if result.get('command'):
                result['original_command'] = result['command']
            result['command'] = text
    if not result.get('command'):
        text = command(request.get('argv')) or command(zip_record(z, 'execution.json').get('command'))
        if text:
            result['command'] = text
    return result


def steps(row):
    primary = 'Общий запуск группы углов' if row.get('group_leader') else 'Запуск'
    return [dict(label=label, command=row[key]) for key,label in (
        ('pip_command','Подготовка диполей PIP'), ('original_command','Исходный запуск'),
        ('command','Возобновление' if row.get('original_command') else primary))
        if row.get(key)]


def under(origin, output):
    if not origin or not output:
        return False
    path = Path(origin)
    return '..' not in path.parts and Path(output) in path.parents


def matching_run(info, rows):
    # A size, a wavelength or even a job ID alone can refer to several attempts.
    matches = [r for r in rows if r.get('host') == info.get('host') and
               r.get('id') == info.get('job') and under(info.get('origin'), r.get('output'))
               and (info.get('started') is None or info['started'] == r.get('started'))]
    if matches:
        return steps(matches[0]) if len(matches)==1 else []
    previous = [r['previous_launch'] for r in rows if r.get('host')==info.get('host') and
                r.get('id')==info.get('job') and under(info.get('origin'),(r.get('previous_launch') or {}).get('output'))
                and (info.get('started') is None or info['started']==r['previous_launch'].get('started'))]
    return steps(previous[0]) if len(previous)==1 else []


def segments(items):
    launches = {}
    for item in items:
        data = item.get('parameters') or {}
        launch = data.get('launch') or {}
        args = launch.get('arguments') or []
        if '--output' in args[:-1]:
            launches[Path(args[args.index('--output')+1])] = command(args,launch.get('binary'))
    result = []
    for item in items:
        data = item.get('parameters') or {}
        launch = data.get('launch') or {}
        text = command(data.get('recorded_run_command')) or command(launch.get('arguments'),launch.get('binary'))
        label = 'θ {theta_min_deg:g}–{theta_max_deg:g}°'.format(**item)
        if not text and data.get('reconstruction'):
            samples = (data.get('verified_sampling_representatives') or {}).get('representatives',[])
            folders = {Path(s.get('folder','')).parent for s in samples}
            if len(folders)==1:
                jobs = folders.pop()
                if jobs.name=='jobs':
                    text = launches.get(jobs.parent)
                    label += ' · исходный расчёт для восстановленного участка'
        result.append(dict(label=label,command=text))
    return result


def local_commands(entry):
    import adda_catalog
    from archive_detail import active_entries, read
    info = entry.info
    if info['method']=='GO':
        return []
    if info['method']=='ADDA':
        prefix = info['payload_member'].rsplit('/',1)[0]
        z = adda_catalog.archive(info['native_archive'])
        data = zip_record(z,prefix+'/provenance/parent_command.json')
        return steps(dict(command=command(data.get('command'))))
    folder = entry.file.parent
    data = read(folder/'parameters.json')
    if data.get('segments'):
        return segments(data['segments'])
    prov = data.get('provenance') or {}
    text = (command(data.get('original_launch_command')) or command(data.get('command'))
            or command(prov.get('arguments'),prov.get('binary')))
    if text:
        return steps(dict(command=text))
    if info.get('host') and info.get('origin'):
        from matrices import ARTIFACTS
        root = next((p for p in folder.parents if p.parent==ARTIFACTS and p.name.startswith('po_usb_')),None)
        if root:
            job = read(folder/'job.json')
            ident = job.get('id') or Path(info['origin']).parents[2].name
            rec = active_entries(root/(info['host']+'.json')).get(ident,{})
            saved = rec.get('entry') or {}
            if rec.get('marker',{}).get('matrix') == info['origin']:
                text = command(saved.get('command'))
                if text:
                    return steps(dict(command=text))
            if job.get('arguments'):
                return [dict(label='Сохранённые аргументы · путь к программе неизвестен',
                             command=shlex.join(job['arguments']),partial=True)]
    return []


def for_matrices(requests, publications, history):
    import matrices
    results = {}
    remote = [key for key in requests if key.startswith('server-')]
    saved = {}
    runs = None
    if remote:
        with publications.connect() as db:
            sql = 'SELECT id,job,meta FROM publications WHERE id IN ('+','.join('?'*len(remote))+')'
            saved = {k:dict(json.loads(meta),job=job) for k,job,meta in db.execute(sql,remote)}
        runs = history.records()
    for key, version in requests.items():
        try:
            entry = None if key in saved else matrices._index()[key]
            info = saved[key] if entry is None else entry.info
            if (version and version!=info.get('sha256')) or not matrices.publishable(info['shape']):
                results[key] = dict(error='Версия матрицы изменилась. Обновите график.')
                continue
            items = matching_run(info,runs) if entry is None else local_commands(entry)
            if not items and info.get('source')=='Сохранённый раунд' and info.get('origin'):
                if runs is None:
                    runs = history.records()
                items = matching_run(dict(info,job=Path(info['origin']).parents[2].name),runs)
            results[key] = dict(steps=items)
        except (OSError,ValueError,KeyError,IndexError,zipfile.BadZipFile):
            results[key] = dict(error='Не удалось прочитать запись об этом запуске.')
    return results
