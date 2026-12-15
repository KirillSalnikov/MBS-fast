"""Download the original selected matrix and the log belonging to that publication."""
import base64
import json
import subprocess
import zipfile
from pathlib import Path
from tempfile import NamedTemporaryFile

from fastapi import HTTPException
from fastapi.responses import FileResponse
from fastapi.responses import Response
from starlette.background import BackgroundTask

import matrices
from lan_dispatch import HOSTS, fleet_root_expression, run_remote

LOG_SOURCE = Path(__file__).with_name('log_remote.py').read_text()
LOCAL_LOGS = ('console.log','result_log.txt','run.log','production_controller.log','fullauto_history.jsonl')


def attachment(path, name, *, temporary=False):
    return FileResponse(path, media_type='application/octet-stream', filename=name,
                        background=BackgroundTask(path.unlink) if temporary else None)


def native_matrix(publications, ident, state_dir, version=None):
    if ident.startswith('server-'):
        detail = publications.local_detail(ident, state_dir)
        path = Path(detail['matrix_path'])
        if version and version != path.stem:
            raise HTTPException(409,'Матрица обновилась. Выберите её ещё раз.')
        job = detail['job']
        stage = 'final' if Path(detail['origin']).name=='mueller_fullauto.dat' else 'snapshot'
    else:
        entry=matrices._index()[ident]
        if entry.info['method']=='ADDA':
            import adda_catalog
            return Response(adda_catalog.source_bytes(entry.info), media_type='application/octet-stream',
                            headers={'Content-Disposition': 'attachment; filename="'+ident+'_native_'+('Sij.txt' if len(entry.info['available_elements'])==16 else 'backscatter.json')+'"'})
        if entry.group:
            raise KeyError(ident)
        path=entry.file
        if entry.info['method']=='GO':
            path=Path(entry.info.get('native_file',path))
            return attachment(path,path.name)
        stage=entry.info['state']
        job=ident
        if path.suffix=='.csv' and (path.parent/'mueller_evaluated.dat').is_file():
            path=path.parent/'mueller_evaluated.dat'
    return attachment(path,job+'_'+stage+path.suffix)


def log_download(publications, ident, state_dir, version=None):
    if not ident.startswith('server-'):
        entry=matrices._index()[ident]
        if entry.info['method']=='ADDA':
            import adda_catalog
            return Response(adda_catalog.certificate_bytes(entry.info), media_type='application/json',
                            headers={'Content-Disposition': 'attachment; filename="'+ident+'_certificate.json"'})
    detail=publications.local_detail(ident,state_dir)
    file=Path(detail['matrix_path'])
    if ident.startswith('server-') and version and version!=file.stem:
        raise HTTPException(409,'Публикация обновилась. Выберите её ещё раз.')
    job=detail.get('job') or ident
    candidates=[file.parent/name for name in LOCAL_LOGS]
    candidates.extend(Path(p) for p in detail.get('log_paths',[]) if Path(p).name in LOCAL_LOGS)
    def local(p):
        return (matrices.ARTIFACTS in p.parents and
                p.is_file() and p.resolve()==p)
    if (detail.get('assembly') or {}).get('kind')=='segments':
        logs=list(dict.fromkeys(Path(p) for p in detail.get('log_paths',[])
                    if Path(p).name in (*LOCAL_LOGS,'console_tail.txt') and local(Path(p))))
        if not logs:
            raise HTTPException(404,'Для участков этой матрицы журналы не сохранились.')
        with NamedTemporaryFile(prefix='mbs-segment-logs-',delete=False) as tmp:
            bundle=Path(tmp.name)
        try:
            with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
                for path in logs:
                    z.write(path,str(path.relative_to(matrices.ARTIFACTS)))
            return attachment(bundle,job+'_segment_logs.zip',temporary=True)
        except BaseException:
            bundle.unlink(missing_ok=True)
            raise
    for p in candidates:
        if local(p):
            return attachment(p,job+'_'+p.name)
    host,origin=detail.get('host'),detail.get('origin')
    unavailable=False
    if host in HOSTS and origin:
        try:
            result=copy_remote_log(host,job,origin)
            if result:
                p, name=result
                return attachment(p,job+'_'+('history.jsonl' if name.endswith('.jsonl') else 'run.log'),temporary=True)
        except (OSError,ValueError,RuntimeError,TimeoutError,subprocess.SubprocessError):
            unavailable=True
    for name in detail.get('log_paths',[]):
        p=Path(name)
        if p.name=='console_tail.txt' and local(p):
            return attachment(p,job+'_console_tail.txt')
    if unavailable:
        raise HTTPException(503,'Не удалось получить журнал с сервера. Повторите скачивание позже.')
    raise HTTPException(404,'Для этой публикации журнал расчёта не сохранился.')


def copy_remote_log(host,job,origin):
    target=None
    stamp=None
    try:
        offset=0
        while True:
            args=', '.join([fleet_root_expression(host),repr(job),repr(origin),repr(stamp),repr(offset)])
            data=json.loads(run_remote(host,LOG_SOURCE+'\nprint(json.dumps(log_piece('+args+')))\n',timeout=45))
            if data is None:
                if offset:
                    raise ValueError('log disappeared')
                return None
            if stamp is None:
                stamp=data['stamp']
                target=NamedTemporaryFile(prefix='mbs-log-',delete=False)
                name=data['name']
            if data['stamp']!=stamp or data['name']!=name:
                raise ValueError('log changed')
            block=base64.b64decode(data['chunk'],validate=True)
            target.write(block)
            offset+=len(block)
            if offset==stamp[2]:
                target.close()
                return Path(target.name),name
            if not block or offset>stamp[2]:
                raise ValueError('incomplete log chunk')
    except BaseException:
        if target:
            target.close()
            Path(target.name).unlink(missing_ok=True)
        raise
