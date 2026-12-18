"""SSH entry point. task, worker and payload are supplied by direct.py."""
import base64
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
import time
import zlib

def main():
    if task['node'] and socket.gethostname().split('.')[0]!=task['node']:
        raise ValueError('Неверное имя вычислительного узла.')
    root=Path(task['root'])
    state=root/'state.json'
    if state.exists():
        r=json.loads(state.read_text())
        if r['state']=='running':
            proc=Path('/proc')/str(r['pid'])/'stat'
            if not proc.exists() or proc.read_text().split()[21]!=r['identity']:
                r=json.loads(state.read_text())
                if r['state']=='running':
                    return dict(state='failed',detail='Процесс завершился вне очереди. Проверьте stdout.log.')
        try:
            native=json.loads((root/'result'/'fullauto_status.json').read_text())
            if r['state']=='running':
                r.update(live=fullauto_live(root/'result',native,task.get('cached_angles')),
                         error=native.get('combined_error95'),phase=native.get('status'),
                         phi=native.get('phi'),counts=native.get('counts_per_seed'),round=native.get('round'))
            for key in ('target_depth','depth_selection_fallback','automatic_depth','final_checks'):
                if key in native:
                    r[key]=native[key]
        except (OSError,ValueError):
            pass
        progress=root/'result'/'execution_progress.json'
        if progress.exists():
            try:
                phase=json.loads(progress.read_text())
                r['round']=phase.get('round',r.get('round'))
            except (OSError,ValueError):
                pass
        r['elapsed']=max(0,(time.time() if r['state']=='running' else r['updated'])-r['start'])
        return r
    if root.exists():
        if time.time()-root.stat().st_mtime<90:
            return dict(state='running',detail='Подготовка')
        return dict(state='failed',detail='Каталог уже существует без статуса. Повторный запуск заблокирован.')
    if not task.get('run'):
        return dict(state='failed',detail='Каталог расчёта недоступен.')
    spec=task['run']
    if task.get('depth_cpu_binary'):
        if (spec['method'] not in ('po','go') or spec['argv'][0]!=task['depth_cpu_binary']
                or not os.access(task['depth_cpu_binary'],os.X_OK)):
            raise ValueError('Сборка FullAuto с выбором допуска недоступна на сервере.')
    elif task.get('go_binary'):
        if spec['method']!='go' or spec['argv'][0]!=task['go_binary'] or not os.access(task['go_binary'],os.X_OK):
            raise ValueError('Сборка GO для контроля углов недоступна на сервере.')
    elif spec['method']!='adda' and not task['node']:
        config=json.loads((Path(task['campaign'])/'config.json').read_text())
        if spec['argv'][0]!=config['binary']:
            raise ValueError('Версия MBS-fast на сервере сменилась. Создайте новый план.')
        spec['lib']=config.get('environment',{}).get('LD_LIBRARY_PATH')
    root.mkdir(mode=0o700,parents=True,exist_ok=False)
    if payload:
        (root/('shape.obj' if 'pip' in spec else 'input.dat')).write_bytes(zlib.decompress(base64.b64decode(payload)))
    if 'avg' in spec:
        (root/'avg_params.dat').write_text(spec['avg'])
    (root/'request.json').write_text(json.dumps(spec))
    with open(str(root/'stdout.log'),'ab') as out:
        subprocess.Popen([sys.executable,'-c',worker],cwd=str(root),stdin=subprocess.DEVNULL,
                         stdout=out,stderr=subprocess.STDOUT,start_new_session=True)
    return dict(state='running',detail='Подготовка')

try:
    print(json.dumps(main()))
except Exception as e:
    print(json.dumps(dict(state='failed',detail=str(e)[:400])))
