"""Durable, serial CPU queue per host, independent of GPU admission."""
import base64
import hashlib
import json
from pathlib import Path
import time
import zlib
import particles
import ssh_transport
from settings import HERE, SERVERS, campaign, data_path

REMOTE=(HERE/'fullauto_progress.py').read_text()+'\n'+(HERE/'direct_remote.py').read_text()
WORKER=(HERE/'direct_worker.py').read_text()


def execute(host,root,p=None,cached_angles=None):
    task=dict(root=str(root),cached_angles=cached_angles,node=host if SERVERS[host].get('standalone') else None,campaign=campaign(host))
    data=b''
    if p:
        run=task['run']=p['_direct']
        if run['method'] in ('po','go') and run['argv'][0]==SERVERS[host].get('depth_cpu_binary'):
            task['depth_cpu_binary']=SERVERS[host]['depth_cpu_binary']
        elif run['method']=='go' and run['argv'][0]==SERVERS[host].get('go_binary'):
            task['go_binary']=SERVERS[host]['go_binary']
        if run['method']=='adda':
            import mesh_io
            data=mesh_io.pip_input(p)[0]
            if hashlib.sha256(data).hexdigest()!=run['obj_sha256']:
                raise ValueError('Геометрия изменилась после проверки.')
        elif p['shape']=='uploaded':
            data=particles.existing(p['particle_id']).read_bytes()
        elif p['shape']=='arb':
            data=data_path('reference_particle').read_bytes()
    payload=base64.b64encode(zlib.compress(data)).decode() if data else ''
    code='task,worker,payload='+repr((task,WORKER if p else '',payload))+'\n'+REMOTE
    return json.loads(ssh_transport.remote(host,code,timeout=60 if data else 20))


def tick(host,connect):
    with connect() as db:
        row=db.execute("""SELECT * FROM jobs WHERE host=? AND state IN ('running','pending','waiting','unavailable')
            AND json_extract(params,'$._direct') IS NOT NULL
            ORDER BY state='running' DESC, attempted DESC,priority='front' DESC,
            CASE WHEN priority='front' THEN (SELECT min(x.rowid) FROM jobs x WHERE x.batch=jobs.batch) END DESC,
            rowid LIMIT 1""",(host,)).fetchone()
    if not row or row['next_try']>time.time():
        return
    root=Path(row['output_parent'])/('lan_'+row['id'])
    launching=row['state']!='running'
    with connect() as db,db:
        db.execute('UPDATE jobs SET attempted=1 WHERE id=?',(row['id'],))
    delay=0
    progress=row["cpu_progress"]
    try:
        cached=(json.loads(progress or '{}').get('live') or {}).get('angles')
        res=execute(host,root,json.loads(row['params']) if launching else None,cached)
        state,detail=res['state'],res['detail']
        progress=json.dumps({key:res.get(key) for key in ('start','elapsed','round','target_depth',
                            'automatic_depth','depth_selection_fallback','final_checks','live','error','phase','phi','counts')})
    except (ValueError,FileNotFoundError) as e:
        state,detail='failed',str(e)
    except Exception:
        state='waiting' if launching else 'running'
        detail='Нет подтверждения от сервера. Повторная связь через минуту.'
        delay=60
    with connect() as db,db:
        db.execute('UPDATE jobs SET state=?,detail=?,updated=?,next_try=?,cpu_progress=? WHERE id=?',
                   (state,detail[:450],time.time(),time.time()+delay,progress,row['id']))

def matrix(host,root,method):
    name='mueller' if method=='adda' else 'mueller_fullauto.dat'
    path=Path(root)/'result'/name
    code="""import base64,sys
from pathlib import Path
p=Path(%r)
if p.is_symlink() or not p.is_file() or p.stat().st_size>32*1024*1024:
    sys.exit(1)
print(base64.b64encode(p.read_bytes()).decode())
""" % str(path)
    return base64.b64decode(ssh_transport.remote(host,code,timeout=60).strip(),validate=True)
