from collections import Counter
from contextlib import asynccontextmanager, closing, contextmanager
from pathlib import Path
import hashlib
import json
import logging
import os
import secrets
import re
import shlex
import sqlite3
import threading
import tempfile
import time
import uuid
import zipfile

from starlette.background import BackgroundTask
from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
import monitor
import run_history
import launch_commands
import history_final
import calculation
import direct
import completion_report
import orjson
from fastapi.responses import Response
import matrices
from geometry_preview import geometry
from publications import Publications
from queue_layout import default_parent, parent_path
import downloads
import lifecycle_dispatch
import refinements
import pole
import size_series
import server_settings
import password_auth
import particles
import parameters
import shape_series
import grapher_export
from selection_export import MAX_REQUEST_BYTES as SERIES_REQUEST_BYTES, export_series
from settings import state_dir, allowed_hosts, campaign
import lan_dispatch as dispatch

HERE = Path(__file__).resolve().parent
STATE = state_dir()
STATE.mkdir(mode=0o700, parents=True, exist_ok=True)
token_file = STATE/'operator.key'
if not token_file.exists():
    with os.fdopen(os.open(token_file,os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600),'w') as f:
        f.write(secrets.token_urlsafe(32)+'\n')
TOKEN = token_file.read_text().strip()
fleet = monitor.Monitor(STATE)
write_lock = threading.Lock()


database_lock = threading.RLock()

@contextmanager
def connect():
    with database_lock, closing(sqlite3.connect(STATE/'queue.sqlite',timeout=5)) as db:
        db.row_factory = sqlite3.Row
        yield db


with connect() as db:
    db.executescript('''
    PRAGMA journal_mode=WAL;
    CREATE TABLE IF NOT EXISTS batches(id TEXT PRIMARY KEY, digest TEXT, name TEXT, created REAL);
    CREATE TABLE IF NOT EXISTS jobs(id TEXT PRIMARY KEY, batch TEXT, host TEXT, params TEXT,
      state TEXT, detail TEXT, updated REAL, next_try REAL DEFAULT 0);
    CREATE TABLE IF NOT EXISTS queue_edits(host TEXT NOT NULL, job TEXT NOT NULL, token TEXT NOT NULL,
      action TEXT NOT NULL, state TEXT NOT NULL, detail TEXT DEFAULT '', updated REAL NOT NULL,
      PRIMARY KEY(host,job));
    CREATE INDEX IF NOT EXISTS jobs_due ON jobs(host,state,next_try);
    CREATE INDEX IF NOT EXISTS jobs_batch ON jobs(batch);
    ''')
    for column, definition in [('priority', "TEXT DEFAULT 'back'"), ('output_parent', 'TEXT'), ('attempted', 'INTEGER DEFAULT 1'), ('cpu_progress','TEXT')]:
        if column not in [r[1] for r in db.execute('PRAGMA table_info(jobs)')]:
            db.execute('ALTER TABLE jobs ADD COLUMN '+column+' '+definition)
    db.commit()


publications = Publications(connect,fleet)
history = run_history.RunHistory(connect,STATE)


def checked(request):
    if not password_auth.signed_in(request) and not secrets.compare_digest(request.headers.get('x-operator-key','').encode(),TOKEN.encode()):
        raise HTTPException(403,'Для изменения очереди войдите как администратор.')


def plan(body):
    selected=body['hosts']
    if not isinstance(selected,list) or not selected or any(h not in monitor.HOSTS for h in selected):
        raise ValueError('Выберите серверы для расчёта.')
    hosts=list(dict.fromkeys(selected))
    priority=body.get('priority','back')
    if priority not in ('front','back'):raise ValueError('Выберите положение в очереди.')
    paths=body.get('output_parents',{})
    if not isinstance(paths,dict) or set(paths)-set(hosts):raise ValueError('Проверьте серверы для путей.')
    parents={h:parent_path(paths.get(h) or default_parent(h)) for h in hosts}
    batch_uuid=uuid.UUID(body['request_id']) if body.get('request_id') else uuid.uuid4()
    stats={r['host']:r for r in fleet.snapshot()}
    mode=calculation.mode(body)
    commands=body.get('commands',{})
    if not isinstance(commands,dict):raise ValueError('Проверьте список команд.')
    cores={h:max(1,len(stats[h].get('gpus',[]))) if mode=='cuda' else 1 for h in hosts}
    load={h:sum(j['state'] in ('running','queued') for j in stats[h].get('jobs',[])) for h in hosts}
    with connect() as db:
        native_ids={h:{j['id'] for j in stats[h].get('jobs',[])} for h in hosts}
        for row in db.execute("SELECT id,host FROM jobs WHERE state IN ('waiting','unavailable','pending','queued','submitted','running')"):
            host=row['host']
            if host in load and 'lan_'+row['id'] not in native_ids[host]:
                load[host]+=1
    base=body['params']
    if not isinstance(base,dict):raise ValueError('Некорректные параметры.')
    if base.get('shape') == 'uploaded':
        particles.existing(base.get('particle_id'))
        name=base.get('particle_name','')
        if not isinstance(name,str) or len(name)>255 or any(ord(c)<32 for c in name):
            raise ValueError('Проверьте название файла частицы.')
    candidates=[h for h in hosts if stats[h].get('online') and not stats[h].get('paused')] or hosts
    rows=[]
    for index,dimensions in enumerate(shape_series.expand(body)):
        p={**base,**dimensions}
        shape=p.get('shape','droxtal')
        host=min(candidates,key=lambda h:((load[h]+1)/cores[h],hosts.index(h)))
        ident=uuid.uuid5(batch_uuid,json.dumps([shape,index,dimensions],sort_keys=True)).hex
        geom=str(Path(campaign(host))/particles.native_path(p['particle_id'],'lan_'+ident)) if p.get('shape')=='uploaded' else 'arb1_planar_mbs.dat'
        load[host]+=1
        output=str(Path(parents[host])/('lan_'+ident))
        label=shape_series.label(shape,p)
        try:
            command=calculation.prepare(body,p,host,stats[host],geom,output,commands.get(ident))
        except ValueError as exc:
            raise ValueError(f'Набор №{index+1} ({label}). {exc}') from exc
        rows.append(dict(id=ident,host=host,params=p,dimensions=dimensions,geometry_label=label,priority=priority,output_parent=parents[host],output=output,
                         budgets=parameters.effective_tolerances(p,backend='cuda' if mode=='cuda' else 'cpu'),command=command))
    if commands.keys()-{r['id'] for r in rows}:raise ValueError('Список команд устарел. Проверьте план.')
    return rows


host_locks = {h:threading.Lock() for h in monitor.HOSTS}
WAITING_STATES = {'queued','pending','waiting','unavailable','submitted'}

def finish_edit(db, edit, state, detail='', delivered=False):
    db.execute('UPDATE queue_edits SET state=?, detail=?, updated=? WHERE host=? AND job=? AND token=?',
               (state, detail,time.time(),edit['host'],edit['job'],edit['token']))
    if not edit['job'].startswith('lan_'):
        return
    job = edit['job'][4:]
    if state=='cancelled':
        db.execute("UPDATE jobs SET state='cancelled',detail='',updated=? WHERE host=? AND id=?",
                   (time.time(),edit['host'],job))
    elif state=='reordered':
        db.execute("UPDATE jobs SET priority=?,state=CASE WHEN ? THEN 'queued' ELSE state END,detail='',updated=? WHERE host=? AND id=?",
                   (edit['action'],delivered,time.time(),edit['host'],job))


def apply_edit(edit):
    host,key,action=edit['host'],edit['job'],edit['action']
    with connect() as db:
        local=db.execute('SELECT state,attempted,params FROM jobs WHERE host=? AND id=?',
                         (host,key[4:] if key.startswith('lan_') else '')).fetchone()
    if local and not local['attempted'] and local['state'] in WAITING_STATES:
        result={'state':'absent'}
    elif local and '_direct' in json.loads(local['params']):
        result={'state':'already_started_or_finished'}
    else:
        try:
            result=dispatch.edit_pending(host,key,action,edit['token'])
        except Exception:
            result={'state':'retry','detail':'Сервер пока не подтвердил изменение.'}
    state=result['state']
    if state=='absent':
        if local and local['state'] in WAITING_STATES:
            state='cancelled' if action=='cancel' else 'reordered'
        else:
            state='missing'
    with connect() as db, db:
        finish_edit(db,edit,'requested' if state=='retry' else state,result.get('detail',''),result['state']=='reordered')


def deliver_once(h):
    with connect() as db:
        edits=db.execute("SELECT * FROM queue_edits WHERE host=? AND state='requested' ORDER BY updated",(h,)).fetchall()
    for edit in edits:
        apply_edit(edit)
    direct.tick(h,connect)
    if monitor.SERVERS[h].get('standalone'):
        return
    with connect() as db:
        rows=db.execute("SELECT id,params,priority,output_parent,batch,rowid,(SELECT min(x.rowid) FROM jobs x WHERE x.batch=jobs.batch) AS batch_order FROM jobs WHERE host=? AND state IN ('pending','waiting','unavailable') AND next_try<=? AND json_extract(params,'$._direct') IS NULL AND NOT EXISTS (SELECT 1 FROM queue_edits e WHERE e.host=jobs.host AND e.job='lan_'||jobs.id AND e.state='requested') ORDER BY (priority='front') DESC, CASE WHEN priority='front' THEN (SELECT min(x.rowid) FROM jobs x WHERE x.batch=jobs.batch) END DESC, rowid LIMIT 256",(h,time.time())).fetchall()
    if rows:
        with connect() as db, db:
            db.executemany('UPDATE jobs SET attempted=1 WHERE id=?',[(r['id'],) for r in rows])
        placements={r['id']:dict(parent=r['output_parent'], priority=r['priority'], sequence=r['rowid'],
                                batch=r['batch_order']) for r in rows if r['output_parent']}
        results=dispatch.dispatch_batch(h,{r['id']:json.loads(r['params']) for r in rows},placements=placements,launch=True)
        with connect() as db, db:
            for key,res in results.items():
                state='waiting' if res.get('retry') else res['state']
                db.execute('UPDATE jobs SET state=?,detail=?,updated=?,next_try=? WHERE id=?',
                           (state,res.get('detail','')[:450],time.time(),time.time()+60,key))


def delivery(h):
    while True:
        try:
            with host_locks[h]:
                deliver_once(h)
        except Exception:
            logging.exception('Queue delivery on %s',h)
        time.sleep(8)


@asynccontextmanager
async def lifespan(app):
    threading.Thread(target=fleet.loop,daemon=True).start()
    threading.Thread(target=history.loop,args=(queue,),daemon=True).start()
    threading.Thread(target=publications.periodic,daemon=True).start()
    for h in monitor.HOSTS:
        threading.Thread(target=delivery,args=(h,),daemon=True).start()
    yield


app=FastAPI(docs_url=None,redoc_url=None,openapi_url=None,lifespan=lifespan)
app.mount('/static',StaticFiles(directory=HERE/'static'),name='assets')


@app.middleware('http')
async def local_only(req,call_next):
    # Origin checks also protect read-only refresh endpoints from drive-by requests.
    host=req.headers.get('host','')
    allowed=allowed_hosts()
    if host not in allowed or (req.method=='POST' and req.headers.get('origin') not in (None,'http://'+host,'https://'+host)):
        return JSONResponse({'detail':'Источник запроса не разрешён.'},status_code=403)
    if req.method=='POST' and (not req.headers.get('content-length','0').isdigit() or int(req.headers.get('content-length','0'))>{'/api/history/export':2**20, '/api/preview':2**20, '/api/submit':2**20, '/api/particles':particles.MAX_BYTES, '/api/exports/grapher':grapher_export.MAX_BODY_BYTES, '/api/matrix-series/export':SERIES_REQUEST_BYTES}.get(req.url.path,65536) or req.headers.get('transfer-encoding')):
        return JSONResponse({'detail':'Слишком большой запрос.'},status_code=413)
    response=await call_next(req)
    response.headers['X-Content-Type-Options']='nosniff'
    response.headers['Referrer-Policy']='same-origin' if req.url.path=='/' else 'no-referrer'
    response.headers['X-Frame-Options']='DENY'
    response.headers['Cache-Control']='no-store' if req.url.path.startswith('/api') else 'no-cache'
    return response


@app.get('/')
def home():
    static = HERE/'static'
    def version_asset(match):
        name = match.group(1)
        digest = hashlib.sha256((static/name).read_bytes()).hexdigest()[:12]
        return f'"/static/{name}?v={digest}"'
    html = re.sub(r'"/static/([a-z0-9.-]+\.(?:js|css))"', version_asset, (static/'index.html').read_text())
    return Response(content=html, media_type='text/html')


@app.get('/api/admin/servers')
def server_configuration(request: Request):
    checked(request)
    return server_settings.catalog()


@app.post('/api/admin/servers/{host}/{action}')
def edit_server(host: str, action: str, body: dict, request: Request):
    checked(request)
    try:
        if action == 'test':
            return server_settings.diagnose(host,body)
        if action == 'save':
            return server_settings.save(host,body)
        raise HTTPException(404,'Неизвестное действие.')
    except server_settings.Conflict as exc:
        raise HTTPException(409,str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(422,str(exc)) from exc


@app.get('/api/session')
def session(request:Request):
    return {'admin':password_auth.signed_in(request)}


@app.post('/api/login')
def login(body:dict, request:Request):
    token = password_auth.login(body.get('password'))
    if not token:
        raise HTTPException(403,'Неверный пароль администратора.')
    response = JSONResponse({'admin':True})
    response.set_cookie(password_auth.COOKIE,token,max_age=password_auth.TTL,
                        httponly=True,samesite='strict',secure=request.url.scheme=='https')
    return response


@app.post('/api/logout')
def logout(request:Request):
    password_auth.logout(request)
    response = JSONResponse({'admin':False})
    response.delete_cookie(password_auth.COOKIE)
    return response


@app.get('/api/schema')
def schema():return parameters.parameter_schema()


@app.get('/api/fleet')
def status():
    data=fleet.snapshot()
    counts={d['host']:Counter(j['state'] for j in d.get('jobs',[])) for d in data}
    with connect() as db:
        for host,state,n in db.execute("SELECT host,state,count(*) FROM jobs WHERE json_extract(params,'$._direct') IS NOT NULL GROUP BY host,state"):
            if host in counts:counts[host]['queued' if state in WAITING_STATES else state]+=n
    return [dict({k:v for k,v in d.items() if k!='jobs'},default_output_parent=default_parent(d['host']),
                 modes=calculation.modes(d['host'],d),counts=counts[d['host']]) for d in data]


@app.post('/api/refresh')
def refresh():
    fleet.refresh()
    return {'ok':True}


def native_queue_rows(samples, builds):
    rows = {}
    for sample in samples:
        host = sample['host']
        plan = builds.get(host, {})
        confirmed = plan.get('jobs', {}) if sample.get('runner_sha256') and plan.get('runner_sha256') == sample['runner_sha256'] else {}
        for record in sample.get('jobs', []):
            key = record['id']
            row = dict(record, host=host, online=sample.get('online'), seen=sample.get('last_good'))
            argv = row.pop('launch_argv',None)
            if argv:
                row['command'] = launch_commands.command(argv)
            previous = row.get('previous_launch')
            if previous:
                row['previous_launch'] = dict(previous,command=launch_commands.command(previous['command']))
            if row.get('state') == 'queued':
                row['revision'] = None
                row.pop('binary_path', None)
                if key in confirmed and not row.get('planned_revision'):
                    row.update(planned_revision=confirmed[key]['revision'], planned_binary=confirmed[key]['binary'])
            rows[host, key] = row
    return rows


@app.get('/api/queue')
def queue():
    try:
        builds = json.loads((STATE/'queue_builds.json').read_text())
    except (OSError, ValueError):
        builds = {}
    native = native_queue_rows(fleet.snapshot(), builds)
    from matrix_locations import run_copies
    archived = {(r.get('host'),r.get('id'),r.get('output')) for r in run_copies(STATE).values()
                if isinstance(r,dict) and r.get('output')}
    with connect() as db:
        edits=db.execute('SELECT * FROM queue_edits').fetchall()
        rows=db.execute('SELECT j.rowid AS sequence, j.*, b.name,b.created FROM jobs j JOIN batches b ON j.batch=b.id ORDER BY j.rowid DESC').fetchall()
    for r in rows:
        if r['host'] not in monitor.HOSTS:
            continue
        p=json.loads(r['params'])
        key=r['host'],'lan_'+r['id']
        info=native.setdefault(key,dict(host=r['host'],id=key[1],state=r['state'],shape=p['shape'],size=p['size_um'],wave=p['wavelength_um'],reason=r['detail'],target_percent=p['tolerance_percent'] if '_refinement' in p else parameters.effective_tolerances(p)['effective_percent'],angles=[p.get('theta_min',0),p.get('theta_max',180)]))
        if p.get('size_um') and p.get('shape') in parameters.SHAPE_BY_NAME and '_refinement' not in p:
            info['geometry_label']=shape_series.label(p['shape'],p)
        info.update(refinement_mode=p.get('_refinement',{}).get('mode'),particle_name=p.get('particle_name'),batch=r['name'],batch_id=r['batch'],submitted=r['created'],sequence=r['sequence'],priority=r['priority'],
                    output=info.get('output') or str(Path(r['output_parent'] or default_parent(r['host']))/key[1]))
        if info.get('state')=='converged' and (*key,info.get('output')) in archived:
            info.update(storage_only=True,can_stop=False,can_resume=False)
        if info.get('state') == 'awaiting_checkpoint':
            info.update(can_stop=False, can_resume=False, refinement_mode=None,
                        angles=[p.get('theta_min', 0), p.get('theta_max', 180)])
        elif info.get('transfer_mode') in ('checkpoint','verified_jobs'):
            info['refinement_mode'] = None
        if '_direct' in p:
            spec=p['_direct']
            progress=json.loads(r['cpu_progress'] or '{}')
            info.update(method=spec['method'],threads=spec['threads'],direct=True,
                        n=progress.get('target_depth'),automatic_depth=progress.get('automatic_depth'),
                        depth_selection_fallback=progress.get('depth_selection_fallback'),final_checks=progress.get('final_checks'),
                        go_control=spec.get('go_control'),go_intervals=spec.get('go_intervals'),
                        target_percent=None if spec['method']=='adda' else 100*float(spec['argv'][spec['argv'].index('--fullauto')+1]),
                        pip_command=launch_commands.command(spec.get('pip')),
                        command=shlex.join(spec['argv']),started=progress.get('start'),can_stop=False,
                        elapsed_seconds=progress.get('elapsed'),round=progress.get('round'),seen=r['updated'],
                        online=bool(progress.get('elapsed') is not None and r['next_try']<=time.time()))
            if info['state']=='running' and progress.get('live'):
                info.update({k:progress.get(k) for k in ('live','error','phase','phi','counts')})
            if info['state'] in ('converged','failed','incomplete'):info['finished']=r['updated']
        if r['state']=='cancelled' and info['state'] in WAITING_STATES:
            info['state']='cancelled'
    for edit in edits:
        job=native.get((edit['host'],edit['job']))
        if job is None:continue
        if edit['state']=='requested':
            job.update(pending_edit=edit['action'], edit_detail=edit['detail'])
        elif edit['state']=='already_started_or_finished':
            job['edit_detail']='Расчёт уже вышел из очереди. Запрос изменения отклонён.'
        elif edit['state']=='cancelled' and job['state'] in WAITING_STATES:
            job['state']='cancelled'
    return list(native.values())


@app.get('/api/history')
def history_list():
    history.sync(queue)
    return history.records()


@app.get('/api/history/{key}/final')
@app.get('/api/history/{key}/angles')
def history_final_summary(key:str,request:Request):
    rows=history.records({key})
    if not rows or 'matrix' not in (rows[0].get('results') or ()):
        raise HTTPException(404,'Итоговая матрица ещё не сохранена.')
    try:
        if request.url.path.endswith('/angles'):
            return Response(history_final.read(history.path(key),angles=True),media_type='application/json')
        return history_final.read(history.path(key))
    except (OSError,ValueError,zipfile.BadZipFile):
        raise HTTPException(503,'Не удалось прочитать параметры из архива.')


@app.get('/api/history/{key}/matrix')
@app.get('/api/history/{key}/integrals')
@app.get('/api/history/{key}/results')
def history_result(key:str,request:Request):
    kind=request.url.path.rsplit('/',1)[-1]
    rows=history.records({key})
    if not rows or not rows[0].get('results'):
        raise HTTPException(404,'У этого запуска нет сохранённой итоговой матрицы.')
    row=rows[0]
    if kind=='results':
        return history_package(rows,results_only=True)
    try:
        with zipfile.ZipFile(history.path(key)) as z:
            member=run_history.result_members(z).get(kind)
            if not member:
                raise HTTPException(404,'Итоговая таблица отсутствует.')
            data=z.read(member)
    except (OSError,zipfile.BadZipFile):
        raise HTTPException(503,'Не удалось прочитать сохранённый результат.')
    name=run_history.result_name(row)+'_'+Path(member).name
    if not Path(member).suffix:
        name+='.txt'
    return Response(data,media_type='application/octet-stream',
                    headers={'Content-Disposition':f'attachment; filename="{name}"'})


@app.get('/api/history/{key}/download')
def history_download(key:str,request:Request):
    checked(request)
    rows=history.records({key})
    if not rows:
        raise HTTPException(404,'Запуск не найден.')
    row=rows[0]
    if row['archive']=='pending':
        history.save(row)
        rows=history.records({key})
    if rows and rows[0]['archive'] in ('ready','partial'):
        return FileResponse(history.path(key),media_type='application/zip',
                            filename='mbs_'+row['method']+'_'+key+'.zip')
    if row['archive']=='pending':
        raise HTTPException(503,'Итоговые файлы ещё не получены. Повторите позже.')
    return history_package(rows)


def history_package(rows,results_only=False):
    with tempfile.NamedTemporaryFile(dir=history.folder,suffix='.zip',delete=False) as out:
        path=Path(out.name)
        try:
            export=history.export_results if results_only else history.export
            export(rows,out)
        except Exception:
            path.unlink(missing_ok=True)
            raise
    filename='mbs_history.zip'
    if results_only:
        filename=run_history.result_name(rows[0])+'.zip' if len(rows)==1 else 'mbs_results.zip'
    return FileResponse(path,media_type='application/zip',filename=filename,
                        background=BackgroundTask(path.unlink))


@app.post('/api/history/export')
async def history_export(request:Request):
    from urllib.parse import parse_qs
    from starlette.concurrency import run_in_threadpool
    fields=parse_qs((await request.body()).decode('ascii','replace'))
    keys=set(fields.get('key',[]))
    kind=fields.get('format',[''])[0]
    if kind in ('csv','zip'):
        checked(request)
    if not keys or kind not in ('csv','zip','results','summary'):
        raise HTTPException(422,'Выберите запуски и формат.')
    rows=await run_in_threadpool(history.records,keys)
    if len(rows)!=len(keys):
        raise HTTPException(409,'Данные обновились. Обновите список запусков.')
    if kind in ('csv','summary'):
        fields=run_history.FIELDS if kind=='csv' else run_history.SUMMARY_FIELDS
        return Response(run_history.csv_data(rows,fields),media_type='text/csv',
                        headers={'Content-Disposition':'attachment; filename="mbs_history.csv"'})
    return await run_in_threadpool(history_package,rows,kind=="results")


@app.get('/api/stopped')
def stopped_jobs(request:Request):
    checked(request)
    return [j for j in queue() if j['state']=='stopped']


@app.post('/api/queue/{host}/{job}/lifecycle')
def lifecycle_action(host:str, job:str, body:dict, request:Request):
    checked(request)
    action=body.get('action')
    if (host not in host_locks or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,159}',job)
            or action not in ('stop','resume') or body.get('confirmed') is not True
            or not isinstance(body.get('attempt'),str) or len(body['attempt'])>160):
        raise HTTPException(422,'Выберите расчёт и подтвердите действие.')
    with host_locks[host]:
        try:
            result=lifecycle_dispatch.send(host,job,action,body['attempt'],body.get('allow_no_checkpoint') is True)
        except Exception as exc:
            logging.warning('Lifecycle delivery failed on %s: %s',host,type(exc).__name__)
            raise HTTPException(503,'Нет подтверждения от сервера. Обновите состояние задачи.')
    if 'error' in result:raise HTTPException(409,result['error'])
    fleet.refresh()
    return result


@app.post('/api/queue/{host}/{job}/edit')
def queue_edit(host:str, job:str, body:dict, request:Request):
    checked(request)
    action=body.get('action')
    if host not in host_locks or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,159}',job) or action not in ('front','back','cancel'):
        raise HTTPException(422,'Проверьте сервер, расчёт и действие.')
    with host_locks[host]:
        with connect() as db, db:
            previous=db.execute('SELECT * FROM queue_edits WHERE host=? AND job=?',(host,job)).fetchone()
            if previous and previous['state']=='requested':
                if previous['action']!=action:raise HTTPException(409,'Предыдущий запрос ещё обрабатывается.')
            else:
                current=next((r for r in queue() if r['host']==host and r['id']==job),None)
                if not current or current['state'] not in WAITING_STATES:
                    raise HTTPException(409,'Изменить можно только ожидающую задачу.')
                db.execute("INSERT OR REPLACE INTO queue_edits VALUES(?,?,?,?,?,?,?)",
                           (host,job,uuid.uuid4().hex,action,'requested','',time.time()))
        with connect() as db:
            edit=db.execute('SELECT * FROM queue_edits WHERE host=? AND job=?',(host,job)).fetchone()
        apply_edit(edit)
        with connect() as db:
            result=dict(db.execute('SELECT state,detail FROM queue_edits WHERE host=? AND job=?',(host,job)).fetchone())
    if result['state'] in ('missing','already_started_or_finished'):
        raise HTTPException(409,'Задача уже запущена или больше не ожидает на выбранном сервере.')
    fleet.refresh()
    return result


def validate(body):
    try:return plan(body)
    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:
        raise HTTPException(422,str(exc)[:350])


@app.post('/api/particles')
async def upload_particle(request:Request):
    from starlette.concurrency import run_in_threadpool
    checked(request)
    try:
        return await run_in_threadpool(particles.accept, await request.body())
    except ValueError as exc:raise HTTPException(422,str(exc))
    except RuntimeError as exc:raise HTTPException(503,str(exc))


@app.post('/api/geometry-series')
def geometry_series(body:dict):
    try:
        rows=shape_series.expand(body)
        name=body.get('params',{}).get('shape','droxtal')
        return [dict(dimensions=p,geometry_label=shape_series.label(name,p)) for p in rows]
    except (ValueError,TypeError,ArithmeticError) as exc:
        raise HTTPException(422,str(exc))


@app.post('/api/geometry')
def geometry_model(body:dict):
    try:return geometry(body)
    except (ValueError,TypeError,ArithmeticError) as exc:raise HTTPException(422,str(exc))
    except RuntimeError as exc:raise HTTPException(503,str(exc))


@app.post('/api/budgets')
def budgets(body:dict):
    try:return parameters.effective_tolerances(body,backend=body.get("backend","cuda"))
    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:raise HTTPException(422,str(exc))


@app.post('/api/preview')
def preview(body:dict):return validate(body)


@app.post('/api/submit')
def submit(body:dict, request:Request):
    checked(request)
    try:key=str(uuid.UUID(body.get('request_id','')))
    except (ValueError,TypeError):raise HTTPException(422,'Некорректный идентификатор очереди.')
    digest=hashlib.sha256(json.dumps(body,sort_keys=True).encode()).hexdigest()
    with write_lock, connect() as db, db:
        old=db.execute('SELECT digest FROM batches WHERE id=?',(key,)).fetchone()
        if old:
            if old[0]!=digest:raise HTTPException(409,'Этот идентификатор уже использован.')
        else:
            rows=validate(body)
            if 'preview_hosts' in body and body['preview_hosts']!=[r['host'] for r in rows]:
                raise HTTPException(409,'Распределение серверов изменилось. Проверьте план ещё раз.')
            label=str(body.get('name') or ('Серия ADDA' if body.get('method')=='adda' else 'Серия fullauto'))[:96]
            db.execute('INSERT INTO batches VALUES(?,?,?,?)',(key,digest,label,time.time()))
            db.executemany('INSERT INTO jobs(id,batch,host,params,state,detail,updated,priority,output_parent,attempted) VALUES(?,?,?,?,?,?,?,?,?,0)',
                           [(r['id'],key,r['host'],json.dumps(r['params']),'pending','',time.time(),r['priority'],r['output_parent']) for r in rows])
    return {'batch':key}


@app.get('/api/refinements/{ident}')
def refinement_options(ident:str, percent:float=None):
    if percent is not None and not 0<percent<100:raise HTTPException(422,'Укажите допуск от 0 до 100%.')
    try:return refinements.prepare(publications,STATE,ident,percent)
    except (KeyError,ValueError,FileNotFoundError) as e:raise HTTPException(422,str(e))
    except ConnectionError as e:raise HTTPException(503,str(e))


@app.post('/api/refinements/{ident}')
def submit_refinement(ident:str,body:dict,request:Request):
    checked(request)
    try:
        key=str(uuid.UUID(body['request_id']))
        percent=float(body['percent'])
        mode=body['mode']
        priority=body.get('priority','back')
        if priority not in ('front','back'):raise ValueError('Выберите положение в очереди.')
        if mode not in ('window','fresh') or not 0<percent<100:raise ValueError('Недействительный план.')
        plan_digest=body['plan_digest']
        if not isinstance(plan_digest,str) or len(plan_digest)!=64:raise ValueError('Обновите план досчёта.')
        token=body['token']
        if not isinstance(token,str) or len(token)!=64:raise ValueError('Проверьте параметры.')
    except (TypeError,KeyError,ValueError) as e:raise HTTPException(422,str(e))
    digest=hashlib.sha256(json.dumps((['refine',ident,percent,mode,token,plan_digest]+(['front'] if priority=='front' else []))).encode()).hexdigest()
    def replay(db):
        old=db.execute('SELECT digest FROM batches WHERE id=?',(key,)).fetchone()
        if old and old[0]!=digest:raise HTTPException(409,'Идентификатор запроса уже занят.')
        return bool(old)
    with connect() as db:
        if replay(db):return {'batch':key}
    r=refinement_options(ident,percent)
    if not r.get('available') or r['mode']!=mode or r['token']!=token or r['plan_digest']!=plan_digest:raise HTTPException(409,'Чекпоинт изменился. Обновите план.')
    args=r['args'];ri=next((args[i+1:i+3] for i,v in enumerate(args) if v in ('--ri','--refractive-index')),[])
    if len(ri)!=2:raise HTTPException(422,'Исходный показатель преломления не найден.')
    spec={k:r[k] for k in ('origin','token','mode','percent','angles','args','selected')}
    params=dict(shape=r['shape'],size_um=r['size'],wavelength_um=r['wave'],ri_real=float(ri[0]),ri_imag=float(ri[1]),
                theta_min=r['angles'][0],theta_max=r['angles'][1],tolerance_percent=percent,_refinement=spec)
    host=r['host']
    label=('Досчёт с чекпоинта' if mode=='window' else 'Новый fullauto')+' · '+str(percent)+'% · '+ident
    with write_lock,connect() as db, db:
        if not replay(db):
            db.execute('INSERT INTO batches VALUES(?,?,?,?)',(key,digest,label,time.time()))
            db.execute('INSERT INTO jobs(id,batch,host,params,state,detail,updated,priority,output_parent,attempted) VALUES(?,?,?,?,?,?,?,?,?,0)',
                       (uuid.uuid5(uuid.UUID(key),ident).hex,key,host,json.dumps(params),'pending','',time.time(),priority,default_parent(host)))
    return {'batch':key}


@app.get('/api/matrices')
def catalog():
    return [dict(row, has_checkpoint_link=refinements.has_checkpoint_link(row)) for row in publications.catalog()]


@app.post('/api/matrices/refresh')
def recatalog():
    info=publications.start()
    return dict(info,message='Идёт сбор опубликованных матриц с доступных серверов.' if info['busy'] else 'Каталог обновлён.')


@app.get('/api/sync')
def sync_info():return dict(publications.info)


@app.get('/api/report/{period}')
def completion(period:str):
    if period not in completion_report.PERIODS:raise HTTPException(404,'Неизвестный период.')
    return completion_report.report(fleet.snapshot(),publications.catalog(),period)


@app.post('/api/launch-commands')
def matrix_commands(body:dict):
    requested = body.get('matrices')
    if (not isinstance(requested,dict) or not 1<=len(requested)<=64 or
            not all(isinstance(k,str) and (v is None or isinstance(v,str)) for k,v in requested.items())):
        raise HTTPException(422,'Выберите от 1 до 64 матриц.')
    return launch_commands.for_matrices(requested,publications,history)


@app.post('/api/curves')
def curves(body:dict):
    ids, element = body.get('ids'), body.get('element')
    if not isinstance(ids,list) or not 1 <= len(ids) <= 12 or not all(isinstance(i,str) for i in ids) or element not in matrices.ELEMENTS:
        raise HTTPException(422,'Проверьте матрицы и элемент.')
    result={}
    for ident in dict.fromkeys(ids):
        try:
            result[ident]=publications.curve(ident,element)
        except (FileNotFoundError,KeyError,ValueError):
            result[ident]=None
    return Response(orjson.dumps(result,option=orjson.OPT_SERIALIZE_NUMPY),media_type='application/json')


@app.get('/api/size-series/catalog')
def size_catalog():
    return size_series.catalogue(publications)


@app.get('/api/size-series')
def size_data(shape:str,wave:float,method:str='PO',element:str='M11'):
    try:
        data=size_series.series(publications,shape,wave,method,element)
    except ValueError as exc:
        raise HTTPException(422,str(exc))
    return Response(orjson.dumps(data,option=orjson.OPT_SERIALIZE_NUMPY),media_type='application/json')


@app.get('/api/backscatter/catalog')
def backscatter_catalog():
    return pole.scice.catalogue()


@app.get('/api/backscatter')
def backscatter(shape:str,wave:float):
    return pole.records(publications,shape,wave)


@app.post('/api/matrix-series/export')
def download_series(body:dict):
    return export_series(publications,STATE,body)


@app.get('/api/exports/grapher')
def check_grapher():
    return {'available': True, 'format': 'gpj' if grapher_export.conversion_folder() else 'bas'}


@app.get('/api/exports/grapher/example')
def grapher_example():
    path = HERE/'static/examples/MBS-demo.bas'
    return FileResponse(path, filename=path.name, media_type='application/octet-stream')


@app.post('/api/exports/grapher')
def download_grapher_project(body:dict):
    return grapher_export.response(body)


@app.get('/api/matrices/{ident}')
def get_matrix(ident:str):
    try:return publications.matrix(ident)
    except (KeyError,ValueError,FileNotFoundError):raise HTTPException(404,'Матрица недоступна.')


@app.get('/api/matrices/{ident}/files/{kind}')
def download_file(ident:str,kind:str,version:str=''):
    try:
        if kind=='matrix' and ident.startswith('iitm-'):
            data=size_series.iitm_catalog.matrix_tsv(ident)
            return Response(data,media_type='text/tab-separated-values',
                            headers={'Content-Disposition':'attachment; filename="IITM-mueller.tsv"'})
        if kind=='matrix':return downloads.native_matrix(publications,ident,STATE,version)
        if kind=='log':return downloads.log_download(publications,ident,STATE,version)
    except (KeyError,FileNotFoundError):
        raise HTTPException(404,'Файл отсутствует в базе матриц.')
    raise HTTPException(404,'Неизвестный вид файла.')


@app.get('/plotly.js')
def plotly():
    from plotly import __file__ as pl
    return FileResponse(Path(pl).parent/'package_data/plotly.min.js',media_type='application/javascript')

@app.get('/api/jobs/{host}/{job_id}/matrix')
def direct_matrix(host:str,job_id:str,request:Request):
    checked(request)
    with connect() as db:
        row=db.execute("SELECT params,output_parent FROM jobs WHERE host=? AND 'lan_'||id=? AND state IN ('converged','incomplete')",
                       (host,job_id)).fetchone()
    spec=json.loads(row['params']).get('_direct') if row else None
    if not spec or not re.fullmatch('lan_[0-9a-f]{32}',job_id):
        raise HTTPException(404,'Матрица отсутствует.')
    try:
        data=direct.matrix(host,Path(row['output_parent'])/job_id,spec['method'])
    except Exception:
        raise HTTPException(503,'Проверьте связь с сервером и наличие матрицы размером до 32 МиБ.')
    return Response(data,media_type='application/octet-stream',
                    headers={'Content-Disposition':f'attachment; filename="{spec["method"]}_{job_id}.dat"'})


@app.get('/api/jobs/{host}/{job_id}/angles')
def job_angles(host:str, job_id:str):
    from job_detail import live_angles
    row = next((r for r in queue() if r['host']==host and r['id']==job_id),None)
    if (not row or row.get('state') != 'running' or row.get('method') in ('adda','go')
            or not (row.get('direct') or matrices.publishable(row.get('shape')))):
        raise HTTPException(404,'Активный расчёт физической оптики не найден.')
    try:
        return Response(live_angles(row),media_type='application/json',headers={'Cache-Control':'no-store'})
    except FileNotFoundError:
        raise HTTPException(409,'Матрица обновилась. Повторите после следующего опроса очереди.')
    except KeyError:
        raise HTTPException(404,'Для этой матрицы нет доступной таблицы точности по углам.')
    except Exception:
        raise HTTPException(503,'Не удалось прочитать угловую статистику с сервера.')


@app.get('/api/jobs/{host}/{job_id}/detail')
def job_history(host:str, job_id:str):
    record = next((j for j in queue() if j['id']==job_id and j['host']==host),None)
    if record is None or not (record.get('direct') or matrices.publishable(record.get('shape'))):raise HTTPException(404,'Задача отсутствует в очереди.')
    basic = dict(host=host,job=job_id,state=record['state'],started=record.get('started'),
                 finished=record.get('finished'),elapsed_seconds=record.get('elapsed_seconds'),
                 parameters={},events=[],integrals={},log_paths=[])
    basic.update(queue_output=record.get('output'), binary_path=record.get('binary_path'), planned_binary=record.get('planned_binary'))
    if record['state']=='running':
        basic['progress']={k:record.get(k) for k in ('live','state','phase','error','target_percent',
                              'round','n','depth_selection_fallback','online','seen','method','acceptance')}
    if record.get('direct'):
        root=record['output']
        basic.update(parameters=dict(method=record['method'],threads=record['threads'],command=record['command']),
                     coverage=record.get('reason') or 'Ожидает запуска',log_paths=[root+'/stdout.log',root+'/result'])
        if record.get('storage_only') and record['state']=='converged':
            filename = 'mueller' if record['method']=='adda' else 'mueller_fullauto.dat'
            basic.update(matrix_path=root+'/result/'+filename, origin_directory=root, storage_only=True)
        return basic
    if record['state']=='awaiting_checkpoint':
        basic.update(parameters={k:record[k] for k in ('size','wave','angles','target_percent') if record.get(k) is not None},
                     coverage=record.get('reason') or 'Ожидает переноса и проверки чекпоинта.')
        return basic
    if record['state'] in ('pending','waiting','queued','unavailable','submitted'):
        with connect() as db:
            r=db.execute('SELECT params FROM jobs WHERE id=? AND host=?',(job_id.removeprefix('lan_'),host)).fetchone()
        if r:
            basic.update(parameters=json.loads(r[0]),coverage='Заявка сохранена. История подбора появится после запуска.')
        else:
            basic.update(parameters={k:record[k] for k in ('size','wave','angles','target_percent') if record.get(k) is not None},coverage='Ожидает запуска на сервере.')
        return basic
    try:
        from job_detail import get_detail
        details=(get_detail(host,job_id,stored_output=record['output']) if record.get('storage_only')
                 else get_detail(host,job_id))
    except Exception:
        details={}
        try:
            a=matrices.archive_detail(job_id)
            if a.get('host')==host or any(x.get('id')==job_id and x.get('host')==host for x in matrices.catalog()):
                details=a
        except (KeyError,FileNotFoundError):pass
        basic['coverage']='Подробный журнал с сервера сейчас недоступен.'
    return {**basic,**{k:v for k,v in details.items() if v is not None}}


@app.get('/api/matrix-detail/{ident}')
def publication_detail(ident:str):
    try:
        return publications.local_detail(ident,STATE)
    except KeyError:raise HTTPException(404,'Матрица отсутствует в каталоге.')

@app.get('/api/matrix-history/{ident}')
def publication_history(ident:str):
    data=publication_detail(ident)
    origin=data.get('origin') or data.get('source_matrix')
    host=data.get('host')
    job=data.get('job') or ident
    if origin and host in monitor.HOSTS and isinstance(job,str):
        try:
            from job_detail import get_detail
            native=get_detail(host,job,publication_path=origin)
        except (KeyError,ValueError,RuntimeError,OSError,TimeoutError):
            native={}
        if native.get('matrix_path')==origin and (native.get('events') or native.get('round_series',{}).get('round')):
            if native.get('assembly'):
                stored = data.get('assembly') or {}
                data['assembly']={**stored,**{k:v for k,v in native['assembly'].items() if v is not None and (v!=[] or not stored.get(k))}}
            for key in ('events','round_series','round_series_coverage','coverage'):
                if native.get(key):data[key]=native[key]
            data['log_paths']=list(dict.fromkeys(data.get('log_paths',[])+native.get('log_paths',[])))
            data['parameters']={**data.get('parameters',{}),**native.get('parameters',{})}
    return data
