"""Mirror the latest published matrix of each job, retaining provenance with its DAT."""
from concurrent.futures import ThreadPoolExecutor
from datetime import date
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
import logging
import threading
import time

import lan_dispatch as dispatch
import matrices


def portal_dimensions(params):
    """Retain the actual dimensions of a portal job when publishing its matrix."""
    if not params or not params.get('size_um') or params.get('_refinement'):
        return {}
    shape=params.get('shape')
    size=params['size_um']
    diameter=params.get('diameter_um')
    if shape=='bullet' and not diameter:
        diameter=round(2.31*size**.63,2)
    if shape in ('column','hollow','two_columns','rosette_custom','rosette_separate') and not diameter:
        diameter=7
    meta={}
    if params.get('k_eq'):
        from geometry_preview import geometry
        original=geometry(dict(params,k_eq=None))['dmax_um']
        scaled=geometry(params)['dmax_um']
        meta.update(xeq=params['k_eq'],dmax_um=scaled)
        size*=scaled/original
        if diameter:
            diameter*=scaled/original
    if diameter:
        meta.update(diameter_um=diameter,size_label=f'L = {size:g} мкм',size=size)
    elif params.get('k_eq'):
        meta.update(size=scaled,size_label=f'Dmax = {scaled:g} мкм')
    return meta


class Publications:
    def __init__(self, connect, fleet):
        self.connect, self.fleet = connect, fleet
        self.lock = threading.Lock()
        self.info = {'busy': False, 'finished': None, 'saved': 0, 'failed': 0}
        with connect() as db:
            db.execute('CREATE TABLE IF NOT EXISTS publications (id TEXT PRIMARY KEY, host TEXT, job TEXT, meta TEXT, dat BLOB)')
            db.commit()

    def catalog(self):
        with self.connect() as db:
            live=[dict(json.loads(raw),job=job) for job,raw in db.execute('SELECT job,meta FROM publications ORDER BY rowid DESC')]
        for row in live:
            if row['shape']=='arb':row['shape_label']=matrices.LABELS['arb']
        return [r for r in live if matrices.publishable(r['shape'])]+matrices.catalog()

    def matrix(self, ident):
        if not ident.startswith('server-'):
            return matrices.matrix(ident)
        with self.connect() as db:
            row=db.execute('SELECT meta,dat FROM publications WHERE id=?',(ident,)).fetchone()
        if not row:raise KeyError(ident)
        info=json.loads(row[0])
        if not matrices.publishable(info['shape']):raise KeyError(ident)
        return {**info,**matrices.read_matrix_bytes(row[1])}

    def curve(self,ident,element):
        if not ident.startswith('server-'):
            return matrices.curve(ident,element)
        import io
        with self.connect() as db:
            row=db.execute('SELECT meta,dat FROM publications WHERE id=?',(ident,)).fetchone()
        if not row or not matrices.publishable(json.loads(row[0])['shape']):raise KeyError(ident)
        return matrices.read_curve(io.BytesIO(row[1]),element)

    def local_detail(self, ident, state_dir):
        if not ident.startswith('server-'):
            return matrices.archive_detail(ident)
        with self.connect() as db:
            row = db.execute('SELECT job,meta,dat FROM publications WHERE id=?',(ident,)).fetchone()
        if not row:
            raise KeyError(ident)
        job, raw, data = row
        info = json.loads(raw)
        if not matrices.publishable(info['shape']):raise KeyError(ident)
        folder = state_dir / 'published' / info['host'] / job
        folder.mkdir(parents=True, exist_ok=True)
        target = folder / (info['sha256']+'.dat')
        if not target.is_file():
            with NamedTemporaryFile(dir=folder, delete=False) as tmp:
                tmp.write(data)
            Path(tmp.name).replace(target)
        return dict(events=[],parameters=info.get('progress',{}),integrals=info.get('integrals',{}),
                    integral_source=info.get('integral_source'),integral_scope='Для выбранной публикации',
                    matrix_path=str(target),origin=info['origin'],host=info['host'],job=job,
                    elapsed_seconds=info.get('elapsed_seconds'),state=info.get('native_state'),
                    coverage='Снимок опубликованной матрицы. Время указано на момент сбора.',
                    log_paths=[])

    def start(self):
        with self.lock:
            if self.info['busy'] or time.time()-(self.info['finished'] or 0)<15:
                return dict(self.info)
            self.info.update(busy=True,saved=0,failed=0)
            threading.Thread(target=self.collect,daemon=True).start()
            return dict(self.info)

    def periodic(self):
        while True:
            try:
                if not any(h.get('online') for h in self.fleet.snapshot()):
                    time.sleep(5)
                    continue
                self.start()
            except Exception:
                logging.exception('Automatic matrix refresh failed')
            time.sleep(300)

    def collect(self):
        try:
            archived={r['id'] for r in matrices.catalog(refresh=True) if r['state']=='final'}
            with self.connect() as db:
                known={(r[0],r[1]):json.loads(r[2]) for r in db.execute('SELECT host,job,meta FROM publications')}
            def host_work(d):
                h=d['host']
                for j in d.get('jobs',[]):
                    if not matrices.publishable(j['shape']):continue
                    key=j['id']
                    if j['state'] not in ('converged','running','failed','incomplete','stopped'):continue
                    prev=known.get((h,key),{})
                    needs_pole_source=bool(prev) and 'pole_value_source' not in prev and prev.get('theta_max')==180
                    if (key in archived or prev.get('state')=='final') and not needs_pole_source:continue
                    awaiting_final=j['state']=='converged' and prev.get('state')!='final'
                    if not awaiting_final and not needs_pole_source and 'integrals' in prev and prev.get('sample_version') and prev['sample_version']==j.get('error_time') and j['state']==prev.get('native_state'):continue
                    try:
                        m=dispatch.fetch_native_matrix(h,key)
                        if not m or (prev.get('state')=='final' and m['kind']!='final'):continue
                        if not needs_pole_source and 'integrals' in prev and prev.get('sha256')==m['sha256'] and prev.get('state')==m['kind']:continue
                        g=m['grid'];sh=j['shape'];lo,hi=g['theta_min'],g['theta_max']
                        ident='server-'+hashlib.sha256((h+'/'+key).encode()).hexdigest()[:28]
                        meta=dict(id=ident,shape=sh,particle_name=j.get('particle_name'),shape_label=matrices.LABELS.get(sh,sh),size=j['size'],wave=float(j['wave']),
                                  angles=f'{lo:g}–{hi:g}°',**g,state='pilot' if m['progress'].get('candidate') and m.get('round') is None else m['kind'],
                                  job=key,started=j.get('started'),finished=j.get('finished'),native_state=j['state'],round=m['round'],source='Публикация сервера '+h,origin=m['source'],
                                  date=date.today().isoformat(),host=h,mode=j.get('mode','coherent'),
                                  normalization=matrices.NATIVE,error_percent=m['error_percent'],sha256=m['sha256'],
                                  pole_value_source=m.get('pole_value_source'),sample_version=j.get('error_time'),progress=m['progress'],elapsed_seconds=j.get('elapsed_seconds'),
                                  integrals=m.get('integrals',{}),integral_source=m.get('integral_source'))
                        if key.startswith('lan_'):
                            with self.connect() as db:
                                launched=db.execute('SELECT params FROM jobs WHERE host=? AND id=?',(h,key[4:])).fetchone()
                            if launched:
                                meta.update(portal_dimensions(json.loads(launched[0])))
                        with self.connect() as db,db:
                            db.execute('INSERT OR REPLACE INTO publications VALUES(?,?,?,?,?)',(ident,h,key,json.dumps(meta),m['data']))
                        with self.lock:self.info['saved']+=1
                    except Exception:
                        logging.warning('Matrix fetch failed: %s / %s',h,key)
                        with self.lock:self.info['failed']+=1
            with ThreadPoolExecutor(max_workers=4) as pool:
                list(pool.map(host_work,(d for d in self.fleet.snapshot() if d.get('online'))))
        finally:
            with self.lock:self.info.update(busy=False,finished=time.time())
