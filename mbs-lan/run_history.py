"""Persistent run records and local archives of final outputs, independent of the live queue."""
import base64
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import lru_cache
import re
import shutil
import hashlib
import io
import json
import logging
import os
from pathlib import Path
import tempfile
import threading
import time
import zipfile

import launch_commands
import settings
import ssh_transport
import matrix_locations

REMOTE = Path(__file__).with_name('history_remote.py').read_text()
FINISHED = {'converged','incomplete','failed','stopped'}
PENDING = {'submitted','queued','waiting','unavailable','pending'}
FIELDS = ('key','host','id','batch','batch_id','method','shape','particle_name','size','geometry_label','wave','angles',
          'state','submitted','started','finished','elapsed_seconds','threads','gpu','revision',
          'target_percent','error','round','rows','counts','reason','output','command','archive','archive_bytes','archive_note')
MATRIX = {'result/mueller','result/mueller_fullauto.dat','accepted/mueller_fullauto.dat'}


# Only numerical outputs belong in guest exports. Commands, input geometry and
# controller logs stay in the authenticated archive.
SUMMARY_FIELDS = tuple(k for k in FIELDS if k not in ('output','command','reason'))
TABLES = ('mueller_forward.dat','mueller_backward.dat','all_mueller_confidence.csv',
          'normalized_mueller_confidence.csv','parameters_accuracy.csv','integral_confidence.tsv')


def result_members(z):
    names = {m.filename for m in z.infolist() if m.file_size}
    # A previous operator-approved snapshot can coexist with a newer final result.
    # Prefer the final output unless an explicit receipt selects the snapshot.
    approved = 'accepted/mueller_fullauto.dat'
    native = 'result/mueller_fullauto.dat'
    if approved in names and 'result/user_acceptance.json' in names:
        try:
            receipt = json.loads(z.read('result/user_acceptance.json'))
            if isinstance(receipt,dict) and str(receipt.get('matrix')).endswith('/operator_accepted_6pct/mueller_fullauto.dat'):
                native = approved
        except ValueError:
            pass
    if 'result/mueller' in names:
        return {'matrix':'result/mueller', **({'integrals':'result/CrossSec'} if 'result/CrossSec' in names else {})}
    if native not in names:
        if approved not in names:
            return {}
        native = approved
    result = {'matrix':native}
    integrals = native.replace('.dat','_integrals.tsv')
    if integrals in names:
        result['integrals'] = integrals
    if native != approved or (result_equal(z, native, 'result/mueller_fullauto.dat')):
        for name in TABLES:
            if 'result/'+name in names:
                result[name] = 'result/'+name
    return result


def result_equal(z, first, second):
    if second not in z.namelist():
        return False
    a,b = z.getinfo(first),z.getinfo(second)
    return (a.file_size,a.CRC) == (b.file_size,b.CRC)


@lru_cache(maxsize=4096)
def available_results(path, inode, modified):
    with zipfile.ZipFile(path) as z:
        results = result_members(z)
        fallback = False
        if results.get('matrix') == 'result/mueller_fullauto.dat':
            try:
                entry = z.getinfo('result/depth_selection.json')
                if entry.file_size <= 1024**2:
                    depth = json.loads(z.read(entry))
                    if isinstance(depth, dict):
                        fallback = bool(depth.get('depth_selection_fallback') or depth.get('fallback_maximum')
                                        or depth.get('pilot_passed') is False)
            except (KeyError,ValueError):
                pass
        return tuple(results), fallback, launch_commands.run_commands(z)


def result_name(row):
    fields = [row['method'],row.get('shape'),row.get('size'),row.get('wave'),row['key']]
    return '_'.join(re.sub('[^0-9A-Za-z._-]', '_', str(v))[:40] for v in fields)


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, indent=2).encode()


def fetch_files(run):
    keys = ('id','output','state','method','started','direct')
    args = {k:run.get(k) for k in keys}
    code = REMOTE + '\nprint(json.dumps(collect(%r, %r)))' % (args, settings.campaign(run['host']))
    payload = json.loads(ssh_transport.remote(run['host'], code, timeout=100))
    return base64.b64decode(payload['data'], validate=True), payload['skipped']


def csv_data(rows, fields=FIELDS):
    out = io.StringIO(newline='')
    writer = csv.writer(out)
    writer.writerow(fields)
    for row in rows:
        values = []
        for field in fields:
            v = row.get(field)
            if isinstance(v, (list, dict)):
                v = json.dumps(v, ensure_ascii=False)
            if isinstance(v, str) and v.lstrip().startswith(('=', '+', '-', '@')):
                v = "'" + v
            values.append(v)
        writer.writerow(values)
    return out.getvalue().encode('utf-8-sig')


class RunHistory:
    def __init__(self, connect, state):
        self.connect = connect
        self.folder = state / 'run-history'
        self.folder.mkdir(mode=0o700, exist_ok=True)
        self.sync_lock = threading.Lock()
        self.locks = [threading.Lock() for _ in range(32)]
        with connect() as db, db:
            db.execute("""CREATE TABLE IF NOT EXISTS run_history(
                key TEXT PRIMARY KEY, host TEXT, job TEXT, data TEXT, params TEXT,
                archive TEXT DEFAULT '', note TEXT DEFAULT '', retry REAL DEFAULT 0)""")
            db.execute("CREATE INDEX IF NOT EXISTS run_history_job ON run_history(host,job)")

    def sync(self, current):
        # A retry with a new start time is a distinct attempt. A pending
        # portal request may appear before the native dispatcher sees it.
        with self.sync_lock:
            rows = [row for row in current() if not row.get('storage_only')
                    and row.get('state') != 'awaiting_checkpoint']
            with self.connect() as db, db:
                params = {(r[0], 'lan_'+r[1]):r[2] for r in db.execute('SELECT host,id,params FROM jobs')}
                existing = {r[0]:r[1] for r in db.execute('SELECT key,data FROM run_history')}
                launched = {(r[0],r[1]) for r in db.execute(
                    "SELECT host,job FROM run_history WHERE json_extract(data,'$.started') IS NOT NULL")}
                for source in rows:
                    row = dict(source)
                    host, job = row['host'], row['id']
                    for k in ('online','seen','queue_position','can_stop','can_resume','acceptance'):
                        row.pop(k, None)
                    if not row.get('method'):
                        row['method'] = 'cuda'
                    def ident(start):
                        return hashlib.sha256(encode([host,job,start])).hexdigest()[:32]
                    key = ident(row.get('started'))
                    if row.get('started') is not None:
                        if ident(None) in existing and json.loads(existing[ident(None)])['state'] not in FINISHED:
                            db.execute('DELETE FROM run_history WHERE key=?', (ident(None),))
                    elif (host,job) in launched and row['state'] in PENDING:
                        continue
                    data = json.dumps(row, ensure_ascii=False)
                    if existing.get(key) == data:
                        continue
                    db.execute("""INSERT INTO run_history(key,host,job,data,params) VALUES (?,?,?,?,?)
                        ON CONFLICT(key) DO UPDATE SET data=excluded.data,params=coalesce(excluded.params,run_history.params),
                        archive=CASE WHEN json_extract(data,'$.state')=json_extract(excluded.data,'$.state')
                            THEN archive ELSE '' END""", (key,host,job,data,params.get((host,job))))

    def records(self, keys=None):
        with self.connect() as db:
            query = 'SELECT key,data,archive,note,retry FROM run_history'
            if keys is not None and len(keys)==1:
                rows = db.execute(query+' WHERE key=?',tuple(keys)).fetchall()
            else:
                rows = db.execute(query).fetchall()
        result = []
        copies = matrix_locations.run_copies(self.folder.parent)
        for key,data,status,note,retry in rows:
            if keys is not None and key not in keys:
                continue
            row = json.loads(data)
            if status:
                try:
                    path = self.path(key)
                    stat = path.stat()
                    row['archive_bytes'] = stat.st_size
                    members, fallback, commands = available_results(path,stat.st_ino,stat.st_mtime_ns)
                    row.update(commands)
                    if row['state'] in ('converged','incomplete'):
                        row['results'] = members
                        if fallback:
                            row['depth_selection_fallback'] = True
                except (OSError,zipfile.BadZipFile):
                    status, note = '', ''
            if not status:
                status = 'pending' if row['state'] in FINISHED and row.get('output') else 'none'
            row.update(key=key, archive=status, archive_note=note, retry=retry)
            result.append(matrix_locations.stored_run(row,copies.get(key)))
        return sorted(result, key=lambda x:x.get('started') or x.get('submitted') or x.get('finished') or 0, reverse=True)

    def path(self, key):
        return self.folder / (key+'.zip')

    def save(self, row):
        key = row['key']
        with self.locks[int(key[:2],16) % len(self.locks)]:
            with self.connect() as db:
                old = db.execute('SELECT data,params,archive FROM run_history WHERE key=?', (key,)).fetchone()
            if not old or (old[2]=='ready' and self.path(key).is_file()):
                return
            data = json.loads(old[0])
            if data['state'] not in FINISHED or not data.get('output'):
                return
            try:
                raw, skipped = fetch_files(data)
                with zipfile.ZipFile(io.BytesIO(raw)) as z:
                    names = z.namelist()
                    if z.testzip() or not names:
                        raise ValueError('Missing files')
                missing = data['state'] in ('converged','incomplete') and not MATRIX.intersection(names)
                status = 'partial' if skipped or missing else 'ready'
                note = 'Нет итоговой матрицы. ' if missing else ''
                if skipped:
                    tails = [n for n in skipped if n+'.tail' in names]
                    omitted = [n for n in skipped if n not in tails]
                    if tails:
                        note += 'Сохранён конец большого журнала ' + ', '.join(tails) + '. '
                    if omitted:
                        note += 'Превышен размер пакета. Пропущены ' + ', '.join(omitted)
                tmp = None
                try:
                    with tempfile.NamedTemporaryFile(dir=self.folder, delete=False) as out:
                        tmp = Path(out.name)
                        out.write(raw)
                        with zipfile.ZipFile(out,'a',compression=zipfile.ZIP_DEFLATED) as z:
                            z.writestr('run.json',encode(data))
                            if old[1]:
                                z.writestr('parameters.json',encode(json.loads(old[1])))
                            z.writestr('manifest.json',encode(dict(key=key,files=names,skipped=skipped,
                                        saved=time.time(),archive=status,note=note)))
                    with self.connect() as db, db:
                        updated = db.execute("""UPDATE run_history SET archive=?,note=?,retry=? WHERE key=?
                            AND json_extract(data,'$.state')=?""",
                            (status,note,time.time()+3600 if missing else 0,key,data['state']))
                        if updated.rowcount:
                            os.replace(tmp,self.path(key))
                finally:
                    if tmp:
                        tmp.unlink(missing_ok=True)
            except Exception:
                logging.exception('Cannot archive run %s',key)
                with self.connect() as db, db:
                    db.execute('UPDATE run_history SET note=?,retry=? WHERE key=?',
                               ('Нет доступа к итоговым файлам. Повтор через 15 минут.',time.time()+900,key))

    def loop(self, current):
        with ThreadPoolExecutor(max_workers=3) as pool:
            busy = {}
            sync_after = 0
            while True:
                try:
                    if time.monotonic() >= sync_after:
                        self.sync(current)
                        sync_after = time.monotonic()+15
                    for host, task in list(busy.items()):
                        if task.done():
                            del busy[host]
                            task.result()
                    if len(busy)<3:
                        for row in self.records():
                            if not (row['archive']=='pending' or (row['archive']=='partial' and row['retry'])):
                                continue
                            if row.get('storage_only') or row['host'] not in settings.SERVERS or row['retry']>time.time() or row['host'] in busy:
                                continue
                            busy[row['host']] = pool.submit(self.save, row)
                            if len(busy)==3:
                                break
                except Exception:
                    logging.exception('History refresh failed')
                time.sleep(1)

    def export_results(self, rows, out):
        summary = [{k:row.get(k) for k in SUMMARY_FIELDS} for row in rows]
        with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=1) as dest:
            dest.writestr('runs.csv',csv_data(summary,SUMMARY_FIELDS))
            dest.writestr('runs.json',encode(summary))
            for row in rows:
                if not row.get('results'):
                    continue
                prefix = result_name(row)+'/' if len(rows)>1 else ''
                with zipfile.ZipFile(self.path(row['key'])) as source:
                    for member in result_members(source).values():
                        with source.open(member) as src, dest.open(prefix+Path(member).name,'w') as dst:
                            shutil.copyfileobj(src,dst)

    def export(self, rows, out):
        with zipfile.ZipFile(out,'w',allowZip64=True) as z:
            z.writestr('runs.csv',csv_data(rows),compress_type=zipfile.ZIP_DEFLATED)
            z.writestr('runs.json',encode(rows),compress_type=zipfile.ZIP_DEFLATED)
            with self.connect() as db:
                params = dict(db.execute('SELECT key,params FROM run_history WHERE params IS NOT NULL'))
            for row in rows:
                key = row['key']
                if row['archive'] in ('ready','partial'):
                    z.write(self.path(key),'results/'+key+'.zip')
                elif key in params:
                    z.writestr('parameters/'+key+'.json',encode(json.loads(params[key])))
