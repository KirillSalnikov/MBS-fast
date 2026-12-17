"""Private per-server configuration and read-only connection diagnostics."""
import fcntl
import hashlib
import ipaddress
import json
import os
import re
import subprocess
import tempfile
import threading
from pathlib import Path

import settings
from queue_layout import parent_path
from ssh_transport import remote

FIELDS = ('address', 'port', 'user', 'host_key_alias', 'jump_via', 'campaign',
          'output_parent', 'expected_binary', 'queue_service')
_lock = threading.Lock()


class Conflict(ValueError):
    pass


def destination():
    if settings.CONFIG_FILE == settings.HERE/'config.example.json':
        return settings.DEFAULT_FILE
    return settings.CONFIG_FILE


def config():
    path = destination()
    return json.loads((path if path.exists() else settings.CONFIG_FILE).read_text())


def entry(node):
    revision = hashlib.sha256(json.dumps(node, sort_keys=True).encode()).hexdigest()
    values = {k: node.get(k) for k in FIELDS}
    values['port'] = node.get('port',22)
    return dict(values=values, revision=revision)


def catalog():
    cfg = config()
    return dict(servers={h: entry(cfg['servers'][h]) for h in settings.SERVERS},
                queue_service=cfg['queue_service'])


def candidate(cfg, host, body):
    nodes = cfg['servers']
    if host not in settings.SERVERS or host not in nodes:
        raise ValueError('Неизвестный сервер.')
    node = nodes[host].copy()
    if body.get('revision') != entry(node)['revision']:
        raise Conflict('Настройки сервера уже изменились. Загрузите сохранённые значения.')
    values = body.get('values')
    if not isinstance(values, dict) or set(values) != set(FIELDS):
        raise ValueError('Проверьте состав полей настроек сервера.')
    for key, value in values.items():
        if key == 'port':
            if type(value) is not int or not 1 <= value <= 65535:
                raise ValueError('Порт SSH должен быть целым числом от 1 до 65535.')
        elif value is None or value == '':
            if key in ('address','user','campaign'):
                raise ValueError('Заполните адрес, пользователя SSH и каталог кампании.')
            if key != 'expected_binary' or node.get(key) is not None:
                node.pop(key,None)
            continue
        elif not isinstance(value, str) or len(value)>1024 or any(ord(c)<32 or ord(c)==127 for c in value):
            raise ValueError('Недопустимое значение поля '+key+'.')
        elif key == 'address':
            if '%' in value:
                raise ValueError('Укажите адрес узла без идентификатора зоны.')
            try:
                ipaddress.ip_address(value)
            except ValueError:
                if (len(value)>253 or re.fullmatch(r'[0-9.]+',value) or
                    not all(re.fullmatch(r'[A-Za-z0-9](?:[A-Za-z0-9-]{0,61}[A-Za-z0-9])?', part)
                            for part in value.removesuffix('.').split('.'))):
                    raise ValueError('Укажите IP-адрес или имя узла без протокола и порта.') from None
        elif key == 'user' and not re.fullmatch(r'[a-zA-Z0-9_][a-zA-Z0-9_.-]*', value):
            raise ValueError('Проверьте имя пользователя SSH.')
        elif key == 'host_key_alias' and not re.fullmatch(r'[a-zA-Z0-9\[][a-zA-Z0-9_.:\[\]-]*', value):
            raise ValueError('Проверьте имя ключа в known_hosts.')
        elif key == 'queue_service' and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_@.-]*\.service', value):
            raise ValueError('Укажите имя службы с окончанием .service.')
        elif key in ('campaign','output_parent','expected_binary'):
            value = parent_path(value)
        node[key] = value
    proposed = dict(nodes, **{host: node})
    chain = set()
    hop = host
    while hop:
        if hop in chain or hop not in proposed:
            raise ValueError('Маршрут SSH содержит цикл или неизвестный промежуточный сервер.')
        chain.add(hop)
        hop = proposed[hop].get('jump_via')
    return proposed


def save(host, body):
    target = destination()
    target.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
    with _lock, target.with_suffix('.settings.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        cfg = config()
        nodes = candidate(cfg,host,body)
        if cfg['servers'][host] != nodes[host] or not target.exists():
            cfg['servers'] = nodes
            with tempfile.NamedTemporaryFile(mode='w',encoding='utf-8',dir=target.parent,delete=False) as tmp:
                try:
                    json.dump(cfg,tmp,ensure_ascii=False,indent=2)
                    tmp.write('\n'); tmp.flush(); os.fsync(tmp.fileno())
                    os.replace(tmp.name,target)
                finally:
                    Path(tmp.name).unlink(missing_ok=True)
        settings.SERVERS[host] = nodes[host]
    return entry(nodes[host])


def diagnose(host, body):
    cfg = config()
    nodes = candidate(cfg,host,body)
    n = nodes[host]
    params = (host,n['campaign'],n.get('output_parent') or n['campaign']+'/results',
              n.get('expected_binary'),n.get('queue_service') or cfg['queue_service'])
    code = 'host,folder,output,expected,unit='+repr(params)+'\n'+_PROBE
    if n.get('standalone'):
        code = 'host,output,tools='+repr((host,params[2],{k:n[k] for k in ('cpu_binary','pip_binary','adda_binary')}))+'\n'+_NODE_PROBE
    try:
        return json.loads(remote(host,code,timeout=30,nodes=nodes))
    except (OSError,ValueError,RuntimeError,subprocess.TimeoutExpired) as exc:
        return [dict(name='SSH',ok=False,detail=str(exc))]


_PROBE = (Path(__file__).with_name('gpu_health.py')).read_text() + """
from pathlib import Path
import hashlib,json,os,shutil,socket,subprocess
rows=[]
def result(name,ok,detail):
    rows.append(dict(name=name,ok=bool(ok),detail=str(detail)))
r=Path(folder)
result('SSH',True,socket.gethostname())
try:
    c=json.loads((r/'config.json').read_text())
    matches=c.get('host')==host and c.get('campaign_root')==folder
    result('Кампания',matches,folder if matches else 'Имя узла или путь в config.json отличается от настроек портала.')
    if matches:
        b=Path(c['binary'])
        ok=b.is_absolute() and b.is_file() and os.access(str(b),os.X_OK)
        if ok:
            digest=hashlib.sha256()
            with b.open('rb') as f:
                for chunk in iter(lambda:f.read(1048576),b''):digest.update(chunk)
            ok=digest.hexdigest()==c.get('binary_sha256') and (not expected or expected==str(b))
        result('Бинарник и SHA-256',ok,str(b)+('' if ok else ' · проверьте путь, права и контрольную сумму кампании'))
except (OSError,ValueError,KeyError) as exc:
    result('Чтение файлов кампании',False,exc)
try:
    s=json.loads((r/'status.json').read_text())
    result('Статус очереди',True,s['state'])
except (OSError,ValueError,KeyError) as exc:
    result('Статус очереди',False,exc)
can_write=Path(output).is_dir() and os.access(output,os.W_OK|os.X_OK)
space=(' · свободно %.1f ГиБ' % (shutil.disk_usage(output).free/2**30)) if can_write else ''
result('Запись результатов',can_write,output+space)
try:
    tool=windows_gpu_tool()
    if not tool and blocked_device_query():
        raise OSError('Опрос GPU временно недоступен.')
    device=tool or (shutil.which('nvidia-smi') or '/usr/lib/wsl/lib/nvidia-smi',{})
    gpu=read_gpu_csv(device,'index,name,memory.free',timeout=5).strip()
    result('GPU и свободная видеопамять, МиБ',bool(gpu),gpu)
except (OSError,subprocess.SubprocessError) as exc:
    result('GPU',False,exc)
try:
    env=dict(os.environ,XDG_RUNTIME_DIR='/run/user/'+str(os.getuid()))
    env.setdefault('DBUS_SESSION_BUS_ADDRESS','unix:path='+env['XDG_RUNTIME_DIR']+'/bus')
    proc=subprocess.run(['systemctl','--user','is-active',unit],env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=5)
    result('Служба очереди',proc.returncode==0,unit+' · '+proc.stdout.decode(errors='replace').strip())
except (OSError,subprocess.SubprocessError) as exc:
    result('Служба очереди',False,exc)
print(json.dumps(rows))
"""

_NODE_PROBE = """
import json,socket,os
from pathlib import Path
name=socket.gethostname().split('.')[0]
rows=[dict(name='SSH',ok=name==host,detail=name)]
tools['MPI']='/usr/bin/mpirun'
for key,path in tools.items():
    rows.append(dict(name=key,ok=os.access(path,os.X_OK),detail=path))
rows.append(dict(name='Запись результатов',ok=Path(output).is_dir() and os.access(output,os.W_OK|os.X_OK),detail=output))
print(json.dumps(rows))
"""
