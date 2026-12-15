"""Check SSH, campaign identity and binary without changing the native queue."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess
from settings import CONFIG_FILE, SERVERS, campaign
from ssh_transport import remote

def check(host):
    node=SERVERS[host]
    if node.get("standalone"):
        from server_settings import _NODE_PROBE
        args=(host,node.get("output_parent") or campaign(host)+"/results",
              {k:node[k] for k in ("cpu_binary","pip_binary","adda_binary")})
        try:
            rows=json.loads(remote(host,'host,output,tools='+repr(args)+'\n'+_NODE_PROBE,25))
            return all(r['ok'] for r in rows),host+' '+', '.join(r['name']+' '+('OK' if r['ok'] else 'FAIL') for r in rows)
        except (OSError,RuntimeError,subprocess.TimeoutExpired,ValueError) as exc:
            return False,f'{host}: {exc}'
    code="""from pathlib import Path
import hashlib,json,os
r=Path(%r)
cfg=json.loads((r/'config.json').read_text())
status=json.loads((r/'status.json').read_text())
assert cfg['host']==%r and Path(cfg['campaign_root'])==r,'campaign identity mismatch'
binary=Path(cfg['binary'])
assert binary.is_absolute() and os.access(str(binary),os.X_OK),'missing or non-executable binary'
assert hashlib.sha256(binary.read_bytes()).hexdigest()==cfg['binary_sha256'],'binary checksum mismatch'
print(json.dumps([str(Path.home()),str(binary),cfg.get('commit'),status.get('state')]))
""" % (campaign(host),host)
    try:
        home,binary,commit,state=json.loads(remote(host,code,25))
        if node.get('expected_binary') and node['expected_binary']!=binary:
            raise ValueError('expected_binary отличается от файла кампании')
        return True,f'{host}: {state} | {home} | {campaign(host)} | {binary} | {commit}'
    except (OSError,RuntimeError,subprocess.TimeoutExpired,ValueError) as exc:
        return False,f'{host}: {exc}'

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('hosts',nargs='*',metavar='SERVER')
    args=parser.parse_args()
    hosts=args.hosts or list(SERVERS)
    if set(hosts)-set(SERVERS):parser.error('Неизвестное имя сервера')
    print('Конфигурация',CONFIG_FILE)
    with ThreadPoolExecutor(max_workers=len(hosts)) as pool:
        results=list(pool.map(check,hosts))
    for _,message in results:print(message)
    raise SystemExit(int(not all(ok for ok,_ in results)))
