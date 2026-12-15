"""SSH with a verified host key. Requests run once and go through stdin."""
import os
import re
import shlex
import subprocess
from pathlib import Path

from settings import HERE, SERVERS, campaign, local_path

def root(host):
    return 'Path('+repr(campaign(host))+')'

def ssh_args(host, via=(), *, nodes=None):
    nodes = SERVERS if nodes is None else nodes
    if host in via:
        raise ValueError('Цикл в jump_via: '+host)
    node=nodes[host]
    address=node['address']
    user=node['user']
    if not re.fullmatch(r'[a-zA-Z0-9:.][a-zA-Z0-9.:-]*',address) or not re.fullmatch(r'[a-zA-Z0-9_.-]+',user):
        raise ValueError('Проверьте SSH address и user сервера '+host)
    args=['ssh','-T','-o','StrictHostKeyChecking=yes','-o','ConnectionAttempts=1',
          '-o','ConnectTimeout=7','-o','ControlMaster=no','-o','ControlPath=none',
          '-o','BatchMode='+('no' if node.get('password_file') else 'yes'),
          '-o','NumberOfPasswordPrompts=1','-p',str(int(node.get('port',22))),'-l',user]
    if node.get("known_hosts_file"):
        args.extend(["-o","UserKnownHostsFile="+str(local_path(node["known_hosts_file"]))])
    if node.get('host_key_alias'):
        args.extend(['-o','HostKeyAlias='+node['host_key_alias']])
    if node.get('identity_file'):
        args.extend(['-i',str(local_path(node['identity_file']))])
    if node.get('jump_via'):
        jump=node['jump_via']
        proxy=ssh_args(jump,via+(host,),nodes=nodes)
        args.extend(['-o','ProxyCommand='+shlex.join(proxy[:-1]+['-W','%h:%p',proxy[-1]])])
    args.append(address)
    return args

def ssh_environment(host, *, nodes=None):
    nodes = SERVERS if nodes is None else nodes
    env=os.environ.copy()
    password=nodes[host].get('password_file')
    if password:
        path=local_path(password)
        if not path.is_file() or path.stat().st_uid!=os.getuid() or path.stat().st_mode & 0o077:
            raise PermissionError('Для файла пароля SSH нужны владелец службы и права 0600.')
        env.update(SSH_ASKPASS_REQUIRE='force',SSH_ASKPASS=str(HERE/'ssh_askpass.py'),
                   MBS_SSH_PASSWORD_FILE=str(path),DISPLAY=env.get('DISPLAY') or ':0')
    return env

def remote(host,code,timeout=25, *, nodes=None):
    nodes = dict(SERVERS) if nodes is None else nodes
    python=nodes[host].get('python','python3')
    cmd=ssh_args(host,nodes=nodes)+[shlex.quote(python)+' -']
    result=subprocess.run(cmd,input=code.encode(),stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                          env=ssh_environment(host,nodes=nodes),timeout=timeout)
    if result.returncode:
        raise RuntimeError(host+' SSH: '+result.stderr.decode(errors='replace')[-1200:])
    return result.stdout.decode()
