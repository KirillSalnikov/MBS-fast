"""Pass the subnet listener and the approved upstream over one SSH connection."""
import ipaddress
import shlex
import subprocess
from settings import CONFIG, HERE, SERVERS
from ssh_transport import ssh_args, ssh_environment

def connection(relay, servers):
    """A network relay may remain available after its compute node is retired."""
    host = relay.get('server', 'relay')
    if 'ssh' not in relay:
        return host, servers
    return host, {**servers, host: relay['ssh']}

def main():
    relay = CONFIG['relay']
    host, nodes = connection(relay, SERVERS)
    web = CONFIG['web']
    address = str(ipaddress.IPv4Address(relay['listen']))
    subnet = str(ipaddress.IPv4Network(relay['subnet']))
    port = int(web['port'])
    tunnel = int(relay['tunnel_port'])
    local = '127.0.0.1' if '0.0.0.0' in web['listen'] or '127.0.0.1' in web['listen'] else web['listen'][0]
    options = ['-o','ExitOnForwardFailure=yes','-o','ServerAliveInterval=12','-o','ServerAliveCountMax=3',
               '-R','127.0.0.1:%d:%s:%d' % (tunnel,local,port)]
    ssh = ssh_args(host, nodes=nodes)
    remote = shlex.join([nodes[host].get('python','python3'),'-',address,str(port),subnet,str(tunnel)])
    with (HERE/'subnet_relay.py').open('rb') as source:
        subprocess.run(ssh[:-1]+options+[ssh[-1],remote],stdin=source,env=ssh_environment(host,nodes=nodes),check=True)

if __name__=='__main__':
    main()
