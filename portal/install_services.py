"""Install user unit files for this checkout and this Python interpreter."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

def unit_path(path):
    return '"'+str(path).replace('\\','\\\\').replace('"','\\"').replace('%','%%')+'"'

def install(relay=False):
    project = Path(__file__).resolve().parent
    units = Path(os.environ.get('XDG_CONFIG_HOME',Path.home()/'.config'))/'systemd/user'
    units.mkdir(parents=True,exist_ok=True)
    names = ['mbs-lan.service']
    if relay:
        names.append('mbs-lan-subnet.service')
    for name in names:
        unit = (project/name).read_text()
        for marker,path in {'@PYTHON@':sys.executable,
                            '@SERVE@':project/'serve.py','@RELAY@':project/'run_relay.py'}.items():
            unit=unit.replace(marker,unit_path(path))
        file = units/name
        file.write_text(unit)
        print(file)
    subprocess.run(['systemctl','--user','daemon-reload'],check=True)
    print('Открыть при входе: systemctl --user enable --now '+' '.join(names))

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--relay',action='store_true',help='Install the optional SSH subnet relay')
    install(parser.parse_args().relay)
