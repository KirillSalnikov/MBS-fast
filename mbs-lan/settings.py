"""Workstation configuration. Remote paths always belong to the selected server."""
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_FILE = Path.home()/'.config/mbs-lan/config.json'
CONFIG_FILE = Path(os.environ.get('MBS_PORTAL_CONFIG', DEFAULT_FILE)).expanduser()
if not CONFIG_FILE.exists() and 'MBS_PORTAL_CONFIG' not in os.environ:
    CONFIG_FILE = HERE/'config.example.json'
with CONFIG_FILE.open(encoding='utf-8') as f:
    CONFIG = json.load(f)
SERVERS = CONFIG['servers']
if not SERVERS:
    raise ValueError('Укажите хотя бы один сервер в '+str(CONFIG_FILE))

def local_path(value):
    path = Path(value).expanduser()
    return (CONFIG_FILE.parent/path).resolve()

def state_dir():
    return local_path(os.environ.get('MBS_PORTAL_STATE', CONFIG['paths']['state']))

def data_path(key):
    return local_path(CONFIG['paths'][key])

def allowed_hosts():
    if 'MBS_PORTAL_HOSTS' in os.environ:
        return [value.strip() for value in os.environ['MBS_PORTAL_HOSTS'].split(',')]
    return CONFIG['web']['allowed_hosts']

def campaign(host):
    path=Path(SERVERS[host]['campaign'])
    if not path.is_absolute() or '..' in path.parts:
        raise ValueError('Нужен абсолютный путь кампании на '+host)
    return str(path)
