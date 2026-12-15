"""Output parents on campaign hosts and placement of waiting jobs."""
from pathlib import PurePosixPath

from settings import SERVERS, campaign

def default_parent(host):
    return parent_path(SERVERS[host].get('output_parent') or campaign(host)+'/results')

def parent_path(value):
    if not isinstance(value, str) or not value.startswith('/') or value.startswith('//') or len(value.encode()) > 900:
        raise ValueError('Укажите абсолютный путь к папке результатов на сервере.')
    if '..' in value.split('/') or any(ord(c) < 32 or ord(c) == 127 for c in value):
        raise ValueError('Путь содержит недопустимые символы или переход «..».')
    return str(PurePosixPath(value))
