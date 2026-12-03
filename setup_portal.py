"""Configure an optional Linux LAN portal and its existing MBS queue workers."""
import getpass
import json
import os
from pathlib import Path
import re
import sys
from gui import ROOT, discover, write_json


def configure():
    sys.path.insert(0,str(ROOT/'portal'))
    target = Path(os.environ.get('MBS_PORTAL_CONFIG') or Path.home()/'.config/mbs-fast-gui/portal.json').expanduser()
    if not target.exists():
        defaults = json.loads((ROOT/'portal/config.example.json').read_text())
        program = discover()
        if program:
            defaults['paths']['geometry_binary'] = program
        write_json(target, defaults)
    import settings
    from server_settings import candidate, entry, FIELDS
    cfg=json.loads(target.read_text())
    print('Настройки портала:', target)
    while True:
        host=input('Имя нового узла (Enter — закончить): ').strip()
        if not host:
            break
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*',host) or host in cfg['servers']:
            print('Введите уникальное имя из латинских букв, цифр, дефиса или подчёркивания.')
            continue
        node={'address':input('Адрес SSH: ').strip(), 'user':input('Пользователь SSH: ').strip(),
              'campaign':input('Абсолютный путь действующей кампании на узле: ').strip()}
        try:
            node['port']=int(input('Порт SSH [22]: ').strip() or '22')
            test={**cfg, 'servers':{**cfg['servers'],host:{}}}
            validated=candidate(test,host,{'revision':entry({})['revision'],'values':{k:node.get(k) for k in FIELDS}})
            cfg['servers']=validated
        except ValueError as exc:
            print(exc)
    write_json(target,cfg)
    from password_auth import derived
    state=settings.state_dir()
    if not (state/'web-password').is_file():
        password=getpass.getpass('Задайте пароль администратора: ')
        if not password or password!=getpass.getpass('Повторите пароль: '):
            raise SystemExit('Пароль не задан или не совпадает. Запустите настройку снова.')
        state.mkdir(mode=0o700,parents=True,exist_ok=True)
        salt=os.urandom(16)
        with open(state/'web-password','x',opener=lambda p,f:os.open(p,f,0o600)) as f:
            f.write((salt+derived(password.encode(),salt)).hex())
    print('Запуск портала: python portal/serve.py')


if __name__=='__main__':
    configure()
