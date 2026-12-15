"""Authenticated portal calls submit one operation to the existing native scheduler."""
import inspect
import lifecycle
from lifecycle import attempt, checkpoint, direct, restore_command
from dispatch_remote import save_manifest
import json
import uuid
from pathlib import Path
import dispatch_remote
import lan_dispatch
from settings import CONFIG, SERVERS

PRIMITIVES = Path(lifecycle.__file__).read_text()


def submit_remote(root, unit, job, action, identity, token, allow_no_checkpoint):
    import fcntl, os
    fd = os.open(str(root), os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        status = json.loads((root/'status.json').read_text())
        record = status['jobs'].get(job, {})
        manifest = json.loads((root/'jobs.json').read_text())
        row = next((j for j in manifest['jobs'] if j['id']==job), None)
        if not row or not status.get('lan_lifecycle_version') or identity != attempt(record):
            raise ValueError('Попытка запуска изменилась. Обновите список.')
        previous = row.get('lan_lifecycle', {})
        if previous.get('action')==action and previous.get('attempt')==identity and not record.get('lifecycle_error'):
            return {'state':'requested','token':previous['token']}
        if (previous and previous['token']!=record.get('lifecycle_ack')) or not direct(record):
            raise ValueError('Контроллер занят другим действием или управляет общей группой.')
        saved = checkpoint(record)
        if action=='stop':
            if record.get('state')!='running' or (not saved and not allow_no_checkpoint):
                raise ValueError('Задача уже завершилась или чекпоинт недоступен. Обновите список.')
        elif action=='resume':
            if (record.get('state')!='stopped' or not saved or record.get('resume_env') is None
                    or (root/'operator.pause').exists() or row.get('transfer_to')):
                raise ValueError('Продолжение с исходного чекпоинта сейчас недоступно.')
            restore_command(record, {})
        else:
            raise ValueError('Неизвестное действие.')
        row['lan_lifecycle'] = dict(action=action,attempt=identity,token=token)
        save_manifest(root/'jobs.json', manifest)
    finally:
        os.close(fd)
    return {'state':'requested','token':token}


def send(host, job, action, identity, allow_no_checkpoint):
    args = (SERVERS[host].get('queue_service',CONFIG['queue_service']),job,action,identity,uuid.uuid4().hex,allow_no_checkpoint)
    script = 'import json,tempfile,subprocess,time\n'+PRIMITIVES+'\n'+inspect.getsource(dispatch_remote.save_manifest)+'\n'+inspect.getsource(dispatch_remote.systemctl)+'\n'+inspect.getsource(submit_remote)
    script += '\ntry:\n result=submit_remote('+lan_dispatch.fleet_root_expression(host)+',*'+repr(args)+')'
    if action=='resume':
        script += '\n root='+lan_dispatch.fleet_root_expression(host)+'\n unit='+repr(args[0])+'\n job='+repr(job)
        script += '''
 for _ in range(24):
    record=json.loads((root/'status.json').read_text())['jobs'].get(job,{})
    if record.get('lifecycle_ack')==result['token']:
        if record.get('lifecycle_error'):result={'error':record['lifecycle_error']}
        break
    if (root/'operator.pause').exists():break
    phase=systemctl('show',unit,'-p','ActiveState','--value')
    if phase=='inactive':systemctl('start',unit)
    if phase=='failed':raise ValueError('Штатный диспетчер завершился с ошибкой.')
    time.sleep(.5)'''

    script += '\nexcept (ValueError,OSError) as exc:result={"error":str(exc)}\nprint(json.dumps(result))'
    return json.loads(lan_dispatch.run_remote(host,script,35))
