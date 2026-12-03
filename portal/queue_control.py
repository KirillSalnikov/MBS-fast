"""Pending-only edits shared by the website and the native manifest reader (Python 3.6)."""
def consume_edits(fresh, pending, state):
    pending_by_id = {job['id']: job for job in pending}
    for row in fresh:
        edit = row.get('lan_edit')
        if not edit:
            continue
        key = row['id']
        record = state['jobs'].get(key)
        if record is None or record.get('lan_edit_ack') == edit['token']:
            continue
        job = pending_by_id.get(key)
        if job is None or record['state'] != 'queued':
            outcome = 'already_started_or_finished'
        elif edit['action'] == 'cancel':
            pending.remove(job)
            record['state'] = 'cancelled'
            outcome = 'cancelled'
        else:
            # The runner may keep the old job dict between manifest reloads.
            job = dict(job, lan_priority=edit['action'])
            pending[pending.index(pending_by_id[key])] = job
            outcome = 'reordered'
        record.update(lan_edit_ack=edit['token'], lan_edit_outcome=outcome)


def with_queue_edits(source):
    if "state['lan_edit_version']=1" in source:
        return source
    from pathlib import Path
    # When embedded in the remote SSH script, QUEUE_CONSUMER is supplied by the caller.
    consumer = globals().get('QUEUE_CONSUMER')
    if consumer is None:
        consumer = Path(__file__).read_text().split('\ndef with_queue_edits(')[0]
    marker = "    order={job['id']:idx for idx,job in enumerate(fresh)}"
    flag = " state['lan_queue_version']=1"
    if source.count(marker) != 1 or source.count(flag) != 1:
        raise ValueError('Неизвестная версия обработчика очереди.')
    source = source.replace(marker, '    consume_edits(fresh,pending,state)\n' + marker)
    source = source.replace(flag,flag+"\n state['lan_edit_version']=1")
    insert = source.index('try:\n manifest_stamp=None')
    source = source[:insert] + consumer + '\n' + source[insert:]
    compile(source, 'run_queue_v2.py', 'exec')
    return source
