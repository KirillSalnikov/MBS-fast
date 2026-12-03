"""Install checkpoint-aware dispatch hooks in an existing direct-window supervisor."""
import hashlib
from pathlib import Path


def upgraded(source):
    helper = Path(__file__).with_name('window_dispatch.py').read_bytes()
    name = 'window_dispatch_' + hashlib.sha256(helper).hexdigest()[:16]
    target = 'import ' + name + ' as angular_windows'
    if target in source:
        return source, name

    def change(old, new):
        nonlocal source
        if source.count(old) != 1:
            raise ValueError('Unrecognized queue supervisor at ' + old)
        source = source.replace(old, new)

    change('import window_dispatch_042e751 as angular_windows', target)
    # Host-specific execution overrides can differ even with identical solver flags.
    # Only pack checkpoint jobs whose execution policies the operator has matched.
    change("and '--checkpoint' not in cmd and not restoring",
           "and ('--checkpoint' not in cmd or j['id'] in config.get('checkpoint_window_jobs', [])) and not restoring")
    change("     window_batch=angular_windows.plan(j,pending,state,cmd,out,",
           "     eligible=pending if '--checkpoint' not in cmd else [x for x in pending if x['id'] in config['checkpoint_window_jobs']]\n"
           "     excluded.update(config.get('retry_failed_once', []))\n"
           "     window_batch=angular_windows.plan(j,eligible,state,cmd,out,")
    change("if rc is None and not s.get('window_batch') and", "if rc is None and not angular_windows.batch_for(s) and")
    change("if s.get('window_batch'):angular_windows.complete", "if angular_windows.batch_for(s):angular_windows.complete")
    change("      cmd,env=restore_command(record,env)",
           "      angular_windows.validate_restore(record)\n      cmd,env=restore_command(record,env)")
    change("    if window_batch:angular_windows.started(window_batch,pending,state,state['jobs'][j['id']])",
           "    if restoring:window_batch=angular_windows.batch_for(record)\n"
           "    if window_batch:\n"
           "     angular_windows.started(window_batch,pending,state,record)\n"
           "     if '--checkpoint' in cmd:\n"
           "      record['resume_env']={k:v for k,v in env.items() if physics_env(k)}\n"
           "      record['resume_cwd']=str(root)")
    compile(source,'run_queue_v2.py','exec')
    return source, name
