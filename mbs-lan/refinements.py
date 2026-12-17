"""Resolve a portal matrix to its recorded controller; callers never supply a path or a command."""
import hashlib
import json
from pathlib import Path
import lan_dispatch
import matrices
from refine_worker import refinement_plan


def has_checkpoint_link(info):
    if info.get('storage_only'):
        return False
    path = Path(info.get('origin') or '')
    return (info.get('method', 'PO') == 'PO' and info.get('solver') != 'oldauto'
            and info.get('host') in lan_dispatch.HOSTS and path.is_absolute()
            and '..' not in path.parts and 'campaigns' in path.parts)


def prepare(publications, state_dir, ident, percent=None):
    info=next((r for r in publications.catalog() if r['id']==ident),None)
    if not info or info.get('method', 'PO')!='PO':raise ValueError('Нужна сохранённая матрица PO.')
    if not has_checkpoint_link(info) and info.get('segment_sources'):
        return dict(available=False,reason='Эта матрица собрана по участкам. Ссылки на их исходные папки указаны в данных расчёта; единого чекпоинта для всего диапазона нет.')
    if not has_checkpoint_link(info):
        return dict(available=False,reason='В архиве нет ссылки на серверный чекпоинт fullauto.')
    origin=info['origin']
    source=lan_dispatch.REFINE_SOURCE.split("if __name__=='__main__':")[0]
    remote=source+'\nprint(json.dumps(checkpoint_info('+repr(origin)+')))\n'
    try:checkpoint=json.loads(lan_dispatch.run_remote(info['host'],remote))
    except Exception as e:raise ConnectionError('Не удалось проверить исходную папку на сервере '+info['host']) from e
    if not checkpoint.get('available'):return checkpoint
    result=dict(checkpoint,host=info['host'],shape=info['shape'],size=info['size'],wave=info['wave'],origin=origin,
                angles=[info['theta_min'],info['theta_max']],error=info.get('error_percent'))
    if percent is not None:
        plan=refinement_plan(checkpoint,percent,result['angles'])
        result.update(plan)
        result['plan_digest']=hashlib.sha256(json.dumps([result['token'],plan],sort_keys=True).encode()).hexdigest()
    return result
