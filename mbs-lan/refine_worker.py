"""Inspect a native fullauto publication and run a requested refinement in an admitted GPU slot."""
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile


def document(path):
    if not path.is_file() or path.is_symlink() or path.stat().st_size>2**20:
        return {}
    return json.loads(path.read_text())


def checkpoint_info(origin):
    matrix=Path(origin)
    if not matrix.is_absolute() or '..' in matrix.parts or 'campaigns' not in matrix.parts:
        raise ValueError('Неизвестен исходный каталог кампании.')
    parent=matrix.parent
    if parent.name == 'operator_accepted_6pct' and document(parent/'acceptance.json').get('matrix') == str(matrix):
        parent = parent.parent
    if parent.parent.name in ('public_snapshots','round_snapshots','pilot_snapshots'):
        parent=parent.parent.parent
    root=parent/'work' if (parent/'work/controller_command.json').is_file() else parent
    cmd=document(root/'controller_command.json')
    if not cmd:return {'available':False,'reason':'На сервере нет сохранённой команды fullauto для этой матрицы.'}
    args=cmd.get('argv',[])
    exe=Path(cmd.get('executable',''))
    if not exe.is_absolute() or not exe.name.startswith(('mbs_', 'mbs-fast','mbs_fast')) or not exe.is_file() or not os.access(str(exe),os.X_OK):
        return {'available':False,'reason':'Исходный бинарник недоступен на сервере.'}
    output=next((k for k in ('--output','-o') if k in args),None)
    if not output or Path(args[args.index(output)+1]).resolve()!=parent.resolve() or '--fullauto' not in args:
        return {'available':False,'reason':'Сохранённая команда относится к другому каталогу.'}
    if '--fullauto-refine-window' in args or (root/'refinement_window_policy.json').is_file():
        return {'available':False,'reason':'Вложенное уточнение опубликованного окна эта сборка не поддерживает.'}
    packed=root/'fullauto_checkpoint.bin'
    if packed.is_file() and packed.stat().st_size>0:kind='memory'
    elif all((root/name).is_file() and (root/name).stat().st_size>0 for name in ('configuration.txt','adaptive_checkpoint.tsv','requested_theta.csv','execution_tuning.tsv')):
        kind='disk'
    else:return {'available':False,'reason':'Матрица сохранилась, рабочего чекпоинта на сервере нет.'}
    status=document(root/'fullauto_status.json')
    selected=document(root/'fullauto_parameters.json').get('selected_state') or {}
    selected.update({k:v for k,v in status.items() if v is not None})
    physics={k:selected[k] for k in ('round','phi','target_depth','counts_per_seed','seeds','evaluated_theta','selected_cutoff','automatic_depth','depth_selection_fallback','final_checks') if k in selected}
    depth=document(root/'depth_selection.json')
    if depth.get('depth_selection_fallback') or depth.get('pilot_passed') is False:
        physics['depth_selection_fallback']=True
    import mmap
    with exe.open('rb') as fp, mmap.mmap(fp.fileno(),0,access=mmap.ACCESS_READ) as binary:
        support={k:binary.find(k.encode())>=0 for k in ('fullauto-refine-window','fullauto-depth-start','fullauto-initial')}
    token=hashlib.sha256((root/'controller_command.json').read_bytes()).hexdigest()
    return dict(available=True,kind=kind,root=str(root),output=str(parent),executable=str(exe),
                argv=args,cwd=cmd['cwd'],selected=physics,support=support,token=token,
                percent=100*float(args[args.index('--fullauto')+1]))


def refinement_plan(info, percent, angles):
    if not info.get('available'):raise ValueError(info['reason'])
    p=float(percent)
    if not math.isfinite(p) or not 0<p<100:raise ValueError('Допуск должен быть между 0 и 100%.')
    a=list(info['argv'])
    limits=list(map(float,angles))
    if not 0<=limits[0]<limits[1]<=180:raise ValueError('Нет диапазона углов для уточнения.')
    eps=format(p/100,'.12g')
    prior=info['selected']
    def pop_option(name):
        old=None
        for key in ('--'+name,'--'+name.replace('-','_'))+ (('-n',) if name=='max-reflections' else ()):
            while key in a:
                i=a.index(key)
                old=a[i+1]
                del a[i:i+2]
        return old
    # A window reuses its checkpoint's depth. Never inherit a fixed or failed one.
    fixed=pop_option('max-reflections')
    search=pop_option('fullauto-depth-search')
    reset=(fixed is not None or search not in (None,'on') or prior.get('automatic_depth') is False
           or prior.get('depth_selection_fallback'))
    checked=prior.get('automatic_depth') is True and prior.get('final_checks') is True
    window=checked and not reset and info['support']['fullauto-refine-window'] and info['kind']=='disk' and info['root']==info['output'] and p>=info['percent']
    if window:
        a=list(info['argv'])
        a+=['--fullauto-refine-window',*(format(v,'.12g') for v in limits),eps]
    else:
        if any(k in a for k in ('--fullauto-resume-compatible','--fullauto-cutoff-upgrade','--fullauto-dispatch-pipeline','--analytic-mean-cache')):
            raise ValueError('Исходная команда привязана к другому чекпоинту или внешнему кешу.')
        a[a.index('--fullauto')+1]=eps
        # Keep custom limits for checked runs. Retire a failed or fixed ceiling.
        old_max=pop_option('fullauto-depth-max')
        old_limit=int(old_max or 18)
        initial=pop_option('fullauto-depth-start')
        pop_option('fullauto-final-checks')
        audit=pop_option('fullauto-final-audit') or 'off'
        retain_limit=(old_max and checked and not reset and 13<=old_limit<=28
                      and (not initial or int(initial)<old_limit))
        limit=old_limit if retain_limit else 28
        a.extend(['--fullauto-depth-search','on','--fullauto-depth-max',str(limit),
                  '--fullauto-final-checks','on','--fullauto-final-audit',audit])
        counts=prior.get('counts_per_seed')
        if isinstance(counts,list) and counts and isinstance(counts[0],int) and counts[0]>0 and not counts[0]&(counts[0]-1):
            if info['support']['fullauto-initial'] and not any(k in a for k in ('--fullauto-initial','--fullauto_initial','--adaptive-config')):
                a.extend(['--fullauto-initial',str(counts[0])])
        depth=int(initial) if initial else None
        if checked and not reset and isinstance(depth,int) and 1<=depth<min(old_limit,28) and info['support']['fullauto-depth-start']:
            a.extend(['--fullauto-depth-start',str(depth)])
        output=next(k for k in ('--output','-o') if k in a)
        a[a.index(output)+1]='@new_output'
    # A new refinement must not inherit permission to delete its own
    # checkpoint from an earlier run. A resume of the same job is separate.
    a=[arg for arg in a if arg not in ('--fullauto-delete-checkpoint','--fullauto_delete_checkpoint')]
    return dict(mode='window' if window else 'fresh',args=a,percent=p,angles=limits)


def refinement_executable(request, plan, original, queue_root):
    if not request.get('use_queue_staged_trace'):
        return original
    args=plan['args']
    if plan['mode']!='fresh' or args.count('--fullauto-cutoffs')!=1:
        raise ValueError('Переход на staged-trace требует нового расчёта с явным профилем.')
    i=args.index('--fullauto-cutoffs')+1
    if args[i]!='staged':
        raise ValueError('Изменился исходный профиль отсечения.')
    config=document(queue_root/'config.json')
    binary=Path(config['binary'])
    if (not binary.is_absolute() or binary.parent!=Path(config['release'])/'bin'
            or hashlib.sha256(binary.read_bytes()).hexdigest()!=config['binary_sha256']):
        raise ValueError('Не подтверждён бинарник очереди.')
    args[i]='staged-trace'
    return original if '--fullauto-depth-percent' in args else str(binary)


def refinement_environment(command, scheduler, fresh):
    """Keep the original optical profile and the current node's resource limits."""
    env={k:v for k,v in scheduler.items() if not k.startswith('MBS_')}
    for k,v in command.get('environment',{}).items():
        if k.startswith('MBS_') or k in ('LD_LIBRARY_PATH','OMP_NUM_THREADS','OMP_THREAD_LIMIT'):
            env[k]=v
    for k in ('MBS_HOST_MEM_BUDGET_MB','MBS_HOST_MEM_RESERVE_MB','MBS_GPU_MEM_FRACTION',
              'MBS_FULLAUTO_BACKING_VOLUME','OMP_THREAD_LIMIT'):
        if k in scheduler:env[k]=scheduler[k]
    # A window keeps the solver and schedule of its source checkpoint.
    # A new controller can use the current queue's packing policy.
    if fresh and 'MBS_FULLAUTO_PRODUCTIVE_PADDING' in scheduler:
        env['MBS_FULLAUTO_PRODUCTIVE_PADDING']=scheduler['MBS_FULLAUTO_PRODUCTIVE_PADDING']
    return env


def run_refinement(request, output):
    src=checkpoint_info(request['origin'])
    if not src.get('available') or src['token']!=request['token']:
        raise ValueError('Исходная команда или доступность чекпоинта изменилась.')
    # Legacy requests may lack the verification fields. Read them from the
    # source checkpoint instead of trusting a missing flag in the saved plan.
    src['selected']=dict(request['selected'],**{k:v for k,v in src['selected'].items()
                          if k in ('automatic_depth','depth_selection_fallback','final_checks')})
    plan=refinement_plan(src,request['percent'],request['angles'])
    if plan['mode']!=request['mode']:raise ValueError('Способ досчёта изменился.')
    executable=refinement_executable(request,plan,src['executable'],Path(__file__).resolve().parent)
    args=plan['args']
    config=document(Path(__file__).resolve().parent/'config.json')
    if plan['mode']=='fresh' and config.get('checkpoint'):
        binary=Path(config['binary'])
        if binary.parent!=Path(config['release'])/'bin' or hashlib.sha256(binary.read_bytes()).hexdigest()!=config['binary_sha256']:
            raise ValueError('Изменилась сборка очереди.')
        if '--fullauto-depth-percent' not in args:
            executable=str(binary)
        if '--checkpoint' not in args:args.append('--checkpoint')
        for flag in ('--fullauto-checkpoint-seconds','--fullauto_checkpoint_seconds'):
            if flag in args and args[args.index(flag)+1]=='0':args[args.index(flag)+1]='300'
    command=document(Path(src['root'])/'controller_command.json')
    env=refinement_environment(command,os.environ,plan['mode']=='fresh')
    if plan['mode']=='fresh':
        args[args.index('@new_output')]=str(output)
        for k in ('--threads','--fullauto-dispatch-threads','--po-prepare-threads','--analytic-mean-threads'):
            if k in args:
                i=args.index(k)+1
                args[i]=str(min(int(args[i]),len(os.sched_getaffinity(0))))
    if '--fullauto-gpus' in args and args[args.index('--fullauto-gpus')+1]!='0':
        raise ValueError('Исходная команда требует несколько или другую видимую карту.')
    if output.exists():raise ValueError('Каталог новой задачи уже занят.')
    output.mkdir()
    (output/'refinement_source.json').write_text(json.dumps({**request,'selected':src['selected'],'original_target':src['percent']}))
    if plan['mode']=='fresh':
        os.chdir(command['cwd'])
        os.execve(executable,[executable]+args,env)
    worker=subprocess.Popen([executable,*args],cwd=command['cwd'],env=env)
    def relay(signum, frame):
        worker.send_signal(signum)
    handlers={sig:signal.signal(sig,relay) for sig in (signal.SIGTERM,signal.SIGINT)}
    try:
        rc=worker.wait()
    finally:
        for sig, handler in handlers.items():
            signal.signal(sig,handler)
    if rc:
        raise SystemExit(rc if rc>0 else 128-rc)
    if plan['mode']=='fresh':
        return
    tail=args[-3:]
    child=Path(src['root'])/('refine_theta%s_%s_eps%s'%tuple(t.replace('.','p').replace('-','m').replace('+','a') for t in tail))
    status=document(child/'fullauto_status.json')
    if status.get('status')!='converged' or not (child/'mueller_fullauto.dat').is_file():
        raise ValueError('Нативный контроллер не опубликовал сошедшееся уточнение.')
    for name in ('mueller_fullauto.dat','mueller_fullauto_annotated.csv','mueller_fullauto_integrals.tsv','fullauto_parameters.json','fullauto_status.json'):
        if (child/name).is_file():
            with tempfile.NamedTemporaryFile(dir=output,delete=False) as tmp, (child/name).open('rb') as inp:
                shutil.copyfileobj(inp,tmp)
            os.replace(tmp.name,str(output/name))


def launch_depth_controller(root,record,output):
    # Only for deployments with an older default CUDA build. Keep the queue's
    # actual GPU mask, slot limits and campaign geometry.
    config=document(root/'config.json')
    request=record['lan_refinement']
    binary=Path(request['binary'])
    if (config['binary']!=request['parent_binary'] or not binary.is_absolute()
            or binary.parent.parent.parent!=Path(config['binary']).parent.parent.parent
            or binary.name!=Path(config['binary']).name or binary.is_symlink()
            or hashlib.sha256(binary.read_bytes()).hexdigest()!=request['sha256']):
        raise ValueError('Сборка для подбора глубины изменилась. Проверьте конфигурацию сервера.')
    args=[str(root/'arb1_planar_mbs.dat') if a=='@geometry' else a for a in record['arguments']]
    if '--fullauto-depth-percent' not in args or '--output' in args:
        raise ValueError('Неверные параметры подбора глубины.')
    threads=int(os.environ['OMP_NUM_THREADS'])
    args+=['--fullauto-gpus','0','--fullauto-dispatch-threads',str(threads),'--output',str(output)]
    if config.get('checkpoint'):
        args.append('--checkpoint')
        if '--fullauto-checkpoint-seconds' in args:
            i=args.index('--fullauto-checkpoint-seconds')+1
            if args[i]=='0':args[i]='300'
    if '--rosette-joined' in args:
        os.environ.setdefault('MBS_ROSETTE_ROOT_SPLIT','1')
    os.execve(str(binary),[str(binary)]+args,os.environ)


if __name__=='__main__':
    root,key,out=sys.argv[1:]
    jobs=json.loads((Path(root)/'jobs.json').read_text())['jobs']
    record=next(j for j in jobs if j['id']==key)
    if record['lan_refinement'].get('depth_controller'):
        launch_depth_controller(Path(root),record,Path(out))
    else:
        run_refinement(record['lan_refinement'],Path(out))
