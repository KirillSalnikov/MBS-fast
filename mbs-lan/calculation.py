"""Build and validate token lists. Edited text is never interpreted by a shell."""
import hashlib
import math
import shlex
from pathlib import Path

import parameters
from settings import SERVERS


def modes(host, sample):
    node=SERVERS[host]
    result=[] if node.get('standalone') else ['cuda']
    if sample.get('mbs_ready',True) and (node.get('cpu_binary') or sample.get('binary')):
        result.extend(('po','go'))
    if node.get('adda_binary') and sample.get('adda_ready',True):
        result.append('adda')
    return result


def mode(body):
    method=body.get('method','po')
    backend=body.get('backend','cuda' if method=='po' else 'cpu')
    if method not in ('po','go','adda') or backend not in ('cpu','cuda') or (method!='po' and backend!='cpu'):
        raise ValueError('Выберите метод и совместимый процессор.')
    return 'cuda' if backend=='cuda' else method


def integer(value,lo,hi,label):
    if type(value) is not int or not lo<=value<=hi:
        raise ValueError(f'{label} — целое число от {lo} до {hi}.')
    return value


def average(beta,gamma,j):
    blocks=[]
    for name,limit in [('alpha',360),('beta',180/beta),('gamma',360/gamma)]:
        periodic='false' if name=='beta' else 'true'
        blocks.append(f'{name}:\nmin=0\nmax={limit:g}\nJmin=2\nJmax={j}\neps=1e-3\nequiv={periodic}\nperiodic={periodic}\n')
    return '\n'.join(blocks)


def split_flags(args,adda):
    result={}
    prefix='-' if adda else '--'
    for arg in args:
        if arg.startswith(prefix) and len(arg)>len(prefix) and arg[len(prefix)].isalpha():
            if arg in result:
                raise ValueError('Повтор флага '+arg)
            result[arg]=[]
        elif not result:
            raise ValueError('Ожидался флаг команды.')
        else:
            result[next(reversed(result))].append(arg)
    return result


def checked_command(original,edited,start,adda):
    if edited is None or edited==shlex.join(original):
        return original
    if not isinstance(edited,str) or len(edited)>16384 or '\x00' in edited:
        raise ValueError('Проверьте текст команды.')
    new=shlex.split(edited)
    if new[:start]!=original[:start]:
        raise ValueError('Программу и параметры MPI выбирайте в форме.')
    before,after=(split_flags(v[start:],adda) for v in (original,new))
    rules={'-eps':(1,14),'-ntheta':(1,100000),'-maxiter':(1,10000000),
           '-iter':('qmr','bicgstab','bicg','cgnr','csym','qmr2','bicgstab2'),
           '-pol':('ldr','cldr','cm','rr','fcd','igt_so'),
           '-scat_matr':('muel','both'),'-asym':(),'-Csca':()} if adda else {
           '--fullauto':(0,1),'--incoherent':(),
           '--convergence-passes':(1,1000),'--po-shadow-model':('projected','surface')}
    advanced={} if adda else {'--'+f['key']:f for f in parameters._advanced_fields()}
    for key in before.keys() | after.keys():
        if before.get(key)==after.get(key):
            continue
        vals=after.get(key)
        if key not in rules and key not in advanced:
            raise ValueError('Недоступный флаг или изменение служебного параметра '+key)
        if vals is None:
            if key in ('--fullauto','-ntheta','-eps'):
                raise ValueError('Необходимо значение '+key)
            continue
        if key in advanced:
            if len(vals)!=1 or vals[0]=='':
                raise ValueError('Нужно одно значение '+key)
            parameters._read(vals[0],advanced[key])
            continue
        rule=rules[key]
        if not rule:
            good=not vals
        elif len(vals)!=1:
            good=False
        elif isinstance(rule[0],str):
            good=vals[0] in rule
        elif key=='--fullauto':
            good=0<float(vals[0])<1
        else:
            good=vals[0].isascii() and vals[0].isdigit() and rule[0]<=int(vals[0])<=rule[1]
        if not good:
            raise ValueError('Проверьте значение '+key)
    if not adda:
        if '--fullauto-delete-checkpoint' in after and '--fullauto-checkpoint-seconds' not in after:
            raise ValueError('Для удаления после сходимости нужен интервал сохранения чекпоинта.')
        start_depth=int(after.get('--fullauto-depth-start',['6'])[0])
        if '--fullauto-depth-max' not in after:
            raise ValueError('Сохраните верхний предел поиска FullAuto.')
        if start_depth>=int(after['--fullauto-depth-max'][0]):
            raise ValueError('Для автоподбора нужна начальная глубина ниже предела поиска.')
    return new


def go_grid(body):
    if 'go_step' in body:
        raw=body['go_step']
        step=parameters._number(raw.replace(',','.') if isinstance(raw,str) else raw,'Шаг матрицы GO')
        n=180/step if step>0 else 0
        if not math.isfinite(n) or not 2<=n<=999999:
            raise ValueError('Укажите положительный шаг для 2–999999 интервалов.')
        intervals=round(n)
        if abs(n-intervals)>=1e-8:
            raise ValueError('Для равномерной сетки 180° должно делиться на шаг без остатка.')
        if 'go_intervals' in body and body['go_intervals']!=intervals:
            raise ValueError('Шаг не соответствует числу интервалов GO.')
    else:
        # Keep requests from older clients and saved plans reproducible.
        intervals=integer(body.get('go_intervals',180),2,999999,'Интервалы GO')
    rule=body.get('go_control','auto')
    if rule not in ('auto','manual','all'):
        raise ValueError('Неизвестный режим контроля углов GO.')
    if rule=='all':
        return intervals,None
    if rule=='auto':
        lo,hi=3,175
    else:
        lo,hi=(parameters._number(body[k],k) for k in ('go_min','go_max'))
        if not 0<=lo<hi<=180:
            raise ValueError('Для контроля GO нужны углы 0 ≤ начало < конец ≤ 180°.')
    first=math.ceil(lo*intervals/180-1e-10)
    last=math.floor(hi*intervals/180+1e-10)
    if first>=last:
        raise ValueError('В контрольный диапазон GO должны попасть хотя бы два центра интервалов.')
    return intervals,[180*i/intervals for i in (first,last)]


def prepare(body,p,host,sample,geom,output,edited):
    method=mode(body)
    node=SERVERS[host]
    cuda=method=='cuda'
    if method=='adda' and p.get('delete_checkpoint'):
        raise ValueError('Управление чекпоинтами FullAuto доступно только для ФО и ГО.')
    if method=='go':
        if p.get('tolerance_percent') in ('',None):
            p['tolerance_percent']=3
        p.update(theta_min=0,theta_max=180)
    if (not cuda or node.get('standalone')) and method not in modes(host,sample):
        raise ValueError(f'{host} не настроен для выбранного метода.')
    args=parameters.build_arguments(p,backend='cuda' if cuda else 'cpu',host=host,
                                    geometry_file=geom if cuda else 'input.dat')
    def get(flag,n=1):
        i=args.index('--'+flag)+1
        return args[i:i+n]
    wave=get('wavelength-um')[0]
    p['wavelength_um']=float(wave)
    p.setdefault('shape','droxtal')
    beta,gamma=map(int,get('symmetry',2))
    if cuda:
        cmd=['mbs-fast',*args,'--output',output]
        final=checked_command(cmd,edited,1,False)
        if final!=cmd:
            p['_argv']=['@geometry' if a==geom and p['shape']=='arb' else a for a in final[1:]]
            i=p['_argv'].index('--output')
            del p['_argv'][i:i+2]
        return shlex.join(final)
    cap=int(sample.get('threads') or node.get('threads') or 1)
    per_host=body.get('threads_by_host',{})
    if not isinstance(per_host,dict) or set(per_host)-set(body.get('hosts',[])):
        raise ValueError('Проверьте серверы для выбора потоков.')
    threads=integer(per_host.get(host,body.get('threads',max(1,cap//2))),1,cap,'Потоки на '+host)
    run=dict(method=method,threads=threads,symmetry=[beta,gamma])
    if method=='adda':
        import mesh_io
        dpl=integer(body.get('dpl',20),1,500,'DPL')
        j=integer(body.get('jmax',8),2,12,'Jmax')
        if type(body.get('average',True)) is not bool:
            raise ValueError('Проверьте режим усреднения ADDA.')
        obj,span,radius=mesh_io.pip_input(p)
        nx=max(24,math.ceil(span*dpl/float(wave)))
        if 'rosette' in p['shape'] and nx%2==0:
            nx+=1
        if nx>2048:
            raise ValueError(f'PIP требует сетку {nx}, предел 2048. Проверьте размер и DPL.')
        run.update(pip=[node['pip_binary'],str(nx),'shape.obj'],dpl=dpl,
                   obj_sha256=hashlib.sha256(obj).hexdigest(),avg=average(beta,gamma,j))
        prefix=['/usr/bin/mpirun','--bind-to','none','--oversubscribe','-np',str(threads),node['adda_binary']]
        orient=['avg','avg_params.dat'] if body.get('average',True) else ['0','0','0']
        cmd=prefix+['-shape','read','shape.dat','-eq_rad',format(radius,'.16g'),'-lambda',wave,
                    '-m',*get('ri',2),'-orient',*orient,'-ntheta','720','-eps','5','-dir','result']
        run['argv']=checked_command(cmd,edited,len(prefix),True)
    else:
        if method=='go':
            interval=get('fullauto-checkpoint-seconds')[0]
            args[1]='go'
            # Keep FullAuto depth search and validation when removing PO-only options.
            auto=[token for i,key in enumerate(args) if key.startswith(('--fullauto-depth-','--fullauto-final-'))
                  or key=='--fullauto-physics-audit' for token in args[i:i+2]]
            args=args[:args.index('--fullauto')+2]+auto
            # GO formerly kept no periodic snapshots. Preserve that default,
            # but enable recovery while an opted-in job is still unfinished.
            if p.get('delete_checkpoint'):
                args+=['--fullauto-checkpoint-seconds',interval,'--fullauto-delete-checkpoint']
            intervals,control=go_grid(body)
            run.update(go_control=control,go_intervals=intervals)
            args+=['--scattering-grid','0','180','1',str(intervals),'--convergence-passes','2']
            if control is not None:
                args+=['--fullauto-go-check-range',*map(parameters._fmt,control)]
            args+=['--close']
            if '--incoherent' in args:
                args.remove('--incoherent')
        binary=(node.get('go_binary') if method=='go' else None) or node.get('cpu_binary') or sample['binary']
        if '--fullauto-depth-percent' in args and node.get('depth_cpu_binary'):
            binary=node['depth_cpu_binary']
        cmd=[binary,*args,'--threads',str(threads),'--output','result']
        run['argv']=checked_command(cmd,edited,1,False)
        if node.get('depth_cpu_binary') and '--fullauto-depth-percent' in run['argv']:
            run['argv'][0]=node['depth_cpu_binary']
    p['_direct']=run
    return shlex.join(run['argv'])
