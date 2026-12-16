"""One detached CPU calculation. Compatible with Python 3.6 compute hosts."""
import json
import os
from pathlib import Path
import subprocess
import time

def status(state, detail):
    p=Path('state.tmp')
    p.write_text(json.dumps(dict(state=state,detail=detail,pid=os.getpid(),start=start,
                                 updated=time.time(),identity=identity)))
    p.replace('state.json')

def depth_confirmed():
    def read(name):
        path=Path('result')/name
        return json.loads(path.read_text()) if path.is_file() else {}
    selection=read('depth_selection.json')
    audit=read('physics_validation.json')
    return (selection.get('automatic') is True and selection.get('pilot_passed') is True
            and not selection.get('depth_selection_fallback') and not selection.get('fallback_maximum')
            and audit.get('enabled') is True and audit.get('depth_pass') is True
            and audit.get('passed') is True and audit.get('comparison_depth',-1)>selection.get('target_depth',30))

start=time.time()
identity=Path('/proc/self/stat').read_text().split()[21]
try:
    spec=json.loads(Path('request.json').read_text())
    mbs=spec['method'] in ('po','go')
    if mbs:
        argv=spec['argv']
        if (any(k in argv for k in ('--max-reflections','-n')) or
                any(argv[argv.index(k)+1]!='on' for k in ('--fullauto-depth-search','--fullauto_depth_search') if k in argv)):
            raise ValueError('Фиксированная глубина запрещена. Создайте новый запуск FullAuto.')
    env=dict(os.environ,OMP_NUM_THREADS=str(spec['threads'] if spec['method']!='adda' else 1),
             OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    if spec.get('lib'):
        env['LD_LIBRARY_PATH']=spec['lib']
    with open('stdout.log','ab',buffering=0) as out:
        for stage in ['pip','argv']:
            if stage not in spec:
                continue
            status('running','PIP' if stage=='pip' else spec['method'].upper())
            subprocess.run(spec[stage],stdout=out,stderr=subprocess.STDOUT,env=env,check=True)
            if stage=='pip' and (not Path('shape.dat').is_file() or not Path('shape.dat').stat().st_size):
                raise ValueError('PIP не создал shape.dat')
    matrix=Path('result/mueller' if spec['method']=='adda' else 'result/mueller_fullauto.dat')
    if not matrix.is_file() or not matrix.stat().st_size:
        raise ValueError('Нет итоговой матрицы '+str(matrix))
    if spec['method']=='go' and 'go_control' in spec:
        contract=json.loads(Path('result/precision_contract.json').read_text())
        if contract.get('go_check_range_deg')!=spec['go_control']:
            raise ValueError('Диапазон проверки сходимости GO не совпал с заявкой.')
        with open('result/mueller_fullauto.dat') as matrix_file:
            angles=[float(line.split()[0]) for line in list(matrix_file)[1:] if line.strip()]
        if len(angles)!=spec['go_intervals']+1 or angles[0]!=0 or angles[-1]!=180:
            raise ValueError('GO сохранила неполную сетку 0–180°.')
        detail='Матрица 0–180° записана.'
        if not depth_confirmed():
            status('incomplete',detail+' Точность по глубине отражений не подтверждена.')
            raise SystemExit(0)
        if not contract.get('independent_audit_enabled'):
            detail+=' Без независимой итоговой проверки.'
        status('converged',detail)
    elif mbs and not depth_confirmed():
        status('incomplete','Матрица записана. Точность по глубине отражений не подтверждена.')
    elif spec['method']=='adda' and 'avg' in spec['argv']:
        path=Path('result/log_orient_avg')
        report=path.read_text(errors='replace') if path.is_file() else ''
        if 'All inner integrations converged' in report and 'The outer integration converged' in report:
            status('converged','ADDA записала матрицу, усреднение сошлось.')
        else:
            status('incomplete','Матрица записана, сходимость усреднения не подтверждена. Проверьте result/log_orient_avg.')
    else:
        status('converged','Расчёт завершён')
except Exception as exc:
    detail=str(exc)
    if Path('stdout.log').exists():
        with open('stdout.log','rb') as f:
            f.seek(max(0,os.fstat(f.fileno()).st_size-640))
            detail=f.read().decode(errors='replace').strip()[-380:] or detail
    if isinstance(exc,subprocess.CalledProcessError):
        if exc.returncode==4 and spec['method'] in ('po','go'):
            detail='FullAuto не прошёл итоговую проверку. См. physics_validation.json. '+detail
        else:
            detail='Код завершения '+str(exc.returncode)+'. '+detail
    elif isinstance(exc,ValueError):
        detail=str(exc)
    status('failed',detail[:400])
