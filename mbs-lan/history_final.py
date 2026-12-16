"""Small, numerical summaries for the single result selected by run_history."""
import csv
from functools import lru_cache
import io
import json
import math
import re
import zipfile
from statistics import median

import orjson

from run_history import result_equal, result_members


def text(z, name, limit=4):
    if not name or name not in z.NameToInfo or z.getinfo(name).file_size > limit * 1024**2:
        return ''
    return z.read(name).decode('utf-8-sig', 'replace')


def metadata(z, name):
    try:
        data = json.loads(text(z, name) or '{}')
        return data if isinstance(data, dict) else {}
    except ValueError:
        return {}


def number(x):
    try:
        n = float(x)
        if math.isfinite(n):
            return n
    except (ValueError, TypeError, OverflowError):
        pass
    return None


def count(x):
    n = number(x)
    return int(n) if n is not None and n >= 0 and n.is_integer() else None


def grid(z, name):
    if z.getinfo(name).file_size > 192 * 1024**2:
        return []
    with z.open(name) as f:
        next(f, None)
        angles = [number(line.split(None, 1)[0]) for line in f if line.strip()]
    return angles if None not in angles else []


def annotations(z, angles):
    data = text(z, 'result/mueller_fullauto_annotated.csv', 96)
    if not angles or not data:
        return {}
    computed = direct = controls = checked = 0
    calculated, points = {}, {}
    worst = statistical_worst = None
    size = 0
    for i, row in enumerate(csv.DictReader(io.StringIO(data))):
        source = row.get('value_source')
        flag = row.get('has_direct_calculation')
        if (i >= len(angles) or number(row.get('theta_deg')) != angles[i]
                or source not in ('direct', 'direct_bin', 'interpolated') or flag not in ('0', '1')
                or (source != 'interpolated' and flag != '1')):
            return {}
        size += 1
        if flag == '1':
            calculated[angles[i]] = source != 'interpolated'
        computed += flag == '1'
        direct += source != 'interpolated'
        controls += source == 'interpolated' and flag == '1'
        checked += number(row.get('max_statistical95_scaled_M11')) is not None
        error = number(row.get('max_combined95'))
        kind = ('guard' if flag=='1' else 'interpolated') if source=='interpolated' else (
            'bin' if source=='direct_bin' else 'support')
        points[angles[i]] = dict(kind=kind, error=error, m11=number(row.get('M11')))
        if kind=='bin':
            # GO has statistical bounds for the checked bins, no combined
            # PO interpolation bound. Excluded endpoints remain unknown.
            intervals = [number(row.get(k)) for k in ('max_statistical95_scaled_M11','max_ratio95_absolute')]
            if intervals[0] is not None:
                stat = max(x for x in intervals if x is not None)
                points[angles[i]]['statistical95'] = stat
                if not statistical_worst or stat > statistical_worst['error']:
                    statistical_worst = dict(theta=angles[i], error=stat)
        if error is not None and (not worst or error > worst['error']):
            worst = dict(theta=angles[i], error=error)
    if size != len(angles):
        return {}
    return dict(angle_values=points, calculated=calculated, computed=computed, direct=direct, interpolated=size-direct, controls=controls,
                checked=checked, worst=worst, statistical_worst=statistical_worst)


def orientation_stats(rows):
    # A correction is one paired difference per sample. All depths use the
    # same Sobol prefixes per seed, so their union is the longest prefix.
    def stats(values):
        return [min(values),median(values),max(values)]
    return dict(angles=len(rows), contributions=stats([sum(row) for row in rows]),
                distinct=stats([max(row) for row in rows]))


def budget(z, angles, calculated=None):
    data = text(z, 'result/orientation_budget.csv', 32)
    if not data:
        return {}
    reader = csv.DictReader(io.StringIO(data))
    fields = reader.fieldnames or []
    keys = [k for k in fields if re.fullmatch(r'N_level\d+(?:_per_seed)?|N_per_seed', k)]
    if not keys:
        return {}
    counts, grid_set = {}, set(angles)
    samples = {k:[] for k in keys}
    phi = {}
    seeds, depths = set(), set()
    for row in reader:
        if row.get('kind') in ('forward_delta', 'backward_delta'):
            continue
        theta = number(row.get('theta_deg'))
        if theta in counts or theta not in grid_set:
            return {}
        if 'depth' in fields:
            depths.add(count(row.get('depth')))
        if 'seeds' in fields:
            seeds.add(count(row.get('seeds')))
        for k in keys:
            n = count(row.get(k))
            if n is None:
                return {}
            samples[k].append(n)
        counts[theta] = [samples[k][-1] for k in keys]
        if (points := count(row.get('phi_points'))) is not None:
            phi[theta] = points
    if not counts or (calculated is not None and counts.keys() != calculated.keys()):
        return {}
    groups = {'computed':orientation_stats(counts.values())}
    if calculated and not all(calculated.values()):
        direct = [ns for t,ns in counts.items() if calculated[t]]
        if direct:
            groups['direct'] = orientation_stats(direct)
    result = dict(angle_counts=counts, angle_phi=phi, levels=[[min(ns),max(ns)] for ns in samples.values()],
                  medians_per_seed=[median(ns) for ns in samples.values()],
                  orientations_per_seed=groups, budget_rows=len(counts))
    if phi:
        result['phi'] = [min(phi.values()),max(phi.values())]
    if len(depths) == 1:
        result['n'] = depths.pop()
    if len(seeds) == 1:
        result['seeds'] = seeds.pop()
    return result


def integrals(z, name):
    row = next(csv.DictReader(io.StringIO(text(z, name)), delimiter='\t'), {})
    keys = 'Cext Csca Cabs Qext Qsca Qabs projected_area full_angular_coverage angular_scattering_integral'
    return {k:v for k in keys.split() if (v := number(row.get(k))) is not None}


def adda(z, size):
    log = text(z, 'result/log_orient_avg')
    out = dict(computed=size, direct=size, interpolated=0, without_direct=0)
    solver = text(z, 'result/log', 32)
    for label, key in [('Dipoles/lambda','dpl'), ('Total number of occupied dipoles','dipoles'),
                       ('Total number of iterations','iterations'),
                       ('Total number of single particle evaluations','evaluations')]:
        match = re.search('^'+label+r':\s*(\S+)', solver, re.M)
        if match:
            out[key] = number(match[1])
    alpha = re.search(r'^alpha: from \S+ to \S+ in (\d+) steps', solver, re.M)
    if alpha:
        out['alpha_steps'] = count(alpha[1])
    if log:
        out['average_converged'] = ('All inner integrations converged' in log
                                    and 'The outer integration converged' in log)
        match = re.search(r'In total (\d+) evaluations were used', log)
        if match:
            out['evaluations'] = count(match[1])
    cross = {}
    for line in text(z,'result/CrossSec').splitlines():
        key, _, value = line.partition('=')
        if key.strip() in ('Cext','Cabs','Csca','Qext','Qabs','Qsca') and number(value) is not None:
            cross[key.strip()] = number(value)
    out['integrals'] = cross
    return out


def summarize(z, angular=None):
    members = result_members(z)
    matrix = members.get('matrix')
    if not matrix:
        return {}
    angles = grid(z, matrix)
    out = {}
    if angles:
        out.update(total=len(angles), theta=[min(angles),max(angles)])
    if matrix == 'result/mueller':
        return {**out, **adda(z, len(angles))} if angles else out

    accepted = matrix.startswith('accepted/')
    same = result_equal(z, matrix, 'result/mueller_fullauto.dat')
    out.update(accepted=accepted, integrals=integrals(z, members.get('integrals')))
    receipt = metadata(z,'accepted/acceptance.json') if accepted else {}
    if accepted:
        if not receipt:
            receipt = metadata(z,'result/user_acceptance.json')
        out.update(error=number(receipt.get('observed_error')), epsilon=number(receipt.get('requested_threshold')),
                   round=count(receipt.get('round')))
        validation = receipt.get('angular_validation')
        if isinstance(validation,dict) and count(validation.get('requested')) == len(angles):
            out['computed'] = count(validation.get('direct'))
    if same:
        out.update(annotations(z, angles))
        allocation = budget(z, angles, out.pop('calculated',None))
        if out.get('computed') in (None, allocation.get('budget_rows')):
            out.update(allocation)

    # A running controller may already have moved on after the accepted round.
    final = metadata(z,'result/final_parameters.json') if not accepted else {}
    state = final.get('selected_state')
    if not isinstance(state,dict):
        state = metadata(z,'result/fullauto_status.json')
    if not accepted:
        out.update(error=number(state.get('combined_error95')), epsilon=number(final.get('epsilon')),
                   round=count(state.get('round')))
    matching_round = not accepted or (same and out.get('round') == count(state.get('round')))
    if out.get('computed') is None:
        out['computed'] = out.get('budget_rows')
    if out.get('computed') is None and matching_round and count(state.get('requested_theta')) == len(angles):
        out['computed'] = count(state.get('evaluated_theta'))
    if out.get('computed') is not None and out['computed'] <= len(angles):
        out['without_direct'] = len(angles)-out['computed']
    else:
        out.pop('computed',None)
    if not same:
        return out

    values = out.pop('angle_values',{})
    counts = out.pop('angle_counts',{})
    phi = out.pop('angle_phi',{})
    if angular is not None and (values or counts):
        # Join on the actual theta, not the row number. Guard angles have both
        # an orientation budget and an interpolated value in the final matrix.
        for theta in sorted(values.keys() | counts.keys()):
            point = dict(theta=theta, **values.get(theta,{'kind':'computed'}))
            if theta in counts:
                point['per_seed'] = counts[theta]
                point['phi'] = phi.get(theta)
            angular.append(point)
    depth = metadata(z,'result/depth_selection.json')
    contract = metadata(z,'result/precision_contract.json')
    if out.get('n') is None:
        out['n'] = count(final.get('physical_target_depth',state.get('target_depth',depth.get('target_depth'))))
    if depth:
        out['depth_pilot'] = {key:count(depth.get(key)) for key in
                              ('pilot_candidate_depth','reference_depth','comparison_depth','count_per_seed')}
        for key in ('residual_upper95','reference_upper95','budget'):
            out['depth_pilot'][key] = number(depth.get(key))
    if contract.get('method') == 'go':
        out['statistical_budget'] = number(contract.get('statistical_budget'))
    audit = metadata(z,'result/physics_validation.json')
    if audit.get('enabled'):
        out['depth_check'] = dict(passed=audit.get('depth_pass'),comparison_depth=count(audit.get('comparison_depth')),
            residual=number(audit.get('depth_plus2_residual95_scaled_M11',audit.get('depth_comparison_residual95_scaled_M11'))),
            budget=number(audit.get('depth_budget')))
    fallback = any(v.get('depth_selection_fallback') for v in (depth,state,contract,final)) or depth.get('pilot_passed') is False
    if not fallback:
        out['depth_residual'] = number(depth.get('residual_upper95'))
    for key in ('depth_selection_fallback','automatic_depth','mirror_gamma','final_checks'):
        value = state.get(key,final.get(key,contract.get(key,depth.get(key))))
        if isinstance(value,bool):
            out[key] = value
    if fallback:
        out['depth_selection_fallback'] = True
    if isinstance(state.get('seeds'),list) and state['seeds']:
        out.setdefault('seeds',len(state['seeds']))
    if out.get('seeds') and 'orientations_per_seed' in out:
        out['orientations'] = {
            group:dict(angles=stats['angles'],
                       contributions=[n*out['seeds'] for n in stats['contributions']],
                       distinct=[n*out['seeds'] for n in stats['distinct']])
            for group, stats in out['orientations_per_seed'].items()
        }
    if matching_round:
        if not accepted:
            for key in ('max_pointwise95_scaled_M11','max_guard_residual95_scaled_M11','independent_combined_error95'):
                out[key] = number(state.get(key))
        if isinstance(state.get('counts_per_seed'),list):
            out['peak_counts'] = [count(v) for v in state['counts_per_seed']]
        out['peak_phi'] = count(state.get('phi'))
    control = contract.get('go_check_range_deg')
    if isinstance(control,list) and len(control)==2 and all(number(x) is not None for x in control):
        out['go_control'] = list(map(number,control))
    args = final.get('effective_worker_base')
    if isinstance(args,list):
        for flag,key in [('--symmetry','symmetry'),('--refractive-index','index')]:
            if flag in args:
                i = args.index(flag)
                values = list(map(number,args[i+1:i+3]))
                if len(values)==2 and None not in values:
                    out[key] = values
    return out


def matrix_points(z, points):
    """Keep the original output scale for legacy matrices without row annotations."""
    name = result_members(z).get('matrix')
    if not name or z.getinfo(name).file_size > 192 * 1024**2:
        return
    by_theta = {r['theta']:r for r in points}
    component = 's11' if name == 'result/mueller' else 'm11'
    with z.open(name) as f:
        header = next(f,b'').decode('utf-8-sig','replace').lower().split()
        if component not in header:
            return
        i = header.index(component)
        rows = []
        for line in f:
            if not line.strip():
                continue
            fields = line.split(None,i+1)
            if len(fields)<=i or (theta:=number(fields[0])) is None:
                return
            point = by_theta.get(theta,dict(theta=theta,kind='computed' if component=='s11' else 'unknown'))
            rows.append({**point,component:number(fields[i])})
    if rows and len(rows)==len({r['theta'] for r in rows}) and any(r[component] is not None for r in rows):
        points[:] = sorted(rows,key=lambda r:r['theta'])


@lru_cache(maxsize=24)
def archived(path, inode, modified, size):
    with zipfile.ZipFile(path) as z:
        points = []
        summary = summarize(z, points)
        if summary.get('total') and not any(p.get('m11') is not None for p in points):
            matrix_points(z, points)
        if points:
            summary['angle_rows'] = len(points)
        return summary, orjson.dumps(dict(points=points, seeds=summary.get('seeds')))


def read(path, *, angles=False):
    stat = path.stat()
    summary, data = archived(path, stat.st_ino, stat.st_mtime_ns, stat.st_size)
    return data if angles else summary
