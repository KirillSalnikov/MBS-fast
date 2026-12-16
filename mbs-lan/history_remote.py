"""Read a single finished run. This file is also executed on Python 3.6 nodes."""
import base64
import io
import json
from pathlib import Path
import re
import zipfile


FINAL_FILES = """
mueller_fullauto.dat mueller_forward.dat mueller_backward.dat mueller_evaluated.dat
mueller_fullauto_integrals.tsv fullauto_integrals.log integral_confidence.tsv integral_summary.json
final_parameters.json fullauto_parameters.json fullauto_status.json configuration.txt
controller_command.json controller_resume_command.json explicit_options.json requested_theta.csv
precision_contract.json matrix_output_schema.json final_checks_policy.json
independent_final_validation.json physics_validation.json depth_selection.json depth_candidates.csv
orientation_progress.json angular_sampling.json orientation_budget.csv theta_validation.csv
parameters_accuracy.csv normalized_mueller_confidence.csv all_mueller_confidence.csv
mueller_fullauto_annotated.csv mueller_evaluated_annotated.csv user_acceptance.json
""".split()
ADDA_FILES = """mueller CrossSec log log_orient_avg asym ampl parms gvec RadForce""".split()


def collect(run, campaign):
    job = run['id']
    root = Path(run['output'])
    if (not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,159}', job)
            or not root.is_absolute() or not root.is_dir() or root.resolve() != root
            or not (root.name == job or root.name.startswith(job + '_'))):
        raise ValueError('Missing or invalid run directory')
    paths = []
    extra = {}
    if run.get('direct'):
        if not re.fullmatch(r'lan_[a-f0-9]{32}', job) or root.name != job:
            raise ValueError('Invalid CPU job')
        state = root / 'state.json'
        if state.is_symlink() or json.loads(state.read_text())['state'] != run['state']:
            raise ValueError('CPU state changed')
        paths.extend((n, root / n) for n in
                     ['request.json', 'state.json', 'avg_params.dat', 'input.dat', 'shape.obj', 'shape.dat'])
        out = root / 'result'
    else:
        campaign = Path(campaign)
        rec = json.loads((campaign / 'status.json').read_text())['jobs'][job]
        if (rec.get('output') != str(root) or rec.get('started') != run.get('started')
                or rec.get('state') != run['state']):
            raise ValueError('Native attempt changed')
        extra = {k:rec[k] for k in ('command','threads','cpus','gpu','binary_commit','binary_sha256',
                                    'elapsed_seconds','returncode','started','finished') if k in rec}
        out = root
    if out.is_symlink():
        raise ValueError('Unexpected link')
    files = ADDA_FILES if run.get('method') == 'adda' else FINAL_FILES
    paths.extend(('result/' + n, out / n) for n in files)
    if run.get('direct'):
        paths.append(('stdout.log', root / 'stdout.log'))
    else:
        accepted = out / 'operator_accepted_6pct'
        if accepted.is_dir() and not accepted.is_symlink():
            for n in ('acceptance.json','mueller_fullauto.dat','mueller_fullauto_integrals.tsv'):
                paths.append(('accepted/' + n, accepted / n))
        log = Path(rec.get('log') or str(campaign / 'logs' / (job + '.log')))
        if log.parent == campaign / 'logs' and (log.name == job + '.log' or log.name.startswith(job + '_')):
            paths.append(('stdout.log', log))
    if run.get('method') != 'adda':
        paths.append(('result/fullauto_history.jsonl', out / 'fullauto_history.jsonl'))
    buf = io.BytesIO()
    skipped = []
    limit = 192 * 1024**2
    with zipfile.ZipFile(buf, 'w', compression=zipfile.ZIP_DEFLATED) as z:
        if extra:
            z.writestr('execution.json', json.dumps(extra, ensure_ascii=False, indent=2))
        for name, path in paths:
            if path.is_symlink() or not path.is_file() or path.resolve() != path:
                continue
            size = path.stat().st_size
            if name in ('stdout.log','result/fullauto_history.jsonl') and size > min(limit,32*1024**2):
                # Fullauto journals can span gigabytes. Preserve complete trailing
                # records without reading the full sequence of orientation steps.
                with path.open('rb') as stream:
                    stream.seek(max(0,size-1024**2))
                    tail = stream.read(1024**2).partition(b'\n')[2]
                z.writestr(name+'.tail',tail)
                skipped.append(name)
                continue
            if size > limit or buf.tell() > 64 * 1024**2:
                skipped.append(name)
                continue
            if size:
                z.write(str(path), name)
                limit -= size
    return dict(data=base64.b64encode(buf.getvalue()).decode('ascii'), skipped=skipped)
