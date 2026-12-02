"""Compare the recovered phi calibration against eight direct plain PO scrambles."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

binary = (Path(sys.argv[1]) if len(sys.argv)>1 else
          Path(__file__).resolve().parents[1]/'cpu/bin/mbs_po_mpi').resolve()


def run(root, policy):
    folder = root/policy
    cmd = [binary, '--backend','cpu','--method','po','--particle','3','28.147747952807222',
           '18.91304612023898','--rosette-joined','--symmetry','2','2','--ri','1.304','.000000183',
           '--wavelength-um','.85','--max-reflections','4','--cutoff-profile','off','--fullauto','.001',
           '--fullauto-analytic-controls',policy,'--fullauto-mirror','off','--fullauto-rotation-symmetry','off',
           '--fullauto-resources','off','--fullauto-cutoffs','off','--fullauto-final-checks','off',
           '--fullauto-pilot','16','--fullauto-initial','16','--fullauto-min-correction','16',
           '--fullauto-max-rounds','1','--fullauto-theta-start','5','--fullauto-theta-audit-count','16',
           '--fullauto-workers','persistent','--threads','2','--theta-grid-file',root/'theta',
           '--max-phi-points','4','--output',folder,'--close']
    proc = subprocess.run(cmd,cwd=root,env=dict(os.environ,OMP_NUM_THREADS='2',OMP_THREAD_LIMIT='2'),
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180)
    assert proc.returncode==3,proc.stdout.decode(errors='replace')[-1600:]
    markers = [json.loads(line) for line in (folder/'fullauto_history.jsonl').read_text().splitlines()]
    decisions = [e['data'] for e in markers if e['event']=='raw_phi_validation']
    assert [d['phi'] for d in decisions]==([1,2,4] if policy=='auto' else [])
    for d in decisions:
        assert len(set(d['source_ids']))==8 and d['reused_scrambles']==6
        assert d['max_matrix_or_ratio_difference']<=d['gate'] and not d['production_accuracy_accepted']
    return json.loads((folder/'calibration.json').read_text())['phi_candidates']


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    (root/'theta').write_text(''.join(f'{180*i/16}\n' for i in range(17)))
    recovered, direct = run(root,'auto'), run(root,'off')
    assert [c['phi'] for c in recovered]==[c['phi'] for c in direct]==[1,2,4]
    for a,b in zip(recovered,direct):
        assert a['seconds_estimated_from_two_plain_seeds'] and not b['seconds_estimated_from_two_plain_seeds']
        for field in ('validation95','ratio95'):
            assert math.isclose(a[field],b[field],rel_tol=1e-10,abs_tol=1e-14)
print('PASS: recovered and direct eight-seed phi calibration')
