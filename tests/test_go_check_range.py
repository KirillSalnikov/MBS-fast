"""Exercise the GO convergence range independently of the LAN portal."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def verify(binary):
    with tempfile.TemporaryDirectory() as work:
        root=Path(work)/'go'
        cmd=[str(Path(binary).resolve()),'--method','go','--backend','cpu',
             '--particle','1','1','0.6','--wavelength-um','0.532','--ri','1.3116','0',
             '--symmetry','2','6','--fullauto','0.15','--max-reflections','2',
             '--scattering-grid','0','180','1','180','--threads','4','--close',
             '--fullauto-final-checks','on','--convergence-passes','2','--output',str(root)]
        for args in [['--fullauto-go-check-range','179','1'],['--fullauto-go-check-range','0.1','0.2']]:
            r=subprocess.run(cmd+args,capture_output=True,timeout=10)
            assert r.returncode!=0
        args=cmd+['--fullauto-go-check-range','3','175']
        subprocess.run(args,check=True,timeout=300)
        rows=list(csv.DictReader((root/'parameters_accuracy.csv').open()))
        assert len(rows)==183
        for r in rows:
            expected=r['kind']=='finite_bin' and 3<=float(r['theta_deg'])<=175
            assert int(r['in_convergence_control'])==int(expected)
            assert not int(r['checked95']) or expected
        assert (root/'mueller_backward.dat').is_file() and (root/'mueller_forward.dat').is_file()
        assert len((root/'mueller_fullauto.dat').read_text().splitlines())==182
        for name in ['independent_final_validation','precision_contract','fullauto_status','fullauto_parameters']:
            data=json.loads((root/(name+'.json')).read_text())
            assert data['go_check_range_deg']==[3,175] and data['go_excluded_rows_retained']
            if name=='independent_final_validation':
                assert data['enabled'] and data['passed']
        # Reconstruct the controller's round-to-round stability metric from
        # saved matrices. A larger change outside the selected cone must not
        # affect the decision. Two rounds are sufficient even without convergence.
        short=Path(work)/'rounds'
        args=cmd[:-1]+[str(short),'--fullauto-go-check-range','85','95',
                       '--fullauto-storage','legacy','--fullauto-max-rounds','2']
        subprocess.run(args,capture_output=True,timeout=120)
        events=[json.loads(line) for line in (short/'fullauto_history.jsonl').read_text().splitlines()]
        decisions=[e['data'] for e in events if e['event']=='round_decision']
        assert len(decisions)==2
        def snapshot(index):
            folder,=(short/'round_snapshots').glob(f'*_round{index}_N*')
            lines=(folder/'mueller_evaluated.dat').read_text().splitlines()[1:]
            return {float(line.split()[0]):list(map(float,line.split()[2:])) for line in lines}
        before,after=snapshot(0),snapshot(1)
        assert before.keys()==after.keys() and len(after)==181
        def change(angle):
            a,b=after[angle],before[angle]
            if a[0]<=0 or b[0]<=0:
                return math.inf
            return max(max(abs(x-y)/a[0],abs(x/a[0]-y/b[0])) for x,y in zip(a,b))
        selected=max(change(t) for t in after if 85<=t<=95)
        assert math.isfinite(selected) and selected<max(map(change,after))
        assert math.isclose(decisions[1]['change_scaled_M11'],selected,rel_tol=1e-10)
        print('GO full grid, stability range and independent audit verified')


if __name__=='__main__':
    verify(sys.argv[1])
