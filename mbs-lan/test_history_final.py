import io
import json
import zipfile

from history_final import summarize


def summary(files):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf,'w') as z:
        for name, value in files.items():
            z.writestr(name,json.dumps(value) if isinstance(value,dict) else value)
    with zipfile.ZipFile(buf) as z:
        result = summarize(z)
        json.dumps(result,allow_nan=False)
        return result


MATRIX = 'ScAngle 2pi*dcos M11\n0 1 4\n90 2 3\n180 1 1\n'
HEADER = 'theta_deg,point_type,value_source,has_direct_calculation,max_combined95\n'
ANNOTATED = (HEADER+'0,support,direct,1,0.01\n90,interpolated,interpolated,0,0.04\n'
             '180,guard,interpolated,1,0.03\n')
NATIVE = {'result/mueller_fullauto.dat':MATRIX,
          'result/mueller_fullauto_annotated.csv':ANNOTATED,
          'result/orientation_budget.csv':'theta_deg,N_level0,N_level1,phi_points\n0,32,8,4\n180,64,8,8\n',
          'result/fullauto_status.json':{'target_depth':3,'round':9,'evaluated_theta':1},
          'result/final_parameters.json':{'epsilon':.05,'selected_state':{'round':8,'target_depth':10,
                                           'combined_error95':.04,'seeds':[11,23]}},
          'result/mueller_fullauto_integrals.tsv':'Cext\tCsca\tfull_angular_coverage\n1\tnan\t0\n'}


def test_direct_guard_is_computed_but_interpolated_in_output():
    d=summary(NATIVE)
    assert (d['total'],d['computed'],d['without_direct']) == (3,2,1)
    assert (d['direct'],d['interpolated'],d['controls']) == (1,2,1)
    assert d['levels']==[[32,64],[8,8]] and d['seeds']==2 and d['phi']==[4,8]
    assert d['medians_per_seed']==[48,8] and d['budget_rows']==2
    assert d['worst']=={'theta':90,'error':.04}
    assert d['integrals']=={'Cext':1,'full_angular_coverage':0}
    assert (d['round'],d['n'],d['error'])==(8,10,.04)


def test_archive_without_matching_annotations():
    d=summary({**NATIVE,'result/mueller_fullauto_annotated.csv':ANNOTATED.replace('90,','45,')})
    assert d['computed']==2 and 'interpolated' not in d and 'worst' not in d


def test_receipt_selects_different_snapshot():
    files={**NATIVE,'accepted/mueller_fullauto.dat':'ScAngle M11\n0 8\n180 4\n',
           'accepted/acceptance.json':{'observed_error':.055,'requested_threshold':.06,'round':2,
                                       'angular_validation':{'direct':1,'requested':2}}}
    assert summary(files)['accepted'] is False
    d=summary({**files,'result/user_acceptance.json':{'matrix':'/private/operator_accepted_6pct/mueller_fullauto.dat'}})
    assert d['accepted'] and (d['total'],d['computed'],d['round'],d['error'])==(2,1,2,.055)
    assert not set(d).intersection({'n','levels','direct','interpolated'})
    assert not d['integrals']


def test_go_separate_poles_are_not_extra_angles():
    d=summary({'result/mueller_fullauto.dat':MATRIX,
               'result/mueller_fullauto_annotated.csv':HEADER+''.join(
                   f'{a},finite_bin,direct_bin,1,\n' for a in [0,90,180]),
               'result/precision_contract.json':{'go_check_range_deg':[5,175]},
               'result/orientation_budget.csv':'kind,theta_deg,N_per_seed,seeds,total_orientations,depth\n'+
                   ''.join(f'finite_bin,{a},512,8,4096,12\n' for a in [0,90,180])+
                   'forward_delta,0,512,8,4096,12\nbackward_delta,180,512,8,4096,12\n'})
    assert d['computed']==d['direct']==d['budget_rows']==3 and d['interpolated']==0
    assert d['medians_per_seed']==[512]
    assert d['n']==12
    assert d['go_control']==[5,175] and d['seeds']==8 and d['levels']==[[512,512]]


def test_adda_counts_integrand_evaluations_separately():
    d=summary({'result/mueller':'theta s11\n0 5\n180 2\n','result/CrossSec':'Cext = 3.2\n',
               'result/log':'Dipoles/lambda: 20.25\nTotal number of occupied dipoles: 2176\nalpha: from 0 to 360 in 32 steps\n',
               'result/log_orient_avg':'All inner integrations converged\nThe outer integration converged\nIn total 30 evaluations were used'})
    assert d['computed']==2 and d['direct']==2 and d['interpolated']==0
    assert d['average_converged'] and d['evaluations']==30 and d['integrals']=={'Cext':3.2}
    assert d['dpl']==20.25 and d['dipoles']==2176 and d['alpha_steps']==32


def test_median_uses_actual_angles_not_midrange_or_uncomputed_zeroes():
    data='theta_deg,N_level0,N_level1\n180,128,64\n0,16,8\n90,32,8\n'
    d=summary({'result/mueller_fullauto.dat':MATRIX,'result/orientation_budget.csv':data})
    assert d['levels']==[[16,128],[8,64]] and d['medians_per_seed']==[32,8]
    d=summary({**NATIVE,'result/orientation_budget.csv':data})
    assert 'medians_per_seed' not in d and 'levels' not in d


def test_total_is_computed_before_median_and_only_for_matching_angles():
    data='theta_deg,N_level0,N_level1\n180,128,64\n0,16,128\n90,32,8\n'
    d=summary({'result/mueller_fullauto.dat':MATRIX,'result/orientation_budget.csv':data})
    all_rows=d['orientations_per_seed']['computed']
    assert all_rows=={'angles':3,'contributions':[40,144,192],'distinct':[32,128,128]}
    d=summary(NATIVE)
    stats=d['orientations_per_seed']
    assert stats['computed']=={'angles':2,'contributions':[40,56,72],'distinct':[32,48,64]}
    assert stats['direct']=={'angles':1,'contributions':[40,40,40],'distinct':[32,32,32]}
    assert d['orientations']['computed']=={'angles':2,'contributions':[80,112,144],'distinct':[64,96,128]}
    assert d['orientations']['direct']['contributions']==[80,80,80]
    assert 'calculated' not in d
    mismatch=NATIVE['result/orientation_budget.csv'].replace('180,','90,')
    assert 'orientations_per_seed' not in summary({**NATIVE,'result/orientation_budget.csv':mismatch})


def test_angular_data_joined_by_theta_and_kept_out_of_summary(tmp_path):
    from history_final import read
    path = tmp_path/'run.zip'
    with zipfile.ZipFile(path,'w') as z:
        for name,value in NATIVE.items():
            if name.endswith('orientation_budget.csv'):
                head,*rows=value.splitlines()
                value='\n'.join([head,*reversed(rows)])
            z.writestr(name,json.dumps(value) if isinstance(value,dict) else value)
    overview=read(path)
    assert overview['angle_rows']==3 and 'angle_counts' not in overview and 'angle_values' not in overview
    dataset=json.loads(read(path,angles=True))
    assert dataset['seeds']==2
    pts=dataset['points']
    assert [r['kind'] for r in pts]==['support','interpolated','guard']
    assert pts[0]['per_seed']==[32,8] and pts[0]['phi']==4
    assert pts[2]['per_seed']==[64,8] and pts[2]['phi']==8
    assert 'per_seed' not in pts[1] and pts[1]['error']==.04


def test_unmatched_and_unannotated_angles():
    def points(files):
        buf=io.BytesIO()
        with zipfile.ZipFile(buf,'w') as z:
            for k,v in files.items():
                z.writestr(k,v)
        result=[]
        with zipfile.ZipFile(buf) as z:
            summarize(z,result)
        return result
    files={'result/mueller_fullauto.dat':MATRIX,
           'result/orientation_budget.csv':NATIVE['result/orientation_budget.csv']}
    assert [r['kind'] for r in points(files)]==['computed','computed']
    files['result/mueller_fullauto_annotated.csv']=ANNOTATED.replace('90,','45,')
    assert all(r.get('error') is None for r in points(files))
    files['result/mueller_fullauto_annotated.csv']=ANNOTATED
    files['result/orientation_budget.csv']=files['result/orientation_budget.csv'].replace('180,','90,')
    assert all('per_seed' not in r for r in points(files))


def test_unmarked_matrix_keeps_unknown_roles_and_adda_uses_native_units(tmp_path):
    from history_final import read
    path = tmp_path/'old.zip'
    with zipfile.ZipFile(path,'w') as z:
        z.writestr('result/mueller_fullauto.dat',MATRIX)
        z.writestr('result/orientation_budget.csv',NATIVE['result/orientation_budget.csv'])
    points=json.loads(read(path,angles=True))['points']
    assert [r['m11'] for r in points]==[4,3,1]
    assert [r['kind'] for r in points]==['computed','unknown','computed']
    assert points[0]['per_seed']==[32,8] and 'per_seed' not in points[1]
    with zipfile.ZipFile(path,'w') as z:
        z.writestr('result/mueller','theta s11\n0 56\n180 9\n')
    assert json.loads(read(path,angles=True))['points'][1]=={'kind':'computed','theta':180,'s11':9}


def test_go_failed_pilot_does_not_report_pilot_error_as_final(tmp_path):
    from history_final import read
    path = tmp_path/'pilot.zip'
    with zipfile.ZipFile(path,'w') as z:
        z.writestr('result/mueller_fullauto.dat',MATRIX)
        z.writestr('result/mueller_fullauto_annotated.csv',
                   HEADER.rstrip()+',max_statistical95_scaled_M11,max_ratio95_absolute,M11\n'
                   '0,finite_bin,direct_bin,1,,,,4\n90,finite_bin,direct_bin,1,,.01,.012,3\n'
                   '180,finite_bin,direct_bin,1,,,,1\n')
        z.writestr('result/precision_contract.json',json.dumps(dict(method='go',statistical_budget=.0225)))
        z.writestr('result/depth_selection.json',json.dumps(dict(target_depth=12,depth_selection_fallback=True,
                   pilot_candidate_depth=6,reference_depth=10,comparison_depth=12,residual_upper95=.361,
                   reference_upper95=.12,budget=.0075)))
    d=read(path)
    assert d['n']==12 and d['depth_selection_fallback'] and d.get('depth_residual') is None
    assert d['depth_pilot']['reference_upper95']==.12 and d['depth_pilot']['pilot_candidate_depth']==6
    assert d['statistical_worst']==dict(theta=90,error=.012) and d['statistical_budget']==.0225
    assert d['error'] is None and d['worst'] is None and d['checked']==1
    assert [r.get('statistical95') for r in json.loads(read(path,angles=True))['points']]==[None,.012,None]
