import io
import json
import shlex
import zipfile

from launch_commands import command, matching_run, run_commands, segments


def test_original_resume_and_no_environment():
    saved = dict(executable='/solver with spaces', argv=['--output','my results/a b',"x'y"],
                 environment={'token':'private'})
    stream=io.BytesIO()
    with zipfile.ZipFile(stream,'w') as archive:
        archive.writestr('execution.json',json.dumps({'command':['python3','wrapper.py']}))
        archive.writestr('result/controller_command.json',json.dumps(saved))
        archive.writestr('result/controller_resume_command.json',json.dumps(dict(saved,argv=['--resume','a'])))
    with zipfile.ZipFile(stream) as archive:
        record=run_commands(archive)
    assert shlex.split(record['original_command'])==[saved['executable'],*saved['argv']]
    assert shlex.split(record['command'])==[saved['executable'],'--resume','a']
    assert 'private' not in str(record)


def test_pip_and_mpi():
    stream=io.BytesIO()
    with zipfile.ZipFile(stream,'w') as z:
        z.writestr('request.json',json.dumps(dict(pip=['pip','80','shape.obj'],argv=['mpirun','-np','4','adda'])))
        z.writestr('result/controller_command.json','bad')
    with zipfile.ZipFile(stream) as z:
        assert run_commands(z)==dict(command='mpirun -np 4 adda',pip_command='pip 80 shape.obj')
    assert command(['--particle','1']) is None


def test_run_matches_server_job_attempt_and_output():
    info=dict(job='job',host='a',origin='/out/job/snapshot/matrix')
    run=dict(id='job',host='a',output='/out/job',started=1,command='solver')
    rows=[run,dict(run,host='b'),dict(run,output='/out/job2'),dict(run,id='wrong')]
    assert matching_run(info,rows)[0]['command']=='solver'
    rows.append(dict(run,started=2,command='new'))
    assert not matching_run(info,rows)
    assert matching_run(dict(info,started=2),rows)[0]['command']=='new'
    previous=dict(output='/old',started=0,command='prior')
    assert matching_run(dict(info,origin='/old/matrix'),[dict(run,previous_launch=previous)])[0]['command']=='prior'


def test_segment_provenance():
    launch=dict(binary='solver',arguments=['--output','/case','--fullauto','0.03'])
    def tail(path):
        return dict(theta_min_deg=170,theta_max_deg=180,parameters=dict(reconstruction=True,
            verified_sampling_representatives={'representatives':[dict(folder=path)]}))
    rows=segments([dict(theta_min_deg=0,theta_max_deg=170,parameters=dict(launch=launch,
                     recorded_run_command=['solver','--refine','0','170'])),
                   tail('/case/jobs/a'),tail('/unrelated/jobs/a')])
    assert [r['command'] for r in rows]==['solver --refine 0 170','solver --output /case --fullauto 0.03',None]
