"""Apply the portal's two hooks to supported native queue variants, preserving host admission."""
def with_refinement(source):
    if "state['lan_refine_version']=1" in source:return source
    marker = '    started=time.time();log'
    if source.count(marker)!=1:raise ValueError('Unknown native launch site')
    source=source.replace(marker,"    if j.get('lan_refinement'):\n     cmd=['/usr/bin/python3',str(root/'lan_refine_v1.py'),str(root),j['id'],str(out)]\n"+marker)
    source=source.replace(" state['lan_queue_version']=1"," state['lan_queue_version']=1\n state['lan_refine_version']=1")
    compile(source,'run_queue_v2.py','exec')
    return source


def upgraded(source):
    source = _portal_runner(source)
    if "state['lan_transfer_version']=1" in source:
        return source
    marker = "    for job in fresh:\n     if job.get('lan_request_sha256') and job['id'] not in jobs_by_id:"
    if source.count(marker)!=1:
        raise ValueError('Unknown native manifest reader')
    source = source.replace(" state['lan_queue_version']=1", " state['lan_queue_version']=1\n state['lan_transfer_version']=1")
    source = source.replace(marker,'''    outbound={job['id']:job['transfer_to'] for job in fresh if job.get('transfer_to')}
    if outbound:
     for job in pending[:]:
      if job['id'] in outbound:
       pending.remove(job)
       state['jobs'][job['id']].update(state='transferred',transferred_to=outbound[job['id']],transferred_unix=time.time())
    for job in fresh:
     if not job.get('transfer_to') and (job.get('lan_request_sha256') or job.get('transfer_from')) and job['id'] not in jobs_by_id:''')
    compile(source, 'run_queue_v2.py', 'exec')
    return source


def _portal_runner(source):
    if "state['lan_queue_version']=1" in source:
        return source

    def replace(old, new):
        nonlocal source
        if source.count(old) != 1:
            raise ValueError('Unexpected queue runner: ' + old)
        source = source.replace(old, new)

    replace(" while pending or active:\n  if stopping:", """ manifest_stamp=None
 state['lan_queue_version']=1
 while pending or active:
  if not stopping:
   manifest_path=root/'jobs.json'
   st=manifest_path.stat()
   stamp=(st.st_ino,st.st_mtime_ns,st.st_size)
   if stamp!=manifest_stamp:
    fresh=json.loads(manifest_path.read_text())['jobs']
    for job in fresh:
     if job.get('lan_request_sha256') and job['id'] not in jobs_by_id:
      jobs_by_id[job['id']]=job
      state['jobs'][job['id']]={'state':'queued','index':job['index']}
      pending.append(job)
    order={job['id']:idx for idx,job in enumerate(fresh)}
    pending.sort(key=lambda job:order.get(job['id'],len(order)))
    manifest_stamp=stamp
  if stopping:""")
    replace("out=Path(record.get('next_output',str(root/'results'/j['id'])));assert not out.exists(),'Refusing to overwrite '+str(out)", """out=Path(record.get('next_output',str(Path(j.get('lan_parent',str(root/'results')))/j['id'])))
    if j.get('lan_parent') and (str(out.parent)!=os.path.realpath(str(out.parent)) or not out.parent.is_dir() or not os.access(str(out.parent),os.W_OK|os.X_OK) or os.path.lexists(str(out))):
     record.update(state='failed',reason='Output directory is unavailable or occupied: '+str(out),finished=time.time());continue
    assert not out.exists(),'Refusing to overwrite '+str(out)""")
    replace("str(root/'results'/(name+'_retry1'))","str(Path(next((j.get('lan_parent',str(root/'results')) for j in manifest['jobs'] if j['id']==name),str(root/'results')))/(name+'_retry1'))")
    if "match=next((j for j in pending if j['id'] in wave" in source:
        replace("match=next((j for j in pending if j['id'] in wave", "match=pending[0] if pending[0].get('lan_priority')=='front' else next((j for j in pending if j['id'] in wave")
    compile(source, 'run_queue_v2.py', 'exec')
    return source
