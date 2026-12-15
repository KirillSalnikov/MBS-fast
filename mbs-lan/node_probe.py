"""Telemetry for CPU nodes without a native CUDA campaign."""
import json
import os
import socket
import time
from pathlib import Path

def cpu():
    v = list(map(int,Path('/proc/stat').read_text().splitlines()[0].split()[1:9]))
    return sum(v),v[3]+v[4]

assert socket.gethostname().split('.')[0] == expected
a,b=cpu()
mem={l.split(':')[0]:int(l.split()[1])/1024 for l in Path('/proc/meminfo').read_text().splitlines()
     if l.startswith(('MemTotal:', 'MemAvailable:', 'SwapTotal:', 'SwapFree:'))}
disks=[]
for path in ['/',str(Path(binary).parent)]:
    try:
        v=os.statvfs(path)
        disks.append(dict(path=path,total=v.f_blocks*v.f_frsize,free=v.f_bavail*v.f_frsize,
                          percent=round(100*(1-v.f_bavail/max(v.f_blocks,1)),1),
                          inodes_free=v.f_favail,inodes_total=v.f_files))
    except OSError:
        pass
time.sleep(.4)
c,d=cpu()
print(json.dumps(dict(cpu=round(100*(1-(d-b)/max(c-a,1)),1),mem=mem,threads=len(os.sched_getaffinity(0)),
    disks=disks,gpus=[],jobs=[],paused=False,binary=binary,revision=Path(binary).parents[2].name,
    mbs_ready=os.access(binary,os.X_OK),adda_ready=all(os.access(p,os.X_OK) for p in (adda,pip,'/usr/bin/mpirun')))))
