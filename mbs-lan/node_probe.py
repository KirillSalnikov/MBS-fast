"""Telemetry for CPU nodes without a native CUDA campaign."""
import json
import os
import re
import socket
import time
from pathlib import Path

def build_revision(executable):
    """Read the build identity without starting a solver on every poll."""
    path = Path(executable)
    receipt = path.parent.parent / 'built.json'
    try:
        if receipt.is_file() and not receipt.is_symlink() and receipt.stat().st_size <= 65536:
            with receipt.open(encoding='utf-8') as f:
                data = json.loads(f.read(65537))
            if isinstance(data, dict) and data.get('binary') == str(path):
                commit = data.get('commit')
                if isinstance(commit, str) and re.fullmatch('(?:[a-f0-9]{40}|[a-f0-9]{64})', commit):
                    return commit
    except (OSError, ValueError):
        pass
    return path.parents[2].name if len(path.parents) > 2 else path.name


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
    disks=disks,gpus=[],jobs=[],paused=False,binary=binary,revision=build_revision(binary),
    mbs_ready=os.access(binary,os.X_OK),adda_ready=all(os.access(p,os.X_OK) for p in (adda,pip,'/usr/bin/mpirun')))))
