"""Isolate native launch failures and avoid claiming a lane until CUDA can create a context."""
import os
from pathlib import Path
import subprocess
import sys
import time

def cuda_memory_failure(log):
    try:
        with Path(log).open('rb') as stream:
            stream.seek(max(0,os.fstat(stream.fileno()).st_size-32768))
            return b'cudasetdevice failed: out of memory' in stream.read().lower()
    except OSError:
        return False

def startup_failure(state,record):
    log=record['log']
    state.setdefault('last_startup_failure',{})[str(record['gpu'])]=dict(log=log,time=time.time())
    record['startup_error']=True
    if cuda_memory_failure(log):
        state.setdefault('cuda_context_wait',{})[str(record['gpu'])]=dict(next_check=time.time()+30,log=log)
        record['failure_reason']='cuda_context_memory'

def context_available(gpu):
    code="""import ctypes,sys
try: lib=ctypes.CDLL('libcuda.so.1')
except OSError: lib=ctypes.CDLL('/usr/lib/wsl/lib/libcuda.so.1')
ctx=ctypes.c_void_p()
rc=lib.cuInit(0)
if not rc: rc=lib.cuDevicePrimaryCtxRetain(ctypes.byref(ctx),0)
if not rc: rc=lib.cuDevicePrimaryCtxRelease(0)
sys.exit(0 if not rc else 1)
"""
    try:
        check=subprocess.run([sys.executable,'-c',code],env=dict(os.environ,CUDA_VISIBLE_DEVICES=str(gpu)),
                             stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=8)
        return check.returncode==0
    except (OSError,subprocess.TimeoutExpired):
        return False

def can_launch(state,gpu):
    holds=state.get('cuda_context_wait',{})
    entry=holds.get(str(gpu))
    if entry is None:return True
    if time.time()<entry['next_check']:return False
    if context_available(gpu):
        del holds[str(gpu)]
        return True
    entry['next_check']=time.time()+30
    return False
