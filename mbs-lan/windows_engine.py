"""Optional Windows GPU engine telemetry for WSL. Embedded in monitor.py only.

These counters do not identify a CUDA device, or measure power. Never put them
in gpus, which is also consumed by the scheduler. No NVIDIA or DXG calls here.
"""
import base64
import collections
import os
from pathlib import Path
import re
import socket
import stat
import subprocess
import sys
import time


# Get raw PERF_100NSEC_TIMER values. The formatted provider can report more than
# 100% when contexts share an engine. The iteration count is intentionally fixed.
_WINDOWS_COUNTERS = r"""
$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
$mem = Get-CimInstance -OperationTimeoutSec 5 -ClassName Win32_PerfFormattedData_GPUPerformanceCounters_GPUAdapterMemory -Property Name,DedicatedUsage
foreach ($x in $mem) {
  [Console]::WriteLine("MEM "+$x.Name+" "+$x.DedicatedUsage)
}
for ($i=0; $i -lt 4; $i++) {
  if ($i) { Start-Sleep -Milliseconds 1520 }
  $gpu = Get-CimInstance -OperationTimeoutSec 5 -ClassName Win32_PerfRawData_GPUPerformanceCounters_GPUEngine -Property Name,Timestamp_Sys100NS,UtilizationPercentage,Frequency_Sys100NS
  [Console]::WriteLine("S "+[DateTimeOffset]::UtcNow.ToUnixTimeMilliseconds())
  foreach ($g in $gpu) {
    if ($g.Frequency_Sys100NS -ne 10000000) { throw 'Clock' }
    [Console]::WriteLine("C "+$g.Name+" "+$g.Timestamp_Sys100NS+" "+$g.UtilizationPercentage)
  }
}
[Console]::WriteLine("END")
"""

# Hold the abstract socket in this separate helper until PowerShell returns.
# A late sample is retrieved on the next portal poll, never by killing /init.
_WINDOWS_SAMPLE = """
import os, subprocess, sys
with open(sys.argv[1], 'xb') as f:
    probe = subprocess.run(sys.argv[4:], cwd=sys.argv[3], stdout=f,
                           stdin=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
if probe.returncode == 0:
    os.replace(sys.argv[1], sys.argv[2])
else:
    os.unlink(sys.argv[1])
"""


def _stalled_host_query(proc):
    try:
        boot_seconds = float((proc/'uptime').read_text().split()[0])
        ticks = os.sysconf('SC_CLK_TCK')
    except (OSError, ValueError, IndexError):
        return False
    for path in proc.glob('[0-9]*/stat'):
        try:
            prefix, _, tail = path.read_bytes().partition(b' (nvidia-smi.exe) ')
            if prefix.isdigit() and tail and path.stat().st_uid == os.getuid():
                if boot_seconds - int(tail.split()[19]) / ticks >= 90:
                    return True
        except (OSError, IndexError, ValueError):
            continue
    return False


def _engine_interval(prev, cur):
    # Compare identical Windows process/adapter/engine instances across
    # snapshots. Exclude a reset, new active context or invalid clock entirely.
    if not prev or not cur:
        return None
    load = collections.defaultdict(float)
    for key in set(prev) | set(cur):
        if key not in prev or key not in cur:
            if (prev.get(key) or cur[key])[1] != 0:
                return None
            continue
        dt = cur[key][0] - prev[key][0]
        used = cur[key][1] - prev[key][1]
        if not 5000000 <= dt <= 75000000 or not 0 <= used <= dt:
            return None
        load[key[0]] += 100.0 * used / dt
    if load and max(load.values()) <= 100:
        return max(load.values())
    return None


def _engine_sample(raw, now):
    if not raw.endswith('END\n'):
        return None
    adapters, frames = {}, []
    try:
        for line in raw.splitlines()[:-1]:
            row = line.split()
            if row[0] == 'MEM':
                _, name, mem = row
                adapters[name] = int(mem)
            elif row[0] == 'S':
                frames.append((int(row[1]) / 1000., {}))
            elif row[0] == 'C':
                # The engine description may include spaces, e.g. Video Codec 0.
                name, tick, count = line[2:].rsplit(' ', 2)
                m = re.fullmatch(r'pid_[0-9]+_(luid_0x[0-9a-f]+_0x[0-9a-f]+_phys_[0-9]+)'
                                 r'_eng_([0-9]+)_engtype_.+', name, re.I)
                if not m:
                    return None
                adapter, engine = m.groups()
                frame = frames[-1][1].setdefault(adapter, {})
                key = (int(engine), name)
                if key in frame:
                    return None
                frame[key] = (int(tick), int(count))
            else:
                return None
        if not adapters or len(frames) != 4 or not -5 <= now - frames[-1][0] <= 200:
            return None
        adapter = max(adapters, key=adapters.get)
        if adapters[adapter] < 128 * 2**20 or not re.fullmatch(
                r'luid_0x[0-9a-f]+_0x[0-9a-f]+_phys_[0-9]+', adapter, re.I):
            return None
        readings = []
        for (t1, first), (t2, second) in zip(frames, frames[1:]):
            if not .5 <= t2-t1 <= 8:
                return None
            value = _engine_interval(first.get(adapter), second.get(adapter))
            if value is not None:
                readings.append((t2, value))
        if len(readings) >= 2:
            return dict(util=round(sum(x[1] for x in readings) / len(readings), 1),
                        used=round(adapters[adapter] / 2**20), time=readings[-1][0],
                        valid=len(readings), total=3)
    except (IndexError, ValueError, OverflowError):
        pass
    return None


def _start_window_sample(folder, options):
    import tempfile
    import threading
    ident = str(os.getuid())
    with socket.socket(socket.AF_UNIX) as guard:
        guard.bind('\0mbs-windows-engine-' + ident)
        # Recheck under the lock. Limit the interop rate even on failures.
        trying = folder/'attempt'
        if trying.exists() and time.time() - trying.lstat().st_mtime < 120:
            return
        with tempfile.NamedTemporaryFile(dir=str(folder), delete=False) as t:
            os.replace(t.name, str(trying))
        part = folder/'pending'
        try:
            part.unlink()
        except FileNotFoundError:
            pass
        command = [sys.executable, '-I', '-S', '-c', _WINDOWS_SAMPLE, str(part),
                   str(folder/'sample'), options['cwd'],
                   './WindowsPowerShell/v1.0/powershell.exe', '-NoProfile', '-NonInteractive',
                   '-EncodedCommand', base64.b64encode(_WINDOWS_COUNTERS.encode('utf-16le')).decode()]
        child = subprocess.Popen(command, env=options['env'], pass_fds=(guard.fileno(),),
                                 start_new_session=True, stdin=subprocess.DEVNULL,
                                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        threading.Thread(target=child.wait, daemon=True).start()


def windows_engine_reading(tool, proc=Path('/proc'), tmpfs=Path('/dev/shm')):
    if not tool or not tool[1].get('env', {}).get('WSL_INTEROP') or not _stalled_host_query(proc):
        return None
    try:
        folder = tmpfs / ('mbs-gpu-view-' + str(os.getuid()))
        folder.mkdir(mode=0o700, exist_ok=True)
        s = folder.lstat()
        if not stat.S_ISDIR(s.st_mode) or s.st_mode & 0o077 or s.st_uid != os.getuid():
            return None
        try:
            _start_window_sample(folder, tool[1])
        except OSError:
            pass  # An earlier request is still in progress.
        source = folder/'sample'
        s = source.lstat()
        if not stat.S_ISREG(s.st_mode) or s.st_uid != os.getuid() or s.st_size > 2**20:
            return None
        return _engine_sample(source.read_text('ascii'), time.time())
    except (OSError, ValueError, subprocess.SubprocessError):
        return None
