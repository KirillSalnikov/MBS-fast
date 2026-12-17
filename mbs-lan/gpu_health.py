"""Bounded read-only GPU probes, also embedded in the remote SSH helper."""
from pathlib import Path
import errno
import os
import socket
import subprocess
import sys
import time


def windows_gpu_tool(proc=Path('/proc'), system=Path('/mnt/c/Windows/System32'),
                     interop=Path('/run/WSL/1_interop')):
    # Query the host directly on WSL. Repeated creation of Linux NVML
    # contexts can queue behind a DXG adapter lock during a CUDA launch.
    # SSH often has no WSL_INTEROP. Avoid inheriting a UNC working directory.
    try:
        if 'microsoft' not in (proc/'sys/kernel/osrelease').read_text().lower():
            return None
        tool = system/'nvidia-smi.exe'
        # Leave DrvFS access to the bounded helper. Even a stat on /mnt/c
        # can block a Linux monitor during a host/guest transport stall.
        if not interop.is_socket():
            return None
        return str(tool), dict(cwd=str(system), env=dict(os.environ, WSL_INTEROP=str(interop)))
    except OSError:
        return None


_WSL_ONCE = """
import os, subprocess, sys
try:
    probe = subprocess.run(sys.argv[2:], cwd=sys.argv[1], stdout=subprocess.PIPE,
                           stdin=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
except OSError:
    sys.exit(1)
if probe.returncode:
    sys.exit(1)
try:
    data = memoryview(probe.stdout)
    while data:
        data = data[os.write(1, data):]
except BrokenPipeError:
    pass
"""


def _read_windows_csv(command, options, timeout):
    # Keep a *single* finite request alive if Windows is slow. SIGKILL on
    # the WSL /init bridge can strand a busy Interop thread in wslhost.
    # The Linux helper holds the abstract socket until the host command
    # exits, even after the caller times out or the SSH session goes away.
    deadline = time.monotonic() + timeout
    with socket.socket(socket.AF_UNIX) as guard:
        retry = min(deadline, time.monotonic() + .5)
        while True:
            try:
                guard.bind('\0mbs-gpu-poll-' + str(os.getuid()))
                break
            except OSError as exc:
                if exc.errno != errno.EADDRINUSE:
                    raise
                if time.monotonic() >= retry:
                    raise BlockingIOError('Windows GPU request still pending') from exc
                time.sleep(.025)
        proc = subprocess.Popen([sys.executable, '-I', '-S', '-c', _WSL_ONCE, options['cwd']] + command,
                                stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL, env=options['env'],
                                pass_fds=(guard.fileno(),), start_new_session=True)
        try:
            raw, _ = proc.communicate(timeout=max(.001, deadline-time.monotonic()))
        except subprocess.TimeoutExpired:
            # Only detach this consumer. No process in the probe keeps
            # stdout, stdin or stderr of the remote SSH command open.
            proc.stdout.close()
            import threading
            threading.Thread(target=proc.wait, daemon=True).start()
            raise
    if proc.returncode:
        raise OSError('Windows GPU query failed')
    return raw.decode('utf-8', 'replace')


def read_gpu_csv(tool, fields, timeout=6):
    executable, options = tool
    # Never use --loop via Windows interop. A timeout kills the bridge, but
    # cannot reliably stop a looping process on the host.
    command = [executable, '--query-gpu='+fields, '--format=csv,noheader,nounits']
    if options.get('env', {}).get('WSL_INTEROP') and executable.endswith('nvidia-smi.exe'):
        return _read_windows_csv(command, options, timeout)
    proc = subprocess.Popen(command,
                            stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, **options)
    try:
        raw, _ = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        try:
            proc.kill()
            proc.wait(timeout=.2)
        except (OSError, subprocess.TimeoutExpired):
            pass  # A blocked ioctl cannot be reaped until the driver returns.
        raise
    if proc.returncode:
        raise OSError('GPU query failed')
    return raw.decode('utf-8', 'replace')


def blocked_device_query(proc=Path('/proc')):
    # stdout timeouts cannot reap a process blocked in a driver ioctl, even
    # after SIGKILL. Never create an unbounded line of replacement probes.
    try:
        version = proc/'sys/kernel/osrelease'
        if version.exists() and 'microsoft' in version.read_text().lower():
            # Only called when the Windows probe is unavailable. Do not
            # fall back to a Linux NVML query through an unresponsive DXG.
            return True
        boot_seconds = float((proc / 'uptime').read_text().split()[0])
        ticks = os.sysconf('SC_CLK_TCK')
    except (OSError, ValueError, IndexError):
        return False
    for stat in proc.glob('[0-9]*/stat'):
        try:
            entry = stat.read_bytes()
            name, _, tail = entry.partition(b' (nvidia-smi) D ')
            if tail and name.isdigit() and boot_seconds - int(tail.split()[18]) / ticks >= 8:
                return True
            if b') D ' in entry and (stat.parent/'wchan').read_bytes().startswith(b'dxg'):
                return True
        except (OSError, ValueError, IndexError):
            continue
    return False
