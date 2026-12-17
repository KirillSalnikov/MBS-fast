from pathlib import Path
import os
import tempfile
import unittest
import socket
import subprocess
import time
from unittest.mock import patch

from gpu_health import blocked_device_query, windows_gpu_tool, read_gpu_csv


class PendingQueries(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.proc = Path(tmp.name)
        (self.proc / 'uptime').write_text('100.00 125.17\n')

    def fake(self, name='nvidia-smi', state='D', age=25):
        process = self.proc / '601'
        process.mkdir(exist_ok=True)
        ticks = os.sysconf('SC_CLK_TCK') * (100-age)
        (process / 'stat').write_text('601 (%s) %s ' % (name, state)
                                     + '0 ' * 18 + str(ticks) + ' 0 0 0\n')

    def test_driver_wait(self):
        self.fake()
        self.assertTrue(blocked_device_query(self.proc))

    def test_skip_recently_started_busy_or_unrelated(self):
        for state, name, age in [('D','nvidia-smi',1), ('S','nvidia-smi',70),
                                 ('D','queue (other)',50), ('R','nvidia-smi',33)]:
            self.fake(name, state, age)
            self.assertFalse(blocked_device_query(self.proc))

    def test_recover(self):
        self.fake()
        self.assertTrue(blocked_device_query(self.proc))
        (self.proc / '601' / 'stat').unlink()
        self.assertFalse(blocked_device_query(self.proc))

    def test_driver_lock_in_cuda_process(self):
        self.fake('mbs_po_gpu_floa', age=2)
        w = self.proc/'601/wchan'
        w.write_text('dxgglobal_acquire_process_adapter_lock')
        self.assertTrue(blocked_device_query(self.proc))
        w.write_text('io_schedule')
        self.assertFalse(blocked_device_query(self.proc))

    def test_windows_query_from_ssh(self):
        release = self.proc/'sys/kernel/osrelease'
        release.parent.mkdir(parents=True)
        release.write_text('6.6.1-microsoft-standard-WSL2')
        interop = self.proc/'1_interop'
        tool = self.proc/'nvidia-smi.exe'
        tool.write_text('#!/bin/sh\nprintf "%s, %s\\r\\n" "$WSL_INTEROP" "$1"\n')
        tool.chmod(0o700)
        self.assertIsNone(windows_gpu_tool(self.proc, self.proc, interop))
        self.assertTrue(blocked_device_query(self.proc))
        with socket.socket(socket.AF_UNIX) as sock:
            sock.bind(str(interop))
            found = windows_gpu_tool(self.proc, self.proc, interop)
            self.assertEqual(read_gpu_csv(found,'index').splitlines(),
                             [str(interop)+', --query-gpu=index'])
            release.write_text('6.6.1-native')
            self.assertIsNone(windows_gpu_tool(self.proc, self.proc, interop))

    def test_slow_interop_keeps_one_finite_request_until_normal_exit(self):
        executable = self.proc/'nvidia-smi.exe'
        executable.write_text('#!/bin/sh\necho started >> calls\n'
                              'while [ ! -f resume ]; do sleep .02; done\n'
                              'echo returned >> calls\nprintf "0, 29\\n"\n')
        executable.chmod(0o700)
        tool = (str(executable), dict(cwd=str(self.proc), env=dict(os.environ, WSL_INTEROP='mock')))
        calls = self.proc/'calls'
        try:
            with self.assertRaises(subprocess.TimeoutExpired):
                read_gpu_csv(tool, 'index', .2)
            with self.assertRaises(BlockingIOError):
                read_gpu_csv(tool, 'index', .2)
            self.assertEqual(calls.read_text().splitlines(), ['started'])
        finally:
            (self.proc/'resume').touch()
        deadline = time.monotonic() + 2
        while time.monotonic() < deadline and 'returned' not in calls.read_text():
            time.sleep(.02)
        self.assertEqual(calls.read_text().splitlines(), ['started','returned'])
        self.assertEqual(read_gpu_csv(tool,'index,utilization.gpu').strip(), '0, 29')
        self.assertEqual(calls.read_text().splitlines(), ['started','returned'] * 2)

    def test_missing_host_tool_releases_guard(self):
        tool = (str(self.proc/'nvidia-smi.exe'),
                dict(cwd=str(self.proc), env=dict(os.environ, WSL_INTEROP='mock')))
        with self.assertRaisesRegex(OSError, 'Windows GPU query failed'):
            read_gpu_csv(tool, 'index', 1)
        with self.assertRaisesRegex(OSError, 'Windows GPU query failed'):
            read_gpu_csv(tool, 'index', 1)

    @patch('gpu_health.subprocess.Popen')
    def test_no_indefinite_wait_after_timeout(self, start):
        p = start.return_value
        p.communicate.side_effect = subprocess.TimeoutExpired('test', 6)
        p.wait.side_effect = subprocess.TimeoutExpired('test', .2)
        with self.assertRaises(subprocess.TimeoutExpired):
            read_gpu_csv(('tool', {}), 'index')
        p.kill.assert_called_once()
        p.wait.assert_called_once_with(timeout=.2)
