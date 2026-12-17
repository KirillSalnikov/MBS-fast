import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from windows_engine import _engine_sample, _engine_interval, _stalled_host_query, windows_engine_reading


def example():
    # Two contexts share engine 3, while engine 0 executes concurrently.
    # Busiest engine is 60%, not 60+55 or max(25,35,55).
    data = ['MEM luid_0x0_0x1_phys_0 209715200', 'MEM luid_0x0_0x2_phys_0 0']
    for i in range(4):
        data.append('S ' + str(100000+i*2000))
        for name, value in [('0_engtype_Video Codec 0', 55), ('3_engtype_3D', 25), ('3_engtype_3D#1',35)]:
            data.append('C pid_7_luid_0x0_0x1_phys_0_eng_{} {} {}'.format(
                name, 1200000000000000+20000000*i, i*200000*value))
        data.append('C pid_7_luid_0x0_0x2_phys_0_eng_1_engtype_Video {} {}'.format(
            1200000000000000+20000000*i, i*20000000))
    return '\n'.join(data+['END',''])


class EngineCounters(unittest.TestCase):
    def test_select_dedicated_card_and_busiest_engine(self):
        self.assertEqual(_engine_sample(example(), 123),
                         dict(util=60, valid=3, total=3, used=200, time=106))

    def test_reject_stale_future_ambiguous_or_incomplete_readings(self):
        self.assertIsNone(_engine_sample(example(), 360))
        self.assertIsNone(_engine_sample(example(), 80))
        for raw in [example().replace('209715200', '30'), example()[:-5], '\nEND\n',
                    example().replace('S 104000', 'S 140000'),example().replace('pid_7','unknown'),
                    example().replace('3D#1', '3D')]:
            self.assertIsNone(_engine_sample(raw, 108))

    def test_invalid_intervals_and_context_turnover(self):
        k, k2 = (0,'x'), (0,'y')
        dt = 20000000
        start = {k:(0,1)}
        for end in [{}, {k:(dt,0)}, {k:(dt,2*dt)}, {k:(dt,100), k2:(dt,1)}, {k:(1,1)}]:
            self.assertIsNone(_engine_interval(start, end))
        self.assertIsNone(_engine_interval({k:(0,0), k2:(0,0)}, {k:(dt,dt), k2:(dt,1000)}))
        self.assertEqual(_engine_interval({k:(0,2**64-200)}, {k:(dt,2**64-100)}), 10000/dt)
        self.assertEqual(_engine_interval(start, {k:(dt,1), k2:(dt,0)}), 0)
        data = _engine_sample(example().replace('15000000','40000000'), 120)
        self.assertEqual(data['valid'], 2)
        self.assertEqual(data['time'], 104)

    def test_pending_host_call_must_be_old(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root/'uptime').write_text('140.0 0.0')
            name = root/'13'/'stat'
            name.parent.mkdir()
            for exe, age, answer in [('nvidia-smi', 100, False), ('nvidia-smi.exe', 85, False),
                                     ('nvidia-smi.exe', 91, True)]:
                name.write_text('13 ('+exe+') S '+'0 '*18+str(os.sysconf('SC_CLK_TCK')*(140-age)))
                self.assertEqual(_stalled_host_query(root), answer)

    @patch('windows_engine._stalled_host_query', return_value=True)
    @patch('windows_engine.subprocess.Popen')
    def test_one_attempt_in_cooldown_or_unsafe_folder(self, popen, pending):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            tool = ('nvidia-smi.exe', dict(env=dict(WSL_INTEROP='mock'), cwd=d))
            folder = root/('mbs-gpu-view-'+str(os.getuid()))
            folder.symlink_to(root, target_is_directory=True)
            self.assertIsNone(windows_engine_reading(tool, root, root))
            popen.assert_not_called()
            folder.unlink()
            self.assertIsNone(windows_engine_reading(None, root, root))
            folder.mkdir(mode=0o700)
            source = folder/'sample'
            source.write_text(example())
            with patch('windows_engine.time.time',return_value=120):
                self.assertEqual(windows_engine_reading(tool, root, root)['util'], 60)
                self.assertEqual(windows_engine_reading(tool, root, root)['util'], 60)
                popen.assert_called_once()
            self.assertTrue(popen.call_args.kwargs['start_new_session'])
            self.assertEqual(len(popen.call_args.kwargs['pass_fds']), 1)
            popen.return_value.kill.assert_not_called()
