"""Public hybrid-field controls, checkpoint identity, and CUDA Jones amplitudes."""

from contextlib import redirect_stderr
from io import StringIO
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.special import roots_legendre

import cli
import stream_matrix as stream
from compare_t import relative_error, squares
from fields import detectors
from gpu_project import CudaSource
from optics import Shape
from project import incident
from ray_model import resolve

HOLLOW = "--particle 10 1 0.7 48.81407483429036"


def options(args="", *, size=40, backend="cuda"):
    parser = cli.parser(backend)
    a = parser.parse_args(["--output", "unused", "--ka", str(size), *args.split()])
    return resolve(a, cli.shape_from_args(a))


def stream_args(path, args="", *, size=200):
    return stream.parser().parse_args([str(path), "--ka", str(size), *args.split()])


class RayOptions(unittest.TestCase):
    def test_default_and_manual_budget(self):
        for size, fraction in ((20, 0.995), (40, 0.998), (80, 0.999), (200, 0.999)):
            for arg, profile in (("", "sinc"), (HOLLOW, "gaussian")):
                expected = dict(ray_model="hybrid", po_power=fraction, packet_profile=profile)
                self.assertEqual(options(arg, size=size), expected)
                a = stream_args("unused", arg, size=size)
                opts = stream.settings(a)[0]
                self.assertEqual({k: opts[k] for k in expected}, expected)
                self.assertEqual(opts["depth"], 8 if arg else 34)
        for size, fraction in ((20.01, 0.998), (40.01, 0.999)):
            self.assertEqual(options(HOLLOW, size=size)["po_power"], fraction)
        self.assertEqual(options("--po-percent 99.95"), options("--po-power .9995"))
        self.assertEqual(options("--po-percent 99.9"), options("--po-power .999"))
        self.assertEqual(options("--po-percent 0")["po_power"], 0.0)
        self.assertEqual(options("--po-percent 100"), {})
        self.assertEqual(options("--ray-model po"), {})
        self.assertEqual(options("--ray-model go-packet"), {"ray_model": "go-packet"})
        self.assertEqual(options("--packet-profile gaussian")["packet_profile"], "gaussian")
        self.assertEqual(options("--ray-model hybrid --ri 1.4 0")["po_power"], 0.999)
        self.assertEqual(options("--particle 1 10 7"), options())

    def test_stream_batch_and_fair_grid(self):
        for size in (20, 40, 100, 200):
            auto = stream.settings(stream_args("unused", HOLLOW, size=size))
            full = stream.settings(stream_args("unused", HOLLOW + " --ray-model po", size=size))
            opts, params = auto
            clean = {
                k: v
                for k, v in opts.items()
                if k not in ("ray_model", "po_power", "packet_profile")
            }
            self.assertEqual(full, (clean, params))
            self.assertLessEqual(opts["batch"], min(64, opts["nphi"] // 12))
            self.assertLessEqual(opts["batch"] * 64 * opts["nout"] ** 2, 512 << 20)
        self.assertEqual(stream.settings(stream_args("unused", "--batch 7"))[0]["batch"], 7)
        self.assertEqual(stream.settings(stream_args("unused", size=400))[0]["batch"], 6)

    def test_auto_fallback(self):
        self.assertEqual(options(backend="cpu"), {})
        for size in (19.9, 201):
            self.assertEqual(options(size=size), {})
        for args in (
            "--particle 2 1 1",
            "--particle 1 2 1",
            "--ri 1.31 0",
            "--ri 1.3116 .001",
            "--diffraction surface-strict",
            "--diffraction surface-paired",
            "--symmetry none",
            "--depth 6",
            "--outgoing-eps 1e-5",
            "--hybrid .01",
            HOLLOW + " --depth 12",
            "--particle 10 1 .7 35",
            "--beam-importance 0.01",
        ):
            with self.subTest(args=args):
                self.assertEqual(options(args), {})

    def test_invalid_requests(self):
        for args in (
            "--po-power .98 --po-percent 99",
            "--po-power nan",
            "--po-power 1.1",
            "--po-percent -1",
            "--po-percent inf",
            "--po-percent nan",
            "--po-percent 101",
        ):
            with self.subTest(args=args), redirect_stderr(StringIO()), self.assertRaises(
                SystemExit
            ):
                options(args)
        with self.assertRaises(ValueError):
            options("--ray-model hybrid", backend="cpu")
        for args in (
            "--ray-model po --po-power .8",
            "--ray-model go-packet --packet-profile sinc",
            "--ray-model hybrid --diffraction surface-paired",
            "--ri .9 0 --po-percent 99",
            "--po-power .9 --hybrid .01",
            "--po-power .9 --particle 2 1 1",
            "--po-power .9 --ri 1.3116 .01",
            "--po-percent 99 --outgoing-eps 1e-5",
        ):
            with self.subTest(args=args), self.assertRaises(ValueError):
                options(args)

    def test_legacy_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            marker = folder / "stream.json"

            def setup(flags):
                args = stream_args(folder, HOLLOW + " " + flags)
                return stream.settings(args)

            for flags in (
                "--ray-model po --depth 34 --batch 6",
                "--ray-model go-packet --po-power .98",
                "--po-percent 99.99 --packet-profile sinc",
            ):
                marker.unlink(missing_ok=True)
                opts, projection = setup(flags)
                if flags.startswith("--ray-model po"):
                    self.assertNotIn("ray_model", opts)
                    self.assertNotIn("po_power", opts)
                    self.assertNotIn("packet_profile", opts)
                marker.write_text(
                    json.dumps(dict(version=1, optics=opts, projection=projection, passes=2))
                )
                self.assertEqual(setup(""), (opts, projection))
                with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                    stream.main(
                        ["--output", tmp, "--ka", "200", *HOLLOW.split(), "--po-power", ".97"]
                    )
            self.assertEqual(setup("--po-power .9999 --packet-profile sinc"), (opts, projection))

    @patch("gpu_project.subprocess.Popen")
    def test_worker_options(self, launch):
        args = (200, 8, 227138, 57)
        CudaSource.launch(*args)
        legacy = launch.call_args.args[0]
        self.assertNotIn("--go-packet", legacy)
        for f in (0.0, 0.98, 1.0):
            for profile in ("sinc", "gaussian"):
                CudaSource.launch(*args, ray_model="hybrid", po_power=f, packet_profile=profile)
                cmd = launch.call_args.args[0]
                self.assertEqual(cmd[1:4], ["--po-power", str(f), "--moment-" + profile])
                self.assertEqual(cmd[4:], legacy[1:])
        for kw in (
            dict(strict=True),
            dict(paired=True),
            dict(shape=Shape(kappa=0.05)),
            dict(shape=Shape(particle=(2, 1, 0.7))),
            dict(index=0.8),
        ):
            with self.assertRaises(ValueError):
                CudaSource.launch(*args, ray_model="go-packet", **kw)


class MetricTests(unittest.TestCase):
    def test_complex_error_and_mirror_weight(self):
        from project import groups, modes

        self.assertEqual(tuple(squares(np.array([1j]), np.array([-1j]))), (1.0, 4.0))
        with tempfile.TemporaryDirectory() as tmp:
            paths = [Path(tmp) / s for s in ("reference", "trial")]
            ms = modes(3)
            for j, root in enumerate(paths):
                root.mkdir()
                (root / "matrix.json").write_text(json.dumps(dict(lin=3, lout=3, ka=1)))
                data = {"modes": ms}
                for s, h, ids in groups(ms):
                    if s > 3:
                        continue
                    a = np.zeros((len(ids), len(ids)), np.complex64)
                    if s in (0, 1) and not h:
                        a[0, 0] = 1j if s == 0 or not j else -1j
                    data[f"s{s}p{h}"] = a
                np.savez(root / "T.npz", **data)
            self.assertAlmostEqual(relative_error(*paths), np.sqrt(8.0 / 3.0))
            # A different trace threshold is legitimate for comparisons.
            # A different refractive index or shape is not.
            for j, root in enumerate(paths):
                (root / "matrix.json").unlink()
                particle = dict(particle=[10, 1, .7, 48.814])
                if j:
                    particle["trace_jones"] = 1e-7
                metadata = dict(backend="cpu", lin=3, lout=3, ka=1, shape=particle)
                (root / "run.json").write_text(json.dumps(metadata))
            self.assertAlmostEqual(relative_error(*paths), np.sqrt(8.0 / 3.0))
            metadata["shape"]["kappa"] = .1
            (paths[1] / "run.json").write_text(json.dumps(metadata))
            with self.assertRaisesRegex(ValueError, "different particles"):
                relative_error(*paths)
            (paths[0] / "matrix.json").write_text(json.dumps(dict(lin=3, lout=3, ka=1)))
            (paths[1] / "matrix.json").write_text(json.dumps(dict(lin=3, lout=3, ka=2)))
            with self.assertRaisesRegex(ValueError, "ka"):
                relative_error(*paths)


@unittest.skipUnless(Path(__file__).with_name("po_cuda").is_file(), "build tmatrix-gpu")
class CudaPackets(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import torch

        if not torch.cuda.is_available():
            raise unittest.SkipTest("requires CUDA")

    def test_deep_trace_stream(self):
        grid = ("--lin 12 --lout 10 --nt 16 --nphi 36 --nout 12 --max-m 8 --batch 3 "
                "--panel 7 --depth 12 --width 4 --reserve-gib 0 --beam-importance 0 "
                "--ray-model po " + HOLLOW)

        def build(folder, threshold, **limits):
            args = stream_args(folder, grid + " --trace-cutoff-jones " + threshold, size=10)
            return stream.run(folder, *stream.settings(args), passes=1, sector_ram_gib=0,
                              build_only=True, **limits)

        with tempfile.TemporaryDirectory() as tmp:
            ref, trial = Path(tmp) / "uncut", Path(tmp) / "threshold"
            self.assertTrue(build(ref, "0"))
            self.assertFalse(build(trial, "1e-7", ring_limit=1))
            with self.assertRaisesRegex(ValueError, "incompatible"):
                build(trial, "1e-6")
            self.assertTrue(build(trial, "1e-7"))
            header = json.loads((trial / "matrix.json").read_text())
            self.assertEqual(header["shape"]["trace_jones"], 1e-7)
            self.assertLess(relative_error(ref, trial), .01)

    def test_stream_restart_and_operator_metric(self):
        from bands import apply_matrix

        grid = (
            "--lin 12 --lout 10 --nt 16 --nphi 36 --nout 12 --max-m 8 --batch 3 "
            "--panel 7 --depth 8 --width 4 --reserve-gib 0"
        )
        with tempfile.TemporaryDirectory() as tmp:
            ref, trial = Path(tmp) / "po", Path(tmp) / "hybrid"
            flags = dict(passes=1, sector_ram_gib=0, build_only=True)

            def build(path, law="", **limits):
                args = stream_args(path, grid + " " + law, size=20)
                return stream.run(path, *stream.settings(args), **flags, **limits)

            self.assertTrue(build(ref, "--ray-model po"))
            self.assertFalse(build(trial, "--po-percent 98", ring_limit=1))
            with self.assertRaisesRegex(ValueError, "incompatible"):
                build(trial, "--po-percent 99")
            self.assertTrue(build(trial))
            cfg = json.loads((trial / "matrix.json").read_text())
            self.assertEqual(cfg["po_power"], 0.98)
            self.assertEqual(cfg["packet_profile"], "sinc")
            cols = np.eye(2 * 12 * 14, dtype=np.complex128)
            a, b = [apply_matrix(folder, cols, direct_packets=False) for folder in (ref, trial)]
            expected = np.linalg.norm(b - a) / np.linalg.norm(a)
            self.assertGreater(expected, 1.0e-5)
            self.assertAlmostEqual(relative_error(ref, trial), expected, places=6)

    def test_packets_and_exact_endpoint(self):
        # Both dimensions exercise partial final CUDA blocks and the IPC
        # handoff between batches of different sizes.
        t, w = roots_legendre(23)
        grid = detectors(np.arccos(t)[:, None], np.arange(46) * np.pi / 23)
        inc, _ = incident(8, 36)

        def sample(shape, ipc=True, **kwargs):
            with CudaSource(40, 8, grid, 5, shape=shape, ipc=ipc, **kwargs) as worker:
                z = list(worker.samples([inc[:5], inc[5:10], inc[10:]]))
                return np.concatenate([a.cpu().numpy() if ipc else a for a in z])

        for shape, profile in (
            (Shape(), "sinc"),
            (Shape((10, 1, 0.7, 48.81407483429036)), "gaussian"),
        ):
            base = sample(shape)
            law = dict(ray_model="hybrid", packet_profile=profile)
            np.testing.assert_array_equal(sample(shape, po_power=1.0, **law), base)
            hybrid = sample(shape, po_power=0.999, **law)
            np.testing.assert_array_equal(hybrid, sample(shape, ipc=False, po_power=0.999, **law))
            weight = np.sqrt(w.repeat(46))[None, :, None, None]
            error = np.linalg.norm(weight * (hybrid - base)) / np.linalg.norm(weight * base)
            self.assertGreater(error, 1e-5)
            self.assertLess(error, 0.03)
            self.assertFalse(np.any(sample(shape, index=1.0, po_power=0.0, **law)))


if __name__ == "__main__":
    unittest.main()
