"""Small CUDA regression checks against the independent CPU path."""

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from fields import detectors, sample
from polar import meridian
from project import basis, incident, modes, project
from so3 import angular_mean

try:
    import torch
except ImportError:
    torch = None


class HarmonicsTest(unittest.TestCase):
    def test_poles_and_meridian(self):
        theta = np.array([0.0, 0.001, 0.3, 1.0, np.pi / 2, 2.3, np.pi])
        ref = basis(theta, 0, modes(80))
        np.testing.assert_allclose(meridian(theta, 80), ref, rtol=2e-6, atol=1e-7)


@unittest.skipUnless(torch is not None and torch.cuda.is_available(), "CUDA PyTorch required")
class CudaTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        for binary in ("po_cuda", "po_jones"):
            if not Path(__file__).with_name(binary).is_file():
                raise unittest.SkipTest(f"Build {binary} for CPU/GPU comparison")
        cls.tf32 = torch.backends.cuda.matmul.allow_tf32
        torch.backends.cuda.matmul.allow_tf32 = False

    @classmethod
    def tearDownClass(cls):
        torch.backends.cuda.matmul.allow_tf32 = cls.tf32

    def test_meridian_on_nondefault_stream(self):
        from gpu_project import _polar_kernel, gpu_meridian

        if _polar_kernel() is None:
            self.skipTest("build po_polar.so with po_cuda")
        # Cover both poles and an incomplete final warp for the azimuthal orders.
        theta = np.array([0, 1e-14, 1e-8, 0.26, 1.32, 2.85, np.pi - 1e-9, np.pi])
        expected = meridian(theta, 137)
        with torch.cuda.stream(torch.cuda.Stream()):
            actual = gpu_meridian(theta, 137).cpu().numpy()
        np.testing.assert_allclose(actual, expected, rtol=2e-6, atol=1e-7)
        with patch("gpu_project._polar_kernel", return_value=None):
            np.testing.assert_array_equal(gpu_meridian(theta, 137).cpu().numpy(), expected)

    def test_sector_archive(self):
        from run_cuda import write_matrix

        blocks = {
            (s, h): torch.randn((s + 1, 13), dtype=torch.complex64, device="cuda")
            for s in range(4)
            for h in range(2)
        }
        ms = modes(7)
        torch.cuda.synchronize()
        with tempfile.TemporaryDirectory() as root, patch("run_cuda.COPY_BYTES", 56):
            folder = Path(root)
            write_matrix(folder, ms, blocks, {})
            with np.load(folder / "T.npz", allow_pickle=False) as archive:
                self.assertEqual(len(archive.files), 9)
                np.testing.assert_array_equal(archive["modes"], ms)
                for (s, h), block in blocks.items():
                    np.testing.assert_array_equal(archive[f"s{s}p{h}"], block.cpu().numpy())
            with (
                patch("zipfile.ZipFile.open", side_effect=OSError("test write error")),
                self.assertRaises(OSError),
            ):
                write_matrix(folder, ms, blocks, {})
            self.assertFalse((folder / "T.npz.part").exists())
            with np.load(folder / "T.npz") as archive:
                self.assertEqual(len(archive.files), 9)

    def test_near_forward_apertures(self):
        from gpu_project import CudaSource

        # Exercise the moment limit and short edge phases across several decades.
        inc = incident(16, 48)[0][::5]
        theta = np.r_[0.0, np.geomspace(1e-9, 0.25, 30), np.pi]
        grid = detectors(theta[:, None], np.arange(19) * (2 * np.pi / 19))
        for ka in (0.001, 0.01, 10, 80):
            with self.subTest(ka=ka):
                ref = sample(ka, 8, inc, grid)
                with CudaSource(ka, 8, grid, len(inc), ipc=False) as src:
                    actual = src.sample(inc)
                self.assertLess(np.linalg.norm(actual - ref) / np.linalg.norm(ref), 2e-5)

    def test_jones_and_ipc(self):
        from gpu_project import CudaSource

        rng = np.random.default_rng(42)
        grid = detectors(np.arccos(rng.uniform(-1, 1, 256)), rng.uniform(0, 2 * np.pi, 256))
        inc, _ = incident(12, 24)
        for ka in (10, 40, 80):
            with self.subTest(ka=ka):
                ref = sample(ka, 8, inc, grid)
                with CudaSource(ka, 8, grid, 32, False) as src:
                    host = src.sample(inc)
                with CudaSource(ka, 8, grid, 32) as src:
                    ipc = src.sample(inc).cpu().numpy()
                np.testing.assert_array_equal(ipc, host)
                self.assertLess(np.linalg.norm(host - ref) / np.linalg.norm(ref), 2e-5)

    def test_streamed_batches(self):
        from gpu_project import CudaSource

        theta = np.array([0, 1e-8, 0.3, 1, np.pi / 2, np.pi - 1e-7, np.pi])
        grid = detectors(theta[:, None], np.arange(37) * (2 * np.pi / 37))
        inc = incident(16, 36)[0]
        inc[0] = (np.pi, 0.0)
        inc[1] = (np.pi / 2, 0.0)
        batches = [inc[:5], inc[5:7], inc[7:12], inc[12:13], inc[13:16]]
        for ipc in (True, False):
            with self.subTest(ipc=ipc), CudaSource(80, 8, grid, 5, ipc=ipc) as src:
                # Check that a later batch cannot overwrite an earlier IPC result.
                answers = list(src.samples(batches))
                self.assertEqual(len(answers), len(batches))
                self.assertEqual(list(src.samples([])), [])
                for batch, actual in zip(batches, answers):
                    expected = src.sample(batch)
                    if ipc:
                        actual, expected = actual.cpu().numpy(), expected.cpu().numpy()
                    np.testing.assert_array_equal(actual, expected)
                with self.assertRaises(ValueError):
                    list(src.samples([inc[:6]]))
        with CudaSource(80, 8, grid, 5) as src:
            stream = src.samples(batches)
            next(stream)
            stream.close()

    def test_compact_and_wide_apertures(self):
        from gpu_project import CudaSource

        theta = np.array([0, 1.0e-7, 0.3, 0.9, np.pi / 2, 2.9, np.pi - 1.0e-7, np.pi])
        grid = detectors(theta[:, None], np.arange(29) * (2 * np.pi / 29))
        inc = incident(16, 36)[0][::3]
        inc[0] = (np.pi, 0.0)
        inc[1] = (np.pi / 2, 0.0)
        with patch.dict(os.environ):
            os.environ.pop("PO_CUDA_WIDE", None)
            os.environ.pop("PO_CUDA_GLOBAL_BEAMS", None)
            os.environ.pop("PO_CUDA_GENERIC_PHASE", None)
            with CudaSource(20, 8, grid, len(inc), ipc=False) as src:
                compact = src.sample(inc)
            os.environ["PO_CUDA_GENERIC_PHASE"] = "1"
            with CudaSource(20, 8, grid, len(inc), ipc=False) as src:
                generic_phase = src.sample(inc)
            os.environ["PO_CUDA_GLOBAL_BEAMS"] = "1"
            with CudaSource(20, 8, grid, len(inc), ipc=False) as src:
                global_memory = src.sample(inc)
            os.environ["PO_CUDA_WIDE"] = "1"
            with CudaSource(20, 8, grid, len(inc), ipc=False) as src:
                wide = src.sample(inc)
        np.testing.assert_array_equal(compact, generic_phase)
        np.testing.assert_array_equal(compact, global_memory)
        np.testing.assert_array_equal(compact, wide)
        ref = sample(20, 8, inc, grid)
        self.assertLess(np.linalg.norm(compact - ref) / np.linalg.norm(ref), 2e-5)

    def test_large_phase_bounds(self):
        from gpu_project import CudaSource

        theta = np.linspace(0, np.pi, 137)
        grid = detectors(theta, 2 * theta)
        inc = incident(16, 36)[0][::9]
        with patch.dict(os.environ):
            os.environ.pop("PO_CUDA_GENERIC_PHASE", None)
            os.environ.pop("PO_CUDA_GLOBAL_BEAMS", None)
            os.environ.pop("PO_CUDA_WIDE", None)
            for ka in (760, 4096):
                with CudaSource(ka, 8, grid, len(inc), ipc=False) as src:
                    bounded = src.sample(inc)
                os.environ["PO_CUDA_GENERIC_PHASE"] = "1"
                with CudaSource(ka, 8, grid, len(inc), ipc=False) as src:
                    generic = src.sample(inc)
                os.environ.pop("PO_CUDA_GENERIC_PHASE")
                np.testing.assert_array_equal(bounded.view(np.uint32), generic.view(np.uint32))

    def test_deep_filtered_worker(self):
        from gpu_project import CudaSource

        rng = np.random.default_rng(77)
        grid = detectors(np.arccos(rng.uniform(-1, 1, 128)), rng.uniform(0, 2 * np.pi, 128))
        inc = incident(12, 24)[0][::2]
        ref = sample(400, 34, inc, grid, beam_importance=1.0e-8)
        with CudaSource(400, 34, grid, len(inc), beam_importance=1.0e-8) as src:
            actual = src.sample(inc).cpu().numpy()
        self.assertLess(np.linalg.norm(actual - ref) / np.linalg.norm(ref), 1e-3)

    def test_folded_projection(self):
        from gpu_project import output_transform
        from packet_basis import project_rows
        from scipy.special import roots_legendre

        # Cross the 96-order block boundary. Include both signs of m,
        # both polarizations and the incomplete packets at high |m|.
        rng = np.random.default_rng(108)
        L, nout, cap = 101, 106, 98
        om = modes(L)
        t, w = roots_legendre(nout)
        table = meridian(np.arccos(t), L).transpose(2, 0, 1)
        for packet, nphi in [(1, 209), (16, 200)]:
            _, project = output_transform(L, nout, azimuths=nphi, packet_width=packet, max_m=cap)
            field = rng.normal(size=(3, nout, nphi, 2, 2, 2)).astype("f4").view("c8")[..., 0]
            actual = project(torch.as_tensor(field, device="cuda")).cpu().numpy()
            fft = np.fft.fft(field, axis=2)
            test = np.empty((len(om[0]), 6), np.complex64)
            for m in range(-cap, cap + 1):
                ids = np.flatnonzero(om[1] == m)
                b = table[ids].conj().reshape(len(ids), -1)
                b *= np.repeat(w * (2 * np.pi / nphi), 2)
                project_rows(b, packet)
                test[ids] = b @ fft[:, :, m].transpose(1, 2, 0, 3).reshape(-1, 6)
            expected = test[abs(om[1]) <= cap]
            self.assertLess(np.linalg.norm(actual - expected) / np.linalg.norm(expected), 2e-6)

    def test_separated_rings_and_partial_batches(self):
        from gpu_mean import angular_mean_cuda
        from gpu_project import gpu_project

        # Five azimuths per ring, two rings per slab and seven incidences per batch.
        # Both slab boundaries and the reversed Gauss node order matter here.
        args = (7, 4, 13, 16, 60, 10, 7)
        rows = 2 * 7 * 9
        with patch("gpu_project.PROJECTION_BYTES", 2 * 16 * rows * 5):
            ms, blocks, stats = gpu_project(*args, batch=7)
        self.assertTrue(stats["separate_inputs"])
        with patch("gpu_project.PROJECTION_BYTES", 0):
            _, dense, stats = gpu_project(*args, batch=7)
        self.assertFalse(stats["separate_inputs"])
        for key, v in dense.items():
            diff = torch.linalg.vector_norm(v - blocks[key])
            self.assertLess(float(diff / torch.linalg.vector_norm(v)), 5e-6)
        expected = angular_mean(ms, {k: v.cpu().numpy() for k, v in dense.items()})
        for chunk in (11, 3):
            actual, stats = angular_mean_cuda(ms, blocks, chunk_size=chunk)
            self.assertEqual(stats["separate_inputs"], chunk >= 4)
            self.assertLess(np.max(abs(actual - expected) / expected[:, :1]), 3e-5)

    def test_rectangular_and_mean(self):
        from gpu_mean import angular_mean_cuda
        from gpu_project import gpu_project

        ms, blocks, _ = gpu_project(10, 8, 24, 36, 72, 24, 20)
        cms, ref, _ = project(10, 8, 24, 36, 72, 24, Lout=20)
        np.testing.assert_array_equal(ms, cms)
        self.assertEqual(blocks.keys(), ref.keys())
        err2 = sum(np.linalg.norm(ref[k] - v.cpu().numpy()) ** 2 for k, v in blocks.items())
        scale = sum(np.linalg.norm(v) ** 2 for v in ref.values())
        self.assertLess(np.sqrt(err2 / scale), 2e-5)
        mueller, _ = angular_mean_cuda(ms, blocks, 64)
        expected = angular_mean(cms, ref)
        self.assertLess(np.max(abs(mueller - expected) / expected[:, :1]), 3e-5)


if __name__ == "__main__":
    unittest.main()
