"""Tests for parity-preserving Fourier packets and both reconstruction paths."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
import packet_basis as packets
import torch
from bands import Tile, apply_matrix, build, matrix_info
from pack_packets import pack


class PacketTests(unittest.TestCase):
    def test_projection_basis(self):
        from bands import input_packets, panel_levels

        # Fixed m, increasing l. Pick each horizontal parity, including a tail.
        rng = np.random.default_rng(42)
        L = 21
        a = (rng.normal(size=(2 * L, 7)) + 1j * rng.normal(size=(2 * L, 7))).astype("c8")
        b = (rng.normal(size=(7, 31)) + 1j * rng.normal(size=(7, 31))).astype("c8")
        direct = a.copy()
        packets.project_rows(direct, 8)
        inp = input_packets(torch.from_numpy(b.copy()), 4).numpy()
        for h in (0, 1):
            ids = 2 * np.arange(L) + (np.arange(L) + h) % 2
            expected = a[ids] @ b
            packets.transform(expected.ravel(), [Tile(1, 1, False, 0, L, 31)], 0, 4, output_width=8)
            np.testing.assert_allclose(direct[ids] @ inp, expected, atol=6e-6)
        levels, buf = panel_levels(torch.tensor([[-32768 + 1j]]), 1, np.ones((3, 2), np.int16))
        self.assertEqual(buf.dtype, np.int32)
        self.assertEqual(levels.dtype, np.int32)
        self.assertEqual(-levels[0, 0, 0], 32768)
        with self.assertRaises(ValueError):
            panel_levels(torch.tensor([[1j]]), 1e-12, buf)

    @unittest.skipUnless(torch.cuda.is_available(), "requires GPU worker")
    def test_direct(self):
        from band_mean import angular_mean_bands
        from rings import acquire

        if not Path(__file__).with_name("po_cuda").exists():
            self.skipTest("requires po_cuda")
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            common = (5, 4, 13, 16, 22, 48, 4, "fp32")
            cache, src = root / "rings", root / "dense"
            acquire(cache, *common)
            build(cache, src, 16, panel=9)
            _, om, im, _ = matrix_info(src)
            x = np.eye(im.shape[1], dtype=np.complex64)
            a = apply_matrix(src, x)
            for m in (13, 8):
                r, d = root / f"cache{m}", root / f"T{m}"
                acquire(r, *common, packet_output_width=4, max_m=m, full_azimuth=True)
                options = {
                    "packet_step": 1.0e-6,
                    "packet_width": 4,
                    "packet_output_width": 4,
                    "panel": 9,
                }
                with self.assertRaises(ValueError):
                    build(r, d, 16, **options)
                with self.assertRaises(ValueError):
                    build(cache, d, 16, **options, direct_packets=True)
                options["direct_packets"] = True
                build(r, d, 16, **options, stop_after=2)
                build(r, d, 16, **options)
                ref = a.copy()
                ref[abs(om[1]) > m] = 0
                b = apply_matrix(d, x)
                self.assertLess(np.linalg.norm(b - ref) / np.linalg.norm(ref), 1e-4)
                self.assertFalse(b[abs(om[1]) > m].any())
                # Single real columns and many incident polarizations use both
                # signs of q. The direct path must leave input arrays intact.
                vec = np.arange(len(x), dtype=np.float32)
                saved = vec.copy()
                direct = apply_matrix(d, vec)
                restored = apply_matrix(d, vec, direct_packets=False)
                np.testing.assert_array_equal(vec, saved)
                self.assertLess(np.linalg.norm(direct - restored) / np.linalg.norm(restored), 2e-6)
                mean, _ = angular_mean_bands(d)
                check, _ = angular_mean_bands(d, direct_packets=False)
                self.assertLess(np.max(abs(mean - check) / check[:, :1]), 2e-5)
                if m == 13:
                    check, _ = angular_mean_bands(src)
                    self.assertLess(np.max(abs(mean - check) / check[:, :1]), 1e-4)

    def test_isometry(self):
        # Non-square matrix, incomplete last packets on both axes.
        t = Tile(1, -5, False, 11, 39, 77)
        rng = np.random.default_rng(42)
        orig = (rng.normal(size=(t.n, t.k)) + 1j * rng.normal(size=(t.n, t.k))).astype(np.complex64)
        a = orig.copy()
        packets.transform(a.ravel(), [t], t.offset, 16, output_width=8)
        self.assertAlmostEqual(float(np.linalg.norm(a) / np.linalg.norm(orig)), 1.0, places=6)
        np.testing.assert_array_equal(a[32:, 64:], orig[32:, 64:])
        self.assertGreater(float(np.linalg.norm(a - orig)), 1)
        packets.transform(a.ravel(), [t], t.offset, 16, inverse=True, output_width=8)
        np.testing.assert_allclose(a, orig, atol=2.0e-6)
        a[:] = 0
        a[::2, 1::2] = 1.0
        packets.transform(a.ravel(), [t], t.offset, 16, output_width=8)
        self.assertFalse(a[1::2, :].any())
        self.assertFalse(a[:, ::2].any())

    def test_quantization(self):
        x = np.array([0, 1.27 - 1.28j, -1.27 + 1.26j, -255 + 1023j, 0.127 - 1.235j], np.complex64)
        step = 0.01
        raw, n = packets.encode(x, step)
        y = packets.decode(raw, n, len(x), step)
        np.testing.assert_allclose(y, x, atol=0.0072)
        with self.assertRaises(ValueError):
            packets.decode(raw, n + 1, len(x), step)

    @unittest.skipUnless(torch.cuda.is_available(), "requires GPU worker")
    def test_operator(self):
        from band_mean import angular_mean_bands
        from rings import acquire

        if not Path(__file__).with_name("po_cuda").exists():
            self.skipTest("requires po_cuda")
        prev = torch.backends.cuda.matmul.allow_tf32
        self.addCleanup(setattr, torch.backends.cuda.matmul, "allow_tf32", prev)
        torch.backends.cuda.matmul.allow_tf32 = False
        for face in [None, 1.0e-4]:
            with self.subTest(face_tol=face), tempfile.TemporaryDirectory() as temp:
                root = Path(temp)
                cache = root / "rings"
                acquire(cache, 5, 4, 13, 16, 22, 48, 4, "fp32", face_tol=face)
                src, via, d = [root / t for t in ("src", "via", "direct")]
                build(cache, src, 16, panel=13)
                w = 4 if face is None else 1
                step = 1.0e-6
                opts = {
                    "packet_step": step,
                    "packet_width": 4,
                    "packet_output_width": w,
                    "panel": 13,
                }
                build(cache, d, 16, stop_after=2, **opts)
                with self.assertRaises(ValueError):
                    matrix_info(d)
                build(cache, d, 16, **opts)
                pack(src, via, 4, step, w)
                self.assertFalse(list(d.glob("*.c64")))
                self.assertEqual(len(list(d.glob("*.pkt"))), 8)
                for f in d.glob("*.pkt"):
                    self.assertEqual(f.read_bytes(), (via / f.name).read_bytes())
                cfg, _, im, _ = matrix_info(d)
                self.assertEqual(cfg["T_bytes"], sum(p.stat().st_size for p in d.glob("*.pkt")))
                x = np.eye(im.shape[1], dtype=np.complex64)
                a = apply_matrix(src, x)
                b = apply_matrix(d, x)
                self.assertLess(np.linalg.norm(b - a) / np.linalg.norm(a), 1.0e-4)
                for li in (13, 16):
                    ref, _ = angular_mean_bands(src, li)
                    mean, _ = angular_mean_bands(d, li)
                    self.assertLess(np.max(abs(mean - ref) / ref[:, :1]), 1.0e-4)
                p = d / "s0p0.pkt"
                data = bytearray(p.read_bytes())
                data[1] ^= 8
                p.write_bytes(data)
                with self.assertRaisesRegex(ValueError, "checksum"):
                    apply_matrix(d, x[:, 0])


if __name__ == "__main__":
    unittest.main()
