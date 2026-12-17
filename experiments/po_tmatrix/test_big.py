"""Cosine cache, panel boundaries, finite SO(3) mean and restart checks."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import packet_basis
import ring_packets
import torch
from band_mean import AngleRollMean, RollMean, angular_mean_bands, blocked_mean
from bands import apply_matrix, build, matrix_info, mode_ids
from polar import meridian, sector_meridian
from project import modes
from rings import acquire, ring_ranks, sectors


class BigTest(unittest.TestCase):
    def test_selected_columns(self):
        t = np.r_[0, np.linspace(0.001, 3.14, 14), np.pi]
        for L in (3, 10, 63):
            ids = mode_ids(modes(L))
            exact = meridian(t, L).transpose(2, 1, 0)
            for s in range(4):
                for h in range(2):
                    cols = np.concatenate([ids[m, h] for m in range(-L, L + 1) if m % 6 == s])
                    np.testing.assert_array_equal(sector_meridian(t, L, s, h), exact[cols])

    def test_mirror_permutation(self):
        for limit in (3, 7, 19):
            ms = modes(19)
            ranks = ring_ranks({"lout": 19, "max_m": limit})
            old = sectors(ms, ranks, grouped=True)
            new = sectors(ms, ranks, grouped=True, paired=True)
            for (key, _, before, _, offset), (key2, ids, after, _, offset2) in zip(old, new):
                self.assertEqual((key, offset), (key2, offset2))
                np.testing.assert_array_equal(np.sort(before), np.sort(after))
                k = len(after) - len(ids)
                np.testing.assert_array_equal(after[: 2 * k : 2], ids[:k])
                np.testing.assert_array_equal(after[1 : 2 * k : 2], ids[:k] - 4 * ms[1, ids[:k]])
                np.testing.assert_array_equal(after[2 * k :], ids[k:])
                self.assertFalse(ms[1, ids[k:]].any())

    def test_wide_levels(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            c = packet_basis.initialize(root, {}, 4, 1.0e-5, 4)
            x = np.array([[[-32768, 32768], [17, 28]], [[410000, 0], [0, -3]]], dtype=np.int32)
            buf = packet_basis.ByteSector(7)
            buf.put(1, 5, x[1:])
            buf.put(0, 0, np.zeros((3, 2), np.int16))
            buf.put(1, 3, x[:1])
            pieces = [(0, 2, []), (2, 7, [])]
            packet_basis.write_sector(root, (0, 0), c, buf, pieces, levels=True)
            levels = np.zeros((7, 2), dtype=np.int32)
            levels[3:] = x.reshape(-1, 2)
            for q, (a, b, _) in enumerate(pieces):
                oracle, n = packet_basis.encode_levels(levels[a:b].copy().ravel())
                actual, stored = buf.pack(q, a, b)
                self.assertEqual(n, stored)
                np.testing.assert_array_equal(actual, oracle)
            z = packet_basis.read_band(root, (0, 0), c, 1, pieces[1], restore=False)
            np.testing.assert_allclose(z[1:].view("f4"), x.ravel() * 1e-5, rtol=2e-7)

    def test_ring(self):
        rng = np.random.default_rng(42)
        w = 17
        a = (rng.normal(size=(50, w, 2)) + 1j * rng.normal(size=(50, w, 2))).astype("c8")
        phase = np.exp(1j * np.arange(w) ** 2)
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            c = {"nphi": 12 * w, "ring_step": 1e-6, "ring_chunk": 11, "reserve_bytes": 0}
            key = (2, 1)
            ring_packets.write(root, 1, key, a.reshape(50, -1), c)
            reader = ring_packets.Reader(root, 1, key, 50, c)
            z = np.empty_like(a[5:39])
            reader.read(5, 39, z)
            for ph in [phase, phase.conj()]:
                np.testing.assert_allclose(
                    z.transpose(0, 2, 1) @ ring_packets.project(ph),
                    a[5:39].transpose(0, 2, 1) @ ph,
                    atol=8e-6,
                )
            f = ring_packets.path(root, 1, key)
            b = bytearray(f.read_bytes())
            b[0] ^= 1
            f.write_bytes(b)
            with self.assertRaisesRegex(ValueError, "checksum"):
                reader.read(5, 39, z)

    @unittest.skipUnless(torch.cuda.is_available(), "requires GPU")
    def test_reused_panel_buffer(self):
        from bands import paired_panels

        # A partial group of rings, a short paired panel and m=0 at the end.
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            key = (0, 0)
            n, pairs, width = 43, 39, 32
            c = {
                "nt": 258,
                "nphi": 12 * width,
                "ring_step": 1.0e-5,
                "ring_chunk": 32,
                "reserve_bytes": 0,
                "paired_rows": True,
            }
            rng = np.random.default_rng(26)
            for i in range(129):
                z = rng.normal(size=(n + pairs, 2 * width, 2)).astype("f4").view("c8")[..., 0]
                ring_packets.write(root, i, key, z, c)
            reader = ring_packets.PanelReader(root, key, n + pairs, c)
            original = reader.load(0, n + pairs)
            with self.assertRaisesRegex(ValueError, "destination"):
                reader.load(0, 1, out=original)
            blocks = list(paired_panels(reader, n, pairs, panel=16))
            for a, b, x, rev in blocks:
                if a < pairs:
                    ref = original[:, 2 * a : 2 * b]
                    np.testing.assert_array_equal(x.cpu().numpy(), ref[:, ::2])
                    np.testing.assert_array_equal(rev.cpu().numpy(), ref[:, 1::2])
                else:
                    np.testing.assert_array_equal(x.cpu().numpy(), original[:, pairs + a : pairs + b])
                    self.assertIs(x, rev)

    @unittest.skipUnless(torch.cuda.is_available(), "requires GPU")
    def test_roll(self):
        torch.manual_seed(2)
        for L in (5, 22):
            om = modes(L)
            a = RollMean(om)
            b = AngleRollMean(om, group=7)
            for n in (3, 15):
                f = torch.randn((len(om[0]), n, 2), dtype=torch.complex64, device="cuda")
                a.add(f)
                b.add(f)
            ref = a.finish()
            self.assertLess(np.max(abs(b.finish() - ref) / ref[:, :1]), 4e-6)

    @unittest.skipUnless(
        torch.cuda.is_available() and Path(__file__).with_name("po_cuda").exists(),
        "requires GPU worker",
    )
    def test_dct_operator(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            r, s = root / "cosine", root / "raw"
            common = (5, 4, 13, 16, 22, 48, 4, "fp32")
            opts = {"packet_output_width": 4, "max_m": 10}
            acquire(r, *common, **opts, ring_step=1.0e-6, ring_chunk=7, stop_after=3)
            acquire(r, *common, **opts, ring_step=1.0e-6, ring_chunk=7)
            self.assertTrue(json.loads((r / "rings.json").read_text())["paired_rows"])
            acquire(s, *common, **opts)
            params = {
                "packet_output_width": 4,
                "packet_width": 4,
                "packet_step": 1.0e-6,
                "direct_packets": True,
                "panel": 9,
            }
            x, y = root / "T", root / "check"
            build(r, x, 16, stop_after=1, **params)
            build(r, x, 16, **params)
            build(s, y, 16, **params)
            _, _, im, _ = matrix_info(x)
            eye = np.eye(im.shape[1], dtype=np.complex64)
            a, b = apply_matrix(x, eye), apply_matrix(y, eye)
            self.assertLess(np.linalg.norm(a - b) / np.linalg.norm(b), 1e-4)
            ref, _ = angular_mean_bands(y)
            self.assertIsNone(blocked_mean(x, block=6, stop_after=1)[0])
            result, stats = blocked_mean(x, block=6)
            self.assertEqual(len(stats["blocks"]), 3)
            self.assertLess(np.max(abs(result - ref) / ref[:, :1]), 1e-4)

            # An old ring cache lacks paired_rows. It must keep its old order
            # even if acquisition resumes with the new implementation.
            legacy = root / "legacy"
            legacy.mkdir()
            conf = json.loads((r / "rings.json").read_text())
            del conf["paired_rows"]
            (legacy / "rings.json").write_text(json.dumps(conf))
            acquire(legacy, *common, **opts, ring_step=1.0e-6, ring_chunk=7)
            build(legacy, root / "oldT", 16, **params)
            prev = apply_matrix(root / "oldT", eye)
            self.assertLess(np.linalg.norm(a - prev) / np.linalg.norm(prev), 1e-4)
