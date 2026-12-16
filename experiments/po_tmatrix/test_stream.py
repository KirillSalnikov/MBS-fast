"""Disk, restart and numerical checks for streamed sector passes."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import packet_basis as packets
import ring_packets
import stream_matrix as stream
import torch
from band_mean import (
    AngleRollMean,
    StreamBasis,
    angular_mean_bands,
    device_tiles,
    rotate,
    rotations,
)
from bands import Tile, build, layout, matrix_info
from gpu_project import output_transform
from project import modes
from rings import acquire, ring_ranks, sectors


class DiskTest(unittest.TestCase):
    def test_planner(self):
        for passes in range(1, 9):
            groups = list(stream.groups(passes))
            self.assertEqual(len(groups), passes)
            self.assertEqual([key for group in groups for key in group], stream.KEYS)
        for lo, li, cutoff in [(5, 5, 3), (14, 18, 12), (43, 61, 43)]:
            om = modes(lo)
            conf = {"lout": lo, "max_m": cutoff}
            ranks = ring_ranks(conf)
            files, rows = stream.dimensions(conf, li)
            exact = layout(om, modes(li), ranks)
            for key, _, both, _, _ in sectors(om, ranks, grouped=True, paired=True):
                self.assertEqual(len(both), rows[key])
                self.assertEqual(files[key][0], exact[key][0])
                for a, b in zip(files[key][1], exact[key][1], strict=True):
                    self.assertEqual(a[:2], b[:2])
        args = stream.parser().parse_args(["unused", "--ka", "600"])
        opts, params = stream.settings(args)
        self.assertEqual(params["lin"], 1224)
        self.assertEqual(stream.choose_passes(opts, 1224, 24, 299), 8)
        self.assertEqual(stream.choose_passes(opts, 1224, 24, 900), 1)
        one = stream.estimate(opts, 1224, 1, 24, 0.36, 0.12)
        six = stream.estimate(opts, 1224, 6, 24, 0.36, 0.12)
        self.assertEqual(one["matrix_gib"], six["matrix_gib"])
        self.assertLess(six["peak_with_reserve_gib"], 0.5 * one["peak_with_reserve_gib"])

    def test_mapped_and_hybrid_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = np.array([[8, -5], [500, -140], [0, -89], [10, 21], [50123, -10000]], np.int32)
            parts = [(0, 2, []), (2, 5, [])]
            for budget, expected in [(None, 5), (0, 0), (6 / stream.GIB, 2)]:
                split = packets.ram_prefix(5, parts, budget)
                self.assertEqual(split, expected)
                sector = packets.ByteSector(5, scratch=root, prefix=split)
                self.assertEqual(sector.scratch_bytes, 2 * (5 - split))
                for q, (a, b, _) in enumerate(parts):
                    sector.put(q, a, data[a:b])
                    actual, size = sector.pack(q, a, b)
                    oracle, length = packets.encode_levels(data[a:b].copy().ravel())
                    self.assertEqual(size, length)
                    np.testing.assert_array_equal(actual, oracle)
            with self.assertRaises(OSError):
                packets.ByteSector(5, scratch=root, reserve=1 << 60)
            self.assertFalse(list(root.iterdir()))

    def test_damage_keeps_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cache = root / "rings"
            cache.mkdir()
            key = (1, 0)
            ring = ring_packets.path(cache, 0, key)
            ring.write_bytes(b"untouched")
            c = packets.initialize(root, {}, 4, 0.001)
            src = packets.ByteSector(4)
            src.put(0, 0, np.zeros((4, 2), np.int8))
            pieces = [(0, 4, [])]
            packets.write_sector(root, key, c, src, pieces, levels=True)
            file = root / "s1p0.pkt"
            good = file.read_bytes()
            file.write_bytes(bytes([good[0] ^ 1]) + good[1:])
            with self.assertRaisesRegex(ValueError, "checksum"):
                stream.retire(root, key, c, pieces, 1)
            self.assertEqual(ring.read_bytes(), b"untouched")
            file.write_bytes(good)
            stream.retire(root, key, c, pieces, 1)
            self.assertFalse(ring.exists())


@unittest.skipUnless(torch.cuda.is_available(), "CUDA required")
class StreamTest(unittest.TestCase):
    def test_streamed_transform(self):
        torch.manual_seed(42)
        for lo in (10, 96):
            om = modes(lo)
            limit = lo - 2
            rank = ring_ranks({"lout": lo, "max_m": limit})
            rows = {k: b for k, _, b, _, _ in sectors(om, rank, grouped=True, paired=True)}
            reference = np.flatnonzero(abs(om[1]) <= limit)
            opt = {"packet_width": 4, "max_m": limit}
            grid, full = output_transform(lo, lo + 4, **opt)
            field = torch.randn((3, len(grid), 2, 2), dtype=torch.complex64, device="cuda")
            expected = full(field)
            for key in [(0, 0), (1, 1), (2, 0), (3, 1)]:
                _, partial = output_transform(lo, lo + 4, **opt, rows=rows[key])
                ids = np.searchsorted(reference, rows[key])
                torch.testing.assert_close(partial(field), expected[ids], atol=2e-6, rtol=2e-6)

    def test_streamed_bases(self):
        torch.manual_seed(3)
        lo = 37
        om = modes(lo)
        for budget in (0, 5):
            store = StreamBasis(budget)
            for n in (5, 3):
                t = np.linspace(0.2, 2.8, n)
                ops, roll = store.prepare(om, t)
                ref = AngleRollMean(om)
                original = rotations(lo, t)
                for _ in range(2):
                    a = torch.randn((om.shape[1], n, 2), device="cuda", dtype=torch.complex64)
                    b = a.clone()
                    rotate(a, ops)
                    rotate(b, original)
                    torch.testing.assert_close(a, b, atol=3e-6, rtol=3e-6)
                    ref.add(b)
                    roll.add(a)
                self.assertLess(
                    np.max(abs(ref.finish() - roll.finish()) / ref.finish()[:, :1]), 3e-6
                )
                self.assertLessEqual(store.budget.device, budget << 20)
        data = np.arange(30, dtype=np.complex64)
        tiles = [Tile(0, 0, False, 4 + a, n, 2) for a, n in [(0, 2), (4, 6), (16, 5), (26, 2)]]
        for chunk in (1, 14, 30):
            decoded = np.concatenate(
                [z.cpu().numpy().ravel() for _, z in device_tiles(data, 4, tiles, chunk)]
            )
            np.testing.assert_array_equal(decoded, data)

    @unittest.skipUnless(Path(__file__).with_name("po_cuda").exists(), "requires GPU worker")
    def test_restart_and_identity(self):
        args = stream.parser().parse_args(
            [
                "unused",
                "--ka",
                "5",
                "--lout",
                "13",
                "--lin",
                "16",
                "--nt",
                "22",
                "--nphi",
                "48",
                "--nout",
                "16",
                "--max-m",
                "10",
                "--batch",
                "4",
                "--panel",
                "9",
                "--depth",
                "4",
                "--width",
                "4",
                "--reserve-gib",
                "0",
            ]
        )
        opts, params = stream.settings(args)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix = root / "stream"
            cache = root / "baseline"
            baseline = root / "original"
            acquire(cache, **opts)
            build(cache, baseline, **params)
            a, _ = angular_mean_bands(baseline, angle_roll=True)
            old, _, _, _ = matrix_info(baseline)
            flags = {"passes": 3, "sector_ram_gib": 0, "block": 6, "resident_mib": 0}
            self.assertFalse(stream.run(matrix, opts, params, ring_limit=2, **flags))
            with self.assertRaises(ValueError):
                stream.run(matrix, dict(opts, depth=5), params, **flags)
            with (
                patch.object(stream, "retire", side_effect=InterruptedError),
                self.assertRaises(InterruptedError),
            ):
                stream.run(matrix, opts, params, **flags)
            self.assertFalse(stream.run(matrix, opts, params, stop_after=1, **flags))
            self.assertFalse(stream.run(matrix, opts, params, mean_limit=1, **flags))
            with patch.object(stream, "acquire", side_effect=AssertionError):
                self.assertTrue(stream.run(matrix, opts, params, **flags))
            self.assertFalse(list((matrix / "rings").glob("*.dct")))
            new, _, _, _ = matrix_info(matrix)
            self.assertEqual(old["packet_sectors"], new["packet_sectors"])
            self.assertEqual(len(json.loads((matrix / "mean.json").read_text())["blocks"]), 3)
            b = np.loadtxt(matrix / "mueller.csv", delimiter=",", skiprows=1)[:, 1:]
            self.assertLess(np.max(abs(a - b) / a[:, :1]), 3e-6)
