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
    blocked_mean,
    choose_block,
    device_tiles,
    rotate,
    rotations,
)
from bands import Tile, apply_matrix, build, layout, matrix_info
from gpu_project import output_transform
from optics import Shape, shape_from_args
from project import expand, modes
from rings import acquire, ring_ranks, sectors


class DiskTest(unittest.TestCase):
    def test_bounded_band_cache_and_checksum(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            key = (1, 0)
            n = 1 << 17
            data = packets.ByteSector(2 * n)
            pieces = [(0, n, [None]), (n, 2 * n, [None])]
            config = packets.initialize(root, {}, 4, 0.001)
            for i, (start, _, _) in enumerate(pieces):
                data.put(i, start, np.full((n, 2), i + 1, np.int8))
            packets.write_sector(root, key, config, data, pieces, levels=True)
            files = {key: (2 * n, pieces)}

            def sweep(cache):
                for q, read in packets.prefetch(
                    root, config, files, 1, restore=False, bounded=True, cache=cache
                ):
                    actual = read(key)
                    self.assertTrue(np.allclose(actual, (q + 1) * (1 + 1j) * 0.001))

            with patch.object(packets, "available_ram", return_value=1):
                cache = packets.BandCache(1, config["T_bytes"])
            self.assertTrue(cache.drop)
            sweep(cache)
            sweep(cache)
            self.assertEqual(cache.used, 1 << 20)
            self.assertEqual(cache.hits, 1)
            self.assertEqual(cache.read_bytes + cache.skipped_bytes, 2 * config["T_bytes"])
            file = root / "s1p0.pkt"
            payload = bytearray(file.read_bytes())
            payload[0] ^= 1
            file.write_bytes(payload)
            with self.assertRaisesRegex(ValueError, "checksum"):
                sweep(packets.BandCache(1, config["T_bytes"]))

    def test_planner_all_symmetries(self):
        counts = []
        for shape in (Shape(), Shape((2, 1.3, 1)), Shape((3, 1.3, 1))):
            sym = shape.symmetry
            c = dict(lout=8, max_m=8, optical_shape=shape.info())
            sizes, rows = stream.dimensions(c, 11)
            actual = layout(modes(8), modes(11), ring_ranks(c), sym)
            for k, (count, pieces) in actual.items():
                self.assertEqual(sizes[k][0], count)
                self.assertEqual([p[:2] for p in pieces], [p[:2] for p in sizes[k][1]])
            self.assertEqual(sum(rows.values()), 2 * 8 * 10)
            counts.append(sum(v[0] for v in sizes.values()))
        self.assertEqual(counts[1], 2 * counts[0])
        self.assertEqual(counts[2], 4 * 8 * 10 * 11 * 13)
        self.assertEqual(choose_block(180, 50, 232, 23 << 30, 50 << 30), 232)
        self.assertLess(choose_block(816, 610, 714, 23 << 30, 50 << 30), 714)
        self.assertEqual(choose_block(816, 610, 714, 1, 1), 1)

    def test_geometry_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "shape.dat"
            path.write_text("first")
            root = path.parent / "job"
            args = stream.parser().parse_args(
                [str(root), "--ka", "5", "--particle-file", str(path)]
            )
            with (
                patch.object(stream, "acquire"),
                patch.object(torch.cuda, "reset_peak_memory_stats"),
            ):
                self.assertFalse(
                    stream.run(root, *stream.settings(args), passes=1, sector_ram_gib=0)
                )
                path.write_text("other")
                with self.assertRaisesRegex(ValueError, "incompatible"):
                    stream.run(root, *stream.settings(args), passes=1, sector_ram_gib=0)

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
    def test_optical_stream(self):
        from gpu_mean import angular_mean_cuda
        from gpu_project import gpu_project

        flags = [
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
            "--batch",
            "4",
            "--depth",
            "4",
            "--max-m",
            "13",
            "--width",
            "4",
            "--panel",
            "9",
            "--reserve-gib",
            "0",
            "--beam-importance",
            "0",
            "--ri",
            "1.3116",
            ".025",
            "--wavelength-um",
            ".63",
            "--abs-points",
            "all",
        ]
        p = stream.parser()
        with self.assertRaises(ValueError):
            stream.settings(p.parse_args([*flags, "--cache-mib", "-1"]))
        args = p.parse_args([*flags, "--particle", "4", "1"])
        opts, params = stream.settings(args)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            kw = {"passes": 3, "sector_ram_gib": 0, "block": 6}
            self.assertFalse(stream.run(root, opts, params, ring_limit=1, **kw))
            args.ri[1] = 0.1
            with self.assertRaises(ValueError):
                stream.run(root, *stream.settings(args), **kw)
            self.assertTrue(stream.run(root, opts, params, **kw))
            computed = np.loadtxt(root / "mueller.csv", delimiter=",", skiprows=1)[:, 1:]
            shape = Shape((4, 1), kappa=0.025, samples=-1)
            ms, b, _ = gpu_project(5, 4, 16, 22, 48, 16, 13, batch=4, shape=shape, wavelength=0.63)
            ref, _ = angular_mean_cuda(ms, b, wavelength=0.63)
            self.assertLess(np.max(abs(computed - ref) / ref[:, :1]), 0.006)

    @unittest.skipUnless(Path(__file__).with_name("po_cuda").exists(), "requires GPU worker")
    def test_bullet_and_general(self):
        from gpu_mean import angular_mean_cuda
        from gpu_project import gpu_project

        flags = (
            "--ka 5 --lout 9 --lin 11 --nt 14 --nphi 36 --nout 12 --batch 6 "
            "--depth 3 --width 4 --panel 7 --reserve-gib 0 --beam-importance 0 "
            "--ri 1.3116 .025 --abs-points all --packet-step 4e-7 --ring-step 5e-6"
        ).split()
        dust = Path(__file__).resolve().parents[2] / "tests/data/phase_dust15.dat"
        for extra in (
            "--particle 2 1.3 1".split(),
            "--particle 2 1.3 1 --symmetry none".split(),
            "--particle 3 1.3 1".split(),
            ["--particle-file", str(dust)],
        ):
            with self.subTest(extra=extra), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                args = stream.parser().parse_args([tmp, *flags, *extra])
                shape = shape_from_args(args)
                opts, params = stream.settings(args)
                kw = dict(passes=2, sector_ram_gib=0, cache_mib=8)
                self.assertFalse(stream.run(root, opts, params, block=8, mean_limit=1, **kw))
                # Automatic restart keeps the previous block boundaries.
                self.assertTrue(stream.run(root, opts, params, **kw))
                stats = json.loads((root / "mean.json").read_text())
                self.assertEqual(stats["node_block"], 8)
                self.assertGreater(stats["cache_this_run"]["hits"], 0)
                self.assertLessEqual(stats["cache_this_run"]["decoded_bytes"], 8 << 20)
                computed = np.loadtxt(root / "mueller.csv", delimiter=",", skiprows=1)[:, 1:]
                ms, blocks, _ = gpu_project(5, 3, 11, 14, 36, 12, 9, batch=6, shape=shape)
                ref, _ = angular_mean_cuda(ms, blocks)
                self.assertEqual(computed.shape, (181, 8 if shape.symmetry.vertical else 16))
                self.assertLess(np.max(abs(computed - ref) / ref[:, :1]), 0.0003)
                x = np.random.default_rng(42).standard_normal((ms.shape[1], 3)) + 0j
                truth = np.zeros((2 * 9 * 11, 3), complex)
                for ids, v in expand(ms, {k: b.cpu().numpy() for k, b in blocks.items()}):
                    truth[ids[: len(v)]] = v @ x[ids]
                for direct in (True, False):
                    actual = apply_matrix(root, x, direct_packets=direct)
                    self.assertLess(np.linalg.norm(actual - truth) / np.linalg.norm(truth), 0.0001)
                self.assertFalse(list((root / "rings").glob("*.dct")))
                uncached, _ = blocked_mean(root, block=7, resident_mib=0, cache_mib=0)
                self.assertLess(np.max(abs(uncached - computed) / ref[:, :1]), 3e-6)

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
