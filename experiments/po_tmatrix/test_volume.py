"""Physics and projection checks for make tmatrix-cpu."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from fields import detectors, geometry, sample
from optics import Shape
from project import project


HERE = Path(__file__).resolve().parent
HOLLOW = Shape((10, 1, 0.7, np.rad2deg(np.arctan(0.8 / 0.7))))
LAWS = ("volume", "fresnel-tir")


def first_born(x, n, inc, obs, mu=0.0, wave=0.532):
    """Independent material integral in six radial triangles, analytic in z."""
    ig = detectors(*inc.T)
    k = 2 * np.pi / wave
    q = k * (ig[:, None, :3] - obs[None, :, :3])

    def frame(g):
        return np.stack((np.cross(g[:, 3:], g[:, :3]), g[:, 3:]), axis=1)

    direct = np.einsum("ipk,oqk->ioqp", frame(ig), frame(obs))
    h, diameter = geometry(x / (1 - mu / 3) ** (1 / 3), wave)
    r = 0.5 * diameter
    a, w = np.polynomial.legendre.leggauss(24)
    u, v = np.meshgrid((a + 1) * 0.5, (a + 1) * 0.5, indexing="ij")
    height = h * (1 - mu * (1 - u))
    weight = 0.25 * np.outer(w, w) * u * r * r * np.sin(np.pi / 3) * height
    height_integral = np.sinc(q[:, :, 2, None, None] * height / (2 * np.pi)) * weight
    theta = np.arange(7) * (np.pi / 3)
    vertices = r * np.column_stack((np.cos(theta), np.sin(theta)))
    form = 0.0
    for p0, p1 in zip(vertices, vertices[1:]):
        z = u[..., None] * (p0 * (1 - v[..., None]) + p1 * v[..., None])
        phase = np.einsum("...k,abk->...ab", q[:, :, :2], z)
        form += np.sum(np.exp(1j * phase) * height_integral, axis=(-2, -1))
    return direct * ((k * k * (n * n - 1) / (4 * np.pi)) * form)[:, :, None, None]


class InteriorTests(unittest.TestCase):
    def setUp(self):
        self.inc = np.array([[2.1, 0.2], [2.6, 0.25], [2.27, 0.19], [2.38, 0.12]])
        t, p = self.inc.T
        self.grid = detectors(
            np.r_[0.4, 0.51, 1.3, 1.8, 2.4, 2.2, 2.9, t, np.pi - t],
            np.r_[0.7, 1.32, 0.1, 0.79, 1.4, 0.15, 3.8, p, p + np.pi],
        )

    def test_matched_and_invalid(self):
        for law in LAWS:
            for shape in (Shape(), HOLLOW):
                z = sample(6, 8, self.inc, self.grid, index=1.0, shape=shape, diffraction=law)
                self.assertFalse(np.any(z))
            for bad in (
                dict(index=0.9),
                dict(shape=Shape(kappa=0.05)),
                dict(beam_importance=1e-5),
                dict(shape=Shape((2, 1, 0.7))),
            ):
                with self.assertRaises(ValueError):
                    sample(6, 8, self.inc, self.grid, diffraction=law, **bad)
        with self.assertRaises(ValueError):
            project(3, 4, 6, 12, 24, 7, outgoing_eps=1e-5, diffraction="fresnel-tir")

    def test_material_born_limit(self):
        for shape, mu in ((Shape(), 0.0), (HOLLOW, 0.8)):
            errors = []
            for n in (1.001, 1.00001):
                z = sample(6, 8, self.inc, self.grid, index=n, shape=shape, diffraction="volume")
                expected = first_born(6, n, self.inc, self.grid, mu)
                errors.append(np.linalg.norm(z - expected) / np.linalg.norm(expected))
            self.assertLess(errors[-1], 1e-3, errors)
            self.assertLess(errors[-1], 0.1 * errors[0], errors)

    def test_vectorization_and_symmetry(self):
        t, p = 2.315, -0.1498
        u = np.linspace(0.11, 3.0, 37)
        v = np.linspace(-np.pi, np.pi, len(u))
        inc = [(t, p), (t, p + np.pi / 3), (t, -p), (np.pi - t, p)]
        grid = [
            detectors(u, v),
            detectors(u, v + np.pi / 3),
            detectors(u, -v),
            detectors(np.pi - u, v),
        ]
        for shape in (Shape(), HOLLOW):
            for law in (*LAWS, "surface-strict", "fresnel-edge", "fresnel-paired"):
                with self.subTest(law=law, shape=shape):
                    a = sample(10, 6, inc, grid, shape=shape, diffraction=law).copy()
                    with patch.dict(os.environ, {"PO_CPU_SCALAR": "1"}):
                        b = sample(10, 6, inc, grid, shape=shape, diffraction=law)
                    self.assertLess(np.linalg.norm(a - b) / np.linalg.norm(a), 5e-9)
                    a[2:] *= [[1, -1], [-1, 1]]
                    for y in a[1:]:
                        self.assertLess(np.linalg.norm(y - a[0]) / np.linalg.norm(a[0]), 5e-8)

    def test_bounded_projection(self):
        args = 4, 4, 11, 24, 48, 32
        for shape in (Shape(), HOLLOW):
            for law in ("surface", "volume", "surface-paired"):
                with self.subTest(law=law, shape=shape):
                    _, a, _ = project(*args, shape=shape, diffraction=law)
                    _, b, t = project(*args, shape=shape, diffraction=law, outgoing_eps=1e-6)
                    self.assertLess(t["detector_fraction"], 0.6)
                    diff = sum(np.linalg.norm(a[k] - b[k]) ** 2 for k in a)
                    norm = sum(np.linalg.norm(v) ** 2 for v in a.values())
                    self.assertLess((diff / norm) ** 0.5, 1e-6)

    def test_edge(self):
        for bad in (dict(shape=Shape((2, 1, 0.7))), dict(shape=Shape(kappa=0.1))):
            with self.assertRaises(ValueError):
                sample(6, 8, self.inc, self.grid, diffraction="fresnel-edge", **bad)
        with self.assertRaises(ValueError):
            project(3, 4, 6, 12, 24, 7, outgoing_eps=1e-5, diffraction="fresnel-edge")
        for model in ("fresnel-tir", "fresnel-edge"):
            z = sample(6, 8, self.inc, self.grid, index=1.0, diffraction=model)
            self.assertFalse(np.any(z))
        a = sample(20, 8, self.inc, self.grid, diffraction="fresnel-tir")
        b = sample(20, 8, self.inc, self.grid, diffraction="fresnel-edge")
        self.assertTrue(np.isfinite(b).all())
        self.assertGreater(np.linalg.norm(a - b), 1e-5)
        for obj in [Shape((1, 1, 1)), Shape((1, 0.7, 1.0)), HOLLOW]:
            b = sample(20, 8, self.inc, self.grid, diffraction="fresnel-edge", shape=obj)
            self.assertTrue(np.isfinite(b).all())

    def test_cli(self):
        with tempfile.TemporaryDirectory() as td:
            for law in (*LAWS, "fresnel-edge", "fresnel-paired"):
                d = Path(td) / law
                cmd = [
                    sys.executable,
                    HERE / "cli.py",
                    "cpu",
                    "--ka",
                    "4",
                    "--depth",
                    "4",
                    "--lin",
                    "9",
                    "--lout",
                    "6",
                    "--nt",
                    "16",
                    "--nphi",
                    "36",
                    "--nout",
                    "24",
                    "--threads",
                    "2",
                    "--diffraction",
                    law,
                    "--output",
                    d,
                ]
                if law == "volume":
                    cmd.extend(["--outgoing-eps", "1e-6"])
                dry = json.loads(subprocess.check_output([*cmd, "--dry-run"]))
                self.assertFalse(d.exists())
                subprocess.run(cmd, check=True, stdout=subprocess.PIPE)
                run = json.loads((d / "run.json").read_text())
                self.assertEqual(dry["detectors"], run["detectors"])
                self.assertEqual(law, run["diffraction"])
                if law == "fresnel-paired":
                    self.assertEqual(run["pair_order"], 6)
                self.assertTrue((d / "T.npz").is_file() and (d / "mueller.csv").is_file())
                bad = subprocess.run([*cmd, "--backend", "cuda", "--dry-run"], capture_output=True)
                self.assertEqual(bad.returncode, 2)
                self.assertIn(b"CPU", bad.stderr)


if __name__ == "__main__":
    unittest.main()
