#!/usr/bin/env python3
"""Compare the native coherent bullet to an independently centred mesh."""
import argparse
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def centred_mesh(path, length, diameter):
    radius = diameter / 2
    r = math.sqrt(3) * radius / 2
    tip = r * math.tan(math.radians(62))
    half = (length + tip) / 2
    xy = [(radius, 0), (radius / 2, r), (-radius / 2, r),
          (-radius, 0), (-radius / 2, -r), (radius / 2, -r)]
    bottom = [(x, y, -half) for x, y in xy]
    top = [(x, y, half - tip) for x, y in xy]
    sides, cap = [], []
    for i in range(6):
        j = (i + 1) % 6
        sides.append([top[j], top[i], bottom[i], bottom[j]])
        cap.append([top[i], top[j], (0, 0, half)])
    faces = [cap[0], *sides, [bottom[0], *bottom[:0:-1]], *cap[1:]]
    with path.open('w') as f:
        f.write('0\n0\n180 60\n')
        for face in faces:
            f.write('\n')
            for v in face:
                f.write('%.17g %.17g %.17g\n' % v)
    return half


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='mbs-bullet-') as name:
        root = Path(name)
        grid = root / 'angles.txt'
        grid.write_text('0\n41.01949025\n42.63868066\n42.90854573\n44.7976012\n180\n')
        base = [str(args.binary.resolve()), '--method', 'po', '--backend', 'cpu',
                '--ri', '1.2906', '0.00042407', '--wavelength-um', '1.55',
                '--theta-grid-file', str(grid), '--phi-points', '8', '--threads', '1',
                '--po-shadow-model', 'projected', '--cutoff-profile', 'off', '--close']

        def run(label, options):
            folder = root / label
            geometry = root / (label + '.geom')
            cmd = base + options + ['--save-geometry', str(geometry), '--output', str(folder)]
            p = subprocess.run(cmd, cwd=root, env={**os.environ, 'OMP_NUM_THREADS': '1'},
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               text=True, timeout=90)
            assert p.returncode == 0, p.stdout[-2000:]
            mat = np.loadtxt(folder / (label + '.dat'), skiprows=1)[:, -16:]
            assert np.isfinite(mat).all() and (mat[:, 0] > 0).all()
            return mat, geometry

        ref = root / 'centred.particle'
        half = centred_mesh(ref, 11.22, 10.6)
        angles = ['--max-reflections', '12', '--sobol-seed', '32', '11',
                  '--haar-alpha', '--mirror-gamma']
        bullet = angles + ['--particle', '2', '11.22', '10.6']
        sym = ['--symmetry', '1', '6']
        native, geometry = run('native', bullet + sym)
        mesh, _ = run('reference', angles + ['--particle-file', str(ref)] + sym)
        default, _ = run('default', bullet)
        verified, _ = run('verified', bullet + ['--verified-rotation-symmetry'])

        def error(m, n):
            return float(np.max(np.abs(m - n) / n[:, :1]))

        errors = dict(centred=error(native, mesh), default=error(default, native),
                      verified=error(verified, native))
        assert max(errors.values()) < 2e-8, errors
        xyz = np.loadtxt(geometry, skiprows=3)
        np.testing.assert_allclose([xyz[:, 2].min(), xyz[:, 2].max()], [-half, half],
                                   atol=1e-12, rtol=0)
        np.testing.assert_allclose(np.loadtxt(geometry, skiprows=2, max_rows=1),
                                   [180, 60], atol=1e-12, rtol=0)

        # A rosette uses its own centre. All six tips must keep their offsets.
        for label, flags, gap in [('gap', [], 1.), ('joined', ['--rosette-joined'], 0.)]:
            _, file = run(label, ['--particle', '3', '11.22', '10.6', '4.5',
                                  '--fixed-orientation', '33', '17', '--max-reflections', '2'] + flags)
            arms = np.loadtxt(file, skiprows=3).reshape(6, 48, 3)
            np.testing.assert_allclose(np.linalg.norm(arms[:, 2, :], axis=1), gap,
                                       rtol=0, atol=1e-12)
        print('PASS bullet and both rosette placements', errors)


if __name__ == '__main__':
    main()
