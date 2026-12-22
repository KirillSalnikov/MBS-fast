"""Build a self-contained HTML experiment from the saved numerical data."""

import csv
import json
from pathlib import Path

import numpy as np


def load_lab(root):
    folder = root / "data"
    curves = json.loads((folder / "curves.json").read_text())
    ref = np.loadtxt(folder / "direct.csv", delimiter=",", skiprows=1)[:, 1:]
    stats = {}
    angles = np.arange(181)
    weights = np.sin(np.deg2rad(angles))
    weights[[0, -1]] = 0
    with (folder / "orders.csv").open() as f:
        for record in csv.DictReader(f):
            key = record["Lin"] + "-" + record["Lout"]
            p = np.array(curves[key])
            assert p.shape == (181, 8) and np.isfinite(p).all()
            assert min(p[:, 0]) > 0 and min(ref[:, 0]) > 0
            delta = np.abs(p - ref)
            error = 100 * delta / ref[:, :1]
            integral = 100 * (delta[:, 0] @ weights) / (ref[:, 0] @ weights)
            for name, value in [
                ("M11_max_pct", error[:, 0].max()),
                ("back_pct", error[-1, 0]),
                ("all_max_pct", error.max()),
                ("angle_deg", error[:, 0].argmax()),
                ("M11_integral_pct", integral),
            ]:
                np.testing.assert_allclose(float(record[name]), value, atol=1e-10)
            stats[key] = [integral, float(record["Jones_L2_pct"])]
    assert set(stats) == set(curves) and len(stats) >= 35
    return {"curves": curves, "stats": stats, "r": ref.tolist()}


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    src = (root / "scripts/practicum.template.html").read_text()
    raw = json.dumps(load_lab(root), separators=(",", ":"), allow_nan=False)
    (root / "practicum.html").write_text(src.replace("__DATA__", raw))
