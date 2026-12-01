#!/usr/bin/env python3
"""Run PO fullauto on the union of disjoint direct theta grids and publish per-window matrices."""

import argparse
import csv
import fcntl
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def read_grid(path):
    angles = []
    for line in path.read_text().splitlines():
        token = line.partition("#")[0].strip()
        if token:
            angles.append(float(token))
    if (
        len(angles) < 2
        or not all(0 <= x <= 180 for x in angles)
        or any(b <= a for a, b in zip(angles, angles[1:]))
    ):
        raise ValueError(
            f"{path} requires at least two strictly increasing angles in [0,180]"
        )
    return angles


def publish(work, destination, windows):
    with (work / "mueller_fullauto_annotated.csv").open() as f:
        rows = list(csv.DictReader(f))
    angles = sorted({x for window in windows for x in window})
    if [float(row["theta_deg"]) for row in rows] != angles or any(
        row["point_type"] != "support"
        or row["value_source"] != "direct"
        or not math.isfinite(float(row["max_combined95"]))
        for row in rows
    ):
        raise ValueError(
            "the controller did not publish every requested angle as a direct support row"
        )
    matrix = (work / "mueller_fullauto.dat").read_text().splitlines()
    header = matrix[0]
    values = [line.split() for line in matrix[1:]]
    if (
        header.split()
        != ["ScAngle", "2pi*dcos"]
        + [f"M{i}{j}" for i in range(1, 5) for j in range(1, 5)]
        or [float(row[0]) for row in values] != angles
        or any(
            len(row) != 18 or not all(math.isfinite(float(x)) for x in row)
            for row in values
        )
    ):
        raise ValueError("invalid final Mueller matrix")
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        result = Path(tmp) / "windows"
        result.mkdir()
        indices = {theta: i for i, theta in enumerate(angles)}
        summary = []
        for i, grid in enumerate(windows, 1):
            folder = result / f"window_{i:02d}"
            folder.mkdir()
            integrand = []
            with (folder / "mueller.dat").open("w") as out:
                print(header, file=out)
                for j, theta in enumerate(grid):
                    lower = (theta + grid[j - 1]) / 2 if j else theta
                    upper = (theta + grid[j + 1]) / 2 if j + 1 < len(grid) else theta
                    weight = (
                        2
                        * math.pi
                        * (
                            math.cos(math.radians(lower))
                            - math.cos(math.radians(upper))
                        )
                    )
                    row = values[indices[theta]]
                    print(row[0], format(weight, ".17g"), *row[2:], file=out)
                    integrand.append(weight * float(row[2]))
            selected = [rows[indices[theta]] for theta in grid]
            with (folder / "accuracy.csv").open("w", newline="") as out:
                writer = csv.DictWriter(out, fieldnames=rows[0].keys())
                writer.writeheader()
                writer.writerows(selected)
            summary.append(
                dict(
                    window=folder.name,
                    theta_min=grid[0],
                    theta_max=grid[-1],
                    rows=len(grid),
                    angular_scattering_integral=math.fsum(integrand),
                    max_combined95=max(
                        float(row["max_combined95"]) for row in selected
                    ),
                )
            )
        (result / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        if destination.exists():
            # A resumed controller may already have published this result. Verify
            # the export against the current source, including the window weights.
            for path in result.rglob("*"):
                if (
                    path.is_file()
                    and (destination / path.relative_to(result)).read_bytes()
                    != path.read_bytes()
                ):
                    raise ValueError(
                        f"published window differs from the solver output: {path.name}"
                    )
        else:
            result.rename(destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument(
        "--grid",
        required=True,
        action="append",
        type=Path,
        help="one grid file per angular window",
    )
    parser.add_argument(
        "flags",
        nargs=argparse.REMAINDER,
        help="-- followed by native long-form PO/fullauto flags",
    )
    options = parser.parse_args()
    flags = options.flags[1:] if options.flags[:1] == ["--"] else options.flags
    if "--fullauto" not in flags:
        parser.error("provide the native --fullauto tolerance after --")
    # Keep one authority for geometry of the output grid and for publication.
    reserved = {
        "--method",
        "--output",
        "--close",
        "--fullauto-layout",
        "--fullauto-theta-start",
        "--fullauto-theta-audit-count",
        "--fullauto-theta-range",
        "--theta-grid-file",
        "--scattering-grid",
        "--auto-theta-grid",
        "--fullauto-refine-window",
    }
    for token in flags:
        if token.startswith("-") and (
            token.split("=")[0] in reserved
            or (not token.startswith("--") and not numeric(token))
        ):
            parser.error(
                f"option controlled by this launcher or unsupported short option: {token}"
            )
    windows = sorted((read_grid(f) for f in options.grid), key=lambda grid: grid[0])
    if len(windows) < 2 or any(a[-1] > b[0] for a, b in zip(windows, windows[1:])):
        parser.error("provide at least two grids with non-overlapping interiors")
    out = options.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    with (out / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        work = out / "work"
        grid = out / "requested_theta.txt"
        recipe = out / "request.json"
        angles = sorted({x for window in windows for x in window})
        command = [
            str(options.solver.resolve()),
            "--method",
            "po",
            *flags,
            "--theta-grid-file",
            str(grid),
            "--fullauto-theta-start",
            str(len(angles)),
            "--output",
            str(work),
            "--close",
        ]
        # The solver interprets relative geometry and cache paths against cwd.
        request = dict(command=command, windows=windows, cwd=os.getcwd())
        if recipe.exists() and json.loads(recipe.read_text()) != request:
            raise ValueError("output belongs to another window or solver configuration")
        if not recipe.exists() and (work.exists() or (out / "windows").exists()):
            raise ValueError("existing results have no matching request")
        for path, content in (
            (recipe, json.dumps(request, indent=2) + "\n"),
            (grid, "".join(f"{x:.17g}\n" for x in angles)),
        ):
            if path.exists():
                if path.read_text() != content:
                    raise ValueError(f"saved input differs: {path}")
            else:
                temp = path.with_suffix(".tmp")
                temp.write_text(content)
                os.replace(temp, path)
        rc = subprocess.run(command).returncode
        if rc:
            return rc if rc > 0 else 128 - rc
        if (
            json.loads((work / "fullauto_status.json").read_text())["status"]
            != "converged"
        ):
            raise ValueError("fullauto has not published a converged matrix")
        publish(work, out / "windows", windows)
        print(out / "windows" / "summary.json")
        return 0


def numeric(token):
    try:
        float(token)
        return True
    except ValueError:
        return False


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError) as error:
        sys.exit(str(error))
