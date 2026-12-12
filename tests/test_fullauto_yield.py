"""A scheduler can yield a memory-mode controller and resume the same command."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import json


def main(binary):
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        grid = base / "theta.txt"
        grid.write_text("".join(f"{n}\n" for n in range(181)))
        out = base / "run"
        out.mkdir()
        request = out / "yield_after_checkpoint"
        command = [
            binary, "--method", "po", "--ri", "1.3116", "0", "--wavelength-um", ".532",
            "--close", "--backend", "cpu", "--particle", "1", "1.4285714285714286", "1",
            "--k-eq", "3", "--theta-grid-file", grid, "--fullauto", ".2", "--checkpoint",
            "--max-reflections", "3", "--max-orientations", "512", "--phi-points", "2",
            "--threads", "4", "--output", out,
        ]
        env = dict(os.environ, OMP_WAIT_POLICY="PASSIVE", CUDA_VISIBLE_DEVICES="")
        request.touch()
        assert subprocess.run(command, env=env, timeout=120).returncode == 75
        assert (out / "fullauto_checkpoint.bin").stat().st_size > 0
        request.unlink()
        subprocess.run(command, env=env, timeout=120, check=True)
        status = json.loads((out / "fullauto_status.json").read_text())
        assert status["status"] == "converged" and status["requested_theta"] == 181
        assert len((out / "mueller_fullauto.dat").read_text().splitlines()) == 182


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
