"""Reproduce the audited CPU beam-pair pilot from an existing FEM checkout."""
import subprocess
import sys
from pathlib import Path

REVISION = "6356149df84ab19bb78ff038f0ac8754f288307a"
FILES = """billiard.hpp device.hpp diffraction.hpp far_field.cuh mask.hpp mirror.hpp
mixed.cuh model.hpp optics.hpp orbit.cuh pair_average.hpp pair_packet.hpp prism.cuh transport.cuh""".split()


def read(repo, name):
    return subprocess.check_output(["git", "-C", str(repo), "show", REVISION + ":" + name])


def main(repo):
    root = Path(__file__).resolve().parents[1]
    out = root / "third_party" / "fem_pairs"
    if read(repo, "LICENSE") != (root / "LICENSE").read_bytes():
        raise ValueError("Check upstream licence")
    out.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        content = read(repo, "src/" + name)
        if name == "pair_average.hpp":
            # Use only the trace + exact ring integral, not the CLI or its
            # all-angle allocation policy. This also keeps GCC 7 supported.
            prefix, sep, _ = content.partition(b"} // namespace pairs\n")
            if not sep or prefix.count(b'#include "cli.hpp"\n') != 1:
                raise ValueError("Review header boundaries")
            content = (b"// MBS-fast adaptation: omit the CLI and the full-grid allocator. See README.md.\n"
                       + prefix.replace(b'#include "cli.hpp"\n', b'') + sep + b"} // namespace eik\n")
        (out / name).write_bytes(content)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python3 scripts/import_prism_pairs.py /path/to/FEM")
    main(Path(sys.argv[1]))
