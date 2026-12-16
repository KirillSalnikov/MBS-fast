"""Export the actual native facets for the geometry selected in the portal."""
from functools import lru_cache
from itertools import combinations
import math
import os
from pathlib import Path
from shutil import copyfile
from subprocess import DEVNULL, PIPE, TimeoutExpired, run
from tempfile import TemporaryDirectory
from threading import BoundedSemaphore

from parameters import FIELDS, SHAPE_BY_NAME, _dimensions, _read


from settings import data_path

BINARY = data_path("geometry_binary")
ARB = data_path("reference_particle")
EXPORT_SLOTS = BoundedSemaphore(2)


def _parse(path):
    blocks = path.read_text().strip().split("\n\n")
    faces = []
    for block in blocks[1:]:  # First block contains native particle metadata.
        face = tuple(tuple(map(float, row.split())) for row in block.splitlines() if row.strip())
        if len(face) < 3 or any(len(v) != 3 or not all(map(math.isfinite, v)) for v in face):
            raise ValueError("MBS-fast вернул некорректную грань")
        faces.append(face)
    vertices = set(v for face in faces for v in face)
    if len(vertices)>256:
        from scipy.spatial.distance import cdist
        points = list(vertices)
        diameter = max(cdist(points[i:i+128],points).max() for i in range(0,len(points),128))
    else:
        diameter = max((math.dist(a, b) for a, b in combinations(vertices, 2)), default=0)
    if not math.isfinite(diameter) or diameter <= 0:
        raise ValueError("MBS-fast вернул вырожденную геометрию")
    return tuple(faces), diameter


@lru_cache(maxsize=96)
def _export(arguments, source=ARB, wave=0.532):
    if not EXPORT_SLOTS.acquire(timeout=2):
        raise ValueError("Построение геометрии занято. Повторите запрос.")
    try:
        with TemporaryDirectory(prefix="mbs-geometry-") as tmp:
            root = Path(tmp)
            if "--particle-file" in arguments:
                # Native geometry readers can write a visibility sidecar.
                copyfile(source, root / "arb.dat")
            command = [str(BINARY), "--method", "po", "--backend", "cpu", *arguments,
                       "--wavelength-um", str(wave), "--ri", "1.31", "0",
                       "--fixed-orientation", "0", "0", "--max-reflections", "0",
                       "--scattering-grid", "0", "180", "1", "2", "--threads", "1",
                       "--close", "--save-geometry", "shape.dat", "--output", "calculation"]
            result = run(command, cwd=tmp, stdin=DEVNULL, stdout=DEVNULL, stderr=PIPE,
                         env=dict(os.environ, OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1"),
                         timeout=30)
            if result.returncode or not (root / "shape.dat").is_file():
                reason = result.stderr.decode(errors="replace").strip().splitlines()
                raise ValueError("MBS-fast отклонил геометрию. " + " ".join(reason[-5:])[:450])
            return _parse(root / "shape.dat")
    except FileNotFoundError as exc:
        raise ValueError("Проверьте paths.geometry_binary и paths.reference_particle в конфигурации портала.") from exc
    except TimeoutExpired:
        raise ValueError("Истекло время построения геометрии") from None
    except OSError as error:
        raise RuntimeError("Недоступен локальный экспорт геометрии MBS-fast") from error
    finally:
        EXPORT_SLOTS.release()


def inspect_file(source, size):
    return _export.__wrapped__(("--particle-file","arb.dat","--resize-dmax-um",str(size)), source)


def geometry(params):
    """Return native polygons, measured Dmax and input size, in the body frame."""
    if not isinstance(params, dict):
        raise ValueError("Требуются параметры частицы")
    name = params.get("shape", "droxtal")
    if not isinstance(name, str) or name not in SHAPE_BY_NAME:
        raise ValueError("Неизвестная форма частицы")
    dimensions = {f["key"]: _read(params.get(f["key"]), f) for f in SHAPE_BY_NAME[name]["fields"]}
    arguments, _ = _dimensions(name, dimensions, "arb.dat")
    source = ARB
    if name == "uploaded":
        from particles import existing
        source = existing(params.get("particle_id"))
    wave = _read(params.get("wavelength_um"), next(f for f in FIELDS if f["key"]=="wavelength_um")) if dimensions["k_eq"] else .532
    faces, diameter = _export(tuple(arguments),source,wave)
    return dict(shape=name, size_um=dimensions["size_um"], dmax_um=diameter, faces=faces)
