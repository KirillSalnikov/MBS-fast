"""Immutable, content-addressed uploads used by preview, submission and SSH delivery."""
import hashlib
import os
import re
import tempfile
from pathlib import Path

from settings import state_dir

MAX_BYTES = 8 * 1024 * 1024


def blob_path(digest):
    if not isinstance(digest, str) or not re.fullmatch('[0-9a-f]{64}', digest):
        raise ValueError('Выберите и загрузите файл частицы.')
    state = state_dir()
    return state/'particles'/(digest+'.particle')


def existing(digest):
    path = blob_path(digest)
    if not path.is_file():
        raise ValueError('Файл частицы отсутствует. Загрузите его снова.')
    return path


def native_path(digest, job_key):
    blob_path(digest)
    return 'lan_particles/'+digest+'/'+job_key+'.particle'


def accept(data):
    from geometry_preview import inspect_file
    if not data or len(data)>MAX_BYTES or b'\x00' in data:
        raise ValueError('Требуется текстовый файл MBS-fast или OBJ размером до 8 МиБ.')
    if re.search(rb"(?m)^[ \t]*v[ \t]+",data):
        from mesh_io import obj_to_native
        data = obj_to_native(data)
    digest = hashlib.sha256(data).hexdigest()
    dest = blob_path(digest)
    dest.parent.mkdir(mode=0o700, exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        source = Path(tmp)/'upload'
        source.write_bytes(data)
        faces, _ = inspect_file(source, 1)
        os.replace(source,dest)
    return dict(id=digest, facets=len(faces))
