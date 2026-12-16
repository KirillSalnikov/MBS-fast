"""Wavefront geometry only. Never resolve external OBJ material/library paths."""
import math


def triangles(faces):
    import numpy as np
    import trimesh
    vertices, indices = {}, []
    for face in faces:
        ids = [vertices.setdefault(tuple(v), len(vertices)) for v in face]
        if len(ids) > 3 and ids[-1] == ids[0]:
            ids.pop()
        if len(ids) < 3 or len(set(ids)) != len(ids):
            raise ValueError('Грань содержит повторяющиеся вершины.')
        if len(ids) > 3:
            pts = np.array(face[:len(ids)])
            edges = np.roll(pts, -1, axis=0) - pts
            normals = np.cross(edges, np.roll(edges,-1,axis=0))
            normal = normals.sum(axis=0)
            scale = np.linalg.norm(normal)
            if (not scale or (normals @ normal < -1e-10*scale**2).any()
                    or abs((pts-pts[0]) @ normal).max() > 1e-6 * scale * np.ptp(pts,axis=0).max()):
                raise ValueError('Перед загрузкой разбейте неплоские или невыпуклые грани на треугольники.')
        indices.extend((ids[0], ids[i], ids[i+1]) for i in range(1,len(ids)-1))
    if len(indices)<4 or len(indices)>50000:
        raise ValueError('Требуется замкнутая поверхность из 4–50000 треугольников.')
    mesh = trimesh.Trimesh(list(vertices), indices, process=False)
    mesh.merge_vertices(digits_vertex=max(0,10-int(math.log10(max(mesh.extents.max(),1e-16)))))
    if not mesh.is_watertight or not (mesh.area_faces > 0).all():
        raise ValueError('Сетка не замкнута или содержит вырожденные грани. Проверьте рёбра модели.')
    mesh.fix_normals(multibody=True)
    if not math.isfinite(mesh.volume) or mesh.volume <= 0:
        raise ValueError('Объём частицы должен быть положительным.')
    return mesh


def obj_to_native(data):
    vertices, faces = [], []
    try:
        for line in data.decode('utf-8-sig').splitlines():
            fields = line.partition('#')[0].split()
            if not fields:
                continue
            if fields[0] == 'v':
                xyz = tuple(map(float,fields[1:4]))
                if len(xyz)!=3 or not all(math.isfinite(x) and abs(x)<1e15 for x in xyz):
                    raise ValueError('Проверьте координаты вершин OBJ.')
                vertices.append(xyz)
            elif fields[0] == 'f':
                face=[]
                for ref in fields[1:]:
                    i = int(ref.split('/')[0])
                    if not i or abs(i)>len(vertices):
                        raise ValueError('Неверная ссылка на вершину OBJ.')
                    face.append(vertices[i-1 if i>0 else i])
                faces.append(face)
            elif fields[0] not in ('vt','vn','o','g','s','usemtl','mtllib','vp','l','p'):
                raise ValueError('Неизвестная запись OBJ '+fields[0][:32])
    except (UnicodeError,IndexError,OverflowError):
        raise ValueError('Ошибка чтения OBJ. Проверьте кодировку и индексы.') from None
    mesh=triangles(faces)
    lines=[str(int(not mesh.is_convex)), '0', '180 360', '']
    for tri in mesh.triangles:
        lines.extend(' '.join(format(v,'.17g') for v in xyz) for xyz in tri)
        lines.append('')
    return ('\n'.join(lines)+'\n').encode()


def pip_input(params):
    from geometry_preview import geometry
    try:
        mesh=triangles(geometry(params)['faces'])
    except ValueError as exc:
        if (params.get('shape')=='rosette_custom' and params.get('cap_um') is not None
                and params['cap_um']<=params.get('diameter_um',7)/2):
            raise ValueError('Проверьте высоту наконечника H. При H ≤ D/2 соседние ветви могут иметь общее ребро или пересекаться. '+str(exc)) from exc
        raise
    obj=mesh.export(file_type='obj',include_normals=False,include_color=False,digits=16)
    return obj.encode(), float(mesh.extents.max()), float((3*mesh.volume/(4*math.pi))**(1/3))
