"""Import the published DB_go_ice tables into the site's local data store."""
import csv
import hashlib
import io
import json
import math
import os
import re
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from tempfile import TemporaryDirectory, NamedTemporaryFile
from zipfile import ZipFile

from go_catalog import ROOT, NOTE

FAMILIES = {'Arbitrary-1':'arb','Arbitrary-2':'arb2','Arbitrary-3':'arb3','Arbitrary-4':'arb4',
            'Droxtal':'droxtal','Bullet':'bullet','Column-aggregate':'column_aggregate',
            'Plate-aggregate':'plate_aggregate','Bullet-rosette':'bullet_rosette'}
ELEMENTS = [f'M{i}{j}' for i in range(1,5) for j in range(1,5)]


def import_ice(archive):
    from go_catalog import verification_metadata
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    ROOT.mkdir(parents=True, exist_ok=True)
    entries = []
    with TemporaryDirectory(dir=ROOT) as temp, ZipFile(archive) as z:
        dest = Path(temp)
        for member in z.namelist():
            parts = member.split('/')
            if parts[0]!='DB_go_ice' or parts[1] not in FAMILIES or not member.endswith(('.dat','.txt')):
                continue
            shape = FAMILIES[parts[1]]
            wave = float(parts[2])
            name = parts[-1]
            if not re.fullmatch(r'[A-Za-z0-9_.-]+', name):
                raise ValueError(member)
            data = z.read(member)
            path = dest/name
            if path.exists():
                raise ValueError('Repeated filename: '+member)
            path.write_bytes(data)
            sha = hashlib.sha256(data).hexdigest()
            row = dict(shape=shape,wave=wave,sha256=sha,member=member,native=name,file=name,id='go-'+path.stem)
            if name.endswith('.txt'):
                match=re.fullmatch(r'(Arb[1-4]_Dmax|Bul_L|Drox_Dmax)([\d.]+)_lm([\d.]+)\.txt',name)
                if not match or float(match[3])!=wave:raise ValueError(member)
                _,elements,count=verification_metadata(path,path.stat().st_mtime_ns,len(data))
                row.update(size=float(match[2]),rows=count,available_elements=elements,angular_note=NOTE)
            else:
                lines=data.decode('utf-8-sig').splitlines()
                table=list(csv.reader(lines,delimiter=';')) if ';' in lines[0] else [s.split() for s in lines if s.strip()]
                keys=table[0][2:]
                ratio=keys==['M11']+[k+'/M11' for k in ELEMENTS[1:]]
                if (not ratio and keys!=ELEMENTS) or len(table)!=182:raise ValueError(member)
                csv_name=name+'.csv'
                with (dest/csv_name).open('w') as stream:
                    writer=csv.writer(stream)
                    writer.writerow(['theta','2pi*dcos',*ELEMENTS])
                    for i,rr in enumerate(table[1:]):
                        a=list(map(float,rr))
                        if len(a)!=18 or a[0]!=i or not all(map(math.isfinite,a)):raise ValueError(member)
                        writer.writerow(a[:3]+[a[2]*v for v in a[3:]] if ratio else a)
                if name=='bullet_all.dat':row['shape']='bullet'
                if name=='bullet_all.dat':
                    variant='Одиночный буллит'
                else:
                    variant=re.search(r'(?:^|_)(p[0-9]+)(?:_|$)', name)[1]
                    if 'compact' in parts:
                        variant='Компактный · '+variant
                    elif 'non_compact' in parts:
                        variant='Некомпактный · '+variant
                    else:
                        variant='Розетта · '+variant
                row.update(size=None,size_label=variant+' · размер не указан',rows=181,
                           available_elements=ELEMENTS,file=csv_name,
                           angular_note='Угловой шаг 1°. '+('В исходном DAT элементы Mij/M11. Для графика умножены на M11.' if ratio else 'В исходном DAT опубликованы Mij.'))
            entries.append(row)
        # Match tenths to the unique higher-precision size in the same shape family.
        for row in entries:
            if row['size'] is None:continue
            v=Decimal(str(row['size']))
            sizes={Decimal(str(r['size'])) for r in entries if r['shape']==row['shape'] and r['size'] is not None and r['wave']==1.55}
            if v.as_tuple().exponent>=-1:
                close=[d for d in sizes if d.quantize(Decimal('.1'),rounding=ROUND_HALF_UP)==v]
                if len(close)==1:row['nominal_size']=float(close[0])
        if not entries:raise ValueError('Пустой каталог GO')
        if not (ROOT/digest).exists():dest.rename(ROOT/digest)
    with NamedTemporaryFile('w',dir=ROOT,delete=False) as stream:
        json.dump(dict(source=archive.name,digest=digest,entries=entries),stream,ensure_ascii=False)
    os.replace(stream.name,ROOT/'ice-index.json')
    return len(entries)


if __name__=='__main__':
    import sys
    print(import_ice(Path(sys.argv[1])))
