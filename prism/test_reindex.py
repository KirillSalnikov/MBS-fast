"""Optional regression on a read-only R5 backup. No resume of the live job."""
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile

from reindex_previous import export

def validate(source, binary):
    def digests(top):
        return {str(p.relative_to(top)):hashlib.sha256(p.read_bytes()).hexdigest()
                for p in top.rglob('*') if p.is_file()}
    before = digests(source)
    with tempfile.TemporaryDirectory() as name:
        base=Path(name)
        out=base/'clean'
        result=export(source,out,binary)
        assert result['source_depth']==28 and result['exported_depth']==26
        assert result['completed_rows']==result['tiles']*2048
        after=digests(out)
        assert all(before[k]==v for k,v in after.items() if k.startswith('work/tile-'))
        assert not any('tile-28-' in k or 'mueller' in k for k in after)
        def reject(path,dest=base/'bad'):
            try:
                export(path,dest,binary)
            except (ValueError, KeyError):
                return
            raise AssertionError('unsafe export succeeded')
        reject(source,out)
        assert after==digests(out)
        copy=base/'copy'
        shutil.copytree(source,copy)
        tentative=copy/'work/tile-26-0.bin'
        raw=tentative.read_bytes()
        tentative.write_bytes(raw[:-1]+bytes([raw[-1]^1]))
        reject(copy)
        # Even a recomputed external hash cannot validate a damaged tile.
        manifest=copy/'checksums.json'
        data=json.loads(manifest.read_bytes())
        data['work/tile-26-0.bin']=hashlib.sha256(tentative.read_bytes()).hexdigest()
        manifest.write_text(json.dumps(data))
        reject(copy)
        tentative.unlink()
        tentative.symlink_to(source/'work/tile-26-0.bin')
        shutil.copyfile(source/'checksums.json',manifest)
        reject(copy)
        tentative.unlink()
        tentative.write_bytes(raw)
        hist=copy/'fullauto_history.jsonl'
        rows=hist.read_bytes().splitlines(keepends=True)
        for i,r in enumerate(rows):
            event=json.loads(r)
            if event['event']=='round_decision' and event['data']['round']==1:
                del rows[i]
                break
        hist.write_bytes(b''.join(rows))
        data=json.loads(manifest.read_bytes())
        data[hist.name]=hashlib.sha256(hist.read_bytes()).hexdigest()
        manifest.write_text(json.dumps(data))
        reject(copy)
        assert not (base/'bad').exists()
    assert before==digests(source)
    return result['completed_rows']

if __name__=='__main__':
    count=validate(Path(sys.argv[1]).resolve(), Path(sys.argv[2]))
    print('Read-only R5 export, native validation, no overwrite, corruption, symlink, history checks passed:',count)
