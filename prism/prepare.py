"""Generate a private build include tree. Never edit the user's FEM checkout."""
import hashlib
from overlay import overlay
from paired import paired
from compact import compact
from diffraction import diffraction
from guided import guided, group_guides
from projected import projected
from rankarc import rankarc
from phasehost import phasehost
from pathlib import Path
import sys

REVISION='d4270f59fe30cb431b6985104ebce8766d28e39a'
here=Path(__file__).resolve().parent
def prepare(source,dest):
    files=(here/'fem-source.sha256').read_text().splitlines()
    for line in files:
        h,n=line.split(None,1)
        data=(source/n).read_bytes()
        if hashlib.sha256(data).hexdigest()!=h:
            raise ValueError('Expected FEM '+REVISION+' at '+n)
        if n in ('src/multilevel.hpp','src/lattice.hpp'):
            key=b'class Integrator {' if n=='src/multilevel.hpp' else b'class Lattice {'
            if data.count(key)!=1:raise ValueError(n)
            data=data.replace(key,key+b'\n    friend struct MbsAccess;',1)
        data=compact(n,paired(n,overlay(n,data)))
        data=diffraction(n,data)
        data=guided(n,data)
        data=projected(n,data)
        data=group_guides(n,data)
        data=rankarc(n,data)
        data=phasehost(n,data)
        out=dest/n
        out.parent.mkdir(exist_ok=True,parents=True)
        if not out.exists() or out.read_bytes()!=data:out.write_bytes(data)
    hdr=dest/'src'/'mbs_loss.hpp'
    src=(here/'Loss.h').read_bytes()
    if not hdr.exists() or hdr.read_bytes()!=src:hdr.write_bytes(src)
    hdr=dest/'src'/'mbs_rank_arc.hpp'
    src=(here/'RankArc.h').read_bytes()
    if not hdr.exists() or hdr.read_bytes()!=src:hdr.write_bytes(src)
    hdr=dest/'src'/'mbs_phase_device.cuh'
    src=(here/'PhaseDevice.cuh').read_bytes()
    if not hdr.exists() or hdr.read_bytes()!=src:hdr.write_bytes(src)
    for name in ('Arc','Host','Grid'):
        hdr=dest/'src'/('mbs_phase_'+name.lower()+'.hpp')
        src=(here/('Phase'+name+'.h')).read_bytes()
        if not hdr.exists() or hdr.read_bytes()!=src:hdr.write_bytes(src)
if __name__=='__main__':prepare(Path(sys.argv[1]),Path(sys.argv[2]))
