"""Reconstruct the corrected round-zero core, its added primitive necklaces and physical certificates."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import zip_longest
import lzma
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_corrected_periods import ROOTS_HASH, verify
from verify_tight_ring_round_zero import FILES, OUTPUT

HERE=Path(__file__).resolve().parent
NEW=(
    ('seam_blk63_r0c','1b26435f59334b00883e284794a70fb6d26bbdece932e3a0a1f625b907f1e69c',
     '167631a4d73ea7895a693c30ff0fc96ca703be784ecb9b7c29911244342a8dd9'),
    ('alive_blk63c','3b76d53b646ca35de3850359f9efaa79f1bb4eb6b56bf77d36b3cf66f6619fad',
     '312859d96922e8cc7642bbd1badcb56c9f78ea0a54a27b025b272ae3d6089b9c'),
)


def difference(a,b):
    left,right=iter(a.splitlines()),iter(b.splitlines())
    x,y=next(left,None),next(right,None)
    count,first=0,None
    while x is not None:
        if y is None or x<y:
            if first is None:first=x
            count+=1
            x=next(left,None)
        elif x==y:
            x,y=next(left,None),next(right,None)
        else:y=next(right,None)
    return count,first


def seam(row):
    key,data=row.split(b' : ')
    total,passed,failed,unknown,context=data.split()
    t,p,f,u=map(int,(total,passed,failed,unknown))
    assert t==p+f+u and t>0 and context
    return key,p==t,t


def run(kernel,inputs):
    with TemporaryDirectory() as tmp:
        root=Path(tmp)
        for name,compressed_hash,raw_hash in (*FILES[1:],*NEW):
            packed=(inputs/('CLAUDE_'+name+'.txt.xz')).read_bytes()
            assert sha256(packed).hexdigest()==compressed_hash
            raw=lzma.decompress(packed)
            assert sha256(raw).hexdigest()==raw_hash
            (root/name).write_bytes(raw)
        counts=Counter()
        lost=Counter()
        changed=extra=0
        with (root/FILES[1][0]).open('rb') as old,(root/NEW[0][0]).open('rb') as new:
            for x,y in zip_longest(old,new):
                assert x and y
                a,p,t=seam(x)
                b,q,v=seam(y)
                assert a==b
                counts[p,q]+=1
                changed+=x!=y
                if p and q:
                    assert v>=t
                    extra+=v-t
                if p and not q:lost[int(a.split()[5])]+=1
        assert counts=={(True,True):549121,(False,False):431538,(True,False):6455}
        assert (changed,extra)==(243920,469882604)
        assert lost=={4:8,5:116,6:285,7:1627,8:4419}
        old=(root/FILES[2][0]).read_bytes()
        new=(root/NEW[1][0]).read_bytes()
        broad=lzma.decompress((inputs/'conservative_ten_letter_windows.txt.xz').read_bytes())
        assert sha256(broad).hexdigest()==OUTPUT
        assert [difference(a,b) for a,b in ((new,old),(old,new),(new,broad),(broad,new))]==[
            (26178,b'0000023411'),(0,None),(0,None),(1134501,b'0000002342')]
        print('Ledger changes',changed,'lost universal rows by seam width',sorted(lost.items()),
              'extra checks on retained universal rows',extra,flush=True)
        words=root/'necklaces.txt'
        subprocess.run([kernel,'--corrected',root/NEW[0][0],root/NEW[1][0],root/FILES[2][0],words],check=True)
        assert sha256(words.read_bytes()).hexdigest()==ROOTS_HASH
        verify(words)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--kernel',type=Path,required=True)
    p.add_argument('--inputs',type=Path,default=HERE)
    args=p.parse_args()
    run(args.kernel.resolve(),args.inputs)
