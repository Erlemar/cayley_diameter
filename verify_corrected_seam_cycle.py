"""Extract the corrected seam decisions along the two reported critical cycles."""
import argparse
import hashlib
import lzma
from pathlib import Path

from verify_corrected_mean_period import WORD

HASHES={
    'CLAUDE_alive_blk63c.txt.xz':'3b76d53b646ca35de3850359f9efaa79f1bb4eb6b56bf77d36b3cf66f6619fad',
    'CLAUDE_seamtab_c.txt.xz':'bd0d6d0f2a76eeef4f89fd63e2668744ce8b58f1d396781e6307ed412ec04421',
    'CLAUDE_seamfail_c.txt.xz':'26d0fac2c1fcceff0a53f7df10796268f494b8267e207983e52a84cc69fa3831',
}


def verify(folder):
    for name,expected in HASHES.items():
        if expected:
            assert hashlib.sha256((folder/name).read_bytes()).hexdigest()==expected
    cycles=(WORD,'12413')
    windows={}
    for w in cycles:
        for i in range(len(w)):
            key=''.join(w[(i+j)%len(w)] for j in range(10))
            windows.setdefault(key,[]).append((w,i))
    with lzma.open(folder/'CLAUDE_alive_blk63c.txt.xz','rt') as f:
        found={w for row in f if (w:=row.strip()) in windows}
    assert found==windows.keys()
    needed={}
    for row in lzma.open(folder/'CLAUDE_seamtab_c.txt.xz','rt'):
        win,*values=row.split()
        if win not in windows:continue
        assert len(values)%2==0
        for k,key in zip(values[::2],values[1::2]):
            for w,i in windows[win]:
                needed.setdefault(int(key),[]).append((w,i,int(k)))
    thresholds={w:[None]*len(w) for w in cycles}
    seen=set()
    with lzma.open(folder/'CLAUDE_seamfail_c.txt.xz','rb') as f:
        for row in f:
            key,_,rest=row.partition(b' ')
            index=int(key.strip())
            if index not in needed:continue
            assert index not in seen
            seen.add(index)
            failure=[s.decode('ascii') for s in rest.split() if not s.startswith(b'=')]
            for w,i,k in needed[index]:
                longest=-1
                for word in failure:
                    start=i+2+k
                    common=next((j for j,x in enumerate(word) if x!=w[(start+j)%len(w)]),len(word))
                    if common==len(word):break
                    longest=max(longest,common)
                else:
                    length=10 if longest<0 else max(10,2+k+longest+1)
                    old=thresholds[w][i]
                    thresholds[w][i]=length if old is None else min(old,length)
    assert seen==needed.keys()
    for w in cycles:
        first=thresholds[w]
        counts=[sum(x is not None and x<=k for x in first) for k in (12,14,15,16,17,20,24)]
        print('Period',w,'admitted seam starts at widths 12,14,15,16,17,20,24:',counts,flush=True)
        assert counts==([0,0,0,1,1,1,1] if w==WORD else [0,0,2,2,2,2,2])
    return thresholds


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    verify(p.parse_args().directory)
