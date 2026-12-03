"""Check the corrected c12 stability potential and its sharp off-period witness."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
from pathlib import Path

from verify_tight_ring_critical_tiles import CRITICAL, DETOURS, OFF_PERIOD, cyclic


WINDOWS = 'f01bb9c952b9bfe8796341b07d473568a341c8b563fad3e4ea79c0ca2656398d'
POTENTIAL = '1e5fcdf58034f8cdba905d222a424b93be4c65efca1305632cdadc89143bf7ff'
DEFAULT = Path(__file__).with_name('corrected_tight_ring_stability.txt.gz')


def stream(path):
    return gzip.open(path,'rb') if path.suffix == '.gz' else path.open('rb')


def verify(windows, potential):
    h = {}
    digest = sha256()
    with stream(potential) as source:
        for line in source:
            digest.update(line)
            word, value = line.split()
            assert len(word) == 11 and set(word) <= set(b'012345') and word not in h
            h[word] = int(value)
    assert digest.hexdigest() == POTENTIAL and len(h) == 1_489_342
    marked = {w.encode() for w in CRITICAL}
    witnesses = {cyclic(w,i,12).encode() for w in (OFF_PERIOD,*DETOURS) for i in range(len(w))}
    seen, count = set(), 0
    digest = sha256()
    with stream(windows) as source:
        for raw in source:
            digest.update(raw)
            w = raw.rstrip()
            assert len(w) == 12
            g = (w[-1]-48) % 3
            assert h.get(w[1:],0)-h.get(w[:-1],0) >= 8*(g-1)+(w not in marked)
            if w in witnesses or w in marked:
                seen.add(w)
            count += 1
    assert digest.hexdigest() == WINDOWS and count == 7_805_687
    assert seen == witnesses | marked
    assert len(OFF_PERIOD) == 24 and sum(int(x)%3 for x in OFF_PERIOD) == 21
    print('Verified all',count,'stability inequalities and every cyclic window of the six witnesses.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('windows',type=Path)
    ap.add_argument('--potential',type=Path,default=DEFAULT)
    args = ap.parse_args()
    verify(args.windows,args.potential)
