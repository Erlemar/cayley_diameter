"""Check the four-bin offset inequality and the two exceptional quarter-shifted bins."""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import mmap

from verify_weighted_bins import TwelveSiteWords
from wrapped4_bridge import apply_affine

ROOT = Path(__file__).resolve().parent


def verify_quarters(directory):
    shapes = set()
    covered = set()
    lengths = Counter()
    for line in (ROOT/'twelve_bin_quarter_words.txt').read_text().splitlines():
        left,right,*word = line.split()
        p = [(int(x,16)+6)%24 for x in left]+[(int(x,16)+18)%24 for x in right]
        moves = list(map(int,word))
        assert sorted(p)==list(range(24)) and len(moves)<=49
        assert [v%24 for v in apply_affine(p,moves)]==list(range(24))
        assert (left,right) not in covered
        covered.add((left,right))
        shapes.update((left,right))
        lengths[len(moves)] += 1
    assert len(shapes)==9 and covered==set(product(shapes,repeat=2))
    if directory:
        tables = TwelveSiteWords(directory)
        ids = set()
        for name in shapes:
            p = tuple(int(x,16) for x in name)
            q = tuple(p.index(i) for i in range(12))
            mask = sum(1<<i for i,x in enumerate(q) if x<6)
            low = tables.ranks[tuple(x for x in q if x<6)]
            high = tables.ranks[tuple(x-6 for x in q if x>=6)]
            ids.add((720*tables.masks[mask]+low)*720+high)
        with (Path(directory)/'w4_packet_radius_3.bin').open('rb') as source:
            data = mmap.mmap(source.fileno(),0,access=mmap.ACCESS_READ)
            positions = set()
            p = data.find(bytes([16]))
            while p>=0:
                positions.add(p)
                p = data.find(bytes([16]),p+1)
            assert ids==positions and data.find(bytes([17]))<0
    print('Quarter-shifted pairs by literal length',dict(sorted(lengths.items())))


def check_adjustments():
    for width in (2,3,4):
        for charges in product((-1,0,1),repeat=width):
            values = sorted(charges,reverse=True)
            cost = 12-sum(values[:2])+sum(values[2:])
            assert 3*cost <= 48-3*width
    count = 0
    for r in range(1,65):
        for f in range(r+1):
            m = r-f
            for p in range(m+1):
                for h in range(abs(m-2*p),m+1,2):
                    if m and h>m-2:
                        continue
                    for e in range(2*f+1):
                        # b/6 is 2p+e, with f the number of centered half-units.
                        half = 2*p+e
                        t,ell = abs(e-f),abs(half-r)
                        assert t<=h+ell
                        rest = 3*(int(m==0))
                        if not ell or ell>=2 or t<=h:
                            cost = rest+69*t
                        elif f>=h+4:
                            cost = rest+69*h+36
                        elif f in (h+2,h+3):
                            cost = -3*m+69*h+48-3*(f-h)
                            if m==h==0 and f==2:
                                continue
                        else:
                            assert f==t==h+1
                            assert (not m and r==1) or (2*f<=r and half%2==0)
                            continue
                        assert cost-72*h-36*ell*ell<=3
                        count += 1
    print('Checked',count,'coarse parameter choices through 64 intervals')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--tables',help='optional twelve-site census directory')
    args = parser.parse_args()
    check_adjustments()
    verify_quarters(args.tables)
