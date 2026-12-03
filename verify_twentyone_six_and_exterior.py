"""Check the sharp 21-site six-run layer and the central-five exterior-run sieve."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import permutations
from math import comb, factorial
from pathlib import Path
import subprocess

from verify_partial_adjacent_maxima import complete_defect, defect
from verify_tight_ring_small_deficits import physical
from verify_twentyone_five9_and_triple7 import even_neighbors, radius
from verify_twentyone_rotation_support import defect_counts

HERE = Path(__file__).resolve().parent
LEDGER = 'twentyone_central_five_exterior.txt.gz'


def sharp_sixes():
    scores = [b*(21-b)-complete_defect(21, [(i,(i+10-b)%21) for i in range(6)])[0]
              for b in range(21)]
    assert {b:v for b,v in enumerate(scores) if v>=104} == {10:110,11:104}
    assert sum(comb(15,m)*defect_counts(m)[3] for m in range(2,7)) == 63_245
    base = [(i+10)%21 for i in range(21)]
    found = []
    for singleton in range(5):
        sites = [6]
        for j in range(5):
            sites.append(sites[-1]+1+(1 if j==singleton else 2))
        assert sites[-1] == 20
        for v in permutations(range(6)):
            if any(i==x for i,x in enumerate(v)) or defect(v)!=3:
                continue
            p = base.copy()
            for i,x in enumerate(v):
                p[sites[i]] = base[sites[x]]
            breaks = [i for i in range(21) if p[i]!=(p[i-1]+1)%21]
            widths = sorted((j-i)%21 for i,j in zip(breaks,breaks[1:]+breaks[:1]))
            assert widths == [1]*7+[2]*4+[6] and radius(p)==107
            found.append(p)
    assert len(set(map(tuple,found)))==25
    moves = [17,16,9,-14,3,2,-15,1,-4,-6,-19,9,1,16,-11,8,-12,-19,15,7,5,-20,-21,18,15,4,3,
             2,14,13,-16,-10,-10,-21,8,-21,19]
    physical(found[0],moves)
    assert len(moves)==37
    print('Fixed central six: 105 odd boards at adjacent distance 109, 63,245 at 107,',
          'including 25 at 107 whose other runs have width at most two. The displayed word attains 37.')


def compatible_tuples(pool, chosen=()):
    yield chosen
    for i,(x,y) in enumerate(pool):
        rest = [(u,v) for u,v in pool[i+1:] if abs(x-u)>=3 and abs(y-v)>=3]
        yield from compatible_tuples(rest,chosen+((x,y),))


def sieve(program=None, graphs=None):
    raw = gzip.decompress((HERE/LEDGER).read_bytes())
    assert sha256(raw).hexdigest()=='e67d63071c8f0e173278897a9235cd70bdbfffb933b1d6e5cb886dab41c478e7'
    rows = {}
    for line in raw.decode().splitlines():
        k,*coords,count = map(int,line.split())
        key = tuple(zip(coords[::2],coords[1::2]))
        assert len(coords)==2*k and key not in rows and 0<=count<=factorial(16-3*k)//2
        rows[key]=count
    starts = [(x,y) for x in range(14) for y in range(14) if x not in (6,7,8) and y not in (5,6,7)]
    assert len(starts)==121
    growing = [p for p in starts if rows[p,]]
    assert len(growing)==118
    all_keys = {key for key in compatible_tuples(growing) if len(key)>=2} | {(p,) for p in starts}
    assert rows.keys()==all_keys
    expected=(3_854_967_798_125,116_552_741_270,1_354_838_975,5_916_315,7_890)
    moments=Counter()
    for key,value in rows.items():
        moments[len(key)]+=value
        if len(key)>1:
            assert all(value<=rows[key[:i]+key[i+1:]] for i in range(len(key)))
    assert tuple(moments[k] for k in range(1,5))==expected[1:]
    # Binomial inversion also gives the nonnegative histogram of the number of maximal strips.
    exact = [sum((-1)**(k-j)*comb(k,j)*expected[k] for k in range(j,5)) for j in range(5)]
    assert min(exact)>=0 and sum(exact)==expected[0]
    assert exact[0]==3_739_763_987_405 and 42*exact[0]==157_070_087_471_010
    if program:
        subprocess.run([program,graphs,'--control'],check=True)
        records=raw.decode().splitlines()
        inp=''.join(line.rsplit(' ',1)[0]+'\n' for line in records)
        reply=subprocess.run([program,graphs,'--maximal'],input=inp,text=True,capture_output=True,check=True)
        assert list(map(int,reply.stdout.split()))==[int(line.rsplit(' ',1)[1]) for line in records]
    print('Central five: 20,943 checked intersections. Exterior maximal-run histogram',exact)
    print('Odd distance-39 boards containing a straight five: at most 157,070,087,471,010.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--counter',type=Path,help='compiled verify_twentyone_central_five_exterior.cpp')
    ap.add_argument('--graphs',type=Path)
    args=ap.parse_args()
    if bool(args.counter)!=bool(args.graphs):
        ap.error('Supply both --counter and --graphs for the native rebuild.')
    sharp_sixes()
    sieve(args.counter.resolve() if args.counter else None,args.graphs)
    even_neighbors(10)
