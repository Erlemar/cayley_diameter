"""Audit the sharp odd shift-nine five and Claude's even shift-seven triple on 21 sites."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb, factorial
from pathlib import Path
import tarfile

from verify_partial_adjacent_maxima import complete_defect, defect
from verify_twentyone_rotation_support import defect_counts
from verify_twentyone_shift8_five_layers import insert_strip
from verify_twentyone_shift9_layers import physical_methods
from verify_twentyone_triple_shift7 import JOBS, CONTROLS, check_partition, validate
from wrapped4_bridge import apply_affine
from wrapped4_general import minimum_lift, outgoing_counts

HERE = Path(__file__).resolve().parent


def radius(p):
    return sum(outgoing_counts(minimum_lift(p)))


def odd_layers():
    scores = [b*(21-b)-complete_defect(21,[(i,(i+9-b)%21) for i in range(5)])[0]
              for b in range(21)]
    assert {b:t for b,t in enumerate(scores) if t>=105} == {9:108,10:105}
    rot = tuple((i+9)%21 for i in range(21))
    top = []
    for i,j in combinations(range(5,21),2):
        q = list(rot)
        q[i],q[j] = q[j],q[i]
        assert radius(q) == 107
        top.append(tuple(q))
    assert len(set(top)) == 120
    sharp = (10,-12,-18,-7,10,-14,-15,9,8,-21,-1,-3,-18,6,-11,5,-2,-12,-7,-15,
             5,-8,-19,-1,-16,-19,4,-21,3,2,-9,-5,-12,-13,1,20,-16)
    assert len(sharp) == 37 and [i%21 for i in apply_affine(top[0],sharp)] == list(range(21))
    assert sum(comb(16,m)*defect_counts(m)[3] for m in range(2,7)) == 94_640
    through = insert_strip(5,1,tuple(range(16)))
    other = tuple((through[(i+1)%21]+9)%21 for i in range(21))
    assert other[:5] == tuple(range(9,14)) and radius(other)==105
    assert sum(other[i]!=(i+10)%21 for i in range(21))==6
    sparse = []
    sites = (5,8,11,14,17,20)
    for order in permutations(range(6)):
        if any(i==x for i,x in enumerate(order)) or defect(order)!=3:
            continue
        q = list(rot)
        for i,x in enumerate(order):
            q[sites[i]] = rot[sites[x]]
        cuts = [i for i in range(21) if q[i] != (q[i-1]+1)%21]
        lengths = sorted((j-i)%21 for i,j in zip(cuts,cuts[1:]+cuts[:1]))
        assert lengths == [1]*6+[2]*5+[5] and radius(q) == 105
        sparse.append((105,tuple(q)))
    assert len(sparse)==5
    print('Fixed shift-nine five, odd layers: 120 at 107, 94,641 at 105. Literal 37-turn witness passed.')
    return sparse


def triple_receipts():
    path = HERE/'CLAUDE_CL-21-3-7_results.tgz'
    assert sha256(path.read_bytes()).hexdigest()=='d47a9233bb147416632cba824d488f5937a4e1bfa57c75628e4bb377c14501bb'
    jobs = {j.name:j for j in JOBS+CONTROLS}
    records = {}
    with tarfile.open(path) as archive:
        for item in archive:
            if item.isfile() and item.name.startswith('shift10/triple7-receipts/'):
                j = jobs[Path(item.name).stem]
                assert j.name not in records
                records[j.name] = validate(j,json.load(archive.extractfile(item)))
    assert set(records)==set(jobs) and all(not r['open_boards'] for r in records.values())
    assert [sum(records[j.name]['counts'][k] for j in JOBS) for k in range(5)] == [
        84_103_913_779_200,43_466,651_128_154,0,0]
    assert all(records[j.name]['counts'][2:]==[0,0,0] for j in CONTROLS)
    check_partition()
    print('Validated 136 returned searches and two controls, zero terminals.')


def even_neighbors(six_radius=9,five_radius=9,triple_radius=7):
    n = 21
    earlier, minimal, counts = {}, [], []
    for h,bound in ((3,5),(4,6),(5,five_radius),(6,six_radius),(7,10)):
        offsets = set(range(-triple_radius,triple_radius+1)) if h==3 else set(range(21)) if h==4 else set()
        patterns = {tuple((e+j)%n for j in range(h)) for e in offsets}
        for e in range(-bound,bound+1):
            for start in range(n):
                for direction in (-1,1):
                    def changed(site):
                        j = (site-start)%n
                        return (start+(j+direction)%4)%n if j<4 else site
                    patterns.add(tuple(changed((e+j)%n) for j in range(h)))
        new = [q for q in patterns if all(q[:w] not in earlier[w] for w in earlier)]
        earlier[h]=patterns
        minimal.extend(new)
        counts.append((len(patterns),len(new)))
    one = sum(factorial(n-len(q))//2 for q in minimal)
    intersections = []
    for d in range(1,11):
        total = 0
        for p in minimal:
            for q in minimal:
                shifted = tuple((x+d)%n for x in q)
                overlap = max(0,min(len(p)-d,len(q)))
                if p[d:d+overlap] != shifted[:overlap]:
                    continue
                m = len(p)+len(q)-overlap
                if len(set(p)|set(shifted))==m:
                    total+=factorial(n-m)//2
        intersections.append(total)
    lower = n*(one-sum(intersections))
    if five_radius==10:
        assert six_radius==10
    elif six_radius==9:
        assert counts == [(105,105),(167,22),(287,65),(343,0),(441,24)]
        assert (one,lower) == (340_718_218_070_630_400,5_162_147_257_070_018_880)
    else:
        assert six_radius==10 and counts == [(105,105),(167,22),(287,65),(378,23),(441,0)]
        assert (one,lower) == (340_732_210_186_368_000,5_162_207_919_885_394_560)
    print('Even ordered placements and new prefixes',counts,'one start',one,'all-start union at least',lower)
    return counts,one,lower


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('--tables',type=Path)
    args = ap.parse_args()
    boards = odd_layers()
    triple_receipts()
    even_neighbors()
    if args.tables:
        assert physical_methods(boards,args.tables,35) == {105:[0,0,2,2,1,0]}
        print('All five boards with a unique long run at adjacent distance 105 have exact distance 35.')
