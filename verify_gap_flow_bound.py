"""Certify the unrestricted 3/16 and 14/75 slopes by counting adjacent gap types."""
from fractions import Fraction as Q
from itertools import permutations

from verify_guarded_charts import chart_depths
from verify_sliding_arrow_bound import strict_crossings


def diagram(p, check_colors):
    n = len(p)
    inverse = [0]*n
    for i, v in enumerate(p):
        inverse[v] = i
    types = ['F' if i == v else 'O' if i < min(v, inverse[i]) else
             'C' if i > max(v, inverse[i]) else 'T' for i, v in enumerate(p)]
    gaps = [(types[i-1], types[i]) for i in range(1, n) if 'F' not in types[i-1:i+1]]
    z = sum(strict_crossings(p))
    h = types.count('T')
    A = sum(t == 'O' for _,t in gaps)
    B = sum(t == 'C' for t,_ in gaps)
    E = sum(t == 'T' for _,t in gaps)
    CC, CT, TC, OT, OC = (gaps.count(tuple(pair)) for pair in ('CC','CT','TC','OT','OC'))
    ears = [i for i in range(1,n) if p[i] == i-1 and p[i-1] == i]
    exposed = sum((i>=2 and p[i-2] == i-2)+(i+1<n and p[i+1] == i+1) for i in ears)
    Y = sum(p[i:i+3] in ((i+1,i+2,i), (i+2,i,i+1)) for i in range(n-2))
    triples = sum(types[i:i+3] == ['O','T','C'] for i in range(n-2))
    assert 2*OC <= 2*z + exposed + A+B+1
    assert Y >= 2*TC-2*h+E-CT-z
    assert triples >= OT+TC-h and Y >= triples-z
    assert TC == len(gaps)-E-A-CC-OC
    colors = 0
    if check_colors:
        fixed = [i for i,v in enumerate(p) if i == v]
        movers = [i for i,v in enumerate(p) if i != v]
        up = {i for i,v in enumerate(p) if i < v}
        for mask in range(1 << len(fixed)):
            selected = up | {i for j,i in enumerate(fixed) if mask >> j & 1}
            rows = chart_depths(p, selected, 0)
            L = sum(types[b[0]] == 'C' and a[1] > b[1] for row in rows
                    for a,b in zip(row, row[1:]))
            for a,b in zip(movers, movers[1:]):
                if p[a] == b and p[b] == a and b-a > 2:
                    L -= len({i in selected for i in range(a+1,b)}) == 2
            base = types.count('C')-len(gaps)+A+E
            assert L >= base+max(0, 2*CC-z)
            colors += 1
    return (len(gaps), h, z, Y, exposed, A, B, E, CC, CT, TC, OT), colors


def check_gap_counts():
    diagrams = colors = 0
    for n in range(2,10):
        for rest in permutations(range(1,n)):
            p = (0,*rest)
            reflected = tuple((-p[-i]) % n for i in range(n))
            direct, count = diagram(p, n <= 8)
            reverse, _ = diagram(reflected, False)
            Z,h,z,Y,exposed,A,B,e,P,CT,TC,OT = (Q(a+b,2) for a,b in zip(direct,reverse))
            assert A == B and TC == OT and CT+TC <= e
            a0 = A + max(0, 2*P-z)
            delta = 2*z+exposed/2+Y+1
            assert 2*delta+5*a0 >= 2*Z-3*h+(h-e)
            assert 3*delta+6*a0 >= 3*Z-5*h+3*(h-e)
            assert Y >= 2*TC-h-z
            assert 2*delta+4*a0 >= 2*Z-3*h+2*(h-e)
            colors += count
            diagrams += 1
    print('Oriented seam pairs', diagrams, 'colored closing counts', colors, flush=True)


def check_boxes(common_center=False):
    s, tau = (Q(3,25) if common_center else Q(1,8)), Q(1,128)
    third_weight = Q(1,2) if common_center else Q(1,3)
    def excluded(f0, f1, h0, h1, v0, v1):
        d = max(0, 2*f0+v0-1)
        if 2*f1+v1 < 1 or v0 > 1-f0 or f1 < h0+d+2*s:
            return True
        charge = h0*(2*h0+v0+2*d)/(6*f1)
        upper = min(1-f0-h0-v0-s, Q(1,3)-s-2*charge)
        a = (1-f1+h0)/2-v1-upper
        rhs = (1-f1)/2+3*h0/2-v1+2*s-3*upper
        p = x = 0
        for _ in range(5 if common_center else 3):
            if f1 < h0+d+2*s+2*x:
                return True
            upper_ratio = 2*f1/(2*s+d+2*x-tau)
            lower_ratio = 2*f1/(f1-h0-tau)
            if upper_ratio < lower_ratio:
                return True
            assert upper_ratio >= lower_ratio > 2
            p = max(p, (h0-v1)/upper_ratio, a/(upper_ratio-1),
                    (a+(s-h1)/2)/(upper_ratio-Q(3,2)), rhs/(4*upper_ratio-5),
                    (rhs+5*(s-h1)/2)/(4*upper_ratio-Q(15,2)),
                    (s+third_weight*h0-upper)/(upper_ratio-2))
            extra = 2*s-(1-third_weight)*h1-upper
            if upper_ratio > 3:
                p = max(p, extra/(upper_ratio-3))
            elif extra > 0:
                return True
            x = p+max(0,(s+p-h1)/2)
            if s+2*x > upper or lower_ratio*p > h1:
                return True
        return False

    pending = [((2*s,Q(1),Q(0),Q(1),Q(0),Q(1)), 0)]
    nodes = depth = 0
    while pending:
        bounds, level = pending.pop()
        nodes += 1
        depth = max(depth, level)
        if excluded(*bounds):
            continue
        assert level < 40, bounds
        i = max((0,2,4), key=lambda j: bounds[j+1]-bounds[j])
        lo,hi = list(bounds),list(bounds)
        lo[i+1] = hi[i] = (bounds[i]+bounds[i+1])/2
        pending.extend(((lo, level+1), (hi, level+1)))
    assert (nodes,depth) == ((21025,36) if common_center else (5843,34))
    r = 1/s-1
    assert 2*(Q(1475,18)+Q(1906,9)*r+Q(4,3))+310 < 4000
    assert 16+28*r < 300 and Q(4223,36)+Q(1924,9)*r+r*r/16+2 < 2000
    assert (2504+1738*r)/9+32/s < 2000
    print('Rational boxes', nodes, 'depth', depth, 'physical slope', (1+s)/6)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    check_gap_counts()
    check_boxes()
    check_boxes(common_center=True)
