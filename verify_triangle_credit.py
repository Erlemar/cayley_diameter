"""Check the adjacent three-cycle credit and the central rational boxes."""
from fractions import Fraction as Q
from itertools import permutations
from verify_guarded_charts import chart_depths
from verify_sliding_arrow_bound import strict_crossings


def check_triangles():
    seams = colorings = triangles = 0
    for n in range(2, 10):
        for rest in permutations(range(1, n)):
            p = (0, *rest)
            inv = [0]*n
            for i, v in enumerate(p):
                inv[v] = i
            fixed = [i for i,v in enumerate(p) if i == v]
            types = ['F' if i == v else 'O' if i < min(v, inv[i]) else
                     'C' if i > max(v, inv[i]) else 'T' for i,v in enumerate(p)]
            gaps = [i for i in range(1,n) if 'F' not in types[i-1:i+1]]
            a = sum(types[i] == 'O' for i in gaps)
            b = sum(types[i-1] == 'C' for i in gaps)
            e = sum(types[i] == 'T' for i in gaps)
            h = types.count('T')
            z = sum(strict_crossings(p))
            ears = [i for i in gaps if p[i] == i-1 and p[i-1] == i]
            exposures = sum((i>=2 and p[i-2] == i-2)+(i+1<n and p[i+1] == i+1)
                            for i in ears)
            triples = [(i, 0 if p[i] == i+1 else 1) for i in range(n-2)
                       if (p[i:i+3] == (i+1,i+2,i) or p[i:i+3] == (i+2,i,i+1))]
            assert len(triples)+1 >= 2*len(gaps)-e-2*h-3*a-4*b-exposures-3*z
            seams += 1
            if not triples:
                continue
            up = {i for i, v in enumerate(p) if i < v}
            for mask in range(1 << len(fixed)):
                chosen = up | {i for j, i in enumerate(fixed) if mask >> j & 1}
                rows = chart_depths(p, chosen, 0)
                for i, side in triples:
                    stream = rows[side]
                    j = next(j for j, entry in enumerate(stream) if entry[0] == i+1)
                    left, right = stream[j:j+2]
                    assert (left[:2], right[:2]) == ((i+1, i), (i+2, i+1))
                    assert left[2] == right[2]
                colorings += 1
                triangles += len(triples)
    print('Fixed seams', seams, 'colorings with a triple', colorings, 'physical pairs', triangles)


def check_boxes():
    s = Q(17, 128)
    def exclude(f0, f1, h0, h1, v0, v1):
        if 2*f1+v1 < 1 or h0 > f1-s or v0 > 1-f0:
            return True
        d = max(0, 2*f0+v0-1)
        charge = h0*(2*h0+v0+2*d)/(6*f1)
        upper = min(1-f0-h0-v0-s, Q(1,3)-s-2*charge)
        a = (1-f1+h0)/2-v1-upper
        p = max(0, (h0-v1)/(16*f1), a/(16*f1-1),
                (a+(s-h1)/2)/(16*f1-Q(3,2)))
        rhs = Q(3,2)*(1-f1)+Q(5,2)*h0-3*v1+2*s-5*upper
        # For the second inequality substitute h1 in the additional s-h term.
        p = max(p, rhs/(96*f1-7), (rhs+Q(7,2)*(s-h1))/(96*f1-Q(21,2)))
        least_x = p + max(0, (s+p-h1)/2)
        return s+2*least_x > upper or 16*f0*p > h1

    pending = [((s,Q(1),Q(0),Q(1),Q(0),Q(1)),0)]
    nodes = depth = 0
    while pending:
        box, level = pending.pop()
        nodes += 1
        depth = max(depth, level)
        if exclude(*box):
            continue
        assert level < 40, box
        i = max((0,2,4), key=lambda j: box[j+1]-box[j])
        mid = (box[i]+box[i+1])/2
        left, right = list(box), list(box)
        left[i+1] = right[i] = mid
        pending.extend(((left,level+1),(right,level+1)))
    assert (nodes,depth) == (17195,35)
    r = 1/s-1
    contiguous = Q(1475,18)+Q(1906,9)*r+Q(4,3)
    local = Q(4223,36)+Q(1924,9)*r+r*r/16
    assert 16+28*r < 300 and 2*contiguous+310 < 4000
    assert local+2 < 2000 and Q(2504+1738*r,9)+32/s < 2000
    print('Rational boxes', nodes, 'depth', depth, 'physical coefficient', (1+s)/6)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    check_triangles()
    check_boxes()
