"""Check the discrepancy identity and the physical bound for circular four-cycles."""
from itertools import permutations
from fractions import Fraction
from verify_interval_target_extrema import fast_defect


def errors(p):
    """Each entry is n times the anchored rectangle's signed error."""
    n = len(p)
    rows = [[0]*n]
    seen = [False]*n
    for u,y in enumerate(p[:-1],1):
        seen[y] = True
        count = 0
        row = []
        for v in range(n):
            row.append(n*count-u*v)
            count += seen[v]
        rows.append(row)
    return rows


def source_discrepancy(p):
    """n times the largest error over source prefixes and circular target intervals."""
    return max(max(row)-min(row) for row in errors(p))


def verify():
    tests = shifted = 0
    for n in range(2,9):
        top = n*n//4
        for p in permutations(range(n)):
            D = source_discrepancy(p)
            if n <= 6:
                direct = max(abs(n*sum((v-start)%n<w for v in p[:u])-u*w)
                             for u in range(n) for start in range(n) for w in range(n+1))
                assert D == direct
            best = 0
            for b in range(n):
                y = tuple((v-b)%n for v in p)
                arr = errors(y)
                assert max(max(row)-min(row) for row in arr) == D
                # Multiply the claimed centered-Q identity by 12 n^2.
                expression = sum(n*(arr[u][y[u]]-arr[u][u])+sum(arr[u])-n*arr[u][u]
                                 for u in range(1,n))
                q = fast_defect(y)
                assert 12*expression == n*n*(12*q-(n*n-1))
                assert abs(n*(12*q-(n*n-1))) <= 24*(n-1)*D
                best = max(best,b*(n-b)-q)
                shifted += 1
            assert abs(n*(12*(top-best)-(n*n-1))) <= 24*(n-1)*D
            if n<=6:
                # Each choice of source seam yields the same physical adjacent metric.
                for seam in range(n):
                    v = tuple((p[(i+seam)%n]-seam)%n for i in range(n))
                    assert abs(n*(12*(top-best)-(n*n-1))) <= 24*(n-1)*source_discrepancy(v)
            tests += 1
    print('Labeled boards',tests,'relative-width identities',shifted,flush=True)
    for n in (100,1000,10000,1000000):
        top = n*n//4
        cap = (top+4)//3
        overhead = min(Fraction(16*(n-1)+220,9), Fraction(67*n+1046+13*(n%2),45))
        threshold = (3*(cap+1)-top+Fraction(n*n-1,12)-overhead)/(2*(n-1))
        print('Size, cap, discrepancy must be at least this large for a violation',
              n,cap,threshold,flush=True)
    for k in range(2,24):
        for w in range(2,24):
            n = k*w
            for length in range(n+1):
                for q in range(k+1):
                    part = length%k
                    error = max(min(q,part)*k-q*part, q*part-max(0,q+part-k)*k)
                    assert 4*error<=k*k
                for local_sites in {length//k,(length+k-1)//k}:
                    for r in range(w+1):
                        error = max(min(r,local_sites)*w-r*local_sites,
                                    r*local_sites-max(0,r+local_sites-w)*w)
                        assert 4*error<=w*w
    print('All residue-block discrepancy envelopes checked through 23 by 23.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    verify()
