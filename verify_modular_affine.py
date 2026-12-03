"""Certify the physical radius of modular affine boards and their adjacent formula."""
from math import gcd
from pathlib import Path

from verify_interval_target_extrema import fast_defect


def base_defect(n, a):
    g = gcd(n, a-1)
    squares = sum((i+(a*i)%n-n)**2 for i in range(1, n))
    numerator = 3*n*(n-1) - n*(g*g-1) + 3*squares
    quotient, remainder = divmod(numerator, 6*n)
    assert not remainder
    return quotient


def rotation_maximum(n):
    top = n*n//4
    return (top+4)//3 - int(n%2 == 1 and n%3 != 0)


def turn(p, move):
    first = abs(move)-1
    assert 0 <= first < len(p)
    q = bytearray(p)
    for j in range(4):
        source = first+(j+(1 if move>0 else -1))%4
        q[(first+j)%len(p)] = p[source%len(p)]
    return bytes(q)


def replay(n, a, c, word):
    p = bytes((a*i+c)%n for i in range(n))
    for m in word:
        p = turn(p, m)
    assert p == bytes(range(n)), (n, a, c)


def signed_upper(n, a, c, q0):
    g = gcd(n, a-1)
    sign = (q0+c*(g-c))%2
    upper = 0
    for b in range(n):
        r = (c-b)%g
        score = b*(n-b) - q0 - r*(g-r)
        price = min((9*score+16*n+204)//27,
                    (45*score+67*n+1046+13*abs(n-2*b))//135)
        upper = max(upper, price)
    return upper-(upper-sign)%2


def eleven_site_reflection():
    n = 11
    identity = bytes(range(n))
    reflection = bytes((-i)%n for i in range(n))
    moves = [m for i in range(1,n+1) for m in (i,-i)]

    def ball(root):
        seen = {root}
        layer = {root}
        for _ in range(4):
            layer = {turn(p,m) for p in layer for m in moves} - seen
            seen.update(layer)
        assert len(seen)==72722
        return seen

    left, right = ball(identity), ball(reflection)
    assert not left.intersection(right)
    assert all(turn(p,m) not in right for p in left for m in moves)
    replay(n,10,0,[4,4,-5,4,8,9,-11,9,6,-4,-11])
    print('Eleven-site reflection has distance 11; each radius-four ball has 72,722 states.')


def verify():
    path = Path(__file__).with_name('modular_affine_words.txt')
    words = {}
    for line in path.read_text().splitlines():
        n, a, c, *moves = map(int, line.split())
        assert (n,a,c) not in words
        words[n,a,c] = moves
    direct = classes = boards = replays = turns = 0
    needed = set()
    for n in range(9, 240):
        if n == 10:
            continue
        top = n*n//4
        cap = (top+4)//3
        target = rotation_maximum(n)
        # Check the upper and attainment claim for the rotations directly from (53).
        rotation_costs = []
        for b in range(n):
            area = b*(n-b)
            extra = 2 if min(b,n-b)==1 and (n-1)%3 else 0
            rotation_costs.append(area//3 + area%3 + extra)
        assert max(rotation_costs) == target
        if n>=13 and n%2 and target<cap:
            h = n//2
            linear = lambda s: (s*(s-1)//2+4)//3
            assert linear(h)+linear(h+1) <= target
        for a in range(1, n):
            if gcd(n,a)>1:
                continue
            g = gcd(n,a-1)
            q0 = base_defect(n, a)
            if n<=45:
                for c in range(n):
                    r = c%g
                    p = tuple((a*i+c)%n for i in range(n))
                    assert fast_defect(p) == q0+r*(g-r)
                    direct += 1
            if a in (1,n-1):
                continue
            assert 24*q0 >= n*n-24*1661
            classes += g
            boards += n
            if n<=20 and target==cap:
                continue
            if n>=12 and (9*(top-q0)+16*n+204)//27<=target:
                continue
            for c in range(g):
                if n>=12 and signed_upper(n,a,c,q0)<=target:
                    continue
                needed.add((n,a,c))
                word = words[n,a,c]
                assert len(word)<=target
                # Conjugate by each distinct source rotation and replay all physical turns.
                for seam in range(n//g):
                    shift = (c+(1-a)*seam)%n
                    changed = [(1 if m>0 else -1)*(1+(abs(m)-1+seam)%n) for m in word]
                    replay(n,a,shift,changed)
                    replays += 1
                    turns += len(word)
    assert set(words)==needed
    print('Direct shifted defects',direct,'non-dihedral conjugacy classes',classes,'boards',boards)
    print('Representative words',len(needed),'translated replays',replays,'physical turns',turns)
    # Beyond 239 the quadratic gap grows faster than the allowance in (109).
    assert 9*(240**2-24*1661) >= 24*(16*240+204)
    assert 9*(2*240+1) >= 24*16
    print('Analytic tail from 240; sharp non-dihedral limsup 5/72.')
    eleven_site_reflection()


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    verify()
