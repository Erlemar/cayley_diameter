"""Refine the sharp-cap size threshold for a single nondivisible outgoing height."""

from collections import Counter
from functools import cache

from verify_compatible_stages import lower_gain
from wrapped4_one_residue import possible_radii


@cache
def compatible_populations(n, zeros):
    x = max(3,zeros)
    populations = [x]
    while 2*x <= n:
        x += lower_gain(n,x)
        if 3*x > 2*n:
            break
        populations.append(x)
    return tuple(populations)


@cache
def direct_populations(n, zeros):
    populations = []
    x = zeros
    while 3*x <= 2*n:
        populations.append(x)
        x += max(1,(x+4)//5-1)
    return tuple(populations)


def lower_capacity(s, eligible):
    """Largest total of lower fixed sites with each eligible incident sum at most one."""
    if not eligible:
        return 2*s
    if eligible == s:
        return s//2
    return 2*(s-eligible)-2+(eligible+2)//2


def remaining_case(n, maximum, defect):
    cap = (n*n//4+4)//3
    allowance = 3*cap-maximum*(n-maximum)+defect
    divisible = maximum % 3 == 0
    residue = (-defect) % 3 if divisible else maximum % 3
    if not residue:
        return None
    short = 14 if residue == 1 else 10
    support_limit = (4*defect+2)//3 if divisible else 2*defect

    for z in range(max(2,maximum-defect),n-1):
        if 3*z > 2*n:
            continue
        populations = compatible_populations(n,z)
        base = short+6 if not divisible else short+(24 if z >= 4 else 36)
        if base+6*(len(populations)-1) <= allowance:
            continue
        if z > 5 and short+6*len(direct_populations(n,z)) <= allowance:
            continue
        first_middle = max(0,maximum+1-z,0 if divisible else n-1-z)
        for middle in range(first_middle,min(n-z-1,support_limit)+1):
            winding = z+middle-maximum
            if not 1 <= winding <= defect:
                continue
            area = maximum*winding-defect
            if divisible:
                if not middle or not 3*(middle-1)+residue <= area <= (maximum-3)*middle+residue:
                    continue
                if 3*(middle-1) > (z+1)*winding+2:
                    continue
                demand = (n-z-middle)*max(2,maximum-middle)+2*middle-1
                if demand > z*(n-maximum):
                    continue
            else:
                if middle != n-z-1 or area % 3 or not 3*middle <= area <= (maximum-residue)*middle:
                    continue
                if 3*middle > z*winding or 3*(n-z) > z*(n-maximum):
                    continue
            prior = sum(v <= z+middle for v in populations[1:])
            if base+6*prior <= allowance:
                continue
            if z >= 3 and 10*(3-residue)+6*(1+prior) <= allowance:
                continue
            if z > 5:
                paid = sum(v <= z+middle for v in direct_populations(n,z))
                if short+6*paid <= allowance:
                    continue

            # With six original zeros, every distinct ordinary height can
            # be clipped uniformly; the exceptional row pays its short price once.
            clips = max(0,(allowance-short)//6) if z >= 6 else 0
            ordinary = middle-int(divisible)
            eligible = 0
            if clips:
                if ordinary < clips:
                    continue
                ordinary_area = area-residue if divisible else area
                numerator = 3*(clips+1)*ordinary+3*clips*(clips-1)//2-ordinary_area
                eligible = max(clips,-(-numerator//(3*clips)))
                if eligible > ordinary:
                    continue
            upper = min(support_limit,z+middle,defect+winding)
            for support in range(max(middle,winding+1),upper+1):
                lower = maximum+winding-support
                if lower > lower_capacity(support,support-middle+eligible):
                    continue
                return z,middle,winding,support
    return None


def main():
    counts = Counter()
    last = {}
    for n,maximum,defect in possible_radii(1000):
        if remaining_case(n,maximum,defect) is not None:
            counts[maximum % 3] += 1
            last[maximum % 3] = n
    print("Remaining numerical cases by maximum modulo three:",dict(sorted(counts.items())))
    print("Largest sizes:",dict(sorted(last.items())))
    assert last == {0:182,1:140,2:130}


if __name__ == "__main__":
    main()
