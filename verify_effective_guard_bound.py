"""Finite unrestricted bounds for wrapped four-cycles. Run with assertions enabled."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from math import isqrt
from random import Random

from verify_guarded_charts import chart_depths, defect
from verify_sliding_arrow_bound import triangular_root, widths
from verify_two_guard_descent_bound import diagonal_type


def fixed_errors(r):
    # Threefold excess. The first coloring counts exposed reciprocal pairs.
    contiguous = Q(1475, 18) + Q(1906, 9)*r
    localized = Q(4009, 36) + Q(1918, 9)*r + r*r/36
    return contiguous, localized


def check_colored_charts():
    cases = exposures = reversed_triples = 0
    for n in range(2, 9):
        for p in permutations(range(n)):
            m, h, u, empty, ears, _, _ = diagonal_type(p)
            fixed = [i for i, v in enumerate(p) if i == v]
            up = {i for i, v in enumerate(p) if i < v}
            exposed = [i for i in range(1, n-1)
                       if p[i-1] == i-1 and p[i] == i+1 and p[i+1] == i]
            triples = [i for i in range(n-2)
                       if p[i] == i+2 and p[i+1] == i+1 and p[i+2] == i]
            for mask in range(1 << len(fixed)):
                first = up | {i for j, i in enumerate(fixed) if mask >> j & 1}
                bands = chart_depths(p, first, 0)
                descent = sum(a[1] > b[1] for band in bands for a, b in zip(band, band[1:]))
                assert 2*(descent+empty) >= m-h
                assert 2*(m-2*descent-u-empty) <= 1+2*h+ears[1]+2*ears[2]
                for i in exposed:
                    band = bands[int(i-1 not in first)]
                    j = next(k for k, row in enumerate(band) if row[0] == i+1)
                    assert j and band[j-1][:2] == (i-1,i-1) and band[j][1] == i
                    assert band[j-1][2] == band[j][2]
                    exposures += 1
                for i in triples:
                    band = bands[int(i+1 not in first)]
                    j = next(k for k, row in enumerate(band) if row[0] == i+2)
                    assert j and band[j-1][:2] == (i+1,i+1) and band[j][1] == i
                    assert band[j][2] == band[j-1][2]-1
                    reversed_triples += 1
                assert len(triples)<=descent
                cases += 1
    return cases, exposures, reversed_triples


def check_empty_gaps():
    seams = colored = 0
    long_same_color = long_mixed_color = third_witnesses = 0
    for n in range(2, 10):
        minima = {}
        for order in permutations(range(1, n)):
            p = (0, *order)
            m, h, u, empty, ears, y, _ = diagonal_type(p)
            if m == 0:
                continue
            inverse = [0]*n
            for i, j in enumerate(p):
                inverse[j] = i
            sites = [i for i in range(n) if p[i] != i]
            gaps = [(a, b) for a, b in zip(sites, sites[1:]) if b == a+1]
            opening = {i for i in sites if i < min(p[i], inverse[i])}
            closing = {i for i in sites if i > max(p[i], inverse[i])}
            right = sum(b not in closing for a, b in gaps)
            left = sum(a not in opening for a, b in gaps)
            reflected = [(-p[-i % n]) % n for i in range(n)]
            reflected_inverse = [(-inverse[-i % n]) % n for i in range(n)]
            assert left == sum(reflected[i-1] != i-1 and reflected[i] != i
                               and i <= max(reflected[i], reflected_inverse[i])
                               for i in range(1,n))
            other = sum(a not in opening or b not in closing for a,b in gaps)
            reciprocal = sum(p[a]==b and p[b]==a for a,b in gaps)
            strict = (u-h)//2
            cc = [(a,b) for a,b in gaps if a in closing and b in closing]
            oo = sum(a in opening and b in opening for a,b in gaps)
            missed = sum(s[a] < s[b] for s in (p,inverse) for a,b in cc)
            assert missed <= min(strict,2*len(cc))
            # Every empty exterior side of a reciprocal ear either belongs
            # to an OO/CC gap or to a gap with both endpoint tests failing.
            double_bad = sum(a not in opening and b not in closing for a,b in gaps)
            assert 2*reciprocal <= (ears[1]+2*ears[2]+oo+len(cc)+2*double_bad+1)
            assert 2*empty <= 2*(left+right)+ears[1]+2*ears[2]+oo+len(cc)+2*strict+1
            assert len(gaps) == empty and 0 <= empty-other-reciprocal <= strict
            assert 2*reciprocal <= ears[1]+2*ears[2]+2*other+1
            assert 2*empty <= 4*(left+right)+ears[1]+2*ears[2]+2*strict+1
            fixed = [i for i in range(n) if p[i] == i]
            f = len(fixed)
            d = n-2*m+empty
            if h <= f:
                lam = 1-Q(h,f)
                surplus = Q(h*(empty+2*d+2*h+6*strict),6*f) + 2*lam*strict/3
                assert 0 <= y <= d
                assert surplus + lam*y/12 >= Q(h*h,3*f) + Q(y,12)
                assert Q(h*h,3*f) >= Q(h,12) - Q(f,192)
                # The full remainder in (564), before averaging over fixed seams.
                charge = surplus + lam*y/12
                assert (12*f*charge - 4*h*h - h*(2*empty+3*d) - f*y
                        == h*(d-y) + (8*f+4*h)*strict)
            up = {i for i in sites if p[i]>i}
            nonempty_ears = [(a,b) for a,b in zip(sites,sites[1:])
                             if b>a+1 and p[a]==b and p[b]==a]
            third = set(sites) - opening - closing
            eligible = {b for b in third if b and p[b-1] == b-1}
            empty_third = sum(b in third for _,b in gaps)
            assert len(third) == h and len(eligible) == h-empty_third
            assert 0 <= empty_third <= right <= empty
            best = best_ear = n
            for mask in range(1 << len(fixed)):
                selected = up | {i for j,i in enumerate(fixed) if mask >> j & 1}
                bands = chart_depths(p,selected,0)
                drops = {(i, b[0]) for i, band in enumerate(bands)
                         for a,b in zip(band,band[1:]) if a[1]>b[1]}
                descents = sum(b in closing for _,b in drops)
                for b in eligible:
                    band = int(inverse[b] > b)
                    if (b-1 in selected) == (band == 0):
                        assert (band,b) in drops
                        third_witnesses += 1
                assert 2*(descents+empty-right) >= m-h
                assert 2*(descents+empty-right-2*len(cc)+missed) >= m-h
                best = min(best,descents)
                mixed = 0
                for a,b in nonempty_ears:
                    interiors = {i in selected for i in range(a+1,b)}
                    mixed += len(interiors)==2
                    if b-a>=3:
                        long_same_color += len(interiors)==1
                        long_mixed_color += len(interiors)==2
                    for chosen in interiors:
                        band = bands[int(not chosen)]
                        end = next(j for j,row in enumerate(band) if row[0]==b)
                        before, closing_row = band[end-1], band[end]
                        assert before[0] == before[1] and a<before[0]<b and closing_row[1]==a
                        if len(interiors)==1:
                            assert before[2] == closing_row[2]+1
                            if b-a == 2:
                                assert before[1] == closing_row[1]+1
                            else:
                                previous = band[end-2]
                                assert previous[:2] == (b-2,b-2)
                                assert before[:2] == (b-1,b-1)
                                assert previous[2] == before[2]
                effective = descents-mixed
                assert 2*(m-effective-u-empty) <= 1+2*h+ears[1]+2*ears[2]+2*len(nonempty_ears)
                assert 2*(m-2*effective-u-empty) <= 1+2*h+ears[1]+2*ears[2]
                assert 2*(effective+empty-right-2*len(cc)+missed) >= m-h
                assert 2*(effective+empty-empty_third) >= m-h
                best_ear = min(best_ear,effective)
                colored += 1
            minima[p] = best, ears[1]+2*ears[2], m-u-empty, best_ear
            seams += 1
        for p, (best, exposures, rhs, best_ear) in minima.items():
            reflected = tuple((-p[-i % n]) % n for i in range(n))
            other, other_exposures, other_rhs, other_ear = minima[reflected]
            assert rhs == other_rhs
            assert 4*(best+other)+exposures+other_exposures+2 >= 4*rhs
            assert 4*(best_ear+other_ear)+exposures+other_exposures+2 >= 4*rhs
    assert long_same_color and long_mixed_color and third_witnesses
    return seams, colored, long_same_color, long_mixed_color, third_witnesses


def check_changed_quotas():
    rng = Random(5416)
    cases = repairs = 0
    for _ in range(260):
        n = rng.randint(28, 83)
        sites = sorted(rng.sample(range(1, n), rng.randint(8, n-10)))
        values = sites[:]
        rng.shuffle(values)
        p = list(range(n))
        for i, v in zip(sites, values):
            p[i] = v
        fixed = [i for i, v in enumerate(p) if i == v]
        up = {i for i, v in enumerate(p) if i < v}
        down = {i for i, v in enumerate(p) if v < i}
        start, end = fixed[5], fixed[-2]
        prefix, suffix = start+1-6, n-end-2
        inner = sum(i <= start and p[i] <= start for i in up | down)
        q = defect(p)
        for j in range(4):
            for first_quota in (j, len(fixed)-j):
                b = len(up)+first_quota
                if min(b,n-b) < 4:
                    continue
                left = first_quota < 4
                original = up if left else down
                change = sorted(original, key=lambda i: abs(p[i]-i))[:4-j]
                assert len(change) == 4-j
                t = abs(2*b-n)
                assert max(abs(p[i]-i) for i in change) <= t+6+triangular_root(q)
                moving = up ^ set(change)
                middle_count = b-len(moving)-4
                assert 0 <= middle_count <= len(fixed)-8
                middle = set(fixed[6:-2][:middle_count])
                base = None
                for phase in range(3):
                    chosen = moving | middle | set(fixed[:2+phase]) | set(fixed[len(fixed)-(2-phase):])
                    assert len(chosen) == b
                    bands = chart_depths(p, chosen, 0)
                    area = sum(d for band in bands for _, _, d in band)
                    assert area <= b*(n-b)-q+2*sum(abs(p[i]-i) for i in change)
                    ends = isolated = 0
                    good = []
                    for sign, band in enumerate(bands):
                        stream = []
                        for coord, source, depth in band:
                            if coord <= start or coord >= end:
                                ends += 1
                            elif source <= start or source >= end:
                                isolated += 1
                            else:
                                stream.append((coord, source, depth+(1-2*sign)*phase))
                        good.append(stream)
                    assert ends <= 8+inner+2*suffix+len(change)
                    assert isolated <= 2*(prefix-inner)+len(change)
                    if base is None:
                        base = good
                    assert good == base
                cases += 1
                repairs += len(change)
    return cases, repairs


def check_local_fixed_sites():
    # Sorting target values inside the interval leaves its incoming sources unchanged.
    cases = swaps = 0
    for n in range(2, 8):
        for p in permutations(range(n)):
            for a in range(n):
                for b in range(a+1, n+1):
                    sites = [i for i in range(a, b) if a <= p[i] < b]
                    current = list(p)
                    strict = sum(i < v for i, v in enumerate(current)), sum(i > v for i, v in enumerate(current))
                    for i in sites:
                        j = current[i]
                        if j == i:
                            continue
                        assert a <= j < b
                        k = current.index(i)
                        current[i], current[k] = i, j
                        swaps += 1
                    assert all(current[i] == i for i in sites)
                    assert {i for i in range(n) if a <= current[i] < b} == {i for i in range(n) if a <= p[i] < b}
                    assert sum(i < v for i, v in enumerate(current)) <= strict[0]
                    assert sum(i > v for i, v in enumerate(current)) <= strict[1]
                    cases += 1
    return cases, swaps


def check_analytic_constants():
    # The constant in the four-arrow inequality comes from all crossing counts.
    u4 = widths(3, 2500)
    constant = max(Q(88,9)+40+8*(2*w-1)+4*triangular_root(z)-z for z,w in enumerate(u4))
    assert constant == Q(5758,9)
    assert 2450**2 > 6*1000**2 and 1415**2 > 2*1000**2
    assert 16*2450+4*1415 < 45000
    assert Q(88,9)+40+8*27+4+45*50-2500 < constant
    e1,e2 = fixed_errors(Q(4))
    assert (5*e1+e2)/6+Q(5,24) <= 1600
    assert Q(2400,18)+Q(1490,3) < 1600
    # The four upper bounds on S have coefficients for (m,F,u,d,D,k,A).
    # The first is doubled. Their sum bounds 5S by n-3k-2A/3.
    constraints = ((Q(1,2),0,-Q(1,2),0,0,-1,-Q(1,3)),
                   (0,1,-1,-1,-1,-1,-Q(1,3)),
                   (0,0,1,0,1,0,-Q(1,3)),
                   (0,0,1,1,0,0,Q(2,3)))
    assert tuple(2*v[0]+sum(v[1:]) for v in zip(*constraints)) == (1,1,0,0,0,-3,-Q(2,3))
    assert fixed_errors(Q(5))[0]+Q(4,3)+Q(1,4)<1143
    assert Q(1920,2)+constant < 1600
    assert Q(604+4*1738,9) < 1600
    # For a deficient seam replace up to four shortest arrows and complete the square.
    assert max(Q(17*t,2)-t*t//4 for t in range(36)) == Q(145,2)
    repaired = Q(1316,9)+48+8+3+Q(145,2)
    assert repaired <= Q(2504,9)
    a = (1-Q(1738,1921))/9
    assert Q(2504-1738,9)+16/a < 1600
    # The reflected window uses sqrt(2) <= 1.415. Check its four- and eight-arrow prices.
    root2 = Q(1415,1000)
    assert root2**2 > 2
    assert Q(88,9)+40+8*21+4 < 222 and 16+20*root2 <= Q(443,10)
    assert Q(1316,9)+120+48+64+8 < 387
    assert 16*46+8 < 40**2 and 32*(1+root2) < 80
    assert 70*46+387+320*root2 <= 4060 and 140*(1+root2)+8*root2 < 350
    assert (9*Q(443,10)+350)/10 < 75
    assert Q(1950,2)+Q(9*222+4060,10)+Q(75**2,4) < 3000
    assert Q(9,10)*Q(11,18)+Q(1,10)*Q(1,2) == Q(3,5)
    # At high F the short-arrow and sufficient-quota bounds suffice.
    assert Q(1738,9*1950) < Q(1,10)
    intercept = 152-Q(422,9)
    assert max(975, Q(6*1738,9))+intercept < 1300
    assert Q(604+5*1738,9) < 1100 and Q(2504+5*1738,9)+160 < 1500
    assert Q(2400,90)+1600 < 3000
    # Fifteen four-arrow prices and two eight-arrow prices give the refined slope.
    slope = Q(61,102)
    assert (15*Q(11,18)+2*Q(1,2))/17 == slope
    assert Q(1970,2)+Q(15*222+2*4060,17)+(15*Q(443,10)+700)**2/(4*17**2) < 3270
    assert Q(1738,9*1970) < slope-Q(1,2) and Q(7,12)<slope
    assert Q(2504+5*1738,9)+16/(slope-Q(1,2)) < 1500
    assert 985+intercept < 1300 and Q(1,12)+Q(1,2)-slope == -Q(1,68)
    e1,e2 = fixed_errors(Q(5))
    assert (16*(e1+Q(4,3))+e2)/17+Q(1,4) < 1150
    assert (Q(2,3)+Q(3,2)+8)/17 == slope
    # Empty closing--closing gaps add two comparisons, except for distinct
    # strict crossings. Together with the ear side count they give L >= S.
    slope = Q(7,12)
    assert (Q(2,3)+Q(1,2))/2 == slope
    assert (e1+Q(4,3)+e2)/2+Q(1,8) < 1200
    assert (3*Q(11,18)+Q(1,2))/4 == slope
    assert 1160+Q(3*222+4060,4)+((3*Q(443,10)+350)/4)**2/4 < 6000
    assert Q(1738,9*2320) <= slope-Q(1,2)
    assert 1160+intercept < 1300 and 6*Q(1738,9)+intercept < 1300
    assert Q(1,12)+Q(1,2) == slope
    assert Q(2504+5*1738,9)+16/(slope-Q(1,2)) < 1500
    # Retain Y, A and the h*(Z+2d) term in the localized coloring.
    slope = Q(81,140)
    assert Q(2,3)+Q(1,192) == Q(43,64)
    assert Q(1,2)+Q(1,12)+Q(2,192) == Q(19,32)
    assert (Q(43,64)+Q(19,32))/(1+2*Q(19,32)) == slope
    e1 = fixed_errors(Q(6))[0] + Q(4,3)
    efull = Q(4223,36)+Q(1924*6,9)+Q(36,16)
    assert Q(652,9)+12+Q(80,3)+Q(10,3)+Q(3,2)+1+Q(1,4) <= Q(4223,36)
    assert (19*e1+16*efull)/35+Q(19,140) == Q(27523,20) < 1400
    assert (99*Q(11,18)+41*Q(1,2))/140 == slope
    cost = 1230+Q(99*222+41*4060,140)+((99*Q(443,10)+41*350)/140)**2/4
    assert cost < 3*2352
    assert Q(1738,9*2460) < slope-Q(1,2)
    assert Q(1,14)+Q(1,2)-slope == -Q(1,140)
    assert 1230+intercept < 1500 and 7*Q(1738,9)+intercept < 1500
    assert Q(4,7)<slope and Q(2504+6*1738,9)+16/(slope-Q(1,2)) < 1800
    assert 1600+2400*(Q(11,18)-slope) < 1800
    # In (565) the limiting S/n solves 18*x*x+4*x-1=0.
    # Bound sqrt(22) from below to price the sparse-site mixture rationally.
    rootlo = Q(46904,10000)
    assert rootlo**2 < 22 < (rootlo+Q(1,10000))**2
    xlo = (rootlo-2)/18
    slo = (1+xlo)/2
    weight = (rootlo-2)/4
    assert (slo-Q(1,2))*9 == weight and Q(1738,9*2585)<slo-Q(1,2)
    cost = Q(2585,2)+weight*222+(1-weight)*4060+(weight*Q(443,10)+(1-weight)*350)**2/4
    assert cost < 3*2661
    assert Q(4,7)<slo and Q(2504+6*1738,9)+16/(slo-Q(1,2)) < 1800
    assert max(Q(2585,2),7*Q(1738,9))+intercept < 1500
    assert 1600+2400*(Q(11,18)-slo) < 1800
    assert max(e1+Q(1,4), (e1+efull)/2+Q(1,8)) < 1500
    # Check both pieces of the elimination of F and both pieces of the
    # elimination of H against the original rational charge.
    for s in map(Q,range(5)):
        for h in map(Q,range(13)):
            for w in (max(Q(0),s-h), max(Q(0),s-h)+Q(5,2)):
                den = 20+h+2*s+w
                f0 = den/3
                endpoint = w/2 + h*(4*h+20-4*s-2*w)/(6*den)
                assert endpoint >= 20*s/(6*(20+3*s))
                for f in {f0/2, f0, (20+f0)/2}:
                    d0 = max(0,(3*f-den)/2)
                    value = w/2 + h*(2*h+20-2*f+3*d0)/(6*f)
                    assert value >= endpoint
    # Equation (571) counts third-site descents in both colorings.
    target = Q(1,7)
    assert (Q(30000,56)-8)**2 >= 8*30000
    assert target*(2-target)/(1-target)**2 == Q(13,36) < Q(1,2)
    assert target/3+target**2/(1-target) == Q(1,14) < Q(1,8)
    assert target/(1-target) < Q(2,3)
    assert target**2/(1-target) == Q(1,42)
    assert Q(2,3)-target/2-Q(1,42) == Q(4,7) == (1+target)/2
    weight = Q(9,14)
    assert weight*Q(11,18)+(1-weight)/2 == Q(4,7)
    error = 1352+222*weight+4060*(1-weight)+(Q(443,10)*weight+350*(1-weight))**2/4
    assert error == Q(692556769,78400) < 3*2945
    assert Q(1738,9*2704) < Q(1,14)
    assert max(Q(2704,2),7*Q(1738,9))+intercept < 1500
    assert Q(2504+6*1738,9)+16/Q(1,14) < 1800
    assert max(e1+Q(9,4),efull+2) < 1500
    assert 2482+30000*(Q(5,26)-Q(4,21)) < 2945
    # Check the decomposition of the two fractional rewards exactly.
    for eta in (Q(0),target/2,target):
        v = eta**2/(1-eta)
        for z in (0,eta,2*eta,3*target):
            for d in (0,target/2,target):
                twice_f = 1+d-z
                score = eta*(2*eta+z+2*d)/3+max(Q(0),eta-z)/8
                remainder = (z-eta)*(eta/3+v) + max(Q(0),eta-z)/8 + d*(2*eta/3-v)
                assert score-v*twice_f == remainder >= 0
    # Variables in the order (n,F,H,d,S,l). Z=n-2F+d.
    deficit = (-2,5,-4,-5,0,0)
    bounds = ((1,-3,1,2,2,2), (0,0,1,1,-1,2), (1,0,0,0,-5,0), (0,0,1,0,0,0))
    cert = tuple(5*a+5*b+c+2*h for a,b,c,h in zip(*bounds))
    assert cert == tuple(-3*v+(20 if i==5 else 0) for i,v in enumerate(deficit))
    assert Q(1,4)*Q(20,3)/12 == Q(5,36) < Q(1,2)
    slope = Q(15,26)
    assert (Q(2,3)+Q(7,12))/(1+2*Q(7,12)) == slope
    assert (7*e1+6*efull)/13+Q(7,52) < 1400
    assert (9*Q(11,18)+4*Q(1,2))/13 == slope
    cost = 1256+Q(9*222+4*4060,13)+((9*Q(443,10)+4*350)/13)**2/4
    assert cost == Q(503275369,67600) < 3*2482
    assert Q(1738,9*2512) < slope-Q(1,2) and 1256+intercept < 1500
    assert Q(1,14)+Q(1,2)-slope < 0 and 7*Q(1738,9)+intercept < 1500
    assert Q(4,7)<slope and Q(2504+6*1738,9)+16/(slope-Q(1,2)) < 1800
    assert 1600+2400*(Q(11,18)-slope) < 1800
    # Short terminal transpositions in the direct physical preparation, on six sites.
    for distance, order in enumerate((
            ((0,1),(2,1),(1,1),(2,1),(2,1)),
            ((0,1),(1,1),(2,1),(0,3),(2,3)),
            ((0,1),(1,1),(0,1),(1,1),(1,1))), 1):
        board = list(range(6))
        for start, shift in order:
            part = board[start:start+4]
            board[start:start+4] = part[shift:]+part[:shift]
        goal = list(range(6))
        goal[0], goal[distance] = goal[distance], goal[0]
        assert board == goal


@lru_cache(maxsize=1)
def check_third_incidence():
    """Verify the normalized central inequality in (572) with rational arithmetic."""
    s = Q(2,15)
    assert (Q(130000,120)-8)**2 >= 8*130000
    assert Q(1,2)+s/2 == Q(17,30)
    assert Q(2,3)-Q(1,10) == Q(17,30)
    assert Q(3,5)*Q(11,18)+Q(2,5)*Q(1,2) == Q(17,30)
    sparse = 1450+Q(3,5)*222+Q(2,5)*4060+(Q(3,5)*Q(443,10)+Q(2,5)*350)**2/4
    assert sparse == Q(101444241,10000) < 3*3382
    assert Q(1738,9*2900) < Q(1,15)
    intercept = 152-Q(422,9)
    assert max(1450, Q(1738,9)/s)+intercept < 1700
    ratio = Q(13,2)
    assert Q(2504+1738*ratio,9)+240 < 1800
    cont, _ = fixed_errors(ratio)
    local = Q(4223,36)+Q(1924,9)*ratio+ratio**2/16
    assert max(cont+Q(4,3)+Q(9,4),local+2) < 1600
    assert 2945+130000*(Q(4,21)-Q(17,90)) < 3382

    low, high = Q(39,100), Q(41,100)
    # In this slab the square expansion prices the common zero exactly.
    assert Q(3,10)+Q(7,2)*(low-Q(2,5)) > 0
    assert Q(3,10)+Q(7,2)*(high-Q(2,5)) < 9*high/(32*high-3)
    for f in (low,Q(2,5),high):
        for h in (Q(0),Q(1,10),Q(1,4)):
            delta, w = f-Q(2,5), f+2*h-Q(3,5)
            assert (2*h*h+h*(1-5*f)+f/5 ==
                    w*w/2+3*delta*delta-(Q(3,10)+Q(7,2)*delta)*w)

    def excluded(f0,f1,h0,h1,v0,v1):
        if low <= f0 and f1 <= high:
            return True
        if 2*f1+v1 < 1 or h0 > f1-s or v0 > 1-f0:
            return True
        d0 = max(Q(0),2*f0+v0-1)
        charge = h0*(2*h0+v0+2*d0)/(6*f1)
        upper = min(1-f0-h0-v0-s,Q(1,5)-2*charge)
        a = (1-f1+h0)/2-v1-upper
        p0 = max(Q(0),(h0-v1)/(16*f1),a/(16*f1-1),
                 (a+(s-h1)/2)/(16*f1-Q(3,2)))
        x0 = p0+max(Q(0),(s+p0-h1)/2)
        return s+2*x0 > upper

    pending = [((s,Q(1),Q(0),Q(1),Q(0),Q(1)),0)]
    visited = depth = 0
    while pending:
        box, level = pending.pop()
        visited += 1
        depth = max(depth,level)
        if excluded(*box):
            continue
        assert level < 32, 'Unresolved rational box'
        i = max((0,2,4),key=lambda j: box[j+1]-box[j])
        mid = (box[i]+box[i+1])/2
        left, right = list(box), list(box)
        left[i+1] = right[i] = mid
        pending.extend(((left,level+1),(right,level+1)))
    assert (visited,depth) == (9713,31)
    return visited,depth


def middle_lines():
    # x=2q/(n-2q). Endpoints bound slopes and intercepts separately.
    lines = []
    for i in range(1000):
        a = 4+Q(27*i,1000)
        b = a+Q(27,1000)
        lines.append((-(a-2)/(6*(1+a)), (604+1738*b)/9,
                      (8-a)/(18*(1+a)), Q(412,9)+12*b))
    return lines


def outer(nlo, nhi, delta, budget):
    # Certify C+delta*n <= budget throughout a size interval, C=3*d4-T-2n/3.
    assert nlo >= 4000
    for slope, intercept in ((-Q(8,9),Q(229,9)), (-Q(23,576),Q(5758,9)),
                             (-Q(23,576),Q(3760,9)), (-Q(1,18),Q(4093,9))):
        s = slope+delta
        if s > 0 and nhi is None:
            return False
        if s*(nhi if s>0 else nlo)+intercept > budget:
            return False
    for a, i, b, j in middle_lines():
        a, b = a+delta, b+delta
        def bound(n):
            return min(a*n+i,b*n+j)
        if bound(nlo)>budget or (nhi is not None and bound(nhi)>budget):
            return False
        if nhi is None and min(a,b)>0:
            return False
        if a != b:
            meet = (i-j)/(b-a)
            if meet>=nlo and (nhi is None or meet<=nhi) and bound(meet)>budget:
                return False
    return True


def central(nlo, nhi, delta, budget):
    # Normalize all counts by n. The wanted upper bound is
    # (2/3-delta)*n+budget for the threefold excess above T.
    def quotient(num, upper):
        if (num>0)==upper:
            return num/nlo
        return Q(0) if nhi is None else num/nhi

    def exclude(ml, mh, depth):
        fmax = 1-ml
        e1, e2 = fixed_errors(mh/(1-mh))
        # Contiguous coloring with both types of physical neighboring comparison.
        if quotient(e1+Q(4,3)+Q(1,4)-budget, True) <= Q(1,15)-delta:
            return True
        gap_cost = (16*(e1+Q(4,3))+e2)/17+Q(1,4)
        if quotient(gap_cost-budget, True) <= Q(7,102)-delta:
            return True
        s = Q(1,3)-2*delta+quotient(2*(budget-e1)-Q(1,2), False)
        p = delta+quotient(e2-budget, True)
        umax = min(mh-2*s, fmax-s, Q(4,5)-ml, 1-4*s)
        if fmax < 2*s or umax < 0:
            return True
        # Minimum of u^2/(3F)+(s-u)_+/2 on [0,umax], with F <= fmax.
        u = min(umax, max(Q(0),s), 3*fmax/4)
        if u*u/(3*fmax)+max(Q(0),s-u)/2 > p:
            return True
        if depth == 15:
            return False
        mid = (ml+mh)/2
        return exclude(ml,mid,depth+1) and exclude(mid,mh,depth+1)
    return exclude(Q(0),Q(4,5),0)


def old_bound(n):
    return (3*(n*n//4)+2*n+1490)//9


def certify_all(denominator, constant):
    delta, budget = Q(3,denominator), Q(3*constant)
    start = int((budget-Q(1490,3))/delta)
    assert start>=4000
    slope = Q(2,9)-Q(1,denominator)
    for n in range(12,start):
        assert old_bound(n) <= (Q(n*n//4,3)+slope*n+constant).__floor__()
    lo, intervals = start, 0
    while not (central(lo,None,delta,budget) and outer(lo,None,delta,budget)):
        hi = lo*21//20
        assert central(lo,hi,delta,budget) and outer(lo,hi,delta,budget), (lo,hi)
        lo = hi
        intervals += 1
    return start, lo, intervals+1


def size_bound(n):
    if n<12:
        raise ValueError('Use n >= 12.')
    if n <= 21:
        return (13, 15, 17, 20, 22, 25, 28, 31, 34, 41)[n-12]
    top = n*n//4
    analytic = (18*top+11*n+28800)//54
    one_fifth = (5*top+3*n+15000)//15
    empty_gaps = (102*top+61*n+333540)//306
    double_closings = (12*top+7*n+72000)//36
    gap_remainders = (140*top+81*n+420*2352)//420
    joint_remainders = (26*top+15*n+78*2482)//78
    all_ears = (36*top+16*n+isqrt(22*n*n)+108*2661)//108
    third_sites = (7*top+4*n+21*2945)//21
    third_incidence = (30*top+17*n+90*3382)//90
    grouped_repairs = (30*top+17*n+90*2090)//90
    adjacent_triangles = (256*top+145*n+768*2102)//768
    both_gap_ends = (16*top+9*n+48*2285)//48
    triangle_centers = (25*top+14*n+75*2406)//75
    hi = min(old_bound(n), analytic, one_fifth, empty_gaps, double_closings,
             gap_remainders, joint_remainders, all_ears, third_sites, third_incidence,
             grouped_repairs, adjacent_triangles, both_gap_ends, triangle_centers)
    # Already certified by the standard run of verify_sliding_benchmarks.cpp, (528).
    benchmarks = {30: 95, 100: 884, 372: 11673, 1000: 83653,
                  2000: 333915, 3000: 750821, 7000: 4085053}
    hi = min(hi, benchmarks.get(n, hi))
    if n<4000:
        return hi
    lo = (top+4)//3
    while lo<hi:
        mid = (lo+hi)//2
        budget = 3*mid+2-top-Q(2*n,3)
        if central(n,n,0,budget) and outer(n,n,0,budget):
            hi=mid
        else:
            lo=mid+1
    return hi


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O so the certificate assertions execute.')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--size',nargs='+',type=int)
    args = ap.parse_args()
    if args.size:
        for n in args.size:
            print(n, size_bound(n))
    else:
        print('Colored charts, exposed ascents and isolated reversed triples:', check_colored_charts(), flush=True)
        print('Oriented fixed seams and their colorings:', check_empty_gaps(), flush=True)
        print('Repaired charts and changed arrows:', check_changed_quotas(), flush=True)
        print('Intervals and local target swaps:', check_local_fixed_sites(), flush=True)
        check_analytic_constants()
        print('Verified 11/54 with threefold intercept 1600 and 1/5 with threefold intercept 3000.')
        print('Verified 61/306 with threefold intercept 3270.')
        print('Verified 7/36 with threefold intercept 6000.')
        print('Verified 27/140 with threefold intercept 7056.')
        print('Verified 5/26 with threefold intercept 7446.')
        print('Verified (16+sqrt(22))/108 with threefold intercept 7983.')
        print('Verified 4/21 with threefold intercept 8835.')
        print('Verified 17/90 with threefold intercept 10146; rational boxes and depth:',check_third_incidence())
        for d,c in ((127,207),(78,233)):
            print('Coefficient, intercept and size intervals:',Q(2,9)-Q(1,d),c,certify_all(d,c),flush=True)
        assert Q(274701,53)<5297
        assert Q(3,1)*(Q(2,9)-Q(1,127)) == Q(245,381)
        for n in (5249,5289,6000,7000,10000,20000,50000,100000):
            print('Size and upper bound:',n,size_bound(n),flush=True)
