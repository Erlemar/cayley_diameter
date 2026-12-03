"""Inflate physical sorting words by ordered triples in arbitrary gaps.

Each packet is (cut, direction). A positive direction adds three sites to
n-b, a negative direction adds three to b. Cuts are before zero-based sites.
The input word uses signed, one-based starts of wrapped four-cycle windows.
"""

from itertools import accumulate
import random

from wrapped4_general import inverse_lift
from wrapped4_bridge import apply_affine


def envelope(n, word):
    """Inverse affine Demazure product of the expanded adjacent-swap word."""
    f = list(range(n))
    for move in word:
        for k in ((0, 1, 2) if move > 0 else (2, 1, 0)):
            i = (abs(move)-1+k) % n
            j = (i+1) % n
            shift = n if j == 0 else 0
            lo, hi = f[i], f[j]+shift
            if lo < hi:
                f[i], f[j] = hi, lo-shift
    return inverse_lift(f)


def cut_bounds(f, cut):
    n = len(f)
    def at(i):
        return f[i%n] + (i//n)*n
    right = 1+max(at(i) for i in range(cut-n,cut))
    left = min(at(i) for i in range(cut,cut+n))
    return left, right


def all_cut_bounds(f):
    """Compute the two periodic half-line extrema at every cut in linear time."""
    n = len(f)
    lo, hi = min(f)-n, max(f)+n
    prefix_lo = list(accumulate(f, min, initial=hi))
    prefix_hi = list(accumulate(f, max, initial=lo))
    suffix_lo = list(reversed(list(accumulate(reversed(f), min, initial=hi))))
    suffix_hi = list(reversed(list(accumulate(reversed(f), max, initial=lo))))
    return [(min(suffix_lo[d], prefix_lo[d]+n),
             1+max(prefix_hi[d], suffix_hi[d]-n)) for d in range(n)]


def step(n, cut, direction, move):
    inside = (cut-abs(move)+1) % n
    if not 1 <= inside <= 3:
        return cut
    if move > 0:
        return cut + (4-inside if direction > 0 else -1)
    return cut + (1 if direction > 0 else -inside)


def stationary_word(m, word, triples):
    """Lift a physical word while fixing the triples inserted before each old site."""
    if m < 4 or len(triples) != m or any(a < 0 for a in triples):
        raise ValueError("Supply a nonnegative triple count at each old seam.")
    size = m + 3*sum(triples)
    old_sites = [i+3*a for i, a in enumerate(accumulate(triples))]

    def location(index):
        lap, site = divmod(index, m)
        return lap*size + old_sites[site]

    lifted = []
    for letter in word:
        start = abs(letter)-1
        if not 0 <= start < m:
            raise ValueError("Window start outside the original circle.")
        last = location(start+3)
        positive = [1 + i % size for i in range(location(start), last, 3)]
        for site in range(start+1, start+4):
            pivot = location(site)-1
            for j in range(triples[site % m]):
                positive.append(-(1+(pivot-3-3*j) % size))
        lifted.extend(positive if letter > 0 else (-v for v in reversed(positive)))
    return lifted


def supported_gaps(perm, b, word, right_overrun=0):
    """For each gap between marked sites, all eligible R and L insertion cuts."""
    n = len(perm)
    marks = [i for i in range(n) if (perm[i]-b) % n != i]
    f = envelope(n,word)
    bounds = all_cut_bounds(f)
    gaps = []
    for j, start in enumerate(marks or [n-1]):
        width = (marks[(j+1)%len(marks)]-start-1)%n+1 if marks else n
        choices = [(start+i+1)%n for i in range(width)]
        right = [d for d in choices if bounds[d][1] <= d+b+right_overrun]
        left = [d for d in choices if bounds[d][0] >= d+b-n]
        gaps.append((right,left))
    return gaps


def embedded(n, cuts, i):
    """Physical position of old slot i, given the integer cuts of the packets."""
    return i + 3*sum(1+(i-d)//n for d in cuts)


def packet_starts(n, packets, cuts, one_interval=False):
    """Physical starts of the distinguished copies of the inserted triples."""
    starts = [0]*len(cuts)
    for residue in set(d%n for d in cuts):
        # At a shared cut keep all left-moving packets before the right-moving
        # ones, and preserve the initial line order of each kind.
        group = [j for j,d in enumerate(cuts) if d%n == residue]
        if one_interval:
            # Oppositely moving halves of one new interval separate at the
            # start and rejoin in reversed order at the end, before crossing.
            group.sort(key=lambda j: (-cuts[j],packets[j][1],j))
        else:
            group.sort(key=lambda j: (packets[j][1], packets[j][0]+residue-cuts[j], j))
        for k,j in enumerate(group):
            starts[j] = embedded(n,cuts,cuts[j])-3*(len(group)-k)
    return starts


def rotate(w, move):
    n = len(w)
    i = abs(move)-1
    a = [w[j%n]+(j//n)*n for j in range(i,i+4)]
    result = a[1:]+a[:1] if move > 0 else a[-1:]+a[:-1]
    for j,v in enumerate(result,i):
        w[j%n] = v-(j//n)*n


def stage(n, packets, before, after, move=0, one_interval=False):
    """Compile one interleaving change, optionally carrying one old pivot."""
    size = n+3*len(packets)
    w = [None]*size
    lengths = [0]*size
    old_src = [embedded(n,before,i) for i in range(n)]
    old_dst = [embedded(n,after,i) for i in range(n)]
    p_src = packet_starts(n,packets,before,one_interval)
    p_dst = packet_starts(n,packets,after,one_interval)

    def assign(src, dst, width):
        lengths[dst%size] = width
        for j in range(width):
            w[(src+j)%size] = dst+j-((src+j)//size)*size

    start = abs(move)-1
    for i in range(n):
        target = i
        k = (i-start)%n
        if move and k < 4:
            if move > 0:
                target += 3 if k == 0 else -1
            else:
                target += -3 if k == 3 else 1
        assign(old_src[i],old_dst[target%n]+(target//n)*size,1)
    for src,dst in zip(p_src,p_dst):
        assign(src,dst,3)
    assert sum(w) == size*(size-1)//2
    result = []

    def emit(at, sign):
        letter = sign*(at%size+1)
        rotate(w,letter)
        result.append(letter)

    if move:
        # Evacuation left only packets that the old pivot can cross in one
        # direction. Its enlarged jump is an ordered sequence of triple jumps.
        length = embedded(n,before,start+3)-embedded(n,before,start)
        assert length % 3 == 0
        for offset in range(0,length,3):
            if move > 0:
                emit(embedded(n,before,start)+offset,1)
            else:
                emit(embedded(n,before,start+3)-3-offset,-1)

    # The old entries now have the requested relative order. Adjacent inverted
    # objects can be exchanged without splitting a triple at the endpoint.
    while True:
        for i,a in enumerate(w):
            left = lengths[a%size]
            if not left:
                continue
            j = i+left
            b = w[j%size]+(j//size)*size
            if a < b:
                continue
            right = lengths[b%size]
            if left == 1 and right == 3:
                emit(i,1)
            elif left == 3 and right == 1:
                emit(i,-1)
            else:
                assert left == right == 3
                for k in range(3):
                    emit(i+k,-1)
            break
        else:
            assert w == list(range(size))
            return result


def transport(n, word, packets, goals):
    """Carry labeled triples through an old word to the given unwrapped cuts."""
    cuts = [d for d,_ in packets]
    both_directions = len({s for _,s in packets}) == 2
    result = []
    for move in word:
        following = [step(n,d,sign,move) for d,(_,sign) in zip(cuts,packets)]
        if both_directions and any(sign*(goal-d)<0 for d,goal,(_,sign) in zip(following,goals,packets)):
            raise ValueError("A prescribed packet cannot reach its target monotonically.")
        evacuated = [end if sign*move>0 else d
                     for d,end,(_,sign) in zip(cuts,following,packets)]
        if cuts != evacuated:
            result.extend(stage(n,packets,cuts,evacuated))
        result.extend(stage(n,packets,evacuated,following,move))
        cuts = following
    if cuts != goals:
        result.extend(stage(n,packets,cuts,goals))
    overrun = sum(max(0,sign*(d-goal)) for d,goal,(_,sign) in zip(cuts,goals,packets))
    return result,overrun


def inflate_word(n, b, word, packets):
    """Compile an enlarged word. In a one-direction insertion, allow overshoot."""
    if n < 5 or not 0 <= b <= n or any(
            not 0 <= d < n or sign not in (-1,1) for d,sign in packets):
        raise ValueError("Invalid circle, rotation offset or insertion data.")
    if not packets:
        return list(word)
    goals = [d+(b if sign>0 else b-n) for d,sign in packets]
    result,overrun = transport(n,word,packets,goals)
    right = sum(sign>0 for _,sign in packets)
    left = len(packets)-right
    assert len(result) == len(word)+b*right+(n-b)*left+3*left*right+2*overrun
    return result


def inflate_crossing_pairs(n, word, pairs):
    """Exchange inserted triples along oriented chords (clockwise start, end).

    Distinct chords must cross. Copies of the same oriented chord are allowed.
    The running cut tests verify that all chosen endpoints can be reached.
    """
    distinct = sorted(set(pairs))
    if any(not (0 <= a < n and 0 <= b < n and a != b) for a,b in distinct):
        raise ValueError("Expected two distinct cuts on the circle.")
    for i,(a,b) in enumerate(distinct):
        for c,d in distinct[:i]:
            if len({a,b,c,d}) != 4 or ((c-a)%n < (b-a)%n) == ((d-a)%n < (b-a)%n):
                raise ValueError("The oriented pairs must cross.")
    if not pairs:
        return list(word)
    packets,goals = [],[]
    total = 0
    for a,b in pairs:
        distance = (b-a)%n
        packets.extend(((a,1),(b,-1)))
        goals.extend((a+distance,b-distance))
        total += distance
    result,overrun = transport(n,word,packets,goals)
    assert overrun == 0 and len(result) == len(word)+2*total+3*len(pairs)**2
    return result


def inflated_permutation(perm, b, packets):
    n = len(perm)
    cuts = [d for d,_ in packets]
    size = n+3*len(cuts)
    sigma = list(range(size))
    for i,value in enumerate(perm):
        sigma[embedded(n,cuts,i)%size] = embedded(n,cuts,(value-b)%n)%size
    new_b = b+3*sum(sign<0 for _,sign in packets)
    return [(x+new_b)%size for x in sigma]


def verify():
    rng = random.Random(37061)
    cases = moves = 0
    for _ in range(450):
        n = rng.randrange(6,22)
        b = rng.randrange(1,n)
        word = [rng.choice((-1,1))*rng.randint(1,n) for _ in range(rng.randrange(1,27))]
        source = [v%n for v in apply_affine(range(n),[-m for m in reversed(word)])]
        f = envelope(n,word)
        assert all_cut_bounds(f) == [cut_bounds(f,d) for d in range(n)]
        allowed = []
        for d in range(n):
            lo, hi = cut_bounds(f,d)
            for sign, expect in ((1,hi),(-1,lo)):
                x = d
                for letter in word:
                    x = step(n,x,sign,letter)
                assert x == expect
                if (sign>0 and x<=d+b) or (sign<0 and x>=d+b-n):
                    allowed.append((d,sign))
        if not allowed:
            continue
        packets = rng.choices(allowed,k=rng.randint(1,8))
        path = inflate_word(n,b,word,packets)
        parent = inflated_permutation(source,b,packets)
        end = apply_affine(parent,path)
        assert [v%len(parent) for v in end] == list(range(len(parent)))
        cases += 1
        moves += len(path)
    for _ in range(160):
        n = rng.randrange(6,18)
        b = rng.randrange(n)
        word = [rng.choice((-1,1))*rng.randint(1,n) for _ in range(rng.randrange(1,18))]
        source = [v%n for v in apply_affine(range(n),[-m for m in reversed(word)])]
        sign = rng.choice((-1,1))
        packets = [(rng.randrange(n),sign) for _ in range(rng.randint(1,6))]
        path = inflate_word(n,b,word,packets)
        parent = inflated_permutation(source,b,packets)
        end = apply_affine(parent,path)
        assert [v%len(parent) for v in end] == list(range(len(parent)))
        cases += 1
        moves += len(path)
    print(f"{cases} simultaneous insertions verified, {moves:,} physical moves")


if __name__ == "__main__":
    verify()
