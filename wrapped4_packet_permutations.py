"""Exact sorting of permuted consecutive triples at arbitrary fixed sites."""
from itertools import permutations
from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_growth import all_cut_bounds, embedded, envelope, rotate, transport


def packet_lift(n, starts, order):
    """Keep each target triple together in an adjacent-minimum affine lift."""
    if sorted(order) != list(range(len(starts))) or n < 4:
        raise ValueError("Invalid packet permutation or circle size.")
    if any(not 0 <= x < n for x in starts):
        raise ValueError("Packet starts must be physical sites.")
    occupied = {(i+j)%n for i in starts for j in range(3)}
    if len(occupied) != 3*len(starts):
        raise ValueError("The three-site packets must be disjoint.")
    residues = [(starts[j]-starts[i])%n for i,j in enumerate(order)]
    lower,rest = divmod(sum(residues),n)
    assert rest == 0
    displacement = residues.copy()
    for i in sorted(range(len(starts)), key=residues.__getitem__, reverse=True)[:lower]:
        displacement[i] -= n
    values = list(range(n))
    for start,delta in zip(starts,displacement):
        for z in range(3):
            site = (start+z)%n
            values[site] += delta
    return values,displacement


def shortest_word(n, starts, order):
    initial,_ = packet_lift(n, starts, order)
    values = initial.copy()
    widths = [1]*n
    for start in starts:
        widths[start] = 3
        widths[(start+1)%n] = widths[(start+2)%n] = 0
    path = []
    while True:
        for i,a in enumerate(values):
            left = widths[a%n]
            if not left:
                continue
            j = i+left
            b = values[j%n]+(j//n)*n
            if a < b:
                continue
            right = widths[b%n]
            if left == 1 and right == 3:
                moves = [i+1]
            elif left == 3 and right == 1:
                moves = [-i-1]
            else:
                assert left == right == 3
                moves = [-(1+(i+z)%n) for z in range(3)]
            for mv in moves:
                rotate(values,mv)
            path.extend(moves)
            break
        else:
            assert values == list(range(n))
            assert 3*len(path) == sum(outgoing_counts(initial))
            return path


def extend(n, word, cuts, order):
    """Insert one triple at each distinct old cut, permuting them by order.

    Return None if this choice of minimum lift fails the cut tests. Otherwise
    the returned word has the old cost plus the exact stand-alone packet cost.
    """
    if sorted(set(cuts)) != list(cuts) or any(not 0 <= c < n for c in cuts):
        raise ValueError("Use distinct old cuts in increasing order.")
    if not cuts:
        return list(word)
    size = n+3*len(cuts)
    starts = [embedded(n,cuts,c)-3 for c in cuts]
    lift,displacements = packet_lift(size,starts,order)
    bounds = all_cut_bounds(envelope(n,word))
    packets,goals = [],[]
    for i,delta in enumerate(displacements):
        j = order[i]
        winding = (starts[i]+delta-starts[j])//size
        e = cuts[j]+n*winding
        d = cuts[i]
        if e >= d and bounds[d][1] <= e:
            packets.append((d,1))
        elif e <= d and bounds[d][0] >= e:
            packets.append((d,-1))
        else:
            return None
        goals.append(e)
    result,overrun = transport(n,word,packets,goals)
    assert not overrun and 3*(len(result)-len(word)) == sum(outgoing_counts(lift))
    return result


def verify():
    rng = Random(714899)
    trials = extensions = 0
    for _ in range(450):
        number = rng.randrange(1,8)
        blank = rng.randrange(0,14)
        widths = [3]*number + [1]*blank
        rng.shuffle(widths)
        if sum(widths) < 4:
            continue
        n = sum(widths)
        at = rng.randrange(n)
        starts = []
        for width in widths:
            if width == 3:
                starts.append(at)
            at = (at+width)%n
        orders = permutations(range(number)) if number <= 3 else [rng.sample(range(number),number)]
        for order in orders:
            lift,_ = packet_lift(n,starts,order)
            path = shortest_word(n,starts,order)
            assert apply_affine(lift,path) == list(range(n))
            assert 3*len(path) == sum(outgoing_counts(minimum_lift([v%n for v in lift])))
            assert 12*len(path) <= n*n-blank*blank
            trials += 1
    for _ in range(900):
        n = rng.randrange(8,25)
        word = [rng.choice((1,-1))*rng.randint(1,n) for _ in range(rng.randrange(12))]
        old = [v%n for v in apply_affine(range(n),[-m for m in reversed(word)])]
        s = rng.randrange(1,min(8,n)+1)
        cuts = sorted(rng.sample(range(n),s))
        order = rng.sample(range(s),s)
        path = extend(n,word,cuts,order)
        if path is None:
            continue
        size = n+3*s
        starts = [embedded(n,cuts,c)-3 for c in cuts]
        p = [v%size for v in packet_lift(size,starts,order)[0]]
        for i,v in enumerate(old):
            p[embedded(n,cuts,i)] = embedded(n,cuts,v)
        assert [v%size for v in apply_affine(p,path)] == list(range(size))
        assert len(path)-len(word) <= (size*size-n*n)//12
        extensions += 1
    assert extensions >= 350
    print(f"Replayed {trials} shortest packet words and {extensions} arbitrary guarded extensions.")


if __name__ == "__main__":
    verify()
