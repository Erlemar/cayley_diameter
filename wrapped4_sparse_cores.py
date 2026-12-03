"""Construct the sparse physical sorting words using prescribed source residues."""

from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_general import outgoing_counts
from wrapped4_residue_lifts import relative_data, select_lift


def core_sort(code, ends, packet, carrier_offsets=None):
    """Sweep a common zero packet through triples with one charged entry."""
    c = list(code)
    n = len(c)
    active = {e % n: 2 if carrier_offsets is None else carrier_offsets[e] for e in ends}
    word = []
    remaining = sum(c)
    while remaining:
        prev = (packet-1) % n
        if prev not in active:
            if c[prev]:
                assert c[prev] % 3 == 0 and c[prev] >= 3
                word.append(prev+1)
                c[(packet+2) % n] = c[prev]-3
                c[prev] = 0
                remaining -= 3
            packet = prev
            continue
        start = (prev-2) % n
        slots = [(start+i) % n for i in range(6)]
        offset = active.pop(prev)
        heads = [c[j] for j in slots[:3]]
        R = heads[offset]
        r = R % 3
        assert r in (1,2) and all(v >= R+3-r and v % 3 == 0
                                   for i,v in enumerate(heads) if i != offset)
        assert all(c[j] == 0 for j in slots[3:])
        if R > r:
            word.extend(-(j+1) for j in slots[:3])
            tail = [v-3 for v in heads]
            remaining -= 9
            active[slots[5]] = offset
        else:
            words = {1: ((-1,3,3),(-1,2,3),(-1,2,2)),
                     2: ((-1,2,3,2),(-2,1,3,-1),(1,-2,-1,2))}
            for m in words[r][offset]:
                cell = slots[abs(m)-1]+1
                word.append(cell if m>0 else -cell)
            tail = [0 if i==offset else v-3 for i,v in enumerate(heads)]
            remaining -= 6+r
        for j,v in zip(slots, [0,0,0]+tail):
            c[j] = v
        packet = start
    return word


def sorting_word(p, b):
    """Choose one exceptional code per charged cycle and return the literal word.

    Return None if the chosen fixed-site reserves cannot be met. The theorem's
    spacing and quota hypotheses are sufficient for this construction.
    """
    if b % 3 or len(p) < 6:
        return None
    _, sites, compact, _ = relative_data(p,b)
    if not sites:
        return None
    n, s = len(p), len(sites)
    gaps = [(sites[(j+1) % s]-i-1) % n for j,i in enumerate(sites)]
    intrinsic = outgoing_counts(compact)
    t = sum(x-i for i,x in enumerate(compact))//s
    unseen = set(range(s))
    charged = []
    while unseen:
        i = min(unseen)
        cycle = []
        while i in unseen:
            unseen.remove(i)
            cycle.append(i)
            i = compact[i] % s
        u = sum(compact[j]-j for j in cycle)//s
        h = (s-t)*u - sum(intrinsic[j] for j in cycle)
        if h % 3:
            charged.append((cycle, (-h) % 3))
    for packet_gap in sorted(range(s), key=gaps.__getitem__, reverse=True):
        if gaps[packet_gap] < 3:
            break
        reserve = [[0,0] for _ in sites]
        reserve[packet_gap][0] = 3
        residues = [0]*s
        ends = []
        for cycle,r in charged:
            options = [j for j in cycle if (j-1) % s != packet_gap and gaps[j-1] >= 2]
            if not options:
                break
            j = max(options, key=lambda j:gaps[j-1])
            reserve[j-1][1] = 2
            residues[j] = r
            ends.append(sites[j])
        else:
            w = select_lift(p,b,3,residues,reserve)
            if w is None:
                continue
            c = outgoing_counts(w)
            word = core_sort(c, ends, (sites[packet_gap]+1) % n)
            assert 3*len(word)-sum(c) == 2*sum(residues)
            return w, word
    return None


def verify():
    rng = Random(18631)
    passed = mixed = narrow = 0
    for _ in range(750):
        s = rng.randrange(2,20)
        order = list(range(s))
        while any(i == v for i,v in enumerate(order)):
            rng.shuffle(order)
        gaps = [rng.randrange(2,9) for _ in range(s)]
        sites = [0]
        for v in gaps[:-1]:
            sites.append(sites[-1]+v+1)
        n = s+sum(gaps)
        b = 3*(n//6+rng.randint(-1,1))
        p = [(i+b) % n for i in range(n)]
        for i,j in enumerate(order):
            p[sites[i]] = (sites[j]+b) % n
        result = sorting_word(p,b)
        if result is None:
            continue
        w, word = result
        assert apply_affine(w,word) == list(range(n))
        assert [x % n for x in w] == p
        h = outgoing_counts(w)
        mixed += any(x % 3 for x in h)
        narrow += min(gaps) < 4
        passed += 1
    assert passed > 500 and mixed > 300 and narrow > 200
    print(f"Replayed {passed} complete sorting words, including {mixed} mixed-residue "
          f"lifts and {narrow} layouts with a gap below four.")


if __name__ == "__main__":
    verify()
