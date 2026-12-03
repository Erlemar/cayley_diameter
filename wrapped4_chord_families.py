"""Four-cycle bounds for partial half-turns and pairwise crossing matchings."""
from functools import cache
from itertools import permutations, product
from pathlib import Path
from random import Random

from verify_noncrossing_cycles import nine, padded
from wrapped4_bridge import rotate_linear
from wrapped4_general import undo
from wrapped4_growth import inflate_word, inflated_permutation, supported_gaps
from wrapped4_runs import rectangle
from wrapped4_single_site import turn


@cache
def local(bits, first):
    """The moving tokens stay in order. Fixed tokens can use any order in this gather."""
    fixed = tuple(i for i, bit in enumerate(bits) if bit == "0")
    moving = tuple(i for i, bit in enumerate(bits) if bit == "1")
    area = sum(bits[i] != first and bits[j] == first
               for j in range(len(bits)) for i in range(j))
    if not fixed or not moving:
        return 0, tuple(range(len(bits)))
    cost, order = min((padded(order), order) for ff in permutations(fixed)
                      for order in (ff + moving if first == "0" else moving + ff,))
    return 3 * cost - area, order


@cache
def plan(bits, first):
    if "0" not in bits or "1" not in bits:
        return 0, None
    for color in "01":
        i = bits.find(color * 3)
        if i >= 0:
            shorter = bits[:i] + bits[i+3:]
            return plan(shorter, first)[0], (i, i+3, color, shorter)
    best = local(bits, first)[0] if len(bits) <= 9 else 10000
    choice = None
    for color in "01":
        positions = [i for i, bit in enumerate(bits) if bit == color]
        for j in range(len(positions)-2):
            i, end = positions[j], positions[j+2]+1
            left, right = i, end
            while left and bits[left-1] != color:
                left -= 1
            while right < len(bits) and bits[right] != color:
                right += 1
            shorter = bits[:i] + bits[i:end].replace(color, "") + bits[end:]
            tail = plan(shorter, first)[0]
            price, a, b = min((local(bits[a:b], first)[0], a, b)
                              for a in range(left, i+1) for b in range(end, right+1)
                              if b-a <= 9)
            if price + tail < best:
                best = price + tail
                choice = a, b, color, shorter
    return best, choice


def excess(bits):
    return sum(plan(bits, first)[0] for first in "01")


@cache
def small_word(order):
    if order == tuple(range(len(order))):
        return ()
    ds = nine()
    for pad in range(10-len(order)):
        state = list(range(9))
        state[pad:pad+len(order)] = [pad+j for j in order]
        if ds[bytes(state)] == padded(order):
            break
    depth = ds[bytes(state)]
    back = []
    while depth:
        for move in (s*i for i in range(1, 7) for s in (1, -1)):
            neighbor = state.copy()
            rotate_linear(neighbor, move)
            if ds[bytes(neighbor)] == depth-1:
                back.append(move)
                state = neighbor
                depth -= 1
                break
        else:
            raise AssertionError("Missing predecessor in the nine-site table.")
    return tuple((abs(v)-1-pad, 1 if v > 0 else -1) for v in undo(back))


def gather_word(bits, first, start, n):
    if n < 9:
        raise ValueError("Nine labeled circle sites are needed for a padded word.")
    word = []
    def append(at, sign):
        word.append(sign * (1+(start+at) % n))
    while "0" in bits and "1" in bits:
        _, choice = plan(bits, first)
        left, right = (choice[0], choice[1]) if choice else (0, len(bits))
        for at, sign in small_word(local(bits[left:right], first)[1]):
            append(left+at, sign)
        if choice is None:
            break
        _, _, color, shorter = choice
        if color == first:
            for i in range(left-1, -1, -1):
                if bits[i] != color:
                    append(i, 1)
            start += 3
        else:
            for j in range(right, len(bits)):
                if bits[j] != color:
                    append(j-3, -1)
        bits = shorter
    return word


def matching(u, v):
    """Exchange the j-th one in u with the j-th one in v in cyclic order."""
    if u.count("1") != v.count("1"):
        raise ValueError("The two arcs must have the same number of moving sites.")
    p = list(range(len(u)+len(v)))
    for i, j in zip((i for i, b in enumerate(u) if b == "1"),
                    (len(u)+j for j, b in enumerate(v) if b == "1")):
        p[i], p[j] = j, i
    return p


def exchange_words(u, v):
    n = len(u)+len(v)
    k = u.count("1")
    if k < 2 or k != v.count("1"):
        raise ValueError("Need matching populations of at least two moving sites per arc.")
    costs = []
    for a, b, start in ((u, v, 0), (v, u, len(u))):
        first = gather_word(a, "0", start, n)
        second = gather_word(b, "1", start+len(a), n)
        offset = start+len(a)-k
        middle = [(1 if x > 0 else -1)*(1+(offset+abs(x)-1) % n)
                  for x in rectangle(k, k, 0)]
        gather = first+second
        costs.append(gather+middle+undo(gather))
    return min(costs, key=len)


def mask(gaps):
    return "".join("0"+"1"*g for g in gaps)


def fixed_count_bounds():
    # Removing an initial triple of moving sites preserves the directional excess.
    bounds = []
    for t in range(10):
        row = [0]*3
        for gaps in product(range(3), repeat=t+1):
            bits = "0".join("1"*g for g in gaps)
            r = sum(gaps) % 3
            row[r] = max(row[r], excess(bits))
        bounds.append(row)
    return bounds


def verify():
    bounds = fixed_count_bounds()
    assert bounds == [[0,0,0],[24,20,28],[18,22,20],[6,6,6],[27,23,28],
                      [24,22,26],[12,12,12],[30,26,28],[30,25,32],[18,18,18]]
    for f in range(12,19):
        t, v = {14:(6,8), 15:(6,9)}.get(f, (f//2, (f+1)//2))
        for k in range(2,8):
            n = 2*k+f
            value = (k*(k+f)+bounds[t][k%3]+bounds[v][k%3]+2*(k%3 != 0))//3
            assert value-(value-k)%2 <= (n*n//4+4)//3
    anchored = [0]*3
    for gaps in product(range(3), repeat=8):
        if gaps == (1,)*8:
            assert excess(mask(gaps)) == 32
            continue
        r = sum(gaps) % 3
        anchored[r] = max(anchored[r], excess(mask(gaps)))
    for r in range(3):
        assert bounds[7][r]+anchored[r]+2*(r != 0) <= 60
    for a in range(9,12):
        for b in (a, a+1):
            bounded = lambda t: 6*(t//3)+(0,28,22)[t%3]
            assert bounded(a)+bounded(b)+2 <= (a+b)**2//4+4

    leftovers = set()
    for t in range(3,9):
        for gaps in product(range(3), repeat=t):
            if any(gaps > gaps[j:]+gaps[:j] for j in range(1,t)):
                continue
            bits = mask(gaps)
            k = sum(gaps)
            best = min(excess(bits[i:]+bits[:i]) for i in range(len(bits)))
            if 2*best+2*(k%3 != 0) > t*t+4:
                leftovers.add(gaps)
    assert leftovers == {(0,1,1),(1,1,1,1,1)}
    rng = Random(759123)
    for line in Path(__file__).with_name("partial_half_turn_words.txt").read_text().splitlines():
        name, *steps = line.split()
        g = tuple(map(int, name))
        leftovers.remove(g)
        p = matching(mask(g), mask(g))
        w = list(map(int, steps))
        h = len(p)//2
        cuts = supported_gaps(p, h, w)
        t = len(g)
        assert len(cuts) == 2*t and len(w) <= (h*h+4)//3
        pairs = []
        for i in range(t):
            a, b = cuts[i], cuts[t+i]
            if a[0] and b[1]:
                pairs.append(((a[0][0],1),(b[1][0],-1)))
            else:
                assert a[1] and b[0]
                pairs.append(((a[1][0],-1),(b[0][0],1)))
        for trial in range(21):
            copies = [rng.randrange(3) if trial else 0 for _ in g]
            packets = [packet for j in range(t) for _ in range(copies[j]) for packet in pairs[j]]
            full = inflated_permutation(p, h, packets)
            assert all(x == i or (x-i)%len(full) == len(full)//2 for i,x in enumerate(full))
            word = inflate_word(2*h, h, w, packets)
            assert len(word) <= ((len(full)//2)**2+4)//3
            for letter in word:
                turn(full, abs(letter)-1, 4, 1 if letter>0 else -1)
            assert full == list(range(len(full)))
    assert not leftovers
    for _ in range(300):
        k = rng.randrange(2,25)
        strings = []
        for _ in range(2):
            bits = list("0"*rng.randrange(4,20)+"1"*k)
            rng.shuffle(bits)
            strings.append("".join(bits))
        u, v = strings
        p = matching(u,v)
        word = exchange_words(u,v)
        assert 3*len(word) <= k*(len(p)-k)+excess(u)+excess(v)+2*(k%3 != 0)
        for mv in word:
            turn(p, abs(mv)-1, 4, 1 if mv>0 else -1)
        assert p == list(range(len(p)))
    print("Verified all fixed-count bounds, two growing seeds and 300 physical chord matchings.")


if __name__ == "__main__":
    verify()
