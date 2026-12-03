"""Stable binary shuffles under four-cycles. All labels have distinct identities.

For a binary string, the zeros carry the increasing lower labels and the ones
the increasing upper labels. linear_shuffle_word sorts it on a line with at
least twelve sites. circular_word also handles rotations of either endpoint,
and inversion, for permutations with at most two cyclic descents on one side.
Run this file to verify the finite proof, using only the accompanying words.
"""
from functools import cache
from itertools import combinations, islice, product
from pathlib import Path
from random import Random
import gzip

from wrapped4_bridge import rotate_linear
from wrapped4_general import shifted, undo


def labeled(bits):
    counts = [0, bits.count("0")]
    values = []
    for bit in bits:
        color = int(bit)
        values.append(counts[color])
        counts[color] += 1
    return values


@cache
def local_words():
    with gzip.open(Path(__file__).with_name("shuffle_twelve_words.txt.gz"), "rt") as f:
        result = {}
        for row in f:
            bits, *letters = row.split()
            assert len(bits) == 12 and set(bits) <= {"0","1"} and bits not in result
            moves = tuple(map(int, letters))
            values = labeled(bits)
            for m in moves:
                rotate_linear(values, m)
            assert values == list(range(12))
            result[bits] = moves
    assert len(result) == 4096
    return result


@cache
def local_cost(bits):
    """Bound valid at any location inside a line of at least twelve sites."""
    return max(len(local_words()["0"*left + bits + "1"*(12-len(bits)-left)])
               for left in range(13-len(bits)))


@cache
def exchange_plan(u, v):
    """Sort v ones followed by u zeros, preserving both internal orders."""
    if not u or not v:
        return 0, "done", 0
    if u+v <= 12:
        return local_cost("1"*v + "0"*u), "local", 0
    choices = []
    if u >= 3:
        choices.append((v + exchange_plan(u-3, v)[0], "zeros", v))
    if v >= 3:
        choices.append((u + exchange_plan(u, v-3)[0], "ones", 0))
    return min(choices)


@cache
def base_plan(bits):
    """Finite interval recursion. Every subword fixes all borrowed sites."""
    trimmed = bits.lstrip("0").rstrip("1")
    if not trimmed:
        return 0, "done", 0
    if trimmed != bits:
        return base_plan(trimmed)[0], "trim", len(bits)-len(bits.lstrip("0"))
    if len(bits) <= 12:
        return local_cost(bits), "local", 0
    choices = []
    for j in range(len(bits)-2):
        if j > 0 and bits[j-1] == bits[j]:
            continue
        triple = bits[j:j+3]
        if triple == "000" or triple == "111":
            zeros = triple == "000"
            toll = bits[:j].count("1") if zeros else bits[j+3:].count("0")
            child = bits[:j]+bits[j+3:]
            choices.append((toll + base_plan(child)[0], "zeros" if zeros else "ones", j))
    for j in range(1, len(bits)):
        left, right = bits[:j], bits[j:]
        cost = base_plan(left)[0] + base_plan(right)[0]
        cost += exchange_plan(right.count("0"), left.count("1"))[0]
        choices.append((cost, "split", j))
    return min(choices)


def emit_sweep(word, start, bits, j, zeros):
    if zeros:
        word.extend(start+i+1 for i in range(j-1,-1,-1) if bits[i] == "1")
    else:
        word.extend(-(start+i-2) for i in range(j+3,len(bits)) if bits[i] == "0")
    return start+3*zeros, bits[:j]+bits[j+3:]


def emit_local(word, start, bits):
    window = max(0, start+len(bits)-12)
    left = start-window
    padded = "0"*left + bits + "1"*(12-left-len(bits))
    for m in local_words()[padded]:
        word.append(m+window if m > 0 else m-window)


def emit_base(word, start, bits, exchange=False):
    if exchange:
        _, action, j = exchange_plan(bits.count("0"), bits.count("1"))
    else:
        _, action, j = base_plan(bits)
    if action == "local":
        emit_local(word, start, bits)
    elif action == "trim":
        emit_base(word, start+j, bits.lstrip("0").rstrip("1"))
    elif action in ("zeros","ones"):
        at, child = emit_sweep(word, start, bits, j, action == "zeros")
        emit_base(word, at, child, exchange)
    elif action == "split":
        left, right = bits[:j], bits[j:]
        emit_base(word, start, left)
        emit_base(word, start+j, right)
        emit_base(word, start+left.count("0"),
                  "1"*left.count("1")+"0"*right.count("0"), True)


def thin_word(bits):
    """Sort one or two occurrences of the rarer color by stable insertions."""
    from wrapped4_general import insert_left
    n = len(bits)
    word = []
    if bits.count("0") <= bits.count("1"):
        for j, source in enumerate(i for i,c in enumerate(bits) if c == "0"):
            word.extend(insert_left(j, source-j, n))
    else:
        sources = [i for i,c in enumerate(bits) if c == "1"]
        for j, source in enumerate(reversed(sources)):
            word.extend(undo(insert_left(source, n-1-j-source, n)))
    return word


def linear_shuffle_word(bits):
    """Return nonwrapping signed starts for at least three tokens of each color."""
    n = len(bits)
    if n < 12 or set(bits) != {"0","1"} or min(bits.count("0"),bits.count("1")) < 3:
        raise ValueError("Needs at least twelve sites and at least three of each color.")
    word = []
    start = 0
    original = bits
    while True:
        u, v = bits.count("0"), bits.count("1")
        j = bits.find("000") if u >= 9 else -1
        if j >= 0:
            start, bits = emit_sweep(word, start, bits, j, True)
            continue
        j = bits.find("111") if v >= 9 else -1
        if j >= 0:
            start, bits = emit_sweep(word, start, bits, j, False)
            continue
        if min(u,v) < 9:
            emit_base(word, start, bits)
            break
        first_zeros = (i for i, color in enumerate(bits) if color == "0")
        j = next(islice(first_zeros, 2, None))+1
        emit_local(word, start, bits[:j])
        start, bits = start+3, "1"*(j-3)+bits[j:]
    u = original.count("0")
    limit = (u*(n-u)+4)//3 + is_exception(original)
    assert len(word) <= limit and all(1 <= abs(m) <= n-3 for m in word)
    return word


def is_exception(bits):
    return (bits.count("0") % 3 == bits.count("1") % 3 == 2
            and bits.lstrip("1").rstrip("0") == "01")


def physical_shuffle_word(bits):
    from wrapped4_growth import inflate_word
    n = len(bits)
    u, v = bits.count("0"), bits.count("1")
    if min(u,v) < 3:
        if n < 19:
            word = []
            emit_base(word, 0, bits)
            return word
        return thin_word(bits)
    if is_exception(bits):
        left, right = (u-5)//3, (v-5)//3
        seed = (-6,-7,4,3,10,9,-6,-7)
        packets = [(0,1)]*right + [(0,-1)]*left
        word = inflate_word(10, 5, seed, packets)
        assert len(word) == (u*v-1)//3
        return list(shifted(word, -3*left, n))
    return linear_shuffle_word(bits)


def inverse(p):
    q = [0]*len(p)
    for i,v in enumerate(p):
        q[v] = i
    return q


def circular_word(p):
    """Sort p if p or its inverse has at most two cyclic descents, n >= 12."""
    n = len(p)
    if n < 12 or sorted(p) != list(range(n)):
        raise ValueError("Needs a permutation on at least twelve sites.")
    for invert, q in ((False, p), (True, inverse(p))):
        for s in range(n):
            r = [(q[(i+s) % n]-s) % n for i in range(n)]
            inv = inverse(r)
            breaks = [i+1 for i in range(n-1) if inv[i] > inv[i+1]]
            if len(breaks) <= 1:
                u = breaks[0] if breaks else 0
                bits = "".join("0" if x < u else "1" for x in r)
                assert labeled(bits) == r
                word = list(shifted(physical_shuffle_word(bits), s, n))
                return undo(word) if invert else word
    raise ValueError("Both orders have more than two cyclic descents.")


def masks(u, v):
    for occupied in combinations(range(u+v), u):
        bits = ["1"]*(u+v)
        for j in occupied:
            bits[j] = "0"
        yield "".join(bits)


def base_cases():
    # Reversal with color exchange interchanges u and v.
    for u in range(3,9):
        for v in range(max(u,6), max(8,2*(u+1))+1):
            if v <= 8:
                yield from masks(u,v)
            else:
                for gaps in product(range(3),repeat=u+1):
                    if sum(gaps) == v:
                        yield "0".join("1"*i for i in gaps)


def verify():
    from wrapped4_growth import all_cut_bounds, envelope, rotate
    local_words()
    seed = (-6,-7,4,3,10,9,-6,-7)
    p = labeled("1111010000")
    for m in seed:
        rotate(p, m)
    assert [v%10 for v in p] == list(range(10))
    assert all_cut_bounds(envelope(10, seed))[0] == (-5,3)
    largest = max(local_cost("".join("1"*i+"0" for i in gaps))
                  for gaps in product(range(3), repeat=3))
    assert largest == 6
    totals = [0,0]
    for bits in base_cases():
        u, v = bits.count("0"), bits.count("1")
        bound = (u*v+4)//3
        cost = base_plan(bits)[0]
        assert cost <= bound+is_exception(bits), (bits, cost, bound)
        # Also test the orientation restored by the symmetry.
        reflected = bits[::-1].translate(str.maketrans("01","10"))
        assert base_plan(reflected)[0] <= bound+is_exception(bits)
        totals[0] += 1
        totals[1] += cost > bound
    for n in range(12,19):
        for u in (0,1,2):
            for bits in masks(u,n-u):
                assert base_plan(bits)[0] <= (n*n//4+4)//3
                assert base_plan(bits[::-1].translate(str.maketrans("01","10")))[0] <= (n*n//4+4)//3
    print(f"{totals[0]:,} terminal shuffles up to symmetry, {totals[1]} exceptions, "
          f"4,096 local words and 27 gathering shapes verified.")
    rng = Random(82034)
    tested = letters = 0
    for n in (12,13,18,19,22,28,34,40,57,84,117):
        for t in range(120):
            u = rng.randrange(n+1)
            bits = list("0"*u + "1"*(n-u))
            if t % 5:
                rng.shuffle(bits)
            elif 0 < u < n:
                bits = list("1"*(n-u-1)+"01"+"0"*(u-1))
            p = labeled(bits)
            b, s = rng.randrange(n), rng.randrange(n)
            p = [(p[(i+s)%n]+b)%n for i in range(n)]
            if t%2:
                p = inverse(p)
            word = circular_word(p)
            assert len(word) <= (n*n//4+4)//3
            for m in word:
                rotate(p, m)
            assert [x%n for x in p] == list(range(n))
            tested += 1
            letters += len(word)
    print(f"{tested:,} circular words replayed, {letters:,} physical moves.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
