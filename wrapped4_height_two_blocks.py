"""Height-two certificates and their affine extensions on concatenated six-site masks."""

from functools import lru_cache
from itertools import product
from random import Random

from wrapped4_bridge import apply_affine, binary_source
from wrapped4_general import shifted, undo
from wrapped4_perfect_binary import uniform_word


BLOCKS = ('111000', '110100', '101100', '011100')


def extend_height(bits, height, word, cut, extra):
    """Grow the fixed affine height at a midpoint with compatible virtual ranks."""
    n, p = len(bits), sum(bits)
    q = n-p
    if q < 3 or not (0 <= cut <= len(word)) or extra < 0 or extra % 3:
        raise ValueError("Use at least three zeros, a valid cut and a nonnegative triple increment")
    if extra == 0:
        return list(word)
    origins = apply_affine(range(n), word[:cut])
    layout = [bool(bits[v % n]) for v in origins]
    zero_rank = {i: j for j, i in enumerate(i for i, flag in enumerate(bits) if not flag)}
    order = [q*(v//n) + zero_rank[v % n] for v in origins if not bits[v % n]]
    advance = all(order[(j+extra) % q] + q*((j+extra)//q) == v+extra for j, v in enumerate(order))
    triples = {layout[i] for i in range(n) if layout[i] == layout[(i+1) % n] == layout[(i+2) % n]}
    if False in triples and advance:
        middle = uniform_word(layout, extra)
    elif True in triples and extra % (3*q) == 0:
        reflected = [not layout[-i % n] for i in range(n)]
        reversed_word = uniform_word(reflected, p*(extra//q))
        middle = [(-1 if g > 0 else 1) * (1 + (-(abs(g)-1)-3) % n) for g in reversed_word]
    else:
        raise ValueError("This midpoint has no qualifying triple and rank shift")
    assert len(middle) == p*extra//3
    result = list(word[:cut]) + middle + list(shifted(word[cut:], extra, n))
    assert apply_affine(binary_source(bits, height+extra), result) == list(range(n))
    return result


def ball(order, depth):
    paths = {order: ()}
    frontier = [order]
    for _ in range(depth):
        new = []
        for state in frontier:
            for i in range(len(state) - 3):
                window = state[i:i+4]
                for sign in (1, -1):
                    other = state[:i] + window[sign:] + window[:sign] + state[i+4:]
                    if other not in paths:
                        paths[other] = paths[state] + (sign*(i+1),)
                        new.append(other)
        frontier = new
    return paths


@lru_cache(maxsize=None)
def local(block):
    """Return a short word and the location of an internal ordered zero triple, if found."""
    bits = [c == '1' for c in block]
    source = tuple(binary_source(bits, 2))
    target = tuple(range(len(bits)))
    assert sorted(source) == list(target)
    depth = 2 if len(bits) == 6 else 3
    front, back = ball(source, depth), ball(target, depth)
    words = sorted((front[x] + tuple(undo(back[x])) for x in front.keys() & back.keys()),
                   key=lambda w: (len(w), w))
    if not words:
        raise ValueError("No local height-two word")
    for word in words:
        order = list(target)
        for i in range(len(word) + 1):
            zero = [v for v in order if not bits[v]]
            if zero == sorted(zero) and '000' in ''.join(block[v] for v in order):
                return word, i
            if i < len(word):
                order = apply_affine(order, word[i:i+1])
    return words[0], None


def route(blocks, padding, height):
    """The ith nonnegative padding follows the ith block. Return the full signed word."""
    if not blocks or len(blocks) != len(padding) or any(b not in BLOCKS for b in blocks):
        raise ValueError("Use equal nonzero numbers of block and padding entries")
    if min(padding) < 0 or height < 2 or height % 3 != 2:
        raise ValueError("Use nonnegative padding and a height congruent to two modulo three")
    d = len(blocks)
    seq = ''.join(b + '0'*g for b, g in zip(blocks, padding))
    bits = [x == '1' for x in seq]
    n = len(bits)
    starts = [0]
    for g in padding[:-1]:
        starts.append(starts[-1] + 6 + g)
    front, back = [], []
    odd_runs = 0
    if any(padding):
        first = (next(i for i, g in enumerate(padding) if g) + 1) % d
    elif d >= 2:
        first = next(i for i in range(d) if local(blocks[i]+blocks[(i+1) % d])[1] is not None)
    else:
        first = 0
    left, index = d, first
    while left:
        j = index
        k = 1
        while k < left and padding[(j+k-1) % d] == 0:
            k += 1
        odd_runs += k % 2
        for consumed in range(0, k, 2):
            i = (j+consumed) % d
            block = blocks[i] + (blocks[(i+1) % d] if consumed+1 < k else '')
            word, cut = local(block)
            part = list(shifted(word, starts[i], n))
            if not any(padding) and left == d and consumed == 0:
                if cut is None:  # One six-site circle can use its seam.
                    assert d == 1
                    for t in range(len(part)+1):
                        order = apply_affine(range(n), part[:t])
                        zeros = [v for v in order if not bits[v % n]]
                        mid = [bits[v % n] for v in order]
                        if zeros == sorted(zeros) and any(not any((mid+mid[:2])[h:h+3]) for h in range(n)):
                            cut = t
                            break
                    assert cut is not None
                front.extend(part[:cut])
                back.extend(part[cut:])
            else:
                back.extend(part)
        left -= k
        index = (j+k) % d
    assert len(front) + len(back) <= 3*d + odd_runs
    word = extend_height(bits, 2, front+back, len(front), height-2)
    assert apply_affine(binary_source(bits, height), word) == list(range(n))
    return word, odd_runs


def verify():
    missing = [v for v in product(BLOCKS, repeat=2) if local(''.join(v))[1] is None]
    assert missing == [('101100', '110100')]
    count = turns = 0
    cases = [(v, [0]*d, 3*d-1) for d in range(1, 5) for v in product(BLOCKS, repeat=d)]
    random = Random(39287)
    for _ in range(300):
        d = random.randrange(2, 21)
        blocks = random.choices(BLOCKS, k=d)
        pad = [random.randrange(4) if random.randrange(4) == 0 else 0 for _ in blocks]
        height = 2+3*random.randrange(1, d+3)
        cases.append((blocks, pad, height))
    for pattern, pad, m in cases:
        word, odd = route(pattern, pad, m)
        p, s = 3*len(pattern), sum(pad)
        assert len(word) <= p*(m+1)//3 + odd
        if m == p+s-1 and (s==0 or s>=12):
            assert len(word) <= ((2*p+s)**2//4+4)//3
        count += 1
        turns += len(word)
    print(f"20 local interval cases and {count:,} complete words verified ({turns:,} signed turns).")
    extended = 0
    while extended < 160:
        n = random.randrange(9, 37)
        plus = set(random.sample(range(n), random.randrange(3, n-2)))
        bits = [i in plus for i in range(n)]
        front = [random.choice((-1, 1))*random.randint(1, n) for _ in range(2*n)]
        layout = [bits[v % n] for v in apply_affine(range(n), front)]
        if not any(layout[i] == layout[(i+1) % n] == layout[(i+2) % n] for i in range(n)):
            continue
        word = front + list(undo(front)) + uniform_word(bits, 3)
        extend_height(bits, 3, word, len(front), 3*(n-len(plus)))
        extended += 1
    print(f"{extended} additional height extensions verified from unrestricted midpoint orders.")


if __name__ == '__main__':
    verify()
