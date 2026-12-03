"""Sort a rotation composed with an arbitrary permutation of given transposition length."""

from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_color_reduction import complement, normal_form, stable_route
from wrapped4_crossing_repair import repair
from wrapped4_contract_triples import value
from wrapped4_general import insert_left, shifted, undo
from wrapped4_perfect_binary import uniform_word
from wrapped4_permuted_blocks import transposition_length
from wrapped4_rotation_words import rotation_word
from wrapped4_uniform_bridges import physical_action


def split_cycles(y, k):
    n = len(y)
    f = [i + (v-i) % n for i, v in enumerate(y)]
    original = list(f)
    swaps = []
    for i in range(n):
        while f[i] % n != i:
            j = f[i]
            a, b = (i, j) if value(f, j) <= i+n else (j-n, i)
            small, large = value(f, a), value(f, b)
            assert a < b and small < large < small+n
            swaps.append((large-k, small-k))
            f[a % n] = large - (a // n)*n
            f[b % n] = small - (b // n)*n
    return original, f, swaps


def rotate_lift_word(positive, b, seam):
    n = len(positive)
    if b % 3 == 0:
        return uniform_word(positive, b)
    if (n-b) % 3 == 0:
        reflected = [not positive[-i % n] for i in range(n)]
        word = uniform_word(reflected, n-b)
        return [(-1 if g > 0 else 1)*(1 + (-(abs(g)-1)-3) % n) for g in word]
    v = ''.join('1' if positive[(seam+i) % n] else '0' for i in range(n))
    front, rear = stable_route(v), stable_route(complement(v))
    return list(shifted(front, seam, n)) + list(shifted(undo(rear), seam+b, n))


def route(x, b):
    n = len(x)
    if n < 12 or not 0 <= b < n:
        raise ValueError("Use an offset on a circle of at least twelve sites")
    y = [(v-b) % n for v in x]
    if sorted(y) != list(range(n)):
        raise ValueError("Expected a permutation")
    k = n-b
    free = [i for i in range(n) if y[i] == i]
    upper = k - sum(v < i for i, v in enumerate(y))
    if not b or not 0 <= upper <= len(free):
        order, word, h = y.copy(), [], 0
        for i in range(n):
            if order[i] == i:
                continue
            j = order.index(i)
            start, distance = (i, j-i) if 2*(j-i) <= n else (j, n-j+i)
            word.extend(insert_left(start, distance, n))
            word.extend(undo(insert_left(start+1, distance-1, n)))
            order[i], order[j] = order[j], order[i]
            h += 1
        word.extend(rotation_word(n, b))
        assert physical_action(x, word) == list(range(n))
        assert 3*len(word) <= b*k + 10 + h*(n+27)
        return word, h
    original, endpoint, swaps = split_cycles(y, k)
    best = None
    for start in range(max(1, len(free))):
        upper_sites = {free[(start+i) % len(free)] for i in range(upper)}
        signs = [v == i+n or i in upper_sites for i, v in enumerate(endpoint)]
        seam = free[start] if free else 0
        bits = ''.join('1' if signs[(seam+i) % n] else '0' for i in range(n))
        cyc = bits + bits[:2]
        triple = b % 3 == 0 and '000' in cyc or k % 3 == 0 and '111' in cyc
        score = (not triple, len(normal_form(bits)))
        if best is None or score < best[0]:
            best = score, upper_sites, signs, seam
    score, upper_sites, signs, seam = best
    word = rotate_lift_word(signs, b, seam)
    lift = [i+b if flag else i-k for i, flag in enumerate(signs)]
    assert apply_affine(lift, word) == list(range(n))
    for large, small in reversed(swaps):
        lift, word = repair(lift, word, large, small)
    assert lift == [v-k+n*(i in upper_sites) for i, v in enumerate(original)]
    assert [v % n for v in lift] == list(x)
    assert apply_affine(lift, word) == list(range(n))
    h, moved = len(swaps), n-len(free)
    extra = 0 if not score[0] else 6 if b % 3 == 0 or k % 3 == 0 else 2*moved+28
    assert 3*len(word) <= b*k + 9*h + extra
    return word, h


def verify():
    rng = Random(958271)
    records = turns = 0
    for n in range(12, 37):
        for b in range(n):
            for _ in range(2):
                y = list(range(n))
                for _ in range(rng.randrange(1, min(8, n//2))):
                    a, z = rng.sample(range(n), 2)
                    y[a], y[z] = y[z], y[a]
                x = [(v+b) % n for v in y]
                word, h = route(x, b)
                assert h == transposition_length(y)
                cap = (n*n//4+4)//3
                if n >= 12*h+12 and 3*cap-b*(n-b) >= 13*h+28:
                    assert len(word) <= cap
                records += 1
                turns += len(word)
    print(f"{records:,} rotation perturbations and {turns:,} signed four-turns replayed.")


if __name__ == "__main__":
    verify()
