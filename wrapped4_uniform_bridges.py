"""Construct two coordinated gatherings for a uniform affine height.

The order of the zero labels is preserved. The two gatherings are allowed
the same final permutation of the one labels. All returned turns have signed
one-based physical window starts.
"""

from functools import cache
import gzip
from pathlib import Path
from random import Random

from wrapped4_binary_excess import binary_word
from wrapped4_bridge import binary_source, rotate_linear
from wrapped4_general import shifted, undo
from wrapped4_shuffles import emit_base, emit_sweep


@cache
def catalogue():
    result = {}
    with gzip.open(Path(__file__).with_name("uniform_bridge_words.txt.gz"), "rt") as rows:
        for line in rows:
            bits, order, front_pad, back_pad, cut, *letters = line.split()
            pi = [] if order == "-" else [int(ch, 16) for ch in order]
            a, p = bits.count("0"), bits.count("1")
            assert bits not in result and sorted(pi) == list(range(p))
            words = tuple(map(int, letters))
            plans = [(int(front_pad), words[:int(cut)]), (int(back_pad), words[int(cut):])]
            for side, (pad, word) in enumerate(plans):
                zero, one = 0, 0
                state = list(range(12))
                for i, bit in enumerate(bits, pad):
                    if bit == "0":
                        state[i] = pad + zero + side * p
                        zero += 1
                    else:
                        state[i] = pad + pi[one] + (1 - side) * a
                        one += 1
                for move in word:
                    rotate_linear(state, move)
                assert state == list(range(12))
            result[bits] = tuple(plans)
    assert len(result) == 8190
    return result


def complement(bits):
    return bits.translate(str.maketrans("01", "10"))


def physical_action(state, word):
    state = list(state)
    n = len(state)
    for move in word:
        sites = [(abs(move) - 1 + j) % n for j in range(4)]
        old = [state[j] for j in sites]
        step = 1 if move > 0 else -1
        for j, site in enumerate(sites):
            state[site] = old[(j + step) % 4]
    return state


def exchange_word(a, b):
    word = []
    emit_base(word, 0, "1" * a + "0" * b, exchange=True)
    return word


def gathers(bits, n):
    """Construct two words relative to site zero of a physical n-site host."""
    @cache
    def build(w):
        if not w or len(set(w)) == 1:
            return (), ()
        options = [(binary_word(w), binary_word(complement(w)))]
        if w in catalogue():
            options.append(tuple(tuple(shifted(word, -h, n))
                                 for h, word in catalogue()[w]))
        j = w.find("000")
        if j >= 0:
            left, right = [], []
            _, v = emit_sweep(left, 0, w, j, True)
            _, other = emit_sweep(right, 0, complement(w), j, False)
            assert other == complement(v)
            f, b = build(v)
            options.append((left + list(shifted(f, 3, n)), right + list(b)))
        for j in range(1, len(w)):
            u, v = w[:j], w[j:]
            f1, b1 = build(u)
            f2, b2 = build(v)
            a, p = u.count("0"), u.count("1")
            c, q = v.count("0"), v.count("1")
            front = list(f1) + list(shifted(f2, j, n))
            back = list(b1) + list(shifted(b2, j, n))
            front.extend(shifted(exchange_word(p, c), a, n))
            back.extend(shifted(exchange_word(a, q), p, n))
            options.append((front, back))
        f, b = min(options, key=lambda pair: sum(map(len, pair)))
        return tuple(f), tuple(b)

    return build(bits)


def uniform_word(bits, spares, use_literal=False):
    """Sort a mask starting with the designated consecutive zero separator."""
    if not bits.startswith("0" * spares) or not 0 < spares < bits.count("0"):
        raise ValueError("The separator must be a nonempty proper subset of the zeros.")
    n, q = len(bits), bits.count("0")
    core = bits[spares:]
    if use_literal:
        plans = catalogue()[core]
        front, back = [list(shifted(word, -pad, n)) for pad, word in plans]
    else:
        front, back = gathers(core, n)
    return list(shifted(front, spares, n)) + list(shifted(undo(back), q, n))


def verify():
    cases = moves = 0
    for core in catalogue():
        for spares in (1, 2, 3):
            bits = "0" * spares + core
            if len(bits) < 12 or bits.count("0") == spares:
                continue
            word = uniform_word(bits, spares, use_literal=True)
            x = binary_source([b == "1" for b in bits], bits.count("0") - spares)
            assert physical_action([i % len(bits) for i in x], word) == list(range(len(bits)))
            cases += 1
            moves += len(word)
    rng = Random(261122)
    for _ in range(50):
        spares = rng.randrange(1, 4)
        core = "".join(rng.choice("01") for _ in range(rng.randrange(13, 24)))
        bits = "0" * spares + core
        word = uniform_word(bits, spares)
        x = binary_source([b == "1" for b in bits], core.count("0"))
        assert physical_action([i % len(bits) for i in x], word) == list(range(len(bits)))
        cases += 1
        moves += len(word)
    print(f"Replayed {cases} full physical words ({moves} turns) using the paired gatherings.")


if __name__ == "__main__":
    verify()
