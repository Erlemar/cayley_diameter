"""Triple deletion for stable binary gatherings and wrapped uniform-height inputs.

A zero labels a member of the first increasing color class. Moves are signed
one-based starts on the physical circle. The linear routines use a host with
at least twelve sites whenever a residual sorting word borrows padding.
"""

from collections import Counter
from functools import cache
from itertools import product
from random import Random

from wrapped4_binary_excess import binary_bound, binary_word, inversions
from wrapped4_bridge import rotate_linear
from wrapped4_general import shifted, undo
from wrapped4_shuffles import emit_sweep, labeled
from wrapped4_uniform_bridges import binary_source, complement, physical_action


def normal_form(bits):
    """Reduced positive word in the free product of two cyclic groups of order three."""
    stack = []
    for bit in bits:
        if bit not in "01":
            raise ValueError("Expected zero and one symbols")
        if len(stack) >= 2 and stack[-2] == stack[-1] == bit:
            del stack[-2:]
        else:
            stack.append(bit)
    return "".join(stack)


def stable_route(bits, start=0):
    """Delete equal triples at zero excess, then stably sort the reduced interval."""
    moves = []
    while True:
        a, b = bits.find("000"), bits.find("111")
        locations = [pos for pos in (a, b) if pos >= 0]
        if not locations:
            break
        pos = min(locations)
        start, bits = emit_sweep(moves, start, bits, pos, bits[pos] == "0")
    if "10" in bits:
        moves.extend(binary_word(bits, start))
    return moves


def stable_charge(bits):
    residue = normal_form(bits)
    return 0 if "10" not in residue else binary_bound(residue.count("0"), residue.count("1"))


def separator(bits):
    """Choose a zero in a shortest cyclic reduction, retaining a zero if all disappear."""
    if not bits or set(bits) - {"0", "1"} or "0" not in bits:
        raise ValueError("Expected a nonempty mask containing a zero")
    stack = []
    last_zero = None
    for i, bit in enumerate(bits):
        if len(stack) >= 2 and bits[stack[-2]] == bits[stack[-1]] == bit:
            if bit == "0":
                last_zero = i
            del stack[-2:]
        else:
            stack.append(i)
    # The linear normal form has runs of one or two. Only the seam
    # can support a further triple; each such deletion occurs there.
    lo, hi = 0, len(stack)
    while hi-lo >= 3 and bits[stack[lo]] == bits[stack[hi-1]]:
        bit = bits[stack[lo]]
        if bits[stack[lo+1]] == bit:
            if bit == "0":
                last_zero = stack[hi-1]
            lo += 2
            hi -= 1
        elif bits[stack[hi-2]] == bit:
            if bit == "0":
                last_zero = stack[lo]
            lo += 1
            hi -= 2
        else:
            break
    return next((i for i in stack[lo:hi] if bits[i] == "0"), last_zero)


def one_spare_route(bits, at=None):
    """Sort the projected uniform code with height equal to the number of zeros minus one."""
    n, q = len(bits), bits.count("0")
    if n < 12 or set(bits) != {"0", "1"} or q < 2:
        raise ValueError("Expected two colors, at least two zeros and at least twelve sites")
    if at is None:
        at = separator(bits)
    if not 0 <= at < n or bits[at] != "0":
        raise ValueError("The indicated separator must be a zero")
    core = bits[at+1:] + bits[:at]
    front = stable_route(core)
    back = stable_route(complement(core))
    return list(shifted(front, at+1, n)) + list(shifted(undo(back), at+q, n))


def word_census(n):
    """Count all 2**n binary words by the length of their free-product normal form."""
    # H=x(1+H^3) counts first-passage words and G=1/(1-2xH^2) counts returns.
    # Use the last-step recurrence for the number per individual reduced word.
    # The predecessor on its nonterminal color has two extra letters. A final
    # one-letter syllable also has a predecessor obtained by direct deletion.
    # The equal per-word counts at a given length follow from the triangle tree.
    per_word = [1] + [0]*(n+2)
    for step in range(n):
        following = [0]*(n+3)
        following[0] = 2*per_word[2]
        for length in range(1, step+2):
            following[length] = per_word[length-1] + per_word[length+2]
        per_word = following
    forms = [1, 2]
    if n >= 2:
        forms.append(4)
    while len(forms) <= n:
        forms.append(forms[-1]+forms[-2])
    distribution = [u*v for u,v in zip(per_word[:n+1], forms)]
    assert sum(distribution) == 2**n
    return distribution


def verify():
    @cache
    def perfect(bits):
        if "10" not in bits:
            return True
        for i in range(len(bits)-3):
            run = bits[i:i+4]
            if run in ("1000", "1110"):
                step = "0001" if run == "1000" else "0111"
                if perfect(bits[:i]+step+bits[i+4:]):
                    return True
        return False

    masks = 0
    for n in range(18):
        counts = Counter()
        for digits in product("01", repeat=n):
            bits = "".join(digits)
            reduced = normal_form(bits)
            assert perfect(bits) == ("10" not in reduced)
            counts[len(reduced)] += 1
            if "0" in bits:
                at = separator(bits)
                core = bits[at+1:] + bits[:at]
                # Along any cyclic deletion history removing a marked zero
                # last among the zeros, at most four symbols need remain.
                best = min(len(normal_form(bits[i+1:]+bits[:i]))
                           for i, v in enumerate(bits) if v == "0")
                assert len(normal_form(core)) <= max(4, best)
            masks += 1
        assert word_census(n) == [counts[k] for k in range(n+1)]

    rng = Random(462015)
    tested = moves = 0
    for n in range(12,90):
        for _ in range(12):
            bits = "".join(rng.choices("01", k=n))
            if set(bits) != {"0","1"} or bits.count("0") < 2:
                continue
            at = separator(bits)
            core = bits[at+1:] + bits[:at]
            for s in (core, complement(core)):
                offset = rng.randrange(5)
                word = stable_route(s, offset)
                host = list(range(max(12, len(s)+offset+3)))
                host[offset:offset+len(s)] = [offset+j for j in labeled(s)]
                for g in word:
                    assert 0 < abs(g) <= len(host)-3
                    rotate_linear(host, g)
                assert host == list(range(len(host)))
                assert 3*len(word) <= inversions(s)+stable_charge(s)
            word = one_spare_route(bits, at)
            p, a = bits.count("1"), bits.count("0")-1
            lift = binary_source([v == "1" for v in bits], a)
            assert physical_action([v % n for v in lift], word) == list(range(n))
            assert 3*len(word) <= p*a+stable_charge(core)+stable_charge(complement(core))
            tested += 1
            moves += len(word)
    print(f"{masks:,} masks checked against the directed geodesic test and the length census.")
    print(f"{tested:,} full wrapped words replayed, totaling {moves:,} turns.")


if __name__ == "__main__":
    verify()
