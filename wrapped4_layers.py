"""Count cyclic adjacent-swap distance layers using the arcs of a permutation.

layer_counts(n, depth) gives the number of physical permutations at each
distance floor(n²/4)-t, 0 <= t <= depth. No search of the Cayley graph is
needed. Omitting depth computes the entire distribution.
"""

from collections import Counter
from itertools import permutations
from math import comb, factorial

from wrapped4_general import minimum_lift, universal_excess


def arc_steps(states, limit):
    """Add one nonfixed vertex to a directed arc diagram without loops."""
    result = Counter()
    for (height, lower, defect), count in states.items():
        result[height + 1, lower, defect] += count  # Open both arcs.
        for digit in range(min(height, limit - defect)):
            new_defect = defect + 1 + digit
            result[height, lower, new_defect] += count      # Close upper.
            result[height, lower + 1, new_defect] += count  # Close lower.
        # At a double closure, count ordered pairs of ranks with given sum.
        for digits in range(min(2 * height - 1, limit - defect)):
            ways = min(digits + 1, 2 * height - 1 - digits)
            result[height - 1, lower + 1, defect + 1 + digits] += ways * count
    return result


def layer_counts(n, depth=None):
    if n < 1 or (depth is not None and depth < 0):
        raise ValueError("Expected a positive size and a nonnegative depth.")
    top = n*n // 4
    depth = top if depth is None else min(depth, top)
    counts = [0] * (depth + 1)
    # Keys count active upper arcs, lower sources seen, and defect.
    states = Counter({(0, 0, 0): 1})
    last = min(n - 1, 2 * depth)
    for marked in range(last + 1):
        choices = comb(n, marked)
        for (height, lower, defect), count in states.items():
            if height:
                continue
            for offset in range(marked - lower, n - lower):
                t = top - offset * (n - offset) + defect
                if t <= depth:
                    counts[t] += choices * count
        if marked < last:
            states = arc_steps(states, depth)
            # Each currently open pair of arcs needs a distinct later
            # double closure to return to height zero.
            states = {key: value for key, value in states.items()
                      if key[0] <= last - marked - 1
                      and key[2] + key[0] <= depth}
    return counts


def largest_uncovered_deficit(n):
    """Largest T_n-d2 that the general word bound alone can leave open."""
    top = n*n // 4
    cap = (top + 4) // 3
    return min(top, top - 3 * (cap + 1) + universal_excess(n))


def packed_offset_layers(n, depth):
    """Yield (canonical offset, displacement deficit, arc-deficit counts).

    A fixed site is a separate step. For a given offset M the two exclusions
    ascents > M and descents >= n-M are disjoint. Inversion exchanges their
    statistics, so only the number of descents needs a counter.
    """
    if n < 1 or depth < 0:
        raise ValueError("Expected a positive size and a nonnegative depth.")
    bits = factorial(n).bit_length() + 2
    mask = (1 << (bits * (depth + 1))) - 1
    digit_mask = (1 << bits) - 1

    def geometric(poly, height):
        # Multiply by 1 + t + ... + t^(height-1) using shifts and addition.
        result, length = poly, 1
        for bit in bin(height)[3:]:
            result = (result + (result << (bits * length))) & mask
            length *= 2
            if bit == "1":
                result = (result + (poly << (bits * length))) & mask
                length += 1
        return result

    current = {(0, 0): 1}
    for i in range(n):
        remaining = n-i-1
        following = Counter()
        for (height, descents), poly in current.items():
            if height + 1 <= remaining:
                following[height + 1, descents] += poly
            one_close = 0
            if height:
                one_close = geometric((poly << bits) & mask, height)
                following[height - 1, descents + 1] += geometric(one_close, height)
            if height <= remaining:
                following[height, descents] += poly + one_close
                if one_close:
                    following[height, descents + 1] += one_close
        current = following

    prefix = []
    total = 0
    for d in range(n):
        total += current.get((0, d), 0)
        prefix.append(total)
    for offset in range(n):
        shift = n*n//4 - offset*(n-offset)
        if shift > depth:
            continue
        admissible = prefix[offset] + prefix[n-offset-1] - total
        yield offset, shift, [(admissible >> (bits*q)) & digit_mask
                              for q in range(depth-shift+1)]


def band_budget(size):
    """Minimum worst-case excess from the six- and seven-label placements."""
    groups = (size+6)//7
    return 14*groups + 2*max(0, size-6*groups)


def stable_band(n):
    """Count inputs left by stable placement and the top five distance layers."""
    if n < 12:
        raise ValueError("Stable placement uses a twelve-site line.")
    top = n*n//4
    cap = (top+4)//3
    depth = min(top, top + 14 + band_budget(n-1) - 3*(cap+1))
    remaining = 0
    if depth < 5:
        return remaining
    for b, shift, counts in packed_offset_layers(n, depth):
        for q, count in enumerate(counts):
            deficit = shift + q
            distance = top-deficit
            first_above = cap+1 + ((distance-cap-1) % 2)
            if deficit >= 5 and distance+band_budget(b)+band_budget(n-b) >= 3*first_above:
                remaining += count
    return remaining


def residue_band(n,ordered=False):
    """Count the inputs left by a width bound and the sharp q <= 4 theorem."""
    from verify_stable_rate import band_bound, ordered_band_bound

    if n < 12:
        raise ValueError("Stable placement uses a twelve-site line.")
    top = n*n//4
    cap = (top+4)//3
    if ordered:
        allowance = [ordered_band_bound(b)+ordered_band_bound(n-b-1) for b in range(n)]
    else:
        allowance = [band_bound(b)+band_bound(n-b) for b in range(n)]
    depth = min(top, top+max(allowance)-3*(cap+1))
    if depth < 5:
        return 0
    remaining = 0
    for b, shift, counts in packed_offset_layers(n, depth):
        for q in range(5,len(counts)):
            distance = top-shift-q
            first_above = cap+1+(distance-cap-1)%2
            if distance+allowance[b] >= 3*first_above:
                remaining += counts[q]
    return remaining


def verify():
    for n in range(1, 9):
        top = n*n // 4
        direct = [0] * (top + 1)
        for perm in permutations(range(n)):
            w = minimum_lift(perm)
            length = sum(abs((b - a) // n) for i, a in enumerate(w)
                         for b in w[i + 1:])
            direct[top - length] += 1
        assert layer_counts(n) == direct
        assert layer_counts(n, 4) == direct[:5]
        fast = [0] * (top + 1)
        for _, shift, counts in packed_offset_layers(n, top):
            for q, count in enumerate(counts):
                fast[shift+q] += count
        assert fast == direct
    for n in (9, 10, 12, 15, 16, 20, 24):
        assert sum(layer_counts(n)) == factorial(n)
    assert layer_counts(16, 5) == [1, 122, 5000, 104160, 1332242, 11683184]
    print("Full distributions agree with every permutation through n=8,")
    print("with n! through the listed sizes to 24, and all six certified S16 layers.")
    for n in (16, 22, 100, 1000):
        print(f"n={n}: counts from the top, deficits 0 to 5: {layer_counts(n, 5)}")


if __name__ == "__main__":
    import sys
    if len(sys.argv) == 3 and sys.argv[1] == "stable-band":
        print(stable_band(int(sys.argv[2])))
    elif len(sys.argv) == 3 and sys.argv[1] == "residue-band":
        print(residue_band(int(sys.argv[2])))
    elif len(sys.argv) == 3 and sys.argv[1] == "ordered-band":
        print(residue_band(int(sys.argv[2]),ordered=True))
    elif len(sys.argv) == 1:
        verify()
    else:
        raise SystemExit("Usage: python3 wrapped4_layers.py [stable-band N | residue-band N | ordered-band N]")
