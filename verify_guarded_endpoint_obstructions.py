"""Unrestricted lower bounds for the benchmark split and for the two cuts in AAA."""
from collections import defaultdict, deque
from functools import lru_cache
import gzip
from itertools import permutations
from pathlib import Path

from agy_branch.verify_six_swap_residue_absorption import (
    apply_circ, boundaries, compose_circle_191, perm_word, rot_linear_inplace,
    step_cut, verify_chart_191, word_q, word_w, build_verified_bank, synthesize_raw_h_chart,
)

ROOT = Path(__file__).resolve().parent
BENCHMARK = "MBAMAMAMCAMAMA"
ALPHABET = "MABC"


def inversion_count(row):
    return sum(a > b for i, a in enumerate(row) for b in row[i + 1:])


def rotations(row):
    """Yield every ordinary four-turn and its nonnegative inversion defect."""
    for start in range(len(row) - 3):
        a, b, c, d = row[start:start + 4]
        prefix, suffix = row[:start], row[start + 4:]
        yield prefix + (b, c, d, a) + suffix, 2 * sum(x > a for x in (b, c, d))
        yield prefix + (d, a, b, c) + suffix, 2 * sum(x < d for x in (a, b, c))


@lru_cache(maxsize=None)
def sortable(row, budget):
    if all(a < b for a, b in zip(row, row[1:])):
        return True
    # Inversion count plus remaining budget drops by precisely three each step.
    return any(cost <= budget and sortable(after, budget - cost)
               for after, cost in rotations(row))


def local_orders(letter):
    sigma = perm_word(letter)
    choices = []
    for order in permutations(range(len(sigma))):
        for e in range(len(order) + 1):
            s, t = order[:e], order[e:]
            y = tuple(sigma[i] for i in t + s)
            price = inversion_count(order) + inversion_count(y) - len(s) * len(t)
            choices.append((s, t, price))
    return choices


ORDERS = {ch: local_orders(ch) for ch in ALPHABET}
INV = {ch: inversion_count(perm_word(ch)) for ch in ALPHABET}


def check_negative_price(word):
    sigma = perm_word(word)
    sites = boundaries(word) + [len(sigma)]
    suffix_credit = [sum(INV[c] for c in word[k:]) for k in range(len(word) + 1)]
    checked = 0

    def visit(k, s, t, bare):
        nonlocal checked
        if bare - suffix_credit[k] > -3:
            return
        if k == len(word):
            e, n = len(s), len(sigma)
            if e % 3 and (n - e) % 3:
                return
            p, y = s + t, tuple(sigma[i] for i in t + s)
            assert bare == inversion_count(p) + inversion_count(y) - e * (n - e)
            budget = -3 - bare
            assert 0 <= budget <= 4
            checked += 1
            for first in range(0, budget + 1, 2):
                if sortable(p, first) and sortable(y, budget-first):
                    raise AssertionError(f"Relaxed negative-price endpoints on {word} at {e}")
            return
        for a, b, local in ORDERS[word[k]]:
            visit(k + 1, s + tuple(sites[k] + i for i in a),
                  t + tuple(sites[k] + i for i in b), bare + local)

    visit(0, (), (), 0)
    return checked


def benchmark_splits():
    for k in range(len(BENCHMARK)):
        word = BENCHMARK[k:] + BENCHMARK[:k]
        for j in range(1, len(word)):
            if word[:j].count("A") == 3:
                yield word[:j], word[j:]


def split_lower_bound():
    splits = list(benchmark_splits())
    halves = {part for pair in splits for part in pair}
    substrings = {w[i:j] for w in halves for i in range(len(w))
                  for j in range(i + 1, len(w) + 1)}
    assert (len(splits), len(halves), len(substrings)) == (34, 32, 77)
    assert max(map(lambda s: sum(INV[c] for c in s), substrings)) == 7
    candidates = sum(check_negative_price(w) for w in sorted(substrings))
    print(f"Checked {candidates} ordered endpoint pairs across {len(substrings)} subwords. "
          "Each tile has nonnegative price, so each three-swap half costs at least three.")


def split_upper_bound():
    allowed = defaultdict(list)
    with gzip.open(ROOT / "six_swap_transfer_charts.txt.gz", "rt") as source:
        for record in source:
            word, e, price, split, *moves = record.split()
            if word not in BENCHMARK + BENCHMARK or word.count("A") > 3:
                continue
            e, price, split = int(e), int(price), int(split)
            turns = tuple(map(int, moves))
            tile = perm_word(word), e, turns[:split], turns[split:]
            assert 0 <= split <= len(turns)
            assert e % 3 == 0 or (word_w(word) - e) % 3 == 0
            assert verify_chart_191(tile, boundaries(word)) == price
            allowed[word].append((e, price, tile))

    def menu(part):
        dp = [{(0, False): (0, [])}] + [{} for _ in part]
        for i in range(len(part)):
            for j in range(i + 1, len(part) + 1):
                for e, price, tile in allowed.get(part[i:j], ()):
                    for (prev, wide), (cost, prefix) in dp[i].items():
                        key = prev + e, wide or e >= 3
                        if cost + price < dp[j].get(key, (float("inf"), []))[0]:
                            dp[j][key] = cost + price, prefix + [tile]
        return dp[-1]

    for left, right in benchmark_splits():
        word = left + right
        b, n = word_q(word) + 3, word_w(word)
        options = [(v + u, a + c) for (e, f), (v, a) in menu(left).items()
                   for (h, g), (u, c) in menu(right).items() if e + h == b and (f or g)]
        price, route = min(options, key=lambda x: x[0])
        assert (n, b, price) == (24, 12, 6)
        moves = compose_circle_191(n, b, route)
        assert len(moves) == 50 and apply_circ([(x + b) % n for x in perm_word(word)], moves) == list(range(n))
    print("All 34 closed splits attain six. All 34 labeled 50-turn words sort their 24-site board.")


def aaa_two_cuts():
    n = 6
    moves = [sign * j for j in (1, 2, 3) for sign in (-1, 1)]
    identity = tuple(range(n))
    origin = (identity, (2, 2, 4, 4))
    dist = {origin: 0}
    queue = deque([origin])
    reached = defaultdict(list)
    while queue:
        row, cuts = current = queue.popleft()
        reached[row].append((dist[current], cuts))
        for move in moves:
            p = list(row)
            rot_linear_inplace(p, move)
            trace = tuple(step_cut(n, x, direction, move) for x, direction
                          in zip(cuts, (-1, 1, -1, 1)))
            after = tuple(p), trace
            if after not in dist:
                dist[after] = dist[current] + 1
                queue.append(after)
    assert (len(dist), len(reached), max(dist.values())) == (2729, 720, 8)
    sigma = perm_word("AAA")
    for e in range(n + 1):
        best = [float("inf")] * 4
        for p, paths in reached.items():
            y = tuple(sigma[i] for i in p[e:] + p[:e])
            for d, (l, r, u, v) in paths:
                for k, (ll, rr, uu, vv) in reached[y]:
                    first = r <= e + ll and rr <= n - e + l
                    second = v <= e + uu and vv <= n - e + u
                    mask = int(first) + 2 * int(second)
                    best[mask] = min(best[mask], d + k)
        assert best[3] == float("inf")
        if e == 3:
            assert best[0] == best[1] == best[2] == 4
    print("AAA: 2,729 reachable permutation/trace states. No offset protects both cuts. "
          "Either cut alone costs four endpoint moves at the central offset.")


def physical_sort(row, budget):
    moves = []
    while inversion_count(row):
        for index, (next_row, cost) in enumerate(rotations(row)):
            if cost <= budget and sortable(next_row, budget - cost):
                moves.append((1 + index // 2) * (1 if index % 2 == 0 else -1))
                row, budget = next_row, budget - cost
                break
        else:
            raise AssertionError("Inconsistent endpoint sorting test")
    return moves


def unguarded_discount(word):
    """Search all ordinary charts of price at most -3 at the natural offset."""
    sigma = perm_word(word)
    sites = boundaries(word)
    e, n = word_q(word), len(sigma)
    atom = tuple(k for k, c in enumerate(word) for _ in perm_word(c))
    suffix = [sum(INV[c] for c in word[k:]) for k in range(len(word) + 1)]

    def interleavings(s, t, bare):
        queue = deque([(s, t, bare)])
        seen = {(s, t)}
        while queue:
            s, t, bare = queue.popleft()
            p, y = s + t, tuple(sigma[i] for i in t + s)
            assert bare == inversion_count(p) + inversion_count(y) - e * (n - e)
            budget = -3 - bare
            for first in range(0, budget + 1, 2):
                if sortable(p, first) and sortable(y, budget-first):
                    source = [-m for m in reversed(physical_sort(p, first))]
                    target = physical_sort(y, budget-first)
                    result = sigma, e, source, target
                    assert verify_chart_191(result) == -3
                    return result
            if budget < 2:
                continue
            # One reversed pair of different direct-sum letters costs two.
            for side, row in enumerate((s, t)):
                for j in range(len(row) - 1):
                    if atom[row[j]] >= atom[row[j+1]]:
                        continue
                    after = row[:j] + (row[j+1], row[j]) + row[j+2:]
                    pair = (s, after) if side else (after, t)
                    if pair not in seen:
                        seen.add(pair)
                        queue.append((*pair, bare + 2))
        return None

    def visit(k, s, t, bare):
        if bare - suffix[k] > -3 or len(s) > e or len(t) > n-e:
            return None
        if k == len(word):
            return interleavings(s, t, bare)
        for a, b, local in ORDERS[word[k]]:
            witness = visit(k+1, s + tuple(sites[k]+i for i in a),
                            t + tuple(sites[k]+i for i in b), bare + local)
            if witness is not None:
                return witness
        return None

    return visit(0, (), (), 0)


def odd_factor_prices():
    bank = build_verified_bank()
    prices = {}
    for w in sorted({"".join(p) for p in permutations("AAABC")}):
        first, last = sorted((w.index("B"), w.index("C")))
        same_residue = (last - first - 1) % 3 == 0
        tile = unguarded_discount(w)
        assert (tile is not None) == same_residue
        if tile is None:
            tile = synthesize_raw_h_chart(bank, w)
        prices[w] = verify_chart_191(tile)
        assert tile[0] == perm_word(w) and tile[1] == 6
        assert prices[w] == (-3 if same_residue else 3)
    assert sum(v == -3 for v in prices.values()) == 10
    gap = "BAACABACACAAB"
    dual = gap.translate(str.maketrans("BC", "CB"))
    factors = set()
    for word in (gap, dual):
        fibers = [(word[:i].count("A") % 6, (word[:i].count("B") - word[:i].count("C")) % 3)
                  for i in range(len(word) + 1)]
        assert len(set(fibers)) == len(fibers) and fibers[-1] == (1, 0)
        factors.update(word[i:j] for i in range(len(word)) for j in range(i+1, len(word)+1)
                       if (fibers[j][0]-fibers[i][0]) % 6 == 3 and fibers[j][1] == fibers[i][1])
    assert len(factors) == 8 and all(prices[w] == 3 for w in factors)
    print("All 20 unguarded natural-offset prices for AAABC verified. The 10 with "
          "zero or three intervening swaps cost -3 and the other 10 cost +3. "
          "All 8 odd factors in the extremal example cost +3.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable certificate checks.")
    aaa_two_cuts()
    split_lower_bound()
    split_upper_bound()
    odd_factor_prices()
