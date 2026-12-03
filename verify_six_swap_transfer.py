"""Central rotations with sparse triple residues and with paired marked gaps."""
from collections import Counter, defaultdict
import gzip
from itertools import product
from pathlib import Path
import subprocess
import tempfile

from agy_branch.verify_six_swap_residue_absorption import (
    apply_circ, b_cap, boundaries, build_verified_bank, compose_circle_191,
    fiber_f, insert_many_191, perm_word, shift_word, synthesize_raw_h_chart,
    verify_chart_191, word_q, word_w,
)
from verify_six_mark_two_gaps import compile_checker, example_partition

ROOT = Path(__file__).resolve().parent


def triple_residue(word):
    return (word.count("B") - word.count("C")) % 3


def defects_in_gap(gap):
    return sum(triple_residue(run) != 0 for run in gap.split("A"))


def minimum_defects(gap):
    """Minimum over all neutral erasures inside one mark gap, with surviving letter indices."""
    # At raw prefix i, price[r] counts completed nonzero triple intervals.
    # best_at[f][r] remembers a previous prefix with the same full fiber.
    price = [0, float("inf"), float("inf")]
    best_at = {}
    back = []
    pred = [None] * 3
    a = d = 0
    for i in range(len(gap) + 1):
        previous = best_at.setdefault((a, d), [(float("inf"), None)] * 3)
        for r, (cost, pos) in enumerate(previous):
            if cost < price[r]:
                price[r] = cost
                pred[r] = pos, r, False
            if price[r] < cost:
                previous[r] = price[r], i
        back.append(pred)
        if i == len(gap):
            break
        ch = gap[i]
        if ch not in "ABC":
            raise ValueError("A gap may contain only A, B and C.")
        next_price = [float("inf")] * 3
        pred = [None] * 3
        change = (ch == "B") - (ch == "C")
        for r, value in enumerate(price):
            rr = 0 if ch == "A" else (r + change) % 3
            candidate = value + (ch == "A" and r != 0)
            if candidate < next_price[rr]:
                next_price[rr] = candidate
                pred[rr] = i, r, True
        a, d = (a + (ch == "A")) % 6, (d + change) % 3
        price = next_price
    r = min(range(3), key=lambda x: price[x] + (x != 0))
    optimum = price[r] + (r != 0)
    indices = []
    i = len(gap)
    while i:
        j, s, keep = back[i][r]
        if keep:
            indices.append(j)
        i, r = j, s
    indices.reverse()
    previous = -1
    for j in indices + [len(gap)]:
        assert fiber_f(gap[previous + 1:j]) == (0, 0)
        previous = j
    assert defects_in_gap("".join(gap[j] for j in indices)) == optimum
    return optimum, indices


def brute_defects(gap):
    # Enumerate the subsequences with neutral complements, without using the recurrence.
    prefix = [fiber_f(gap[:i]) for i in range(len(gap) + 1)]
    def walk(start, kept):
        if prefix[start] == prefix[-1]:
            yield defects_in_gap(kept)
        for i in range(start, len(gap)):
            if prefix[start] == prefix[i]:
                yield from walk(i + 1, kept + gap[i])
    return min(walk(0, ""))


def circle_defects(word, minimize):
    assert word.count("M") == 6
    origin = word.index("M")
    rotated = word[origin:] + word[:origin]
    gaps = rotated[1:].split("M")
    return sum(minimum_defects(g)[0] if minimize else defects_in_gap(g) for g in gaps)


def check_minimization():
    count = 0
    for length in range(9):
        for letters in product("ABC", repeat=length):
            gap = "".join(letters)
            assert minimum_defects(gap)[0] == brute_defects(gap)
            count += 1
    assert count == 9841
    print(f"Neutral erasure minima matched independent subsequence enumeration on all {count} gaps through length 8.", flush=True)


def check_charts(summary, filename, number):
    charts = defaultdict(list)
    keys = set()
    largest = 0
    with gzip.open(ROOT / filename, "rt") as source, summary.open("w") as out:
        for record in source:
            word, e, price, split, *moves = record.split()
            e, price, split = int(e), int(price), int(split)
            turns = tuple(map(int, moves))
            assert word and set(word) <= set("ABCM") and (word, e) not in keys
            assert 0 <= split <= len(turns)
            keys.add((word, e))
            n = word_w(word)
            assert e % 3 == 0 or (n - e) % 3 == 0
            tile = perm_word(word), e, turns[:split], turns[split:]
            assert verify_chart_191(tile, boundaries(word)) == price
            charts[word].append((e, price, tile))
            largest = max(largest, n)
            print(word, e, price, file=out)
    assert (len(keys), largest) == (number, 22)
    print(f"Replayed both signed endpoints and all letter cuts on {len(keys)} charts, maximum width {largest}.", flush=True)
    return charts


def replay(charts, raw_bank, core, decor):
    origin, route = example_partition(core, charts)
    cursor = origin
    tiles = []
    for word, tile in route:
        attach = []
        for j, site in enumerate(boundaries(word)):
            z = decor.get((cursor + j) % len(core), "")
            if z:
                assert fiber_f(z) == (0, 0)
                inner = synthesize_raw_h_chart(raw_bank, z)
                assert inner[0] == perm_word(z) and inner[1] == word_q(z)
                assert verify_chart_191(inner) <= 0
                attach.append((site, inner))
        tiles.append(insert_many_191(tile, attach))
        cursor += len(word)
    raw = "".join(decor.get(i, "") + c for i, c in enumerate(core))
    shift = sum(word_w(decor.get(i, "") + core[i]) for i in range(origin))
    b, n = word_q(raw) + 3, word_w(raw)
    moves = shift_word(n, shift, compose_circle_191(n, b, tiles))
    assert apply_circ([(x + b) % n for x in perm_word(raw)], moves) == list(range(n))
    cap = 3 * (raw.count("A") % 2)
    charge = 3 * len(moves) - b * (n - b)
    assert charge <= cap and len(moves) <= b_cap(n)
    return n, b, len(moves), charge, circle_defects(raw, False), circle_defects(raw, True)


def examples(charts):
    raw_bank = build_verified_bank()
    first = "CCMAMAAMBBMAMAAM"
    second = "CCMAAMAMBBMAAMAM"
    cases = [(first, {}), (second, {}), (first, {1: "BACA" * 3}),
             (second, {1: "BACA" * 3, 10: "AAAAAA", 12: "BC"}),
             ("BAAAMMMCAAAAAAMMM", {})]
    for core, decor in cases:
        assert circle_defects(core, False) == 2
        n, b, turns, charge, initial, optimal = replay(charts, raw_bank, core, decor)
        assert optimal == 2
        print(f"Labeled {n}-site board, offset {b}, {turns} turns, charge {charge}, "
              f"triple intervals of nonzero residue {initial} before and {optimal} after minimization.", flush=True)


def example_pairs(charts):
    w = "BAACABACACAAB"
    dual = w.translate(str.maketrans("BC", "CB"))
    pair_routes = {}
    for first, second in product((w, dual), repeat=2):
        word = "M" + first + "M" + second
        dp = [{(0,False): (0, [])}] + [{} for _ in word]
        for i in range(len(word)):
            for j in range(i+1, len(word)+1):
                for e, v, chart in charts.get(word[i:j], ()):
                    for (prev,wide), (cost,route) in dp[i].items():
                        key = prev+e, wide or e>=3
                        if cost+v < dp[j].get(key, (float("inf"),[]))[0]:
                            dp[j][key] = cost+v, route+[chart]
        cost, route = dp[-1][word_q(word)+1, True]
        assert cost <= 0
        pair_routes[first,second] = route
    for gaps in ((w,dual), (w,w,dual,dual), (w,dual)*3, (w,)*6):
        word = "".join("M"+g for g in gaps)
        n, b = word_w(word), word_q(word)+len(gaps)//2
        tiles = [tile for i in range(0,len(gaps),2) for tile in pair_routes[gaps[i],gaps[i+1]]]
        moves = compose_circle_191(n,b,tiles)
        assert sum(t[1] for t in tiles) == b and b%3 == 0
        assert apply_circ([(x+b)%n for x in perm_word(word)], moves) == list(range(n))
        charge = 3*len(moves)-b*(n-b)
        assert charge <= 0 and len(moves) <= b_cap(n)
        assert all(minimum_defects(g)[0] == 6 for g in gaps)
        print(f"Paired-gap labeled replay on {n} sites and {len(gaps)} marks, "
              f"offset {b}, {len(moves)} turns, charge {charge}.", flush=True)


def fiber_sum(*args):
    return sum(a for a, _ in args) % 3, sum(b for _, b in args) % 3


def convolution(left, right):
    counts = Counter()
    for f, u in left.items():
        for g, v in right.items():
            counts[fiber_sum(f, g)] += u*v
    return counts


def check_residual_graph(path):
    with gzip.open(ROOT/"paired_marked_gap_residual.tsv.gz", "rb") as source:
        assert source.read() == path.read_bytes()
    incoming, outgoing = defaultdict(Counter), defaultdict(Counter)
    left_max, right_max = {}, {}
    pairs = Counter()
    def fiber(word):
        a,b = fiber_f(word)
        return a%3,b
    for line in path.read_text().splitlines():
        a,b,cost = line.split()
        a,b = ("" if x=="_" else x for x in (a,b))
        assert int(cost) in (3,6,9,63)
        r,s = defects_in_gap(a),defects_in_gap(b)
        assert r+s <= 5 and max(r,s) <= 4
        fa,fb = fiber(a),fiber(b)
        incoming[b][fa] += 1
        outgoing[a][fb] += 1
        pairs[fiber_sum(fa,fb)] += 1
        left_max[b] = max(left_max.get(b,0),r)
        right_max[a] = max(right_max.get(a,0),s)
    triples = Counter()
    chain_max = 0
    for center in incoming.keys() & outgoing.keys():
        chain_max = max(chain_max,left_max[center]+defects_in_gap(center)+right_max[center])
        for ends, count in convolution(incoming[center],outgoing[center]).items():
            triples[fiber_sum(fiber(center),ends)] += count
    assert (sum(pairs.values()),sum(triples.values()),chain_max) == (27971,3018307,9)

    free = Counter()
    def enumerate_paths(a,d,seen):
        free[a%3,d] += 1
        for aa,dd in (((a+1)%6,d),(a,(d+1)%3),(a,(d+2)%3)):
            if (aa,dd) not in seen:
                enumerate_paths(aa,dd,seen|{(aa,dd)})
    enumerate_paths(0,0,{(0,0)})
    power = [Counter({(0,0):1})]
    for _ in range(6):
        power.append(convolution(power[-1],free))
    count = power[6][0,0]
    adjacent = convolution(triples,power[3])[0,0]
    opposite = convolution(convolution(pairs,pairs),power[2])[0,0]
    upper = 6*adjacent + 3*opposite
    assert count == 187116230980501429531922722
    print(f"Residual directed two-edge paths: {sum(triples.values())}; maximum three-gap run sum {chain_max}. "
          f"At most {upper} of {count} phase-zero rooted six-gap descriptions can miss both pairings. "
          f"Adjacent-edge events {adjacent}, opposite-edge events {opposite}.", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable certificate checks.")
    check_minimization()
    with tempfile.TemporaryDirectory() as work:
        summary = Path(work) / "checked.txt"
        binary = Path(work) / "six_swap_transfer"
        charts = check_charts(summary, "six_swap_transfer_charts.txt.gz", 7495)
        examples(charts)
        pair_summary = Path(work) / "checked_pairs.txt"
        pair_charts = check_charts(pair_summary, "paired_marked_gap_charts.txt.gz", 19229)
        example_pairs(pair_charts)
        compile_checker(ROOT / "six_swap_transfer.cpp", binary)
        residual = Path(work) / "residual.tsv"
        subprocess.run([str(binary), str(summary), str(pair_summary), str(residual)], check=True)
        check_residual_graph(residual)


if __name__ == "__main__":
    main()
