"""Verify the neutral substitutions, the bounded marked cores, and their physical words."""
from collections import Counter, deque
import gzip
from itertools import product
from pathlib import Path

from agy_branch.verify_balanced_mixed_six_mark import (
    LETTER_Q, LETTER_W, apply_circ, build_pure_triple_neutral_chart,
    build_verified_bank, compose_circle_universal, is_common_cut_191, perm_word,
    rot_linear_inplace, shift_word,
    synthesize_stage1_unmarked_chart, verify_chart_191,
)
from wrapped4_intervals import insert_many, physical_word


ROOT = Path(__file__).resolve().parent


def fibers(word):
    a = d = 0
    states = [(a, d)]
    for ch in word:
        assert ch in "ABC"
        a = (a + (ch == "A")) % 6
        d = (d + (ch == "B") - (ch == "C")) % 3
        states.append((a, d))
    return states


def split_at_letters(word, kept):
    blocks = [word[left + 1:right] for left, right in zip([-1] + kept, kept + [len(word)])]
    assert all(fibers(block)[-1] == (0, 0) for block in blocks)
    return "".join(word[i] for i in kept), blocks


def reduce_gap(word):
    """Keep the edge immediately after the last visit to each surviving state."""
    states = fibers(word)
    last = {state: pos for pos, state in enumerate(states)}
    pos, kept = 0, []
    while True:
        end = last[states[pos]]
        if end == len(word):
            break
        kept.append(end)
        pos = end + 1
    core, blocks = split_at_letters(word, kept)
    visited = fibers(core)
    assert len(set(visited)) == len(visited)
    assert len(core) <= 17 and sum(LETTER_W[ch] for ch in core) <= 46
    return core, blocks


def swap_core(word):
    """Recognize a gap consisting of surviving swaps interspersed with neutral words."""
    states = fibers(word)
    r, d = states[-1]
    if d:
        return None
    kept = []
    for i, ch in enumerate(word):
        if len(kept) == r:
            break
        if ch == "A" and states[i] == (len(kept), 0):
            kept.append(i)
    return split_at_letters(word, kept) if len(kept) == r else None


def keep_return(word):
    """Keep the first edge of a nonempty neutral word and erase loops after it."""
    assert word and fibers(word)[-1] == (0, 0)
    suffix, blocks = reduce_gap(word[1:])
    loop = word[0] + suffix
    states = fibers(loop)
    assert states[-1] == states[0] and len(set(states[:-1])) == len(states) - 1
    return loop, [""] + blocks


def word_of(gaps):
    return "".join("M" + "A" * g for g in gaps)


def representative(gaps):
    forms = [gaps[i:] + gaps[:i] for i in range(6)]
    return min(forms + [g[::-1] for g in forms])


def boundaries(word):
    cuts, size = [], 0
    for ch in word:
        cuts.append(size)
        size += LETTER_W[ch]
    return tuple(cuts)


def read_certificates(filename, role):
    charts, routes = {}, {}
    path = ROOT / filename
    contents = gzip.decompress(path.read_bytes()).decode() if path.suffix == ".gz" else path.read_text()
    for line in contents.splitlines():
        kind, *items = line.split()
        if kind == "chart":
            ident, word, offset, price, split, *moves = items
            ident, offset, price, split = map(int, (ident, offset, price, split))
            moves = tuple(map(int, moves))
            alphabet = "AM" if role == "core" else "ABCM"
            assert ident not in charts and word and set(word) <= set(alphabet) and 0 <= split <= len(moves)
            tile = (perm_word(word), offset, moves[:split], moves[split:])
            assert verify_chart_191(tile, boundaries(word)) == price
            charts[ident] = (word, tile, price)
        else:
            assert kind == role
            key, mark_offset, origin, *pieces = items
            entry = key, int(mark_offset)
            assert entry not in routes
            routes[entry] = int(origin), tuple(map(int, pieces))
    return charts, routes


def check_partition(word, charts, route, offset, cap):
    origin, parts = route
    assert 0 <= origin < len(word)
    assert "".join(charts[i][0] for i in parts) == word[origin:] + word[:origin]
    tiles = [charts[i][1] for i in parts]
    assert sum(tile[1] for tile in tiles) == offset
    assert len(tiles) == 1 or max(tile[1] for tile in tiles) >= 3
    assert all((len(t[0]) - t[1]) % 3 == 0 or (t[1] - offset) % 3 == 0 for t in tiles)
    price = sum(charts[i][2] for i in parts)
    assert price <= cap
    sig = perm_word(word)
    n = len(sig)
    moves = compose_circle_universal(n, offset, [("191", tile) for tile in tiles])
    assert 3 * len(moves) - offset * (n - offset) == price
    moves = shift_word(n, len(perm_word(word[:origin])), moves)
    assert apply_circ([(x + offset) % n for x in sig], moves) == list(range(n))
    inverse = perm_word(word.translate(str.maketrans("BC", "CB")))
    conjugate = [-m for m in reversed(shift_word(n, n - offset, moves))]
    assert apply_circ([(x - offset) % n for x in inverse], conjugate) == list(range(n))


def check_routes():
    charts, routes = read_certificates("six_mark_neutral_core_certificates.txt", "core")
    multiplicity = Counter(representative(p) for p in product(range(6), repeat=6) if sum(p) % 3 == 0)
    expected = {("".join(map(str, g)), h) for g in multiplicity for h in (0, 1, 3, 4) if sum(g) or h in (0, 3)}
    assert set(routes) == expected and sum(multiplicity.values()) == 15552
    sizes = Counter()
    used = set()
    for (key, h), route in routes.items():
        gaps = tuple(map(int, key))
        used.update(route[1])
        s = sum(gaps)
        check_partition(word_of(gaps), charts, route, s + h, 4 if h % 3 else 3 * (s % 2))
        if h == 3:
            sizes[s] += 1
    assert used == set(charts) and max(len(c[1][0]) for c in charts.values()) == 18
    print(f"Replayed {len(charts)} charts, every letter boundary, {len(routes)} labeled core words and their inverses.")
    print("Dihedral classes in order of 0, 3, ..., 30 swaps:", [sizes[s] for s in range(0, 31, 3)])


def check_substitutions():
    bank = build_verified_bank()
    skeleton = "AMM" * 3
    back = (-4, -1, -5, -6, 4, -1, -7, -8, -9, 6, 4, 3, -5)
    core = (tuple(perm_word(skeleton)), 6, (), back)
    cuts = boundaries(skeleton)
    assert verify_chart_191(core, cuts) == 3
    lengths = []
    for k in range(4):
        inserts = ("", "B" * (3 * k), "C" * (3 * k)) * 3
        intervals = [(d, build_pure_triple_neutral_chart(bank, z)) for d, z in zip(cuts, inserts) if z]
        tile = insert_many(core, intervals)
        w = "".join(z + c for c, z in zip(skeleton, inserts))
        n = len(tile[0])
        assert n == 12 + 54 * k and tile[1] == n // 2 and list(tile[0]) == perm_word(w)
        # The input starts at the preceding one-site mark. Restore those original labels.
        original = ("MA" + "B" * (3 * k) + "M" + "C" * (3 * k)) * 3
        assert original[1:] + original[:1] == w
        moves = shift_word(n, 1, physical_word(tile))
        assert apply_circ([(x + n // 2) % n for x in perm_word(original)], moves) == list(range(n))
        assert len(moves) == (n * n + 15) // 12
        lengths.append(len(moves))
    print("Physical lengths on the O_k family for k=0,1,2,3:", lengths)
    # Fill all nine cuts at once, including the seam, with unequal intervals and mixed swaps.
    packets = ("BC", "CB", "BBBBBB", "CCC", "AAAAAA", "BBB", "CB", "CCC", "BC")
    inner = [synthesize_stage1_unmarked_chart(bank, z) for z in packets]
    tile = insert_many(core, zip(cuts, inner))
    word = "".join(z + c for c, z in zip(skeleton, packets))
    assert list(tile[0]) == perm_word(word) and tile[1] == 3 + sum(LETTER_Q[c] for c in word)
    moves = physical_word(tile)
    n, b = len(tile[0]), tile[1]
    assert apply_circ([(x + b) % n for x in tile[0]], moves) == list(range(n))
    assert 3 * len(moves) - b * (n - b) == 3 + sum(verify_chart_191(t) for t in inner) <= 3
    print(f"Reinserted nine nonempty intervals simultaneously on {n} sites in {len(moves)} turns.")


def check_gap_reduction():
    path_count = max_width = max_edges = 0
    returns = set()

    def walk(a, d, visited, word, width):
        nonlocal path_count, max_width, max_edges
        path_count += 1
        max_width, max_edges = max(width, max_width), max(len(word), max_edges)
        for ch, u, v, h in (("A", (a + 1) % 6, d, 2), ("B", a, (d + 1) % 3, 3), ("C", a, (d - 1) % 3, 3)):
            bit = 1 << (3 * u + v)
            if (u, v) == (0, 0):
                returns.add(word + ch)
            elif not (visited & bit):
                walk(u, v, visited | bit, word + ch, width + h)

    walk(0, 0, 1, "", 0)
    assert (path_count, max_width, max_edges) == (34484, 46, 17)
    for length in range(9):
        for letters in product("ABC", repeat=length):
            word = "".join(letters)
            reduce_gap(word)
            # Compare the greedy swap test with all neutral-prefix parses.
            states = fibers(word)
            reachable = {0}
            for i, ch in enumerate(word):
                if ch == "A" and states[i][1] == 0:
                    reachable.update(j + 1 for j in tuple(reachable) if j % 6 == states[i][0])
            expected = states[-1][1] == 0 and any(j % 6 == states[-1][0] for j in reachable)
            assert (swap_core(word) is not None) == expected
            if word and states[-1] == (0, 0):
                loop, blocks = keep_return(word)
                assert loop in returns and "".join(z + c for z, c in zip(blocks, loop)) + blocks[-1] == word
    longest = "BBA" * 5 + "BB"
    assert reduce_gap(longest)[0] == longest
    long_word = longest + ("CB" * 19 + "A" * 12)
    core, blocks = reduce_gap(long_word)
    assert "".join(z + c for z, c in zip(blocks, core)) + blocks[-1] == long_word
    assert fibers(long_word)[-1] == fibers(core)[-1]
    assert swap_core("B" * 10 + "A" + "C" * 10) is None
    print("Enumerated 34,484 simple gap paths, of maximum 17 letters and 46 sites.")
    return returns


def check_returns(returns):
    charts, routes = read_certificates("six_mark_neutral_return_certificates.txt.gz", "return")
    assert len(returns) == 11735 and set(routes) == {(w, h) for w in returns for h in (1, 4)}
    used = set()
    for (loop, h), route in routes.items():
        used.update(route[1])
        check_partition("MMMMMM" + loop, charts, route, sum(LETTER_Q[ch] for ch in loop) + h, 4)
    assert used == set(charts) and max(len(c[1][0]) for c in charts.values()) == 21
    print(f"Replayed {len(charts)} charts and all {len(routes)} labeled return words and their inverses.")


def check_reduced_cuts():
    pairs = positive = negative = 0
    for n in range(4, 7):
        identity = tuple(range(n))
        paths = {identity: ()}
        queue = deque([identity])
        while queue:
            row = queue.popleft()
            for i in range(n - 3):
                group = row[i:i + 4]
                for mv, raises in ((i + 1, group[0] == min(group)), (-i - 1, group[-1] == max(group))):
                    if not raises:
                        continue
                    nxt = list(row)
                    rot_linear_inplace(nxt, mv)
                    nxt = tuple(nxt)
                    if nxt not in paths:
                        paths[nxt] = paths[row] + (mv,)
                        queue.append(nxt)
        for src, front in paths.items():
            rank = {label: i for i, label in enumerate(src)}
            for dst, forward in paths.items():
                back = tuple(-mv for mv in reversed(forward))
                for e in range(n + 1):
                    first, second = src[:e], src[e:]
                    sig = dict(zip(second + first, dst))
                    x = y = inversions = 0
                    for j in range(n):
                        for i in range(j):
                            if sig[i] > sig[j]:
                                inversions += 1
                                x += rank[i] < e <= rank[j]
                            elif (rank[i] < e) == (rank[j] < e) and rank[i] > rank[j]:
                                y += 1
                    assert 3 * (len(front) + len(back)) - e * (n - e) == inversions - 2 * x + 2 * y
                    pairs += 1
                    for c in range(n + 1):
                        if any(sig[i] >= c for i in range(c)):
                            continue
                        ordered = all(all(a < c or b >= c for a, b in zip(group, group[1:]))
                                      for group in (first, second))
                        assert ordered == is_common_cut_191(n, e, front, back, c)
                        positive += ordered
                        negative += not ordered
    assert negative > 0
    print(f"Reduced endpoint criterion: {pairs} charts, {positive} protected and {negative} unprotected direct-sum cuts.")


def main():
    check_routes()
    check_substitutions()
    check_reduced_cuts()
    check_returns(check_gap_reduction())


if __name__ == "__main__":
    main()
