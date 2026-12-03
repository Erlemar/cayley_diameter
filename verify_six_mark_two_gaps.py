"""Replay ordinary chart words and verify all balanced six-mark circles with two arbitrary gaps."""
from collections import Counter, defaultdict
import gzip
from itertools import combinations, product
from pathlib import Path
import subprocess
import sys
import tempfile

from agy_branch.verify_balanced_mixed_six_mark import LETTER_W, dihedral_4, perm_word, verify_chart_191


from agy_branch.verify_three_swap_residue_transfer import (
    LETTER_Q, apply_circ, boundaries, build_pure_triple_neutral_chart, compose_circle_191,
    insert_many_191, shift_word,
)


ROOT = Path(__file__).resolve().parent


def compile_checker(source, binary):
    options = ["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror"]
    if sys.platform == "darwin":
        sdk = Path(subprocess.check_output(["xcrun", "--show-sdk-path"], text=True).strip())
        clang = sdk.parent.parent / "usr/bin/clang++"
        options[0] = str(clang) if clang.is_file() else subprocess.check_output(
            ["xcrun", "--find", "clang++"], text=True).strip()
        options.extend(["-isysroot", str(sdk)])
    subprocess.run([*options, str(source), "-o", str(binary)], check=True)


def check_width_eight():
    witnesses = {
        2: ((1, 1), (-4, -5, -1, 4)),
        3: ((1, 1, -3), (5, 4, -1, 4)),
        5: ((1, -4, -5), (2, -1, 3, 4)),
        6: ((1, 4), (-1, 3, -5, -5)),
    }
    attained = set()
    for e, (front, back) in witnesses.items():
        for word, offset, u, v in dihedral_4("BMCM", e, front, back):
            width, cuts = 0, []
            for ch in word:
                cuts.append(width)
                width += LETTER_W[ch]
            assert verify_chart_191((perm_word(word), offset, u, v), cuts) == 6
            attained.add((word, offset))
    assert len(attained) == 16


def check_charts(out):
    charts = defaultdict(list)
    aligned = defaultdict(list)
    seen = set()
    max_width = 0
    with gzip.open(ROOT / "six_mark_two_gap_charts.txt.gz", "rt") as source, out.open("w") as summary:
        for record in source:
            word, e, price, split, *moves = record.split()
            offset, price, split = map(int, (e, price, split))
            turns = tuple(map(int, moves))
            assert 0 <= split <= len(turns) and word and (word, offset) not in seen
            seen.add((word, offset))
            width, cuts = 0, []
            for ch in word:
                cuts.append(width)
                width += LETTER_W[ch]
            assert offset % 3 == 0 or (width - offset) % 3 == 0
            chart = perm_word(word), offset, turns[:split], turns[split:]
            assert verify_chart_191(chart, cuts) == price
            charts[word].append((offset, price, chart))
            if "M" not in word and offset % 3 == 0:
                aligned[word].append((offset, price))
            print(word, offset, price, file=summary)
            max_width = max(max_width, width)
    assert (len(seen), max_width) == (29506, 26)
    print(f"Physically checked {len(seen)} signed endpoint pairs and every letter boundary, "
          f"maximum width {max_width}.", flush=True)
    return aligned, charts


def odd_paths(word="", state=(0, 0), seen=frozenset({(0, 0)})):
    if state == (3, 0):
        yield word
    a, d = state
    for ch, next_state in (("A", ((a+1)%6, d)), ("B", (a, (d+1)%3)), ("C", (a, (d-1)%3))):
        if next_state not in seen:
            yield from odd_paths(word+ch, next_state, seen | {next_state})


def ordinary_price(word, aligned):
    """Join aligned ordinary charts after restoring every neutral insertion inside them."""
    quota = len(word) + word.count("B")
    prefix = [{0:0}] + [{} for _ in word]
    for i in range(len(word)):
        for end in range(i+1, len(word)+1):
            for e, v in aligned.get(word[i:end], ()):
                for previous, price in prefix[i].items():
                    total = previous + e
                    prefix[end][total] = min(prefix[end].get(total, 999), price+v)
    return prefix[-1].get(quota, 999)


def check_odd_paths(aligned, output):
    price_counts = Counter()
    weak = []
    for word in odd_paths():
        dual = word.translate(str.maketrans("BC", "CB"))
        price = min(3, ordinary_price(word, aligned), ordinary_price(dual, aligned))
        price_counts[price] += 1
        if price == 3:
            weak.append(word)
    assert price_counts == {-9:108, -3:344, 3:77}
    output.write_text("".join(word+"\n" for word in weak))
    print("Ordinary charges on the 529 simple odd paths:", dict(sorted(price_counts.items())), flush=True)



def example_partition(core, charts):
    cap = 3 * (core.count("A") % 2)
    for origin in range(len(core)):
        word = core[origin:] + core[:origin]
        best = [{(0,False):(0, [])}] + [{} for _ in word]
        for i in range(len(word)):
            for j in range(i+1, min(len(word), i+16)+1):
                tile_word = word[i:j]
                for offset, price, chart in charts.get(tile_word, ()):
                    delta = offset - sum(LETTER_Q[c] for c in tile_word)
                    for (prev, wide), (cost, prefix) in best[i].items():
                        key = prev+delta, wide or offset >= 3
                        if cost+price < best[j].get(key, (999, None))[0]:
                            best[j][key] = cost+price, prefix+[(tile_word, chart)]
        price, parts = best[-1].get((3,True), (999, []))
        if price <= cap:
            return origin, parts
    raise AssertionError("Failed to reconstruct a physical example")


def replay_partition(core, origin, route, decorations):
    assert "".join(w for w,_ in route) == core[origin:] + core[:origin]
    assert sum(tile[1] for _,tile in route) == 3 + sum(LETTER_Q[c] for c in core)
    assert any(tile[1] >= 3 for _,tile in route)
    odd = perm_word("AAA"), 3, (), (2,-1,-3,-2)
    assert verify_chart_191(odd) == 3
    cursor, tiles = origin, []
    for word, chart in route:
        attach = []
        for local, cut in enumerate(boundaries(word)):
            block = decorations.get((cursor+local)%len(core), "")
            if block:
                inserted = odd if block=="AAA" else build_pure_triple_neutral_chart(block)
                attach.append((cut, inserted))
        tiles.append(insert_many_191(chart, attach))
        cursor += len(word)
    full = "".join(decorations.get(i,"")+c for i,c in enumerate(core))
    n = len(perm_word(full))
    b = sum(LETTER_Q[c] for c in full) + 3
    shift = sum(LETTER_W[core[i]] + len(perm_word(decorations.get(i,""))) for i in range(origin))
    moves = shift_word(n, shift, compose_circle_191(n, b, tiles))
    assert apply_circ([(x+b)%n for x in perm_word(full)], moves) == list(range(n))
    charge = 3*len(moves) - b*(n-b)
    assert (full.count("B")-full.count("C"))%3 == 0 and charge <= 3*(full.count("A")%2)
    return n, b, len(moves), charge


def labeled_examples(charts):
    two = "MBA" + "MM" + "AACAAA" + "MMM"
    six = "".join("M"+w for w in ("AAA","ABABBA","ABBABA","AAA","ACACCA","ACCACA"))
    tests = []
    for core in (two, six):
        tests.extend([(core, {}), (core, {i:"BC" for i in range(0,len(core),3)})])
    tests.append((two, {4:"AAA", 1:"BCCB", 8:"BC"}))
    for core, decorations in tests:
        origin, route = example_partition(core, charts)
        n, b, turns, charge = replay_partition(core, origin, route, decorations)
        print(f"Labeled {n}-site board, {b=}, {turns} turns, charge {charge}.", flush=True)


def two_residue_six_swaps():
    bank, rows, routes = defaultdict(list), [], {}
    for line in (ROOT/"six_mark_two_residue_certificates.txt").read_text().splitlines():
        label, *fields = line.split()
        if label == "T":
            number, word, e, split, *turns = fields
            assert int(number) == len(rows)
            e, split, turns = int(e), int(split), tuple(map(int, turns))
            assert 0 <= split <= len(turns)
            u, v = turns[:split], turns[split:]
            rows.append((word,(perm_word(word), e, u, v)))
            for w, off, a, b in dihedral_4(word, e, u, v):
                tile = perm_word(w), off, a, b
                assert off%3 == 0 or (len(tile[0])-off)%3 == 0
                price = verify_chart_191(tile, boundaries(w))
                bank[w].append((off, price, tile))
        else:
            assert label == "R"
            w, rotation, *parts = fields
            assert w not in routes
            routes[w] = int(rotation), [rows[int(i)] for i in parts]
    assert (len(rows), len(routes)) == (42,30)
    for w, (rotation, route) in routes.items():
        replay_partition(w, rotation, route, {})
    distinct, checked = set(), 0
    dual = str.maketrans("BC","CB")
    for a,b in combinations(range(12),2):
        for x,y in product(("B","BB","C","CC"),repeat=2):
            if ((x+y).count("B")-(x+y).count("C"))%3:
                continue
            word = "".join(ch+{a:x,b:y}.get(i,"") for i,ch in enumerate("MA"*6))
            images = (word, word[::-1], word.translate(dual), word.translate(dual)[::-1])
            canonical = min(s[j:]+s[:j] for s in images for j,ch in enumerate(s) if ch=="M")
            assert canonical in routes
            distinct.add(canonical)
            origin, route = example_partition(word, bank)
            replay_partition(word, origin, route, {})
            checked += 1
    assert (len(distinct),checked) == (29,528)
    stress = "MBAMAMAMCAMAMA"
    origin, route = example_partition(stress, bank)
    physical = []
    for k in range(4):
        fill = {stress.index("B"):"B"*(3*k), stress.index("C"):"C"*(3*k)}
        physical.append(replay_partition(stress,origin,route,fill)[2])
    assert physical == [48,147,300,507]
    print(f"Six alternating swaps, {checked} rooted two-residue boards, 29 symmetry classes, "
          f"four labeled enlargements {physical}.", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the certificate checks are enabled.")
    check_width_eight()
    two_residue_six_swaps()
    with tempfile.TemporaryDirectory() as work:
        rule_file = Path(work) / "checked.txt"
        binary = Path(work) / "two_gaps"
        compile_checker(ROOT / "six_mark_two_gaps.cpp", binary)
        aligned, charts = check_charts(rule_file)
        labeled_examples(charts)
        odd_file = Path(work) / "odd.txt"
        check_odd_paths(aligned, odd_file)
        subprocess.run([str(binary), str(rule_file), str(odd_file)], check=True)


if __name__ == "__main__":
    main()
