"""Reconstruct physical words for the original six-gap descriptions in Claude's entry 65."""
from argparse import ArgumentParser
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from agy_branch import verify_within_gap_triple_transport as tiles

ROOT = Path(__file__).resolve().parent
AUDIT_GAPS = ("ABA", "A", "C", "B", "C", "")


def circle(gaps):
    return "".join("M"+g for g in gaps)


def check_substring_claim():
    bank = tiles.VerifiedBank()
    good = []
    for gap in AUDIT_GAPS:
        for i in range(len(gap)):
            for j in range(i+1, len(gap)+1):
                part = gap[i:j]
                chart = bank.guarded.get((part, tiles.word_q(part)))
                if chart and chart[1] <= -3*(part.count("A") % 2):
                    good.append(part)
    assert good == ["ABA"]
    removed = circle(("",)+AUDIT_GAPS[1:])
    parent = circle(AUDIT_GAPS)
    assert (tiles.fiber_f(parent), tiles.word_w(parent), 3+tiles.word_q(parent)) == ((3,0), 24, 12)
    assert (tiles.fiber_f(removed), tiles.word_w(removed), 3+tiles.word_q(removed)) == ((1,2), 17, 8)
    assert (tiles.word_w("ABA"), tiles.word_q("ABA")) == (7,4)


def read_charts(records):
    charts = []
    for word, offset, price, front, back in records:
        width = tiles.word_w(word)
        assert word and all(c in "ABCM" for c in word)
        assert 0 <= offset <= width and (offset % 3 == 0 or (width-offset) % 3 == 0)
        chart = tiles.perm_word(word), offset, front, back
        assert tiles.verify_chart_191(chart, tiles.boundaries(word)) == price
        charts.append((word, price, chart))
    assert len(charts) == len({(w, ch[1]) for w, _, ch in charts}) == 2762
    return charts


def replay(word, allowed, charts, routes):
    root, cut = min((word[i:]+word[:i], i) for i in range(len(word)) if word[i] == "M")
    offset, ids = routes[root]
    assert 0 <= offset < len(root) and all(0 <= i < len(charts) for i in ids)
    origin = (cut+offset) % len(word)
    parts = [charts[i] for i in ids]
    assert "".join(w for w, _, _ in parts) == word[origin:]+word[:origin]
    n, b = tiles.word_w(word), 3+tiles.word_q(word)
    assert tiles.fiber_f(word) in ((0,0), (3,0)) and b % 3 == (n-b) % 3 == 0
    assert allowed == 3*(word.count("A") % 2)
    selected = [chart for _, _, chart in parts]
    assert sum(ch[1] for ch in selected) == b and max(ch[1] for ch in selected) >= 3
    steps = tiles.compose_circle_191(n, b, selected)
    steps = tiles.shift_word(n, tiles.word_w(word[:origin]), steps)
    initial = [(b+x) % n for x in tiles.perm_word(word)]
    assert tiles.apply_circ(initial, steps) == list(range(n))
    cost = 3*len(steps)-b*(n-b)
    assert cost == sum(p for _, p, _ in parts) <= allowed
    assert len(steps) <= (n*n+15)//12
    return root, n, b, len(steps), cost


def cover_adjacent_edges():
    from verify_opposite_marked_gap_transfer import chart_prices
    from verify_six_mark_two_gaps import compile_checker

    prices = chart_prices()
    for key, (_, price, _) in tiles.VerifiedBank().guarded.items():
        prices[key] = min(price, prices.get(key, price))
    assert len(prices) == 41399
    new_charts = [
        ("AMCCMMB", 6, [-9,-10,8,5,-2,4,3,-6], [-6,-7,-8,5,-2,5,-9]),
        ("AMBBMMB", 8, [6,-9,-10,3,2,-5,7,6], [6,5,-2,-8,5,-8,-9]),
    ]
    for word, offset, front, back in new_charts:
        for w, e, _, price, ch in tiles.dihedral_4_charts(word, offset, -3, front, back):
            assert e % 3 == 0 or (tiles.word_w(w)-e) % 3 == 0
            assert tiles.verify_chart_191(ch, tiles.boundaries(w)) == price
            prices[w, e] = min(price, prices.get((w, e), price))
    assert len(prices) == 41407
    with TemporaryDirectory() as temp:
        work = Path(temp)
        graph = gzip.decompress((ROOT/"paired_marked_gap_residual.tsv.gz").read_bytes())
        assert sha256(graph).hexdigest() == "204599a19f9de2ff75c3f18eb5c05dd4268d9d2b973e8d5cbbb692d80e2f8064"
        (work/"graph").write_bytes(graph)
        with (work/"prices").open("w") as target:
            for (w, e), price in sorted(prices.items()):
                print(w, e, price, file=target)
        compile_checker(ROOT/"opposite_marked_gap_transfer.cpp", work/"cover")
        subprocess.run([str(work/"cover"), "--adjacent-edges", str(work/"prices"), str(work/"graph")],
                       check=True)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--adjacent-edges", action="store_true",
                        help="also prove the complete adjacent-edge and three G30 gaps theorem")
    args = parser.parse_args()
    check_substring_claim()
    source = (ROOT/"CLAUDE_circular_census_failures.tsv").read_bytes()
    assert sha256(source).hexdigest() == "af554928c1af7869e2b79b76fcac6e5a53f6bc76a058996cb27873757c9fb5d7"
    records, routes = json.loads(gzip.decompress((ROOT/"six_mark_census_routes.json.gz").read_bytes()))
    charts = read_charts(records)
    seen, roots, sizes = set(), set(), Counter()
    for line in source.decode().splitlines():
        *six, allow = line.split()
        assert len(six) == 6 and all(g=="_" or all(c in "ABC" for c in g) for g in six)
        gaps = tuple("" if g=="_" else g for g in six)
        assert gaps not in seen
        seen.add(gaps)
        root, n, _, _, _ = replay(circle(gaps), int(allow), charts, routes)
        roots.add(root)
        sizes[n] += 1
    assert len(seen) == 6588 and len(roots) == 3581 and min(sizes)==6 and max(sizes)==54
    root, n, b, turns, cost = replay(circle(AUDIT_GAPS), 3, charts, routes)
    assert (n, b, turns, cost) == (24, 12, 47, -3)
    assert roots | {root} == routes.keys()
    print("Replayed all 6,588 submitted descriptions on their labeled circles,"
          " including the six-site auxiliary core. All 2,762 signed tiles protect every letter cut.")
    print(f"AGY-25 excision example: {turns} physical turns at {n} sites, charge {cost}.")
    if args.adjacent_edges:
        cover_adjacent_edges()


if __name__ == "__main__":
    main()
