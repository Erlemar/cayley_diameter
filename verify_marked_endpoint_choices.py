"""Verify the marked half-turn bounds at 24, 28 and 30, and the physical +10 search at 21."""
from argparse import ArgumentParser
from collections import Counter, deque
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
import lzma
from math import comb, factorial
from operator import itemgetter
from pathlib import Path
import tarfile

from verify_claude_six_mark_cut import F, G, cap, colors, line, replay, validate
from verify_six_mark_gap_inflation import direct_bound, orbit_key
from verify_six_mark_pilot_inflation import crossing_ledger, inflate_many
from verify_twentyone_unique_triple_ten import cells, verify_output

ROOT = Path(__file__).resolve().parent
ARCHIVES = {
    "CLAUDE_unique_triple_ten_receipts.tar.xz": "0c159e07f37ef5d457fa567bd7a08c07e4fc7db7ff2f71b7b5054c33f2f92dd4",
    "CLAUDE_six_mark_28_residual_complete.jsonl.xz": "c7fca1d688e568111621b8436a3cbe64e154d71df5f6c6f2dfbb7ee0a0e79293",
    "CLAUDE_six_mark_24_final_and_30_c.tar.xz": "5c29f7fdf9a242afdaa7f327007b764c65713d1abdaf7eaf2b7745cdb5ae816f",
}


def verified_file(name):
    path = ROOT / name
    assert sha256(path.read_bytes()).hexdigest() == ARCHIVES[name]
    return path


def receipts():
    with tarfile.open(verified_file("CLAUDE_unique_triple_ten_receipts.tar.xz")) as archive:
        def read(name):
            return archive.extractfile("receipts/" + name).read()

        for line_text in archive.extractfile("SHA256SUMS").read().decode().splitlines():
            digest, name = line_text.split()
            assert sha256(read(name)).hexdigest() == digest
        jobs = cells()
        assert read("list.out").decode().splitlines() == [" ".join(map(str, (i, *c))) for i, c in enumerate(jobs)]
        counts = [0] * 5
        for i, cell in enumerate(jobs):
            if i == 144:
                result = read("cal144.out").decode().splitlines()
                runner = read("runner_log_tail.txt").decode().splitlines()[0]
                assert runner.startswith("calibration 144 exit 0 ") and runner.endswith(result[-1])
            else:
                assert read(f"search-{i}.status").strip() == b"0"
                result = read(f"search-{i}.out").decode().splitlines()
            counts = [a + b for a, b in zip(counts, verify_output(result, cell))]
        assert counts == [516062505369600, 291610, 36966475024, 0, 0]
    print("21-site receipts, 153 cells; raw, masks, visits, terminals, open:", *counts, flush=True)


def line_moves(n):
    """Map a token's position through each legal nonwrapping turn."""
    shifts = {}
    for start in range(n-3):
        for sign in (1, -1):
            translation = bytearray(range(256))
            for j in range(4):
                translation[start+j] = start + (j-sign) % 4
            shifts[sign*(start+1)] = bytes(translation)
    return shifts


def line_bfs(n):
    initial = bytes(range(n))
    distance = {initial: 0}
    queue = deque([initial])
    shifts = line_moves(n)
    while queue:
        row = queue.popleft()
        for shift in shifts.values():
            neighbor = row.translate(shift)
            if neighbor not in distance:
                distance[neighbor] = 1 + distance[row]
                queue.append(neighbor)
    assert len(distance) == factorial(n) and max(distance.values()) == line(n)
    return distance


def inverse(row):
    return bytes(row.index(i) for i in range(len(row)))


def reflect(row):
    return bytes(len(row)-1-i for i in reversed(row))


def extreme_twelve():
    """Compute all permutations at distance 23 and retain the larger set for the conservative replay."""
    shifts = line_moves(12)
    target = bytes(range(6, 12))
    distance = {target: 0}
    toward = {}
    queue = deque([target])
    while queue:
        placement = queue.popleft()
        for move, shift in shifts.items():
            new = placement.translate(shift)
            if new not in distance:
                distance[new] = distance[placement] + 1
                toward[new] = -move
                queue.append(new)
    assert len(distance) == factorial(12)//factorial(6)
    assert max(distance.values()) == 17 and list(distance.values()).count(17) == 28
    last_six = [w for w, turns in line_bfs(6).items() if turns == 6]
    assert len(last_six) == 51
    one_end = set()
    for placement, depth in distance.items():
        if depth != 17:
            continue
        free = bytes(i for i in range(12) if i not in placement)
        current, dest = placement, free
        while current != target:
            shift = shifts[toward[current]]
            current = current.translate(shift)
            dest = dest.translate(shift)
        assert set(dest) == set(range(6))
        for residual in last_six:
            row = bytearray(12)
            for j, site in enumerate(placement):
                row[site] = 6+j
            for j, site in enumerate(free):
                row[site] = residual[dest[j]]
            one_end.add(bytes(row))
    extreme = {w for w in one_end if reflect(w) in one_end and inverse(w) in one_end
               and reflect(inverse(w)) in one_end}
    assert len(one_end) == 1428 and len(extreme) == 47
    @lru_cache(maxsize=None)
    def reduced_to_identity(w):
        if w == bytes(range(12)):
            return True
        for i in range(9):
            a,b,c,d = w[i:i+4]
            if a>max(b,c,d) and reduced_to_identity(w[:i]+bytes((b,c,d,a))+w[i+4:]):
                return True
            if d<min(a,b,c) and reduced_to_identity(w[:i]+bytes((d,a,b,c))+w[i+4:]):
                return True
        return False
    layers = Counter()
    for w in extreme:
        loss = sum(a<b for i,a in enumerate(w) for b in w[i+1:])
        layers[loss] += 1
        if loss == 3:
            assert reduced_to_identity(w)  # 63 inversions, each of the 21 turns removes three.
    assert layers == {1:11, 3:36}
    print("12-site line, 28 worst placements, 1,428 one-end candidates, 47 after symmetries; "
          "exactly the 11 adjacent exchanges of the reversal need 23 turns.", flush=True)
    return extreme


def coordinates(n, marks, preparation):
    """Read the original source and target ranks along each common live interval."""
    u, v = preparation["source_word"], preparation["target_word"]
    assert all(type(m) is int and 1 <= abs(m) <= n for m in u + v)
    source, target = colors(n, marks)
    end = replay(source, u)
    assert end == replay(target, v)
    si, ti = replay(list(range(n)), u), replay(list(range(n)), v)
    result = []
    for color in (F, G):
        starts = [i for i, c in enumerate(end) if c == color and end[i-1] != color]
        assert len(starts) == 1
        sites = [(starts[0]+j) % n for j in range((n-6)//2)]
        assert all(end[i] == color for i in sites)
        s = [i for i, c in enumerate(source) if c == color]
        t = [i for i, c in enumerate(target) if c == color]
        result.append((tuple(s.index(si[i]) for i in sites), tuple(t.index(ti[i]) for i in sites)))
    return result


def original_order(word, chart):
    s, t = chart
    p = bytearray(len(s))
    for i, j in enumerate(word):
        p[s[i]] = t[j]
    return bytes(p)


def prepared_order(p, chart):
    s, t = chart
    return bytes(t.index(p[i]) for i in s)


def check_24_choices():
    dist = line_bfs(9)
    assert [list(dist.values()).count(k) for k in range(14)] == [
        1, 12, 114, 984, 6691, 28963, 73134, 105612, 87491, 42911, 13688, 2950, 321, 8]
    cache = {}
    covered = set()
    for entry in (ROOT/"marked_half_turn_24_portfolios.jsonl").read_text().splitlines():
        row = json.loads(entry)
        marks = tuple(row["marks"])
        assert marks not in covered
        covered.add(marks)
        pair = row["preparations"]
        assert len(pair) == 2 and all(len(c["source_word"])+len(c["target_word"]) == 25 for c in pair)
        profiles = []
        for (s0, t0), (s1, t1) in zip(*(coordinates(24, marks, c) for c in pair)):
            left = tuple(s0.index(j) for j in s1)
            right = bytes(t1.index(j) for j in t0)
            if (left, right) not in cache:
                permute = itemgetter(*left)
                rename = bytes.maketrans(bytes(range(9)), right)
                cache[left, right] = Counter((v, dist[bytes(permute(p)).translate(rename)])
                                               for p, v in dist.items())
            profiles.append(cache[left, right])
        h, g = profiles
        assert max(i+j for i,j in h) == max(i+j for i,j in g) == 24
        assert sum(h[i,j]*g[k,l] for i,j in h for k,l in g if i+k > 24) == 5200
        assert max(j+l for i,j in h for k,l in g if i+k > 24) == 23
        assert max(min(i+k, j+l) for i,j in h for k,l in g) == 24
    assert len(covered) == 6
    print("24 sites, two 25-turn preparations per exception; both per-color distance sums are at most 24.", flush=True)
    return covered


def check_30_choices():
    extreme = extreme_twelve()
    covered = set()
    histogram = Counter()
    with gzip.open(ROOT/"marked_half_turn_30_portfolios.jsonl.gz", "rt") as source:
        for entry in source:
            row = json.loads(entry)
            marks = tuple(row["marks"])
            assert marks not in covered
            covered.add(marks)
            charts = row["preparations"]
            histogram[len(charts)] += 1
            if len(charts) == 1:
                validate(dict(n=30, marks=marks, **charts[0]))
                continue
            surviving = None
            for chart in charts:
                assert len(chart["source_word"]) + len(chart["target_word"]) == 31
                maps = coordinates(30, marks, chart)
                if surviving is None:
                    surviving = [{original_order(w, m) for w in extreme} for m in maps]
                else:
                    surviving = [{p for p in live if prepared_order(p, m) in extreme}
                                 for live, m in zip(surviving, maps)]
            assert surviving and any(not stream for stream in surviving)
    assert histogram == {1:4, 2:648, 3:702, 4:189, 5:124, 6:7}
    print("30 sites, preparation counts on the final 1,674 orbits:", sorted(histogram.items()), flush=True)
    return covered


def check_28():
    with gzip.open(ROOT/"CLAUDE_six_mark_28_residual_orbits.jsonl.gz", "rt") as f:
        required = {tuple(row["marks"]):row["multiplicity"] for row in map(json.loads, f)}
    assert len(required) == 5447 and sum(required.values()) == 23908
    costs = Counter()
    with lzma.open(verified_file("CLAUDE_six_mark_28_residual_complete.jsonl.xz"), "rt") as f:
        for row in map(json.loads, f):
            assert row["n"] == 28
            del required[tuple(row["marks"])]
            costs[validate(row)] += 1
    assert not required and costs == {63:960, 65:4487}
    print("28 sites, all 5,447 remaining symmetry representatives covered at costs 63 or 65.", flush=True)


def repeatable(n, rows):
    """Test the signed condition and both cost coefficients in (1088) and (1089)."""
    sizes = []
    for entry in rows:
        row = json.loads(entry)
        marks = row["marks"]
        source, _ = colors(n, marks)
        choices = set()
        for chart in row["preparations"]:
            record = dict(n=n, marks=marks, **chart)
            degree, meeting, signed, winding = crossing_ledger(record)
            for f, fc in enumerate(source):
                if fc != F:
                    continue
                for g, gc in enumerate(source):
                    if gc == G and degree[f]+degree[g] <= 6 and signed[f]+signed[g] == 1+2*winding:
                        if meeting[tuple(sorted((f,g)))] == 0:
                            if not choices and not sizes:
                                for k in (1,2):
                                    _, extra = inflate_many(record, [k*int(i in (f,g)) for i in range(n)])
                                    assert extra == k*(degree[f]+degree[g])
                            choices.add((f,g))
        sizes.append(len(choices))
    if n == 24:
        assert sizes == [36,36,36,49,49,49]
    else:
        assert (len(sizes), min(sizes), max(sizes), sum(sizes)) == (1674,72,144,195533)
    print(f"{n} sites, {sum(sizes):,} repeatable choices on {len(sizes):,} exceptional placements.", flush=True)


def coverage(n, physical, extra):
    costs = Counter()
    old = set()
    for row in map(json.loads, physical):
        marks = tuple(row["marks"])
        assert row["n"] == n and marks not in old
        old.add(marks)
        costs[validate(row)] += 1
    assert costs == ({47:11464, 49:52756} if n == 24 else {73:45939, 75:216131})
    old_orbits = {orbit_key(n, ms) for ms in old}
    candidates = {}
    direct = Counter()
    for ms in combinations(range(n), 6):
        reason, _ = direct_bound(n, ms)
        key = orbit_key(n, ms)
        if reason:
            assert ms not in old
            direct[reason] += 1
            old_orbits.add(key)
        elif ms not in old:
            candidates[ms] = key
    remaining = {ms:k for ms,k in candidates.items() if k not in old_orbits}
    assert direct == ({"equation_558":70180, "packet":190} if n == 24 else {"equation_558":283465, "packet":534})
    if n == 24:
        assert set(remaining) == extra
    else:
        assert len(candidates) == 47706 and len(remaining) == 22452
        with gzip.open(ROOT/"six_mark_30_conjugate_words.jsonl.gz", "rt") as f:
            singles = set()
            for row in map(json.loads, f):
                marks = tuple(row["marks"])
                assert row["n"] == n and marks in remaining and validate(row) == 75
                key = remaining[marks]
                assert key not in singles
                singles.add(key)
        assert len(singles) == 3524
        last = {ms:k for ms,k in remaining.items() if k not in singles}
        assert len(last) == 7090 and extra <= last.keys()
        assert len(extra) == len(set(last.values())) == 1674
        assert {last[ms] for ms in extra} == set(last.values())
    assert sum(direct.values()) + len(old) + len(candidates) == comb(n,6)
    print(f"{n} sites, all {comb(n,6):,} placements meet {cap(n)} for arbitrary internal orders.", flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--choices-only", action="store_true", help="check the endpoint-choice theorems without reading the large archives")
    args = parser.parse_args()
    assert __debug__
    small = check_24_choices()
    large = check_30_choices()
    with (ROOT/"marked_half_turn_24_portfolios.jsonl").open() as rows:
        repeatable(24, rows)
    with gzip.open(ROOT/"marked_half_turn_30_portfolios.jsonl.gz", "rt") as rows:
        repeatable(30, rows)
    if not args.choices_only:
        receipts()
        check_28()
        with tarfile.open(verified_file("CLAUDE_six_mark_24_final_and_30_c.tar.xz")) as archive:
            coverage(24, archive.extractfile("cert24_final.jsonl"), small)
            coverage(30, archive.extractfile("cert30_c.jsonl"), large)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    main()
