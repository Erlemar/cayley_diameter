"""Audit the complete marked-half-turn archive, the all-size costs, and the 28-site residual list."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
import tarfile
import tempfile

from verify_claude_six_mark_cut import (
    F, G, candidate, cap, colors, cut_reason, endpoint_groups, group_price,
    line, uniform_exits, validate,
)
from verify_six_mark_pilot_inflation import crossing_ledger
from verify_six_mark_two_gaps import compile_checker


ROOT = Path(__file__).resolve().parent
OWNERS = ROOT / "six_mark_22_run_growth.tsv.gz"
REMAINING = ROOT / "CLAUDE_six_mark_28_residual_orbits.jsonl.gz"


def direct_bound(n, marks):
    exits = uniform_exits(n, marks)
    reason = cut_reason(n, exits)
    if reason is None:
        source, target = endpoint_groups(n, marks)
        if 3 + group_price(source) + group_price(target) + 2 * line((n-6)//2) <= cap(n):
            validate(candidate(n, marks))
            reason = "packet"
    return reason, exits


def check_rectangles():
    """Compare the gate formula with a physical rectangle in both directions."""
    from verify_marked_live_halves import replay
    for ds in product(range(2), repeat=3):
        for up, u1, u2, u3 in product(range(3), repeat=4):
            pivot = [0] * (1+3*up)
            rest = [d for d, u in zip(ds, (u1, u2, u3)) for _ in range(1+3*u)]
            expect = len(pivot) * (int(any(ds)) + sum(u*d for u, d in zip((u1,u2,u3), ds))
                                   + int(ds == (1,0,1) and u2 > 0))
            starts = [i+j+1 for i in range(0,len(rest),3) for j in reversed(range(len(pivot)))]
            for row, output, moves in ((pivot+rest, rest+pivot, starts),
                                       (rest+pivot, pivot+rest, [-z for z in reversed(starts)])):
                count = 0
                for g in moves:
                    new = replay(row, [g])
                    count += new != row
                    row = new
                assert row == output and count == expect
    print("Replayed both signs for all 648 local color and multiplicity patterns.", flush=True)


def audit_22(records_file):
    path = ROOT / "CLAUDE_six_mark_22_complete.tar.xz"
    assert sha256(path.read_bytes()).hexdigest() == "7649b4212f7fe76e2141fcbab01749301669be077c7ced1f74b7db9e901c7072"
    with tarfile.open(path, "r:xz") as archive:
        data = archive.extractfile("./CLAUDE_six_mark_22_certificates.jsonl").read()
        assert sha256(data).hexdigest() == "5bb08ccf87580e722573b1fdf29e7ab1d9349b7e1b98cc492674ed2d9887311a"
        assert not archive.extractfile("./CLAUDE_six_mark_22_unresolved.jsonl").read()
    records = iter(data.splitlines())
    counts, costs, rates = Counter(), Counter(), Counter()
    every_owner = 0
    with records_file.open("w") as out:
        for rank, marks in enumerate(combinations(range(22), 6)):
            reason, h = direct_bound(22, marks)
            if reason:
                counts[reason] += 1
                continue
            row = json.loads(next(records))
            idx = counts["physical"]
            assert (row["n"], tuple(row["marks"]), row["rank"], row["case_index"], row["h"]) == (22, marks, rank, idx, h)
            cost = validate(row)
            assert cost == row["verified_cost"]
            counts["physical"] += 1
            costs[cost] += 1
            u, v = row["source_word"], row["target_word"]
            print(idx, *marks, len(u), *u, len(v), *v, file=out)
            degree, pairs, signed, winding = crossing_ledger(row)
            col, _ = colors(22, marks)
            fs = [i for i in range(22) if col[i] == F]
            gs = [i for i in range(22) if col[i] == G]
            choices = []
            for f, g in product(fs, gs):
                assert signed[f]+signed[g] == 1+2*winding
                rate = degree[f]+degree[g], pairs[tuple(sorted((f,g)))]
                choices.append(rate)
                rates[rate] += 1
            assert (6,0) in choices
            if set(choices) == {(6,0)} and not any(pairs[key] for key in combinations(fs+gs,2)):
                every_owner += 1
    assert next(records, None) is None
    assert counts == {"equation_558":40425, "packet":14, "physical":34174}
    assert costs == {39:2009, 41:32165}
    assert (sum(rates.values()), rates[6,0], every_owner) == (2187136,1651230,4606)
    print("22 sites:", counts, "physical universal costs", costs, flush=True)
    print(f"{rates[6,0]} repeatable rate-six choices, {every_owner} rows allow every owner.", flush=True)


def orbit_key(n, marks):
    r = (n-6)//2
    live = [i for i in range(n) if i not in marks]
    gaps = tuple((live[j]-live[j-1]-1)%n for j in range(2*r))
    return min(gaps, gaps[r:]+gaps[:r], tuple(gaps[-j%(2*r)] for j in range(2*r)),
               tuple(gaps[(r-j)%(2*r)] for j in range(2*r)))


def check_28(output):
    best = {}
    seen = set()
    for entry in output.read_text().splitlines():
        mask, raw, _, _, _, _, _, _, _, _, cost = map(int, entry.split())
        marks = tuple(i for i in range(28) if mask & (1<<i))
        assert len(marks) == 6 and mask not in seen and 0 <= cost <= raw
        seen.add(mask)
        key = orbit_key(28, marks)
        best[key] = min(best.get(key, raw), cost)
    assert len(seen) == 170835
    accounted = Counter()
    unresolved = {}
    for marks in combinations(range(28), 6):
        reason, exits = direct_bound(28, marks)
        if reason:
            accounted[reason] += 1
            continue
        key = orbit_key(28, marks)
        endpoint = best.get(key)
        if endpoint is not None and endpoint + 2*line(11) <= cap(28):
            accounted[endpoint] += 1
            continue
        if key not in unresolved:
            unresolved[key] = dict(n=28, marks=marks, h=exits, multiplicity=0,
                                   best_checked_endpoint=endpoint, live_gaps=key)
        item = unresolved[key]
        assert item["h"] == exits
        item["multiplicity"] += 1
    assert accounted == {"equation_558":184548, "packet":20, 25:17096, 26:4280, 27:145108, 28:1780}
    assert len(unresolved) == 5447 and sum(item["multiplicity"] for item in unresolved.values()) == 23908
    print("28 sites:", accounted, "open placements 23908, orbit representatives 5447.", flush=True)
    return b"".join((json.dumps(item, separators=(",",":"))+"\n").encode() for _,item in sorted(unresolved.items()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-residual", type=Path, help="write the reproducible gzip list for Claude")
    parser.add_argument("--write-owners", type=Path, help="write the certified owners for each all-run base")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O so the certificate checks are enabled.")
    check_rectangles()
    with tempfile.TemporaryDirectory() as work:
        records = Path(work)/"22.txt"
        output = Path(work)/"28.txt"
        binary = Path(work)/"inflate"
        compile_checker(ROOT/"six_mark_gap_inflation.cpp", binary)
        audit_22(records)
        owners = Path(work)/"owners.tsv"
        result = subprocess.run([str(binary), str(records), str(output), str(owners)], check=True,
                                capture_output=True, text=True)
        print(result.stdout.strip(), flush=True)
        assert "All-run families, literal 10884, colored 15278." in result.stdout
        counts = Counter()
        for row in owners.read_text().splitlines():
            _, literal, *positions = map(int, row.split())
            marks, anchors = positions[:6], positions[6:]
            col, _ = colors(22, marks)
            runs = []
            for i, c in enumerate(col):
                if c in (F,G):
                    if i == 0 or col[i-1] != c:
                        runs.append([])
                    runs[-1].append(i)
            assert len(runs) == len(anchors) and all(z in run for z, run in zip(anchors, runs))
            counts[literal] += 1
        assert counts == {1:10884, 0:4394}
        if args.write_owners:
            args.write_owners.write_bytes(gzip.compress(owners.read_bytes(), mtime=0))
        else:
            assert gzip.decompress(OWNERS.read_bytes()) == owners.read_bytes()
        data = check_28(output)
        if args.write_residual:
            args.write_residual.write_bytes(gzip.compress(data, mtime=0))
        else:
            assert gzip.decompress(REMAINING.read_bytes()) == data


if __name__ == "__main__":
    main()
