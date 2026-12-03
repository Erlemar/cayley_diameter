"""Search a waste-four binary-code anchor for a global mixed sorter.

The proposed anchor is (3,3,1), with a zero packet outside it. A perfect
packet sweep around the rest of a cyclic source would leave the anchor
(3,3,1,0,0), closed by the known waste-two three-move identity. Positive
local rows require literal verification and a covering theorem before use.
An exhausted finite search only concerns this anchor/workspace.
"""

from collections import deque
from itertools import product
from pathlib import Path
import argparse
import hashlib
import json


def jump(code, start, direction):
    result = list(code)
    waste = 0
    offsets = (0, 1, 2) if direction == 1 else (2, 1, 0)
    for offset in offsets:
        i = start + offset
        a, b = result[i:i + 2]
        if a > b:
            result[i:i + 2] = (b, a - 1)
        else:
            result[i:i + 2] = (b + 1, a)
            waste += 2
    return tuple(result), waste


def goal(code, residue=1):
    ones = [i for i, value in enumerate(code) if value % 3]
    if len(ones) != 1:
        return None
    i = ones[0]
    if i < 2 or code[i] != residue or code[i - 2:i] != (3, 3):
        return None
    core = {i - 2, i - 1, i}
    for packet in range(len(code) - 2):
        if code[packet:packet + 3] == (0, 0, 0) and not core.intersection(range(packet, packet + 3)):
            return dict(core=i - 2, packet=packet)
    return None


def probe(code, cap=100000, residue=1):
    p = sum(code) // 3
    budget = 6 - 2 * residue
    # The goal has length at least six+residue and the stated seed waste.
    max_depth = p - residue
    queue = deque([(code, 0, 0)])
    parents = {code: None}
    processed = 0
    while queue:
        state, depth, waste = queue.popleft()
        if waste > budget:
            continue
        processed += 1
        target = goal(state, residue)
        if target is not None:
            assert waste == budget
            path = []
            at = state
            while parents[at] is not None:
                before, move = parents[at]
                path.append(move)
                at = before
            path.reverse()
            return dict(status="found", source=code, output=state,
                        prefix=path, waste=waste, processed=processed,
                        seen=len(parents), **target)
        if depth >= max_depth:
            continue
        for i in range(len(code) - 3):
            for direction in (1, -1):
                child, extra = jump(state, i, direction)
                if waste + extra > budget or child in parents:
                    continue
                if len(parents) >= cap:
                    return dict(status="capped", source=code, processed=processed, seen=len(parents))
                parents[child] = state, (i, direction)
                queue.append((child, depth + 1, waste + extra))
    return dict(status="exhausted", source=code, processed=processed,
                seen=len(parents), maximum_depth=max_depth)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--maximum-width", type=int, default=10)
    parser.add_argument("--cap", type=int, default=100000)
    parser.add_argument("--residue", type=int, choices=(1, 2), default=1)
    args = parser.parse_args()
    rows = []
    for width in range(6, args.maximum_width + 1):
        counts = {"found": 0, "exhausted": 0, "capped": 0}
        for bits in product((0, 3), repeat=width):
            if bits.count(3) < 3 or bits.count(0) < 3:
                continue
            if any(bits[i:i + 3] == (0, 0, 0) for i in range(width - 2)):
                continue
            row = probe(bits, args.cap, args.residue)
            rows.append(row)
            counts[row["status"]] += 1
        print(json.dumps(dict(width=width, counts=counts)), flush=True)
    here = Path(__file__).resolve().parent
    report = dict(complete=True, scope="fixed charged anchor in finite workspaces only",
                  residue=args.residue, seed_waste=6 - 2 * args.residue,
                  script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), rows=rows)
    name = "code_seed_probe.json" if args.residue == 1 else "code_seed_two_probe.json"
    (here / name).write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(dict(complete=True, checked=len(rows),
                          found=sum(r["status"] == "found" for r in rows))), flush=True)


if __name__ == "__main__":
    main()
