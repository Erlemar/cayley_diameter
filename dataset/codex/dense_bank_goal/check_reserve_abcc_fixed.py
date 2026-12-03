"""Uncapped fixed-height local ABCC/S→Z1 role check, all binary sources.

No typed-carrier or uniform-comparison restriction is used.  This checks
a local source-and-bank role, not physical optimality or the diameter.
The full finite queue is drained unless a positive word is returned.
"""

from collections import deque
from pathlib import Path
import argparse
import itertools
import json

HERE = Path(__file__).resolve().parent
TYPES = ((1, 0, 2), (0, 2, 1), (2, 1, 0), (2, 1, 0))


def source(weights, height):
    values, correction = [], 0
    for triple, tau in zip((weights[j:j + 3] for j in range(0, 12, 3)), TYPES):
        beta = [0, 0, 0]
        for i in range(3):
            for j in range(i + 1, 3):
                if tau[i] > tau[j]:
                    if triple[i] == 1 and triple[j] == 0:
                        beta[j] -= 1
                    else:
                        beta[i] += 1
        correction += sum(beta)
        values.extend((1 - triple[i]) * height + beta[i] for i in range(3))
    return tuple(values + [0, height - 1, 0, 0, height - 3]), correction


def move(values, start, direction):
    out = list(values)
    change = 0
    for offset in ((0, 1, 2) if direction == 1 else (2, 1, 0)):
        j = start + offset
        a, b = out[j], out[j + 1]
        if a > b:
            out[j], out[j + 1] = b, a - 1
            change -= 1
        else:
            out[j], out[j + 1] = b + 1, a
            change += 1
    assert all(value >= 0 for value in out)
    return tuple(out), 3 + change


def search(initial, budget, height):
    wanted = (0, height - 1, 0, 0, 0)
    queue = deque([(initial, 0)])
    best = {initial: 0}
    parent = {(initial, 0): None}
    count, maximum_depth = 0, 0
    depth = {(initial, 0): 0}
    while queue:
        values, waste = queue.popleft()
        if best[values] != waste:
            continue
        count += 1
        current = (values, waste)
        length = depth[current]
        maximum_depth = max(maximum_depth, length)
        if values[:5] == wanted and all(c % 3 == 0 for c in values[5:]):
            word = []
            at = current
            while parent[at] is not None:
                previous, start, direction = parent[at]
                word.append((start, direction))
                at = previous
            return dict(found=True, nodes=count, states=len(best),
                        word=list(reversed(word)), waste=waste,
                        maximum_depth=maximum_depth)
        for start in range(14):
            for direction in (1, -1):
                nxt, extra = move(values, start, direction)
                new_waste = waste + extra
                if new_waste > budget or new_waste >= best.get(nxt, budget + 1):
                    continue
                next_key = (nxt, new_waste)
                best[nxt] = new_waste
                parent[next_key] = (current, start, direction)
                depth[next_key] = length + 1
                queue.append(next_key)
    return dict(found=False, nodes=count, states=len(best),
                maximum_depth=maximum_depth, queue_exhausted=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--heights', nargs='+', type=int, default=(9, 12, 15, 18))
    args = parser.parse_args()
    reports = []
    for height in args.heights:
        cases = []
        for R in itertools.combinations(range(12), 5):
            R = set(R)
            weights = tuple(int(i not in R) for i in range(12))
            values, correction = source(weights, height)
            if correction > 0:
                continue
            result = search(values, -correction, height)
            result.update(weights=weights, correction=correction, budget=-correction,
                          initial_code=values)
            cases.append(result)
        report = dict(height=height, eligible_sources=len(cases),
                      found=sum(case['found'] for case in cases),
                      nodes=sum(case['nodes'] for case in cases),
                      maximum_depth=max(case['maximum_depth'] for case in cases),
                      complete=all(case.get('queue_exhausted', False) or case['found'] for case in cases),
                      cases=cases)
        reports.append(report)
        print(json.dumps({key: report[key] for key in ('height', 'eligible_sources', 'found',
                                                       'nodes', 'maximum_depth', 'complete')}), flush=True)
        (HERE / 'reserve_abcc_fixed_check.json').write_text(json.dumps(dict(
            checked_heights=reports,
            source_quota_R=5, bank_inventory_in=2, bank_inventory_out=1,
            cost_allowance=0, typed_transport_restriction=False,
            uniform_height_restriction=False,
            scope='fixed-height local bank role only; no physical optimality or diameter obstruction'), indent=2) + '\n')


if __name__ == '__main__':
    main()
