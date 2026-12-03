"""Source-valid six-tile obligations for the two-parity repair plan.

All positive rows retain the exact bank inventory and cost potential.
Missing rows and search caps are kept explicitly; none proves closure.
"""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import copy
import hashlib
import itertools
import json
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0, str(OLD))
from charged_bucket_probe import source, candidates, verify
from symbolic_code_probe import UNIT
from reserve_bank import independent_update
from reserve_transfer_probe import BANKS, POTENTIAL, KINDS
from parity_repair_geometry import CRITICAL


def adapted(row):
    row = copy.deepcopy(row)
    row['charge_style'], row['cost_potential'] = BANKS, POTENTIAL
    verify(row)
    return row


def certificate_row(word, own, following, weights, moves, minimum=12,
                    allowed_wrong=0, provenance=None):
    types = tuple(KINDS[c] for c in word)
    flat = tuple(x for triple in weights for x in triple)
    code, correction, ordered = source(types, flat, own, following, 0, BANKS)
    initial = code
    waste, wrong, changes = 0, 0, []
    for start, direction in moves:
        r = start % 3
        actor, passive = ((start, start + 3 - r) if direction == 1
                          else (start + 3, start + 2 - r))
        wrong += int(code[actor][0] != int(direction == 1))
        wrong += int(code[passive][0] != int(direction == -1))
        code, change, _ = independent_update(code, start, direction, minimum)
        waste += 3 + change
        changes.append(change)
    row = dict(types=types, own=own, following=following, special=0,
               charge_position=0, charge_style=BANKS, cost_potential=POTENTIAL,
               early=True, requires_zero_triple=False,
               allowed_wrong_carriers=allowed_wrong,
               certificate=dict(status='checked', minimum_bulk=minimum,
                                weights=ordered, correction=correction,
                                budget=POTENTIAL[own] - POTENTIAL[following] - correction,
                                waste=waste, wrong_carriers=wrong, phase_A=[],
                                phase_B=moves, initial_code=initial, output_code=code),
               provenance=provenance, independent_changes=changes)
    row = json.loads(json.dumps(row))
    verify(row)
    assert correction + waste == POTENTIAL[own] - POTENTIAL[following]
    return row


def compose(left, right):
    assert left['following'] == right['own']
    N = 3 * len(left['types'])
    chars = {0: 'I', 3: 'A', 4: 'B', 5: 'C'}
    word = ''.join(chars[k] for k in left['types'] + right['types'])
    moves = [(N + start, direction) for start, direction in
             right['certificate']['phase_A'] + right['certificate']['phase_B']]
    moves += left['certificate']['phase_A'] + left['certificate']['phase_B']
    return certificate_row(word, left['own'], right['following'],
                           left['certificate']['weights'] + right['certificate']['weights'],
                           moves, max(12, left['certificate']['minimum_bulk'],
                                      right['certificate']['minimum_bulk']),
                           left.get('allowed_wrong_carriers', 0) +
                           right.get('allowed_wrong_carriers', 0),
                           provenance=dict(method='literal backward composition',
                                           left_source=left.get('source_file'),
                                           right_source=right.get('source_file'),
                                           intermediate_bank=left['following']))


def own_options(word, incoming):
    parity = sum(c != 'I' for c in word) % 2
    if parity == int(incoming != 0):
        return (0,)
    if word[0] == 'C':
        return (3, 2, 1)
    return (2, 1, 3) if word[0] == 'B' else (1, 2, 3)


def composed_option(word, incoming, frozen):
    left_word, right_word = word[:4], word[4:]
    if right_word[0] != 'I' and right_word[1] != 'I':
        return None
    for own in own_options(word, incoming):
        for mid in range(4):
            left = next((row for row in frozen if row['word'] == left_word and
                         row['own'] == own and row['following'] == mid and not row['special']), None)
            right = next((row for row in frozen if row['word'] == right_word and
                          row['own'] == mid and row['following'] == incoming and not row['special']), None)
            if left is not None and right is not None:
                return compose(left, right)
    return None


def native_option(word, incoming, cap, minimum_only=True, minimum=12):
    attempts = []
    types = tuple(KINDS[c] for c in word)
    k = sum(c != 'I' for c in word)
    for own in own_options(word, incoming):
        options = candidates(types, own, incoming, 0, 0, BANKS, POTENTIAL)
        if minimum_only:
            options = [option for option in options if option[2] == -k]
        for _, code, correction, weights, budget in options:
            args = [str(HERE / 'symbolic_role_solver'), '-18', '-5', str(minimum),
                    str(cap), '80', str(budget),
                    *[str(UNIT * a + b) for a, b in BANKS[own]],
                    *[str(UNIT * a + b) for a, b in code]]
            result = json.loads(subprocess.run(args, check=True, capture_output=True,
                                               text=True).stdout)
            attempts.append(dict(own=own, correction=correction, budget=budget,
                                 weights=weights, status=result['status'],
                                 nodes=result['nodes'], states=result['states']))
            if result['status'] == 'found':
                moves = result['phase_A'] + result['phase_B']
                row = certificate_row(word, own, incoming, weights, moves, minimum=minimum,
                                      provenance=dict(method='native search with independent replay',
                                                      cap_per_source=cap, depth=80,
                                                      minimum_sources_only=minimum_only))
                row['attempts'] = attempts
                return row
    return dict(word=word, following=incoming, certificate=None, attempts=attempts,
                scope='missing local obligation; capped or depth-limited searches are inconclusive')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cap', type=int, default=10000)
    parser.add_argument('--incoming', type=int, choices=(0, 1, 2, 3))
    parser.add_argument('--prefix', choices=CRITICAL)
    parser.add_argument('--all-sources', action='store_true')
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--reuse', nargs='*', default=[])
    parser.add_argument('--relevant', action='store_true')
    parser.add_argument('--height', type=int, default=12)
    parser.add_argument('--terminal-height', type=int, default=15)
    parser.add_argument('--output', default='repair6_catalogue.json')
    args = parser.parse_args()
    output = HERE / args.output
    frozen = []
    for row in json.loads((OLD / 'paired_iabc_kernels.atlas.json').read_text()):
        if len(row['types']) not in (2, 4):
            continue
        item = adapted(row)
        item['word'] = ''.join({0: 'I', 3: 'A', 4: 'B', 5: 'C'}[k] for k in item['types'])
        frozen.append(item)
    old = {}
    reuse = [HERE / name for name in args.reuse]
    if args.resume and output.exists():
        reuse.append(output)
    for path in reuse:
        previous = json.loads(path.read_text())
        for row in previous['kernels']:
            if row['certificate'] is not None:
                key = (row.get('word') or ''.join({0: 'I', 3: 'A', 4: 'B', 5: 'C'}[k]
                                                  for k in row['types']), row['following'])
                old[key] = row
    words = [prefix + ''.join(pair) for prefix in CRITICAL
             for pair in itertools.product('IABC', repeat=2)]
    if args.prefix:
        words = [word for word in words if word[:4] == args.prefix]
    jobs = [(word, incoming) for word in words
            for incoming in (range(4) if args.incoming is None else (args.incoming,))]
    if args.relevant:
        jobs = [(word, incoming) for word, incoming in jobs
                if (sum(c != 'I' for c in word) % 2) != int(incoming != 0)]
    rows, pending = [], []
    for word, incoming in jobs:
        row = old.get((word, incoming)) or composed_option(word, incoming, frozen)
        if row is not None:
            rows.append(row)
        else:
            pending.append((word, incoming))

    def save():
        rows.sort(key=lambda row: (row.get('word') or ''.join({0: 'I', 3: 'A', 4: 'B', 5: 'C'}[k]
                                                             for k in row['types']), row['following']))
        data = dict(expected=len(jobs), checked=len(rows),
                    found=sum(row['certificate'] is not None for row in rows),
                    complete=len(rows) == len(jobs) and all(row['certificate'] is not None for row in rows),
                    required_charged_outputs=[1, 2, 3],
                    relevant_columns_only=args.relevant,
                    maximum_minimum_bulk=max((row['certificate']['minimum_bulk'] for row in rows
                                              if row['certificate'] is not None), default=0),
                    search_height=args.height, terminal_search_height=args.terminal_height,
                    kernels=rows,
                    scope='source-valid local six-tile obligations; no cyclic-language completion claim')
        temporary = output.with_suffix('.tmp')
        temporary.write_text(json.dumps(data, indent=2) + '\n')
        temporary.replace(output)
        return data

    save()
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {pool.submit(native_option, word, incoming, args.cap, not args.all_sources,
                               args.terminal_height if args.relevant and word[-1] == 'I' and incoming == 0
                               else args.height):
                   (word, incoming) for word, incoming in pending}
        for future in as_completed(futures):
            row = future.result()
            rows.append(row)
            data = save()
            word, incoming = futures[future]
            print(json.dumps(dict(word=word, incoming=incoming,
                                  found=row['certificate'] is not None,
                                  total_found=data['found'], checked=data['checked'],
                                  expected=data['expected'],
                                  nodes=sum(a['nodes'] for a in row.get('attempts', [])))), flush=True)
    data = save()
    print(json.dumps({key: data[key] for key in ('expected', 'checked', 'found', 'complete')}, indent=2))


if __name__ == '__main__':
    main()
