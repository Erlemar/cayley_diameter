"""Shared search for valid bank sources, with checked exact cost certificates."""

from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0, str(OLD))
from charged_bucket_probe import candidates
from symbolic_code_probe import UNIT
from reserve_transfer_probe import BANKS, POTENTIAL, KINDS
from repair6_catalogue import certificate_row


def search(word, incoming, owners=(1, 2), height=18, cap=200000,
           state_cap=1000000, typed=False, variant=1, minimum_only=False,
           output_name=None, bucket_potential=False, head_reachability=False):
    types = tuple(KINDS[c] for c in word)
    assert len({sum(a for a, b in BANKS[own]) for own in owners}) == 1
    assert len({POTENTIAL[own] for own in owners}) == 1
    options = candidates(types, owners[0], incoming, 0, 0, BANKS, POTENTIAL)
    if minimum_only:
        options = [row for row in options if row[2] == -sum(c != 'I' for c in word)]
    stem = output_name or f'multi_{word}_{incoming}_v{variant}_h{height}_t{int(typed)}'
    input_path = HERE / (stem + '.sources.txt')
    lines = [f'{3 * len(types)} 5 {height} {len(owners)} {len(options)}']
    for own in owners:
        lines.append(' '.join(str(UNIT * a + b) for a, b in BANKS[own]))
    for _, code, correction, weights, budget in options:
        values = [str(budget)] + [str(UNIT * a + b) for a, b in code]
        if bucket_potential:
            N = 3 * len(types)
            tau = {0: (0, 1, 2), 3: (1, 0, 2), 4: (0, 2, 1), 5: (2, 1, 0)}
            labels = [(1 - 2 * weights[t][j], 3 * t + tau[kind][j])
                      for t, kind in enumerate(types) for j in range(3)]
            bank_labels = {
                0: tuple((-1, N + j) for j in range(5)),
                1: ((-1, N + 4), (1, N), (-1, N + 5), (-1, N + 6), (-1, N + 7)),
                2: ((-1, N), (-1, N + 5), (1, N + 1), (-1, N + 6), (-1, N + 7)),
                3: ((-1, N + 5), (-1, N + 4), (1, N), (-1, N + 6), (-1, N + 7)),
            }
            labels += bank_labels[incoming]
            values += [str(UNIT * a + b) for a, b in labels]
        lines.append(' '.join(values))
    input_path.write_text('\n'.join(lines) + '\n')
    binary = ('multisource_head_solver' if head_reachability else
              'multisource_bucket_solver' if bucket_potential else 'multisource_bank_solver')
    command = [str(HERE / binary),
               str(input_path), str(cap),
               '160', str(variant), str(int(typed)), str(state_cap)]
    if bucket_potential:
        phi_height = max(height, (3 * len(types) + 12 + 6 * int(owners[0] != 0) + 6 * int(incoming != 0)) // 2)
        command.append(str(phi_height))
    result = json.loads(subprocess.run(command, check=True, capture_output=True,
                                       text=True).stdout)
    provenance = dict(method='multi-source/multi-goal uniform affine search',
                      minimum_bulk=height, source_count=len(options),
                      correction_counts={str(c): sum(row[2] == c for row in options)
                                         for c in sorted({row[2] for row in options})},
                      source_table_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest(),
                      nodes_cap=cap, state_cap=state_cap, depth=160,
                      typed_transport=typed, score_variant=variant,
                      bucket_potential=bucket_potential,
                      head_reachability=head_reachability,
                      minimum_sources_only=minimum_only,
                      native_result=result)
    if result['status'] == 'found':
        own = owners[result['goal_index']]
        _, initial, correction, weights, budget = options[result['source_index']]
        row = None
        for checked_height in range(3, height + 1, 3):
            try:
                row = certificate_row(word, own, incoming, weights, result['phase_B'],
                                      minimum=checked_height,
                                      allowed_wrong=result['wrong_carriers'],
                                      provenance=provenance)
                break
            except AssertionError:
                continue
        assert row is not None
        assert row['certificate']['output_code'] == result['output_code']
        assert row['certificate']['waste'] == result['waste']
        assert row['certificate']['budget'] == budget
    else:
        row = dict(word=word, following=incoming, certificate=None,
                   provenance=provenance,
                   scope='missing bank role; node/state caps are inconclusive')
    (HERE / (stem + '.json')).write_text(json.dumps(row, indent=2) + '\n')
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--word', default='ABCCAB')
    parser.add_argument('--incoming', type=int, default=3)
    parser.add_argument('--owners', type=int, nargs='+', default=(1, 2))
    parser.add_argument('--height', type=int, default=18)
    parser.add_argument('--cap', type=int, default=200000)
    parser.add_argument('--states', type=int, default=1000000)
    parser.add_argument('--typed', action='store_true')
    parser.add_argument('--variant', type=int, choices=(0, 1, 2), default=1)
    parser.add_argument('--minimum-only', action='store_true')
    parser.add_argument('--output')
    parser.add_argument('--bucket-potential', action='store_true')
    parser.add_argument('--head-reachability', action='store_true')
    args = parser.parse_args()
    row = search(args.word, args.incoming, tuple(args.owners), args.height,
                 args.cap, args.states, args.typed, args.variant,
                 args.minimum_only, args.output, args.bucket_potential or args.head_reachability,
                 args.head_reachability)
    cert = row['certificate']
    print(json.dumps(dict(word=args.word, incoming=args.incoming,
                          found=cert is not None, native=row['provenance']['native_result'],
                          selected_source=None if cert is None else cert['weights'],
                          correction=None if cert is None else cert['correction']), indent=2))


if __name__ == '__main__':
    main()
