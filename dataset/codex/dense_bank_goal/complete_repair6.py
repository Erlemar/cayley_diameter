"""Complete the relevant six-tile columns for the revised zero-I four rule.

Completion of this file means all local obligations have checked words;
the parent's separate geometric proof and composition theorem are still
needed for the universal opposite-triple statement.
"""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import itertools
import json
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
from parity_repair_geometry import CRITICAL
from repair6_catalogue import certificate_row
from multisource_repair import search


def label(row):
    if 'types' in row:
        return ''.join({0: 'I', 3: 'A', 4: 'B', 5: 'C'}[k] for k in row['types'])
    return row['word']


def minimize(row):
    cert = row['certificate']
    for height in range(3, cert['minimum_bulk'] + 1, 3):
        try:
            out = certificate_row(label(row), row['own'], row['following'], cert['weights'],
                                  cert['phase_A'] + cert['phase_B'], minimum=height,
                                  allowed_wrong=row.get('allowed_wrong_carriers', 0),
                                  provenance=row.get('provenance'))
            out['earlier_attempts'] = row.get('attempts', [])
            return out
        except AssertionError:
            continue
    raise AssertionError('A previously checked word lost its advertised height domain')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--base', default='repair6_relevant_catalogue.json')
    parser.add_argument('--reuse', nargs='*', default=[])
    parser.add_argument('--output', default='repair6_completed_catalogue.json')
    parser.add_argument('--cap', type=int, default=200000)
    parser.add_argument('--states', type=int, default=1000000)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--bucket-potential', action='store_true')
    args = parser.parse_args()
    output = HERE / args.output
    base = json.loads((HERE / args.base).read_text())
    indexed = {(label(row), row['following']): row for row in base['kernels']}
    reuse = [HERE / path for path in args.reuse]
    if args.resume and output.exists():
        reuse.append(output)
    for path in reuse:
        data = json.loads(path.read_text())
        rows = data['kernels'] if 'kernels' in data else [data]
        for row in rows:
            if row['certificate'] is not None:
                indexed[label(row), row['following']] = row
    required = [(prefix + ''.join(pair), incoming) for prefix in CRITICAL
                for pair in itertools.product('IABC', repeat=2) for incoming in range(4)
                if (sum(c != 'I' for c in prefix + ''.join(pair)) % 2) != int(incoming != 0)]
    assert len(required) == 216 and set(required) == set(indexed)
    for key in required:
        if indexed[key]['certificate'] is not None:
            indexed[key] = minimize(indexed[key])

    def save():
        rows = [indexed[key] for key in sorted(required)]
        good = [row for row in rows if row['certificate'] is not None]
        data = dict(expected=216, checked=216, found=len(good), complete=len(good) == 216,
                    permitted_charged_outputs=[1, 2, 3],
                    geometric_rule='at a nonterminal I with own parity0 use a four reset',
                    fake_pair_merges_required=False,
                    maximum_minimum_bulk=max(row['certificate']['minimum_bulk'] for row in good),
                    terminal_OI_maximum_minimum_bulk=max(row['certificate']['minimum_bulk'] for row in good
                                                        if row['following'] == 0 and label(row)[-1] == 'I'),
                    nonminimum_sources=sum(row['certificate']['correction'] != -sum(c != 'I' for c in label(row))
                                           for row in good),
                    typed_transport_exceptions=sum(row['certificate'].get('wrong_carriers', 0) for row in good),
                    kernels=rows,
                    scope='local six-tile columns; universal geometry/composition and the full diameter are separate gates')
        temporary = output.with_suffix('.tmp')
        temporary.write_text(json.dumps(data, indent=2) + '\n')
        temporary.replace(output)
        return data

    save()
    pending = [key for key in required if indexed[key]['certificate'] is None]

    def complete(key):
        word, incoming = key
        minimum = 15 if incoming == 0 and word[-1] == 'I' else 18
        if args.bucket_potential:
            row = search(word, incoming, (1, 2, 3), minimum,
                         cap=args.cap, state_cap=args.states,
                         typed=True, variant=1, minimum_only=False,
                         output_name=f'phi_complete_all_{word}_{incoming}',
                         bucket_potential=True)
            row['earlier_attempts'] = indexed[key].get('earlier_attempts', [])
            return row
        # The enlarged goal set is a new role search, not a retry of a cap.
        row = search(word, incoming, (1, 2, 3), minimum,
                     cap=min(args.cap, 50000), state_cap=min(args.states, 300000),
                     typed=True, variant=1, minimum_only=True,
                     output_name=f'complete_min_{word}_{incoming}')
        if row['certificate'] is None:
            row = search(word, incoming, (1, 2, 3), minimum,
                         cap=args.cap, state_cap=args.states,
                         typed=False, variant=1, minimum_only=False,
                         output_name=f'complete_all_{word}_{incoming}')
        row['earlier_attempts'] = indexed[key].get('attempts', [])
        return row

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(complete, key): key for key in pending}
        for future in as_completed(futures):
            key = futures[future]
            row = future.result()
            indexed[key] = row
            report = save()
            print(json.dumps(dict(word=key[0], incoming=key[1],
                                  found=row['certificate'] is not None,
                                  total_found=report['found'], expected=216,
                                  native=row['provenance']['native_result']['status'],
                                  nodes=row['provenance']['native_result']['nodes'])), flush=True)
    report = save()
    print(json.dumps({key: report[key] for key in
                      ('expected', 'found', 'complete', 'maximum_minimum_bulk',
                       'terminal_OI_maximum_minimum_bulk', 'nonminimum_sources')}, indent=2))


if __name__ == '__main__':
    main()
