"""Targeted expanded-bank roles, with exact source ledgers and height checks.

Unsuccessful capped searches are not nonexistence claims. Positive local
certificates are checked independently of the native producer. They do
not assert cyclic language closure or an available physical anchor.
"""

import argparse
from pathlib import Path
import json
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0, str(OLD))
from charged_bucket_probe import candidates, verify
from symbolic_code_probe import UNIT
from reserve_bank import BANKS as OLD_BANKS, POTENTIAL as OLD_POTENTIAL
from reserve_bank import independent_update

BANKS = OLD_BANKS + (
    ((1, -2), (0, 1), (0, 0), (0, 0), (0, 0)),
    ((1, 0), (0, 0), (1, -1), (0, 0), (0, 0)),
)
POTENTIAL = OLD_POTENTIAL + (-1, -1)
NAMES = {'0': 0, '1': 1, '2': 2, '3': 3, 'S': 4, 'P': 5, 'Q': 6}
KINDS = {'I': 0, 'A': 3, 'B': 4, 'C': 5}


def probe(word, own, following, cap=20000, height=9, correction_only=None,
          wrong=0, special=0, early=True):
    types = tuple(KINDS[c] for c in word)
    options = candidates(types, own, following, special, 0, BANKS, POTENTIAL)
    if correction_only is not None:
        options = [row for row in options if row[2] == correction_only]
    cert, attempts = None, []
    for _, code, correction, weights, budget in options:
        args = [str(HERE / 'symbolic_role_solver'),
                str((-1 if early else 1) * 3 * len(types)), '-5', str(height),
                str(cap), '80', str(100 * wrong + budget),
                *[str(UNIT * a + b) for a, b in BANKS[own]],
                *[str(UNIT * a + b) for a, b in code]]
        result = json.loads(subprocess.run(args, check=True, capture_output=True,
                                           text=True).stdout)
        attempts.append(dict(correction=correction, budget=budget,
                             source_weights=weights, status=result['status'],
                             nodes=result['nodes'], states=result['states']))
        if result['status'] != 'found':
            continue
        result.update(weights=weights, correction=correction,
                      initial_code=list(map(list, code)))
        cert = result
        break
    row = dict(types=types, own=own, following=following, special=special,
               charge_position=0, charge_style=BANKS, cost_potential=POTENTIAL,
               early=early, requires_zero_triple=False,
               allowed_wrong_carriers=wrong, certificate=cert, attempts=attempts,
               search=dict(cap_per_source=cap, depth=80, minimum_bulk=height,
                           correction_only=correction_only),
               scope='local source-valid role; all-word closure is not asserted')
    if cert is not None:
        verify(row)
        code = tuple(map(tuple, cert['initial_code']))
        total = 0
        for start, direction in cert['phase_A'] + cert['phase_B']:
            code, change, _ = independent_update(code, start, direction, height)
            total += 3 + change
        assert code == tuple(map(tuple, cert['output_code']))
        assert total == cert['waste']
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--word', default='ABCC')
    parser.add_argument('--own', choices=NAMES, default='S')
    parser.add_argument('--following', choices=NAMES, default='S')
    parser.add_argument('--cap', type=int, default=20000)
    parser.add_argument('--height', type=int, default=9)
    parser.add_argument('--correction', type=int)
    parser.add_argument('--wrong', type=int, choices=(0, 1, 2), default=0)
    parser.add_argument('--special', type=int, choices=(0, 1), default=0)
    parser.add_argument('--anchor', action='store_true')
    parser.add_argument('--output')
    args = parser.parse_args()
    row = probe(args.word, NAMES[args.own], NAMES[args.following], args.cap,
                args.height, args.correction, args.wrong, args.special,
                not args.anchor)
    path = HERE / (args.output or
                   f'reserve_{args.word}_{args.following}_to_{args.own}_h{args.height}_w{args.wrong}.json')
    path.write_text(json.dumps(row, indent=2) + '\n')
    cert = row['certificate']
    print(json.dumps(dict(word=args.word, own=args.own, following=args.following,
                          found=cert is not None, attempts=len(row['attempts']),
                          nodes=sum(a['nodes'] for a in row['attempts']),
                          statuses={status: sum(a['status'] == status for a in row['attempts'])
                                    for status in ('found', 'limited', 'capped')},
                          certificate=None if cert is None else
                          {key: cert[key] for key in ('weights', 'correction', 'waste',
                                                      'phase_A', 'phase_B')}), indent=2))


if __name__ == '__main__':
    main()
