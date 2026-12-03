"""Scan carrier placements, keeping the same inventory and exact cost.

This is a small role search, not an automaton closure certificate.  Capped
or depth-limited attempts never certify nonexistence.
"""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import json
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0, str(OLD))
from charged_bucket_probe import candidates, verify
from symbolic_code_probe import UNIT
from reserve_bank import BANKS as BASE_BANKS, independent_update

KINDS = {'I': 0, 'A': 3, 'B': 4, 'C': 5}


def pair_layouts():
    states = list(BASE_BANKS[:4])
    for high in range(5):
        for small in range(5):
            if high == small:
                continue
            state = [(0, 0)] * 5
            state[high], state[small] = (1, -2), (0, 1)
            state = tuple(state)
            if state not in states:
                states.append(state)
    return tuple(states)


BANKS = pair_layouts()
POTENTIAL = (0,) + (-1,) * (len(BANKS) - 1)


def probe(word, own, following, cap=10000, wrong=0):
    types = tuple(KINDS[c] for c in word)
    k = sum(kind != 0 for kind in types)
    options = [row for row in candidates(types, own, following, 0, 0, BANKS, POTENTIAL)
               if row[2] == -k]
    cert, attempts = None, []
    for _, code, correction, weights, budget in options:
        args = [str(HERE / 'symbolic_role_solver'), str(-3 * len(types)), '-5', '9',
                str(cap), '80', str(100 * wrong + budget),
                *[str(UNIT * a + b) for a, b in BANKS[own]],
                *[str(UNIT * a + b) for a, b in code]]
        result = json.loads(subprocess.run(args, check=True, capture_output=True,
                                           text=True).stdout)
        attempts.append(dict(weights=weights, correction=correction, budget=budget,
                             status=result['status'], nodes=result['nodes'],
                             states=result['states']))
        if result['status'] == 'found':
            result.update(weights=weights, correction=correction,
                          initial_code=list(map(list, code)))
            cert = result
            break
    row = dict(types=types, own=own, following=following, special=0,
               charge_position=0, charge_style=BANKS, cost_potential=POTENTIAL,
               early=True, requires_zero_triple=False,
               allowed_wrong_carriers=wrong, certificate=cert, attempts=attempts,
               search=dict(minimum_bulk=9, cap_per_source=cap, depth=80,
                           ordinary_minimum_sources_only=True),
               scope='local carrier-placement role; no universal language conclusion')
    if cert is not None:
        verify(row)
        code = tuple(map(tuple, cert['initial_code']))
        waste = 0
        for start, direction in cert['phase_A'] + cert['phase_B']:
            code, change, _ = independent_update(code, start, direction)
            waste += 3 + change
        assert code == tuple(map(tuple, cert['output_code'])) and waste == cert['waste']
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cap', type=int, default=10000)
    parser.add_argument('--wrong', type=int, choices=(0, 1, 2), default=0)
    args = parser.parse_args()
    jobs = [('IC', state, 0) for state in range(3, len(BANKS))]
    jobs += [(word, state, 1) for word in ('CBCC', 'CCCC')
             for state in range(3, len(BANKS))]
    rows = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {pool.submit(probe, word, own, following, args.cap, args.wrong):
                   (word, own, following) for word, own, following in jobs}
        for future in as_completed(futures):
            row = future.result()
            rows.append(row)
            if row['certificate'] is not None:
                print(json.dumps(dict(word=futures[future][0], own=row['own'],
                                      bank=BANKS[row['own']],
                                      word_moves=row['certificate']['phase_B'],
                                      waste=row['certificate']['waste'])), flush=True)
    rows.sort(key=lambda row: (row['types'], row['own'], row['following']))
    found = [row for row in rows if row['certificate'] is not None]
    receiver_states = sorted({row['own'] for row in found})
    receiving = []
    for state in receiver_states:
        for own in (1, 2):
            row = probe('ABCC', own, state, args.cap, args.wrong)
            receiving.append(row)
            if row['certificate'] is not None:
                print(json.dumps(dict(word='ABCC', following=state, own=own,
                                      bank=BANKS[state],
                                      word_moves=row['certificate']['phase_B'])), flush=True)
    report = dict(banks=BANKS, potential=POTENTIAL, kernels=rows,
                  receivers=receiving, found_emitters=len(found),
                  emitting_states=receiver_states,
                  found_receivers=sum(row['certificate'] is not None for row in receiving),
                  scope='small placement scan; capped searches are inconclusive; no cyclic closure')
    output = HERE / f'bank_layout_scan_w{args.wrong}.json'
    output.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: report[key] for key in
                      ('found_emitters', 'emitting_states', 'found_receivers', 'scope')}, indent=2))


if __name__ == '__main__':
    main()
