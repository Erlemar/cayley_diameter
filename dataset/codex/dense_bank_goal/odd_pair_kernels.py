"""Fifteen source-valid all-odd two-triple bank transfers, waste exactly2.

These add identity-free pair tiles to the frozen language.  The checked
local rows are not by themselves a cyclic-language or diameter proof.
"""

from pathlib import Path
import hashlib
import json
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
from repair6_catalogue import certificate_row, compose

R1 = {'A': (1, 0, 1), 'B': (1, 1, 0), 'C': (1, 1, 0)}
R2 = {'A': (1, 0, 0), 'B': (0, 1, 0), 'C': (1, 0, 0)}
OWN = {'A': 1, 'B': 2, 'C': 3}


def build_rows():
    rows = []
    for first in 'ABC':
        for last in 'BC':
            for incoming in (1, 2):
                if last == 'B':
                    word = ((5, 1), (6, 1), (3, 1)) if incoming == 1 else ((5, 1), (3, 1))
                else:
                    word = ((5, 1), (6, 1), (4, 1)) if incoming == 1 else ((5, 1), (7, 1), (4, 1))
                row = certificate_row(first + last, OWN[first], incoming,
                                      (R1[first], R2[last]), word, minimum=3,
                                      provenance=dict(method='explicit suffix normalization',
                                                      first_triple='ordinary one-R profile',
                                                      last_triple='ordinary two-R profile'))
                assert row['certificate']['correction'] == -2 and row['certificate']['waste'] == 2
                rows.append(row)
        row = certificate_row(first + 'A', OWN[first], 3,
                              (R1[first], R2['A']), ((4, -1), (6, -1), (5, -1)), minimum=3,
                              provenance=dict(method='explicit residue-one suffix closure'))
        assert row['certificate']['correction'] == -2 and row['certificate']['waste'] == 2
        rows.append(row)
    return rows


def main():
    rows = build_rows()
    output = HERE / 'odd_pair_kernels.json'
    output.write_text(json.dumps(dict(expected=15, found=15, complete=True, kernels=rows,
                                      scope='local all-odd pair transfers; all-word closure is separate'), indent=2) + '\n')
    report = dict(complete=True, local_rows=15, source_R=3, correction=-2, waste=2,
                  minimum_bulk=3, support=11, bank_size=5,
                  kernels_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
                  scoped_comparison_proof='every h>=3 divisible by3; physical use also requires n>=11',
                  transitions=['XB/XC input1 or2 -> phase of X', 'XA input3 -> phase of X'],
                  scope='exact source, full affine updates, budgets; no cyclic universality claim')
    (HERE / 'odd_pair_verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
