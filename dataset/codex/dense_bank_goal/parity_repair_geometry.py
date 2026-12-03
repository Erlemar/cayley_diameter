"""Conditional two-parity-bank language for the proposed six-tile repair.

These matrices are abstract obligations, not certified physical kernels.
The finite closure question is separated from finding the missing rows.
States zero/charged use matrix positions 0/1 of the legacy four slots.
"""

from pathlib import Path
import hashlib
import itertools
import json

HERE = Path(__file__).resolve().parent
ALPHABET = 'IABC'
CRITICAL = ('ABCC', 'BAAB', 'BACC', 'BBBC', 'BBCC', 'CBCC')
NORMAL_ANCHOR_BAD = ('BAII', 'BICC')


def index(word):
    out = 0
    for c in word:
        out = 4 * out + ALPHABET.index(c)
    return out


def full(parity):
    return (1 << 1) | (1 << 4) if parity else (1 << 0) | (1 << 5)


def anchors(word):
    parity = sum(c != 'I' for c in word) % 2
    ordinary = 0 if word in NORMAL_ANCHOR_BAD else 1 << parity
    special = 1 << (1 - parity)
    return ordinary, special


def make_tables():
    tables = {size: [(0, 0, 0)] * 4 ** (2 * size) for size in (1, 2, 3)}
    for chars in itertools.product(ALPHABET, repeat=2):
        word = ''.join(chars)
        parity = sum(c != 'I' for c in word) % 2
        if word[0] == 'I':
            normal = full(parity)
        elif word[1] == 'I':
            normal = 1 << 4  # OI emits charged, receiving the actual zero bank.
        else:
            normal = 0
        tables[1][index(word)] = (normal, 0, 0)
    for chars in itertools.product(ALPHABET, repeat=4):
        word = ''.join(chars)
        parity = sum(c != 'I' for c in word) % 2
        ordinary, special = anchors(word)
        if word[0] == 'I':
            normal = ordinary  # Valid reset-to-zero roles; not assumed total.
        elif word in CRITICAL:
            normal = 1  # Existing critical4 Z0→Z0, not a charged transfer.
        else:
            normal = full(parity)
        tables[2][index(word)] = (normal, ordinary, special)
    for prefix in CRITICAL:
        for chars in itertools.product(ALPHABET, repeat=2):
            word = prefix + ''.join(chars)
            parity = sum(c != 'I' for c in word) % 2
            tables[3][index(word)] = (full(parity), 0, 0)
    return tables


def main():
    tables = make_tables()
    data = '16 4 3\n' + ''.join(' '.join(map(str, row)) + '\n'
                                for size in (1, 2, 3) for row in tables[size])
    output = HERE / 'parity_repair_geometry.txt'
    output.write_text(data)
    obligations = [prefix + ''.join(chars) for prefix in CRITICAL
                   for chars in itertools.product(ALPHABET, repeat=2)]
    report = dict(table_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
                  critical_prefixes=CRITICAL, required_six_words=obligations,
                  required_six_columns=4 * len(obligations),
                  six_output_condition='every charged input emits legacy Z1 or Z2, never Z3',
                  fake_pair_rows=['IB:Z3→Z0', 'IC:Z3→Z0'],
                  required_fake_row_merges=['IBIC', 'ICIC', 'IBCI', 'ICCI',
                                           'IBCCCC', 'ICCCCC', 'IBCBCA', 'ICCBCA',
                                           'IBCCCA', 'ICCCCA'],
                  scope='abstract source obligations; table is not a physical kernel certificate')
    (HERE / 'parity_repair_geometry.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
