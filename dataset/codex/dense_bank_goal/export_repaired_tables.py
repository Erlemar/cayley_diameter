"""Export the exact available-kernel table and a separate reflected language.

The reflected table is ONLY an acceptance transform.  Its rows are not
original-orientation outgoing-code kernels and must never be mixed with
the direct table within a purported physical certificate.
"""

from pathlib import Path
import argparse
import hashlib
import json
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0, str(OLD))
from charged_bucket_probe import verify
from verify_cyclic_obstruction import load_tables, index, decode


def transpose(value):
    return sum(1 << (4 * col + row) for row in range(4) for col in range(4)
               if value & (1 << (4 * row + col)))


def reflected(word):
    return ''.join({'I': 'I', 'A': 'B', 'B': 'A', 'C': 'C'}[c] for c in reversed(word))


def write_table(path, tables):
    path.write_text('16 4 3\n' + ''.join(' '.join(map(str, row)) + '\n'
                                       for size in (1, 2, 3) for row in tables[size]))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--catalogue', default='repair6_bucket_catalogue.json')
    parser.add_argument('--stem', default='repaired_bank_tables')
    args = parser.parse_args()
    raw = (HERE / args.catalogue).read_bytes()
    data = json.loads(raw)
    tables = {size: [list(row) for row in rows] for size, rows in
              load_tables((HERE / 'frozen_bank_tile_tables.txt').read_text()).items()}
    added = []
    maximum_bulk = 12
    for row in data['kernels']:
        if row['certificate'] is None:
            continue
        verify(row)
        assert row['special'] == 0 and row['own'] in (1, 2, 3)
        assert row['following'] in (0, 1, 2, 3) and len(row['types']) == 6
        code_word = ''.join({0: 'I', 3: 'A', 4: 'B', 5: 'C'}[k] for k in row['types'])
        tables[3][index(code_word)][0] |= 1 << (4 * row['own'] + row['following'])
        maximum_bulk = max(maximum_bulk, row['certificate']['minimum_bulk'])
        added.append((code_word, row['own'], row['following']))
    direct = HERE / (args.stem + '.txt')
    write_table(direct, tables)
    mirrored = {size: [tuple(transpose(value) for value in tables[size][index(reflected(decode(i, 2 * size)))])
                       for i in range(4 ** (2 * size))] for size in (1, 2, 3)}
    reverse_path = HERE / (args.stem + '.reflected.txt')
    write_table(reverse_path, mirrored)
    report = dict(added_rows=len(added), local_required_columns=data['expected'],
                  local_columns_complete=data['complete'], maximum_minimum_bulk=maximum_bulk,
                  maximum_support=23, source_catalogue=args.catalogue,
                  source_catalogue_sha256=hashlib.sha256(raw).hexdigest(),
                  direct_table_sha256=hashlib.sha256(direct.read_bytes()).hexdigest(),
                  reflected_table_sha256=hashlib.sha256(reverse_path.read_bytes()).hexdigest(),
                  original_atlas_sha256='212740c90ae811b34ced9f92e6036a4d762ef0ea9996e8369e43b71c830289aa',
                  original_table_sha256='48d09c252fd3e3ce90d587809db8f1273c77153e66ed9bf953d56008b1d89559',
                  reflected_acceptance='T_ref(w)=transpose(T(reverse_with_A_B_swapped(w))); separate picture only',
                  source_quota='Each selected direct or reflected schedule independently telescopes R to h',
                  scope='available-kernel language snapshot; no universal closure claim')
    (HERE / (args.stem + '.json')).write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
