"""Freeze checked bank edges for an exact finite-state language audit.

This checks composition only. Source kernels and their height gates are
separate proof obligations, explicitly retained in the snapshot metadata.
"""

from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
BANK = HERE.parent / 'dense_bank_goal'
ALPHABET = 'IABC'
TYPE = {0: 'I', 3: 'A', 4: 'B', 5: 'C'}


def index(word):
    value = 0
    for character in word:
        value = 4 * value + ALPHABET.index(character)
    return value


def load_tables():
    frozen = (BANK / 'frozen_bank_tile_tables.txt').read_bytes()
    catalogue = (BANK / 'repair6_bucket_catalogue.json').read_bytes()
    rows = [tuple(map(int, line.split())) for line in frozen.decode().splitlines()[1:]]
    report = json.loads(catalogue)
    pair = [row[0] for row in rows[:16]]
    quad = [row[0] for row in rows[16:272]]
    six = [row[0] for row in rows[272:]]
    anchors = [(row[1] | row[2]) & 15 for row in rows[16:272]]
    assert len(six) == 4096
    # A normal I-leading anchor's phase A and B form a normal early reset.
    for j, row in enumerate(rows[16:272]):
        if j // 64 == 0:
            quad[j] |= row[1] & 15
    checked = 0
    largest_bulk = 0
    for row in report['kernels']:
        cert = row.get('certificate')
        if cert is None:
            continue
        assert cert['status'] == 'checked' and row['special'] == 0
        assert row['own'] in (1, 2, 3)
        word = ''.join(TYPE[t] for t in row['types'])
        assert len(word) == 6
        six[index(word)] |= 1 << (4 * row['own'] + row['following'])
        checked += 1
        largest_bulk = max(largest_bulk, cert['minimum_bulk'])
    assert checked == report['found']
    meta = dict(checked_six_columns=checked, expected=report['expected'],
                minimum_uniform_height=3 * largest_bulk,
                frozen_sha256=sha256(frozen).hexdigest(),
                catalogue_sha256=sha256(catalogue).hexdigest(),
                scope='exact language projection of checked kernels; physical height and budget gates retained')
    return pair, quad, six, anchors, meta, catalogue


def apply(mask, matrix):
    result = 0
    for own in range(4):
        if mask & (1 << own):
            result |= (matrix >> (4 * own)) & 15
    return result


def accepts(word, tables):
    pair, quad, six, anchors = tables[:4]
    if len(word) < 4 or len(word) % 2:
        return False
    possible = [0] * (len(word) + 1)
    possible[4] = anchors[index(word[:4])]
    for end in range(6, len(word) + 1, 2):
        for size, rows in ((2, pair), (4, quad), (6, six)):
            if end - size >= 4:
                possible[end] |= apply(possible[end - size], rows[index(word[end - size:end])])
    return bool(possible[-1] & 1)


def cyclic_accepts(word, tables):
    reflected = word[::-1].translate(str.maketrans('AB', 'BA'))
    for picture in (word, reflected):
        for cut in range(len(word)):
            rotated = picture[cut:] + picture[:cut]
            if accepts(rotated, tables):
                return True
    return False


def main():
    tables = load_tables()
    pair, quad, six, anchors, meta, catalogue = tables
    (HERE / 'checked_bank_language_tables.txt').write_text(
        '\n'.join(' '.join(map(str, row)) for row in (pair, quad, six, anchors)) + '\n')
    (HERE / 'checked_bank_language_snapshot.json').write_bytes(catalogue)
    (HERE / 'checked_bank_language_metadata.json').write_text(json.dumps(meta, indent=2) + '\n')
    print(json.dumps(meta), flush=True)


if __name__ == '__main__':
    main()
