"""Constructive parity tiling for every even I/A/B/C word containing I.

This proves an abstract language implication. It does not certify the
physical kernels required to realize its edges.
"""

from itertools import product
from pathlib import Path
import hashlib
import importlib.util
import json
import random

ALPHABET = 'IABC'
CRITICAL = {'ABCC', 'BAAB', 'BACC', 'BBBC', 'BBCC', 'CBCC'}
READY_PREFIXES = {'AA', 'AC', 'BC', 'CA'}
BAD_NORMAL_ANCHORS = {'BAII', 'BICC'}


def parity(word):
    return sum(character != 'I' for character in word) % 2


def certificate(word):
    if len(word) < 4 or len(word) % 2 or any(character not in ALPHABET for character in word) or 'I' not in word:
        raise ValueError('Use an even word of length>=4 containing I')
    event = parity(word)
    cuts = [(i + 1) % len(word) for i, character in enumerate(word) if character == 'I']
    for cut in cuts:
        rotated = word[cut:] + word[:cut]
        if event or rotated[:4] not in BAD_NORMAL_ANCHORS:
            break
    else:
        raise AssertionError('Every after-I cut cannot be a bad normal anchor')
    assert rotated[-1] == 'I'
    current = parity(rotated[:4]) ^ event
    tiles = [dict(start=0, word=rotated[:4], mode='special' if event else 'anchor',
                  own=0, following=current)]
    at = 4
    while at < len(rotated):
        remaining = len(rotated) - at
        if rotated[at] == 'I' and current == 0 and remaining >= 4:
            size = 4
        elif rotated[at] == 'I' or remaining == 2:
            size = 2
        elif rotated[at:at + 4] in CRITICAL and current:
            assert remaining >= 6
            if rotated[at + 4:at + 6] in READY_PREFIXES:
                # The sixth letter is odd, while the row ends in I.
                # Two further letters therefore exist.  Two old quads
                # can choose their intermediate bank in phases 1 or 2.
                assert remaining >= 8
                size = 8
            else:
                size = 6
        else:
            size = 4
        block = rotated[at:at + size]
        assert len(block) == size
        following = current ^ parity(block)
        if size == 2 and block[0] != 'I':
            assert block[1] == 'I' and current == 1 and following == 0
        if size == 2 and block in ('IA', 'IB', 'IC'):
            assert current == 1 and following == 0
        if size == 4 and block[0] == 'I':
            assert current == 0
        if size == 6:
            assert current == 1 and block[:4] in CRITICAL
            assert block[4:] not in READY_PREFIXES
        if size == 8:
            assert current == 1 and block[:4] in CRITICAL
            assert block[4:6] in READY_PREFIXES
        tiles.append(dict(start=at, word=block, mode='normal', own=current, following=following))
        current = following
        at += size
    assert current == 0
    return dict(word=word, cut=cut, rotated=rotated, event=event, tiles=tiles,
                scope='abstract parity tiling; concrete bank roles remain hypotheses')


def index(word):
    result = 0
    for character in word:
        result = 4 * result + ALPHABET.index(character)
    return result


def verify_table(row, table):
    at = 0
    state = 0
    for tile in row['tiles']:
        assert tile['start'] == at and tile['own'] == state
        size = len(tile['word'])
        assert row['rotated'][at:at + size] == tile['word']
        mode = {'normal':0, 'anchor':1, 'special':2}[tile['mode']]
        if size == 8:
            # The critical first quad is intentionally absent from the
            # input-complete parity table.  Its two usable phase columns
            # are checked against the actual frozen table below.
            second = table[2][index(tile['word'][4:])][0]
            assert second & (1 << (4 + tile['following']))
            mask = 1 << (4 + tile['following'])
        else:
            mask = table[size // 2][index(tile['word'])][mode]
        if size == 2 and tile['word'] in ('IB', 'IC'):
            # Explicitly remove the artificial zero-owned charged-input roles.
            mask &= ~(1 << 1)
        if size == 6:
            # The proof uses only charged OWN rows, so remove the unused rows.
            mask &= (1 << 4) | (1 << 5)
        assert mask & (1 << (4 * tile['own'] + tile['following']))
        state = tile['following']
        at += size
    assert at == len(row['word']) and state == 0
    assert row['event'] == parity(row['word'])


def main():
    root = Path(__file__).resolve().parent
    path = root.parent / 'dense_bank_goal/parity_repair_geometry.py'
    spec = importlib.util.spec_from_file_location('_independent_bank_obligation_table', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    table = module.make_tables()
    counts, examples = {}, []
    six_roles = set()
    for length in (4, 6, 8):
        count = 0
        for letters in product(ALPHABET, repeat=length):
            if 'I' not in letters:
                continue
            row = certificate(''.join(letters))
            verify_table(row, table)
            count += 1
            if len(examples) < 6 and row['cut'] != (row['word'].index('I') + 1) % length:
                examples.append(row)
        counts[str(length)] = count
        print(json.dumps(dict(length=length, checked=count)), flush=True)
    rng = random.Random(216384)
    long_count = 0
    for trial in range(1000):
        length = 2 * rng.randrange(5, 501)
        letters = [rng.choice(ALPHABET) for _ in range(length)]
        letters[rng.randrange(length)] = 'I'
        row = certificate(''.join(letters))
        verify_table(row, table)
        long_count += 1
        for tile in row['tiles']:
            if len(tile['word']) == 6:
                six_roles.add((tile['word'], tile['following']))
    obligations = []
    for prefix in sorted(CRITICAL):
        for suffix in product(ALPHABET, repeat=2):
            if ''.join(suffix) in READY_PREFIXES:
                continue
            word = prefix + ''.join(suffix)
            inputs = (0,) if parity(word) else (1, 2, 3)
            for bank in inputs:
                obligations.append(dict(word=word, receiving=bank, own_options=(1, 2, 3)))
    assert len(obligations) == 144
    frozen_path = root.parent / 'dense_bank_goal/frozen_bank_tile_tables.txt'
    frozen_rows = [tuple(map(int, line.split())) for line in frozen_path.read_text().splitlines()[1:]]
    assert len(frozen_rows) == 16 + 256 + 4096
    interface_columns = 0
    macro_columns = 0
    def present(mask, own, following):
        return bool(mask & (1 << (4 * own + following)))
    for letters in product(ALPHABET, repeat=4):
        word = ''.join(letters)
        normal, anchor, special = frozen_rows[16 + index(word)]
        p = parity(word)
        if word not in BAD_NORMAL_ANCHORS:
            for following in ((0,) if p == 0 else (1, 2, 3)):
                assert present(anchor, 0, following)
                interface_columns += 1
        for following in ((1, 2, 3) if p == 0 else (0,)):
            assert present(special, 0, following)
            interface_columns += 1
        if word[0] == 'I':
            for following in ((0,) if p == 0 else (1, 2, 3)):
                assert present(anchor, 0, following)
                interface_columns += 1
        elif word not in CRITICAL:
            for following in range(4):
                own_class = p ^ (following != 0)
                choices = (0,) if own_class == 0 else (1, 2, 3)
                assert any(present(normal, own, following) for own in choices)
                interface_columns += 1
    for word in ('II', 'IA', 'IB', 'IC'):
        normal = frozen_rows[index(word)][0]
        for following in ((1, 2, 3) if word == 'II' else (0,)):
            assert any(present(normal, own, following) for own in (1, 2, 3))
            interface_columns += 1
    for prefix in sorted(CRITICAL):
        first = frozen_rows[16 + index(prefix)][0]
        for middle in (1, 2):
            assert any(present(first, own, middle) for own in (1, 2, 3))
        for ready in sorted(READY_PREFIXES):
            for tail in product(ALPHABET, repeat=2):
                second_word = ready + ''.join(tail)
                second = frozen_rows[16 + index(second_word)][0]
                for following in ((0,) if parity(second_word) else (1, 2, 3)):
                    assert any(present(second, own, following) for own in (1, 2))
                    macro_columns += 1
    report = dict(complete=True, counts=counts, long_checks=long_count,
                  total_checks=sum(counts.values()) + long_count,
                  required_six_columns=len(obligations), obligations=obligations,
                  artificial_pair_roles_removed=True, fake_pair_merges_required=0,
                  existing_interface_columns_checked=interface_columns,
                  two_quad_macro_columns_checked=macro_columns,
                  ready_macro_prefixes=sorted(READY_PREFIXES),
                  frozen_table_sha256=hashlib.sha256(frozen_path.read_bytes()).hexdigest(),
                  script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  abstract_table_source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  scope='conditional abstract parity language; not a physical kernel or diameter certificate')
    (root / 'bank_geometry_verification.json').write_text(json.dumps(report, indent=2) + '\n')
    (root / 'bank_geometry_examples.json').write_text(json.dumps(examples, indent=2) + '\n')
    print(json.dumps({key:report[key] for key in ('complete', 'counts', 'long_checks', 'total_checks',
                                                'required_six_columns')}), flush=True)


if __name__ == '__main__':
    main()
