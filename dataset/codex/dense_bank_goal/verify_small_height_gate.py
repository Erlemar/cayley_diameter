"""Exact source/height gate for the after-I four-anchor at n=18."""

from collections import defaultdict
from pathlib import Path
import hashlib
import itertools
import json
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0, str(OLD))
from charged_bucket_probe import verify

EXPECTED = '212740c90ae811b34ced9f92e6036a4d762ef0ea9996e8369e43b71c830289aa'
CHARS = {0: 'I', 3: 'A', 4: 'B', 5: 'C'}


def main():
    data = (OLD / 'paired_iabc_kernels.atlas.json').read_bytes()
    assert hashlib.sha256(data).hexdigest() == EXPECTED
    rows = json.loads(data)
    anchors, pairs = defaultdict(list), defaultdict(list)
    for row in rows:
        word = ''.join(CHARS[k] for k in row['types'])
        if len(word) == 4 and row['own'] == 0 and not row.get('early', False):
            verify(row)
            anchors[word, row['following'], row['special']].append(row)
        if len(word) == 2 and word in ('II', 'AI', 'BI', 'CI') and row['following'] == 0 and not row['special']:
            verify(row)
            pairs[word, row['own']].append(row)
    anchor_heights = {key: min(row['certificate']['minimum_bulk'] for row in items)
                      for key, items in anchors.items()}
    pair_heights = {key: min(row['certificate']['minimum_bulk'] for row in items)
                    for key, items in pairs.items()}
    covered, holes, witnesses = 0, [], []
    for letters in itertools.product('IABC', repeat=6):
        word = ''.join(letters)
        if 'I' not in word:
            continue
        event = sum(c != 'I' for c in word) % 2
        choices = []
        for cut in range(6):
            if word[(cut - 1) % 6] != 'I':
                continue
            rotated = word[cut:] + word[:cut]
            anchor, terminal = rotated[:4], rotated[4:]
            assert terminal[-1] == 'I'
            for (label, own), pair_height in pair_heights.items():
                if label == terminal:
                    anchor_height = anchor_heights.get((anchor, own, event), 999)
                    choices.append((max(pair_height, anchor_height), cut, anchor, terminal, own))
        if not choices or min(choices)[0] > 9:
            holes.append((word, min(choices) if choices else None))
        else:
            covered += 1
            witnesses.append((word, min(choices)))
    assert covered == 4 ** 6 - 3 ** 6 and not holes
    report = dict(atlas_sha256=EXPECTED, maximum_anchor_minimum_bulk=max(anchor_heights.values()),
                  checked_anchor_rows=sum(len(items) for items in anchors.values()),
                  pair_minimum_bulk=[(key, value) for key, value in sorted(pair_heights.items())],
                  n18_source_words=covered, holes=holes,
                  maximum_selected_minimum_bulk=max(item[1][0] for item in witnesses),
                  bank_size=5, largest_support=17, physical_period=18,
                  scope='all mixed six-letter source schedules at h9; uses existing bank composition and finisher')
    (HERE / 'small_height_bank_gate.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
