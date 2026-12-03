"""Reconcile Claude's final four-run receipts and check the physical one-turn triple theorem."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import re
import tarfile

from verify_triple_tiles import turn
from verify_twentyone_shift10_symmetry import JOBS, check_partition, validate, version
from verify_twentyone_two_runs import census
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_rotation_words import rotation_word


ARCHIVE = Path(__file__).with_name('CLAUDE_CL-21-10_results.tgz')
DIGEST = '6655698f97779f6486ecc4353ca5ab276dcd11044a183a2e1defda231c2c58b3'


def cloud_receipts(path):
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    shard_line = re.compile(r'Finished (\S+) prefixes (\d+) unpriced (\d+)')
    logs = {}
    counts = []
    with tarfile.open(path) as archive:
        names = [m.name for m in archive if m.isfile() and m.name.endswith('.json')]
        assert sorted(names) == sorted('shift10/mirror-receipts/'+j.name+'.json' for j in JOBS)
        for i in range(32):
            for line in archive.extractfile(f'shard_{i}.out').read().decode().splitlines():
                m = shard_line.fullmatch(line)
                assert m and m[1] not in logs
                logs[m[1]] = (int(m[2]),int(m[3]))
        assert set(logs) == {j.name for j in JOBS}
        for job in JOBS:
            row = json.load(archive.extractfile(f'shift10/mirror-receipts/{job.name}.json'))
            assert row['version'] == version() and row['job'] == job.name
            validate(job,row['counts'],row['open_boards'])
            assert logs[job.name] == (row['counts'][2],len(row['open_boards']))
            counts.append(row['counts'])
    assert tuple(map(sum,zip(*counts))) == (35_866_768_896_000,170_774,3_713_042_183,0,0)
    assert (31 + sum(j.weight for j in JOBS))*factorial(15)//2 == factorial(17)//2
    check_partition()
    board = [(i+10)%21 for i in range(21)]
    assert sum(outgoing_counts(minimum_lift(board))) == 110
    word = rotation_word(21,10)
    assert len(word) == 38
    for g in word:
        turn(board,g,cyclic=True)
    assert board == list(range(21))
    print('Returned archive: 136 receipts, 32 shard logs, 3,713,042,183 prefixes, zero terminals.')


def one_turn_runs():
    n = 21
    shorter = {}
    minimal = []
    for h,bound,expected,added in ((3,5,103,103),(4,6,159,18),(5,8,257,57),
                                   (6,9,343,34),(7,10,441,40)):
        patterns = set()
        for offset in range(-bound,bound+1):
            straight = tuple((offset+i)%n for i in range(h))
            for s in range(n):
                for move in (s+1,-s-1):
                    p = list(range(n))
                    turn(p,move,cyclic=True)
                    patterns.add(tuple(p.index(x) for x in straight))
                    turn(p,-move,cyclic=True)
                    assert p == list(range(n))
        new = [row for row in patterns if not any(row[:w] in earlier for w,earlier in shorter.items())]
        assert len(patterns) == expected and len(new) == added
        shorter[h] = patterns
        minimal.extend(new)
    triples = shorter[3]
    consecutive = {a for a,b,c in triples if b==(a+1)%n and c==(a+2)%n}
    assert consecutive == {e%n for e in range(-6,7)}
    shapes = Counter(((b-a)%n,(c-b)%n) for a,b,c in triples)
    assert shapes == {(1,1):13,(1,2):12,(2,1):12,(1,4):11,(1,18):11,
                      (4,1):11,(4,18):11,(18,1):11,(18,4):11}
    assert len(triples)*factorial(18)//2 == 329_722_245_844_992_000
    print('One physical turn from an odd triple: 103 ordered placements,',
          '329,722,245,844,992,000 even boards at one fixed starting rank.')
    one = sum(factorial(n-len(row))//2 for row in minimal)
    assert one == 333_543_706_239_744_000
    pairs = []
    for distance in range(1,11):
        shifted = [tuple((x+distance)%n for x in row) for row in minimal]
        total = 0
        for a in minimal:
            for b in shifted:
                # At these ten spacings the two rank intervals do not wrap
                # beyond 21. Shared ranks must have identical images.
                overlap = max(0,min(len(a)-distance,len(b)))
                if a[distance:distance+overlap] != b[:overlap]:
                    continue
                used = len(set(a).union(b))
                if used == len(a)+len(b)-overlap:
                    total += factorial(n-used)//2
        pairs.append(total)
    lower = n*(one-sum(pairs))
    assert lower == 5_066_971_149_607_945_200
    print('One-turn run family at one start',one,'all-start Bonferroni lower bound',lower)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('--archive',type=Path,default=ARCHIVE)
    ap.add_argument('--census',action='store_true',help='also count distinct boards with any straight four')
    args = ap.parse_args()
    cloud_receipts(args.archive)
    one_turn_runs()
    if args.census:
        # There is always a singleton available outside a prescribed four.
        rows = census(21,4,1)
        totals = tuple(sum(v for (_,_,p),v in rows.items() if p==sign) for sign in (0,1))
        assert totals == (73_699_648_025_719_737,73_699_648_025_700_312)
        print('Distinct even and odd boards with an increasing four-run',*totals)
