"""Rebuild the ordered 39-turn search roots and replay the checkpoint's sorting words."""
import argparse
from array import array
from collections import Counter
from hashlib import sha256
from pathlib import Path
from struct import pack
import sys
from zipfile import ZipFile


ROOT_HASH = 'b42ebabd32fbb66541ae4dde5425532d5ebc7cfb3b046f14b283ff91a2c0fc93'
MASK_HASH = 'e2819f40d246826a5ecd16f7287e78212d8779cac50bb7cf20dc9cdb74f24357'
EDGE_HASH = 'fcc508cf0320288042ba214b1805c67692d480b38511be2bae70c67417e68f7d'
FULL = (1 << 21)-1


def bits(mask):
    while mask:
        lowest = mask & -mask
        yield lowest.bit_length()-1
        mask ^= lowest


def roots_from_tables(prices, graph, graph_output=None):
    assert len(prices) == FULL+1 and sha256(prices).hexdigest() == MASK_HASH
    assert sha256(graph).hexdigest() == EDGE_HASH
    ends = array('I')
    assert ends.itemsize == 4
    ends.frombytes(graph)
    if sys.byteorder == 'big':
        ends.byteswap()
    offsets = {}
    pair_counts = {}
    rows = {}
    for mask,price in enumerate(prices):
        if mask.bit_count() == 9:
            offsets[mask] = 9*len(offsets)
        elif mask.bit_count() == 10 and price > 39:
            positions = list(bits(mask))
            pairs = [0]*10
            for removed,j in enumerate(positions):
                start = offsets[mask ^ (1 << j)]
                for k,row in enumerate(ends[start:start+9]):
                    if row & (1 << j):
                        pairs[k+(k>=removed)] |= 1 << j
            count = sum(pair.bit_count() for pair in pairs)
            if count:
                pair_counts[mask] = count
                rows[mask] = pairs
    assert len(ends) == 9*len(offsets)
    mirrors = {m: sum(1 << ((9-i)%21) for i in bits(m)) for m in pair_counts}
    masks = {m for m,v in mirrors.items() if v in pair_counts}
    degrees = {}
    outgoing = {}
    for m in masks:
        omitted = 0
        for i in bits(FULL ^ m):
            v = FULL ^ m ^ (1 << i)
            if ((v >> 10) | ((v & 1023) << 11)) in masks:
                omitted |= 1 << i
        outgoing[m] = omitted
        degrees[m] = omitted.bit_count()
    ordered = sorted(masks,key=lambda m: (pair_counts[m]*degrees[m],degrees[m],m))
    assert len(ordered) == 22763 and sum(degrees.values()) == 142314
    rank = {m:i for i,m in enumerate(ordered)}
    if graph_output is not None:
        with graph_output.open('w') as stream:
            for m in ordered:
                print(m,rank[mirrors[m]],outgoing[m],*rows[m],file=stream)
    return [(i,m) for i,m in enumerate(ordered) if degrees[m] and i <= rank[mirrors[m]]]


def read_checkpoint(lines):
    ordered = []
    finished = {}
    boards = []
    lengths = []
    exact = 0
    for line in lines:
        if line.startswith('#'):
            continue
        kind,*fields = line.split()
        if kind == 'R':
            rank,root = map(int,fields[:2])
            assert not ordered or rank > ordered[-1][0]
            assert root.bit_count() == 10
            ordered.append((rank,root))
            if fields[2] == '-':
                assert len(fields) == 3
            else:
                visits,leaves,odd = map(int,fields[3:])
                assert visits > 0 and 0 <= odd <= leaves <= visits
                finished[root] = odd
        else:
            assert kind == 'B'
            root = int(fields[0])
            p = list(map(int,fields[1:22]))
            assert sorted(p) == list(range(21))
            assert sum(1 << i for i,y in enumerate(p) if y < 10) == root
            assert sum(x > y for j,x in enumerate(p) for y in p[j+1:]) % 2 == 1
            boards.append((root,*p))
            length,*word = map(int,fields[22:])
            assert len(word) == length <= 39
            adjacent = 0
            for b in range(21):
                rel = [(y-b)%21 for y in p]
                inv = sum(x>y for j,x in enumerate(rel) for y in rel[j+1:])
                defect = sum(abs(x-j) for j,x in enumerate(rel))-inv
                adjacent = max(adjacent,b*(21-b)-defect)
            lower = adjacent//3+adjacent%3
            assert lower <= length
            exact += lower == length
            for move in word:
                assert 1 <= abs(move) <= 21
                sites = [(abs(move)-1+j)%21 for j in range(4)]
                before = [p[j] for j in sites]
                after = before[1:]+before[:1] if move > 0 else before[-1:]+before[:-1]
                for site,label in zip(sites,after):
                    p[site] = label
            assert p == list(range(21))
            lengths.append(length)
    assert len(ordered) == len({m for _,m in ordered}) == 11400
    assert sha256(b''.join(pack('<II',i,m) for i,m in ordered)).hexdigest() == ROOT_HASH
    assert Counter(p[0] for p in boards) == {m:n for m,n in finished.items() if n}
    assert len(boards) == len(set(boards))
    return ordered,finished,boards,lengths,exact


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables',type=Path,help='use two local fourcut tables in place of the bundled copies')
    parser.add_argument('--graph',type=Path,help='export the graph for the joint interval verifier')
    parser.add_argument('--boards',action='store_true',help='write only the terminal verifier input')
    args = parser.parse_args()
    path = Path(__file__).with_name('twentyone_root_progress.zip')
    with ZipFile(path) as bundle:
        ordered,finished,boards,lengths,exact = read_checkpoint(bundle.read('checkpoint.tsv').decode('ascii').splitlines())
        extra = list(map(int,bundle.read('projection-roots.txt').split()))
        assert len(set(extra)) == len(extra) and set(extra).isdisjoint(finished)
        assert set(extra) <= {m for _,m in ordered}
        scan = [(int(m),status) for m,status in
                (line.split() for line in bundle.read('projection-scan.tsv').decode('ascii').splitlines())]
        pending = {m for _,m in ordered}-finished.keys()
        assert len(scan) == len(pending) and {m for m,_ in scan} == pending
        assert all(status in ('excluded','unresolved') for _,status in scan)
        assert {m for m,status in scan if status=='excluded'} == set(extra)
        names = ('fourcut-masks-10-1.bin','fourcut-layer-39.bin')
        data = [(args.tables/name).read_bytes() if args.tables else bundle.read(name) for name in names]
    assert roots_from_tables(*data,graph_output=args.graph) == ordered
    if args.boards:
        for row in boards:
            print(*row)
    else:
        print('Canonical roots',len(ordered),'completed traversals',len(finished),
              'without odd terminals',sum(n==0 for n in finished.values()),'odd boards',len(boards))
        print('Physically replayed turns',sum(lengths),'word lengths',min(lengths),'through',max(lengths))
        print('Words attaining the circular adjacent-distance and parity lower bound',exact)
        print('Joint-interval scan',len(scan),'additional exclusions',len(extra),
              'unresolved',len(scan)-len(extra))
