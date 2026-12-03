"""Independent literal verification of the local gadgets and their full tails."""

from pathlib import Path
from itertools import product
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
sys.path.insert(0,'/home/artgor/cayley/theory/diameter/exact_upper_codex')
from affine_code_three_probe import lift_from_code
from gadgets import certificate


def literal_code(w):
    n = len(w)
    minimum = min(w)
    out = []
    for i,target in enumerate(w):
        stop = max(i+n,target-minimum+n)
        out.append(sum(target > w[j%n]+(j//n)*n for j in range(i+1,stop+1)))
    return out


def literal_jump(w,start,direction):
    n = len(w)
    indices = [start+k for k in range(4)]
    labels = [w[i%n]+(i//n)*n for i in indices]
    if direction == 1:
        shifted = labels[1:]+labels[:1]
        change = sum(-1 if labels[0]>x else 1 for x in labels[1:])
    else:
        shifted = labels[-1:]+labels[:-1]
        change = sum(-1 if labels[-1]<x else 1 for x in labels[:-1])
    out = list(w)
    for i,label in zip(indices,shifted):
        out[i%n] = label-(i//n)*n
    return tuple(out),change


def check(row):
    w = tuple(row['lift'])
    n = len(w)
    initial = literal_code(w)
    assert initial == row['initial_code']
    assert sum(w) == n*(n-1)//2 and sorted(x%n for x in w) == list(range(n))
    changes = []
    for start,direction in row['prefix']:
        before = sum(literal_code(w))
        w,change = literal_jump(w,start,direction)
        after = sum(literal_code(w))
        assert after-before == change
        changes.append(change)
    assert changes == row['prefix_length_changes']
    assert literal_code(w) == row['final_prefix_code']
    assert 3*len(row['prefix'])+sum(changes) == 2
    assert all(c%3 == 0 for c in literal_code(w))
    c = literal_code(w)
    assert any(all(c[(i+k)%n] == 0 for k in range(3)) for i in range(n))
    for start,direction in row['path'][len(row['prefix']):]:
        assert direction == 1
        w,change = literal_jump(w,start,direction)
        assert change == -3
    assert w == tuple(range(n))
    lower = (sum(initial)+2)//3
    lower += (lower-sum(initial))%2
    assert len(row['path']) == lower
    assert 3*len(row['path'])-sum(initial) == 2
    return len(row['path'])


def place_pattern(n,start,pattern,rng):
    code = [rng.choice((0,3,6,9,12)) for _ in range(n)]
    for k,value in enumerate(pattern):
        code[(start+k)%n] = value
    return code


def main():
    rng = random.Random(2026112002)
    counts = dict(pair=0,pair_gap1=0,one_unit=0,one_general=0)
    moves = prefixes = 0
    digest = hashlib.sha256()
    examples = []
    for n in (5,6,7,9,12,18):
        for U,V in product((2,5,8,11,14,17,20),repeat=2):
            for start in (0,n-2):
                code = place_pattern(n,start,(0,U,V,0,0),rng)
                w = lift_from_code(code)
                assert literal_code(w) == code
                row = certificate(w,start,'pair')
                moves += check(row)
                prefixes += len(row['prefix'])
                counts['pair'] += 1
                digest.update(repr((n,start,code,row['path'])).encode())
                if len(examples) < 3:
                    examples.append(row)
    for n in (6,7,9,12,18):
        for U,V in product((2,5,8,11,14,17,20),repeat=2):
            for start in (0,n-2):
                code = place_pattern(n,start,(0,U,0,V,0,0),rng)
                row = certificate(lift_from_code(code),start,'pair_gap1')
                moves += check(row)
                prefixes += len(row['prefix'])
                counts['pair_gap1'] += 1
                digest.update(repr((n,start,code,row['path'])).encode())
    for n in (5,6,7,9,12,18):
        for A,B in product((3,6,9,12,15),repeat=2):
            for start in (0,n-2):
                code = place_pattern(n,start,(A,B,1,0,0),rng)
                row = certificate(lift_from_code(code),start,'one')
                moves += check(row)
                prefixes += len(row['prefix'])
                counts['one_unit'] += 1
                digest.update(repr((n,start,code,row['path'])).encode())
    for n in (7,8,9,12,18):
        for A,B,C in product((3,6,9,12,15),(3,6,9,12,15),(4,7,10,13,16)):
            for start in (0,n-2):
                code = place_pattern(n,start,(A,B,C,0,0,0,0),rng)
                row = certificate(lift_from_code(code),start,'one')
                moves += check(row)
                prefixes += len(row['prefix'])
                counts['one_general'] += 1
                digest.update(repr((n,start,code,row['path'])).encode())
                if len(examples) < 6:
                    examples.append(row)
    here = Path(__file__).resolve().parent
    report = dict(complete=True,models=counts,total_models=sum(counts.values()),
                  verified_prefix_moves=prefixes,verified_full_word_moves=moves,
                  minimum_period=5,maximum_period=18,wrapped_starts_tested=True,
                  unrelated_positive_codes_tested=True,waste_per_full_word=2,
                  source_constructor='existing affine_code_three_probe.lift_from_code',
                  verification='independent literal periodic inversion counts and label replay',
                  digest=digest.hexdigest(),scope='local affine gadgets; physical equality requires a minimum lift')
    report['gadget_sha256'] = hashlib.sha256((here/'gadgets.py').read_bytes()).hexdigest()
    (here/'gadget_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'gadget_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__ == '__main__':
    main()
