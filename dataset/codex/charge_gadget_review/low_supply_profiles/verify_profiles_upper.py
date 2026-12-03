"""Complete small profile domains and literal verification of all full words."""

from collections import Counter
from itertools import product
from pathlib import Path
import hashlib
import json
import random

from profiles_upper import certificate


def literal_code(w):
    n = len(w)
    minimum = min(w)
    return [sum(w[i] > w[j%n]+(j//n)*n for j in range(i+1,max(i+n,w[i]-minimum+n)+1))
            for i in range(n)]


def jump(w,start,direction):
    n = len(w)
    cells = [start+k for k in range(4)]
    values = [w[i%n]+(i//n)*n for i in cells]
    if direction == 1:
        change = sum(-1 if values[0]>x else 1 for x in values[1:])
        shifted = values[1:]+values[:1]
    else:
        change = sum(-1 if values[-1]<x else 1 for x in values[:-1])
        shifted = values[-1:]+values[:-1]
    out = list(w)
    for i,value in zip(cells,shifted):
        out[i%n] = value-(i//n)*n
    return tuple(out),change


def adjacent_word(initial):
    w = list(initial)
    n = len(w)
    code = literal_code(w)
    bank = code.index(0)
    remaining = sum(code)
    count = 0
    while remaining:
        predecessor = (bank-1)%n
        if not code[predecessor]:
            bank = predecessor
            continue
        i,j = predecessor,predecessor+1
        A = w[i%n]+(i//n)*n
        B = w[j%n]+(j//n)*n
        assert A>B
        w[i%n],w[j%n] = B-(i//n)*n,A-(j//n)*n
        code[predecessor],code[bank] = 0,code[predecessor]-1
        bank = predecessor
        remaining -= 1
        count += 1
    assert w == list(range(n))
    return count


def check(row):
    m,n = row['m'],row['n']
    gaps = row['gaps']
    points,at = [],0
    for gap in gaps:
        points.append(at)
        at += gap+1
    assert at == n and m == len(points)
    p = list(range(n))
    for i,point in enumerate(points):
        p[point] = points[(i+1)%m]
    p = [(x+m)%n for x in p]
    w = tuple(row['lift'])
    assert tuple(x%n for x in w) == tuple(p)
    assert sum(w) == n*(n-1)//2 and sorted(x%n for x in w) == list(range(n))
    assert literal_code(w) == row['initial_code']
    movement = sum(min((p[i]-i)%n,(i-p[i])%n) for i in range(n))
    parity = sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))%2
    assert movement == 2*m*(m-1) and parity == 1
    adjacent_lower = movement//2+(movement//2-parity)%2
    lower = (movement+5)//6
    lower += (lower-parity)%2
    assert adjacent_lower == m*m-m+1 == row['length']
    assert lower == (m*m-m+3)//3 == row['physical_lower']
    adjacent = adjacent_word(w)
    assert adjacent == adjacent_lower
    changes = []
    for start,direction in row['prefix']:
        before = sum(literal_code(w))
        w,change = jump(w,start,direction)
        assert sum(literal_code(w))-before == change
        changes.append(change)
    assert changes == row['prefix_length_changes']
    assert literal_code(w) == row['final_prefix_code']
    c = literal_code(w)
    assert all(x%3 == 0 for x in c)
    assert any(all(c[(i+k)%n] == 0 for k in range(3)) for i in range(n))
    for start,direction in row['path'][len(row['prefix']):]:
        assert direction == 1
        w,change = jump(w,start,direction)
        assert change == -3
    assert w == tuple(range(n))
    assert len(row['path']) == row['moves'] and row['moves']-lower in (0,2)
    assert row['moves'] <= m*m//3+1
    assert 3*row['moves']-(m*m-m+1) == row['waste'] in (2,8)
    return len(row['path']),adjacent


def profiles(m):
    for gaps in product(range(3),repeat=m):
        if sum(gaps) == m:
            yield gaps


def independent_count(m):
    coeff = [1]
    for _ in range(m):
        out = [0]*(len(coeff)+2)
        for degree,value in enumerate(coeff):
            for shift in range(3):
                out[degree+shift] += value
        coeff = out
    return coeff[m]


def balanced_sample(m,rng):
    k = rng.randrange(1,m//2+1)
    positions = rng.sample(range(m),2*k)
    gaps = [1]*m
    for i in positions[:k]:
        gaps[i] = 0
    for i in positions[k:]:
        gaps[i] = 2
    return tuple(gaps)


def main():
    rng = random.Random(2026112003)
    here = Path(__file__).resolve().parent
    digest = hashlib.sha256()
    full_domains = []
    cases = Counter()
    total = moves = adjacent = 0
    examples = []
    with (here/'profile_upper_words.jsonl').open('w') as words:
        def process(gaps):
            nonlocal total,moves,adjacent
            row = certificate(gaps)
            a,b = check(row)
            moves += a
            adjacent += b
            total += 1
            cases[row['case']] += 1
            frozen = {key:row[key] for key in ('m','gaps','case','carrier','L_cell','lift','prefix','path','moves','waste')}
            line = json.dumps(frozen,separators=(',',':'))+'\n'
            words.write(line)
            digest.update(line.encode())
            if not any(x['case']==row['case'] for x in examples):
                examples.append(row)

        for m in (6,9):
            count = 0
            for gaps in profiles(m):
                process(gaps)
                count += 1
            assert count == independent_count(m)
            full_domains.append(dict(m=m,complete=True,profiles=count))
            print(json.dumps(dict(stage='complete_domain',m=m,profiles=count,words=total)),flush=True)
        for m in (12,15,18,24,30,45,60):
            for _ in range(6 if m<=24 else 2):
                process(balanced_sample(m,rng))
    report = dict(complete=True,complete_domains=full_domains,verified_words=total,
                  case_counts=dict(cases),verified_four_cycle_moves=moves,
                  verified_cyclic_adjacent_moves=adjacent,maximum_period=120,
                  word_digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((here/'profiles_upper.py').read_bytes()).hexdigest(),
                  scope='uniform g(L)+2 upper for this forward-cycle class; no optimality claim for waste-eight words')
    (here/'profile_upper_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'profile_upper_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__ == '__main__':
    main()
