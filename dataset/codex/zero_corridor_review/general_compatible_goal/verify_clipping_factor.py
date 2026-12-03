"""Literal inversion-set, adjacent-route and four-cycle clipping checks."""

from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[0]))
from verify_zero_corridor import literal_code
from verify_r2_core_extension import jump
from clipping_factor import clipping_factor,substitute_factor_word,lift_from_code
from code_finish import finish_right


def periodic(w,i):
    n = len(w)
    q,r = divmod(i,n)
    return w[r]+q*n


def incoming(w):
    n,maximum = len(w),max(w)
    return [sum(periodic(w,j)>target for j in range(min(i-n,target-maximum-n),i))
            for i,target in enumerate(w)]


def adjacent_literal(w,start):
    n = len(w)
    out = list(w)
    values = [periodic(w,start+1),periodic(w,start)]
    assert values[0]<values[1]
    for k,value in enumerate(values):
        q,i = divmod(start+k,n)
        out[i] = value-q*n
    return tuple(out)


def check(w,height):
    row = clipping_factor(w,height)
    n = len(w)
    code = literal_code(w)
    v,rem = tuple(row['factor']),tuple(row['remainder'])
    clipped = literal_code(v)
    assert clipped==[min(c,height) for c in code]==row['factor_code']
    assert literal_code(rem)==[max(code[(i-height)%n]-height,0) for i in range(n)]
    assert incoming(v)==[clipped[i]-v[i]+i for i in range(n)]
    source_incoming = incoming(w)
    assert all(t<=source_incoming[i] for i,t in enumerate(incoming(v)))
    # Check every periodic inversion in the factor, by its original cell identities.
    subset_edges = 0
    for i,target in enumerate(v):
        stop = max(i+n,target-min(v)+n)
        for j in range(i+1,stop+1):
            if target>periodic(v,j):
                assert periodic(w,i)>periodic(w,j)
                subset_edges += 1
    assert subset_edges==sum(clipped)
    state,small = tuple(w),v
    for i in row['adjacent_path']:
        state = adjacent_literal(state,i)
        small = adjacent_literal(small,i)
    assert state==rem and small==tuple(range(n))
    for lift in (v,rem):
        assert sum(lift)==n*(n-1)//2 and sorted(x%n for x in lift)==list(range(n))
    if row['source_range']<=n:
        assert row['factor_range']<=n and row['remainder_range']<=n
    return row,subset_edges


def cached_binary_word(v,lookup):
    tail = finish_right(v)
    if tail is not None:
        return tail
    code = tuple(literal_code(v))
    n = len(code)
    shift = min(range(n),key=lambda k:code[k:]+code[:k])
    canonical = code[shift:]+code[:shift]
    stored = lookup[(n,canonical)]
    return [((i+shift)%n,d) for i,d in stored['path']]


def main():
    rng = random.Random(2026112010)
    source_counts = dict(minimum_compatible=0,minimum_mixed=0,nonminimum=0)
    sources = []
    for n in (6,9,12,18,24,40):
        for kind in source_counts:
            wanted = 10 if kind=='nonminimum' else 20
            got = 0
            for _ in range(10000):
                if kind=='minimum_compatible':
                    top = min(4,(n-1)//3)
                    code = [0 if rng.random()<0.65 else 3*rng.randint(1,top) for _ in range(n)]
                elif kind=='nonminimum':
                    code = [0 if rng.random()<0.6 else rng.randint(n+1,n+12) for _ in range(n)]
                else:
                    code = [0 if rng.random()<0.6 else rng.randint(1,12) for _ in range(n)]
                if not any(code) or 0 not in code:
                    continue
                w = lift_from_code(code)
                d = [w[i]-i for i in range(n)]
                is_minimum = max(d)-min(d)<=n
                if kind=='nonminimum' and is_minimum or kind!='nonminimum' and not is_minimum:
                    continue
                sources.append(w);source_counts[kind] += 1;got += 1
                if got==wanted:
                    break
            assert got==wanted,(n,kind,got)
    checks = edges = adjacent_moves = wrapped_adjacent = 0
    examples = []
    digest = hashlib.sha256()
    for w in sources:
        M = max(literal_code(w))
        for height in sorted({1,2,3,5,6,M,M+3}):
            row,count = check(w,height)
            checks += 1;edges += count;adjacent_moves += len(row['adjacent_path'])
            wrapped_adjacent += sum(i==len(w)-1 for i in row['adjacent_path'])
            digest.update(repr((w,height,row['factor'],row['remainder'])).encode())
            if len(examples)<8 or len(w)==40 and len(examples)<12:
                examples.append(row)
    old = json.loads((HERE.parent/'compatible_packet_bound'/'probe_levels1.json').read_text())
    lookup = {(row['n'],tuple(row['code'])):row for row in old['rows']}
    substituted = literal_moves = 0
    for n in range(6,11):
        got = 0
        for _ in range(10000):
            code = [rng.choice((0,0,0,3,6)) for _ in range(n)]
            if not any(code) or 0 not in code:
                continue
            w = lift_from_code(code)
            d = [w[i]-i for i in range(n)]
            if max(d)-min(d)>n:
                continue
            source,state = w,w
            full = []
            while any(literal_code(state)):
                factor = clipping_factor(state,3)
                word = cached_binary_word(factor['factor'],lookup)
                substituted_row = substitute_factor_word(state,3,word)
                assert substituted_row['prefix_waste']<=6
                for i,direction in word:
                    state,_ = jump(state,i,direction)
                assert state==substituted_row['remainder']
                full += word;substituted += 1;literal_moves += len(word)
            assert state==tuple(range(n)) and 3*len(full)-sum(code)<=12
            got += 1
            if got==16:
                break
        assert got==16
    report = dict(complete=True,sources=len(sources),source_counts=source_counts,
                  clipping_checks=checks,inversion_subset_edges=edges,
                  literal_adjacent_moves=adjacent_moves,wrapped_adjacent_moves=wrapped_adjacent,
                  cached_binary_factor_substitutions=substituted,literal_four_cycle_moves=literal_moves,
                  verification='literal periodic inversion sets, adjacent routes and four-cycle endpoints',
                  scope='clipping and conditional word composition; no new universal factor sorter',
                  digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((HERE/'clipping_factor.py').read_bytes()).hexdigest())
    (HERE/'clipping_factor_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'clipping_factor_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
