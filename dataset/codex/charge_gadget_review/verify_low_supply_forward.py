"""Independent full words and minimum-source checks for the uniform family."""

from pathlib import Path
import hashlib
import json

from low_supply_forward import certificate
from verify_gadgets import literal_code,literal_jump


def adjacent_witness(initial):
    """An explicit minimum cyclic-adjacent word, using a moving zero-code bank."""
    w = list(initial)
    n = len(w)
    code = literal_code(w)
    remaining = sum(code)
    bank = code.index(0)
    path = []
    while remaining:
        predecessor = (bank-1)%n
        if code[predecessor] == 0:
            bank = predecessor
            continue
        i,j = predecessor,predecessor+1
        left = w[i%n]+(i//n)*n
        right = w[j%n]+(j//n)*n
        assert left > right
        w[i%n],w[j%n] = right-(i//n)*n,left-(j//n)*n
        code[predecessor],code[bank] = 0,code[predecessor]-1
        path.append(predecessor)
        remaining -= 1
        bank = predecessor
    assert w == list(range(n))
    return path


def main():
    cases = []
    moves = prefixes = adjacent_moves = 0
    digest = hashlib.sha256()
    for m in list(range(3,31,3))+[45,60]:
        row = certificate(m)
        n = 2*m
        w = tuple(row['lift'])
        expected_projection = tuple(((i+2)%n+m)%n if i%2==0 else (i+m)%n for i in range(n))
        assert tuple(x%n for x in w) == expected_projection
        assert sum(w) == n*(n-1)//2 and sorted(x%n for x in w) == list(range(n))
        d = [w[i]-i for i in range(n)]
        assert max(d)-min(d) == n
        c = literal_code(w)
        assert c == row['initial_code'] and sum(c) == m*m-m+1
        movement = sum(min((expected_projection[i]-i)%n,(i-expected_projection[i])%n) for i in range(n))
        parity = sum(expected_projection[i]>expected_projection[j] for i in range(n) for j in range(i+1,n))%2
        assert movement == 2*m*(m-1) and parity == 1
        physical_lower = (movement+5)//6
        physical_lower += (physical_lower-parity)%2
        adjacent_lower = (movement+1)//2
        adjacent_lower += (adjacent_lower-parity)%2
        assert physical_lower == (m*m-m+3)//3
        assert adjacent_lower == sum(c)
        adjacent = adjacent_witness(w)
        assert len(adjacent) == adjacent_lower
        adjacent_moves += len(adjacent)
        row['cyclic_adjacent_witness_hash'] = hashlib.sha256(repr(adjacent).encode()).hexdigest()
        changes = []
        for start,direction in row['prefix']:
            before = sum(literal_code(w))
            w,change = literal_jump(w,start,direction)
            assert sum(literal_code(w))-before == change
            changes.append(change)
        assert changes == row['prefix_length_changes']
        if m != 3:
            assert literal_code(w) == row['final_prefix_code']
            assert all(x%3 == 0 for x in literal_code(w))
            c = literal_code(w)
            assert c[n-4:n-1] == [0,0,0]
        for start,direction in row['path'][len(row['prefix']):]:
            assert direction == 1
            w,change = literal_jump(w,start,direction)
            assert change == -3
        assert w == tuple(range(n))
        assert len(row['path']) == (m*m-m+3)//3
        assert 3*len(row['path'])-(m*m-m+1) == 2
        assert len(row['path']) <= m*m//3+1
        moves += len(row['path'])
        prefixes += len(row['prefix'])
        digest.update(repr((m,row['lift'],row['path'])).encode())
        cases.append(row)
    here = Path(__file__).resolve().parent
    report = dict(complete=True,models=len(cases),parameters=[r['m'] for r in cases],
                  maximum_period=max(r['n'] for r in cases),verified_full_word_moves=moves,
                  verified_prefix_moves=prefixes,verified_cyclic_adjacent_moves=adjacent_moves,waste_per_word=2,
                  source_displacement_range_equals_period=True,
                  minimum_source_justification='circular movement plus parity lower bound, matched by an explicit literal adjacent word',
                  digest=digest.hexdigest(),scope='infinite low-supply forward-cycle family, not arbitrary inputs',
                  constructor_sha256=hashlib.sha256((here/'low_supply_forward.py').read_bytes()).hexdigest())
    (here/'low_supply_forward_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'low_supply_forward_examples.json').write_text(json.dumps(cases,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__ == '__main__':
    main()
