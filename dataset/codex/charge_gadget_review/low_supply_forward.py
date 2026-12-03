"""A minimum-length word for the alternating forward-cycle low-supply family."""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path('/home/artgor/cayley/theory/diameter')
sys.path.insert(0,str(ROOT/'exact_upper_codex'))
sys.path.insert(0,str(ROOT/'band'))
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell,g_of
if __package__:
    from .gadgets import separated_pair_prefix
else:
    from gadgets import separated_pair_prefix


def certificate(m):
    if not isinstance(m,int) or m < 3 or m%3:
        raise ValueError('Use m>=3 divisible by three')
    n = 2*m
    initial = tuple(i+2-m if i%2==0 else i-m if i==1 else i+m for i in range(n))
    expected_source = [1,0,0]+[m if i%2 else 0 for i in range(3,n)]
    assert right_code(initial) == expected_source and ell(initial) == m*m-m+1
    assert sum(initial) == n*(n-1)//2
    displacements = [initial[i]-i for i in range(n)]
    assert max(displacements)-min(displacements) == n
    if m == 3:
        prefix = [(3,1),(4,-1),(5,1)]
        state = initial
        changes = []
        for start,direction in prefix:
            state,change = apply_move(state,start,direction)
            changes.append(change)
        assert state == tuple(range(n)) and changes == [-1,-3,-3]
        return dict(m=m,n=n,lift=initial,initial_code=expected_source,length=7,
                    prefix=prefix,prefix_length_changes=changes,path=prefix,
                    moves=3,waste=2,minimum_lift_displacement_range=n)

    H = m-3
    sweep = [(i,1) for i in range(n-1,2,-2)]
    state = initial
    changes = []
    for start,direction in sweep:
        state,change = apply_move(state,start,direction)
        assert change == -3
        changes.append(change)
    after_sweep = [0]*n
    after_sweep[0] = after_sweep[2] = H
    for i in range(6,n,2):
        after_sweep[i] = H
    after_sweep[n-3] = 1
    assert right_code(state) == after_sweep

    setup = [(n-4,-1),(2,1),(0,1)]
    for start,direction in setup:
        state,change = apply_move(state,start,direction)
        assert change == -3
        changes.append(change)
    pair = separated_pair_prefix(right_code(state),n-4)
    assert pair == [(n-3,1),(n-2,1)]
    for start,direction in pair:
        state,change = apply_move(state,start,direction)
        changes.append(change)
    assert changes[-2:] == [-1,-3]
    prefix = sweep+setup+pair
    expected_final = [0]*n
    for i in (1,3,5,n-1):
        expected_final[i] = m-6
    for i in range(6,n-5,2):
        expected_final[i] = H
    assert right_code(state) == expected_final
    assert len(prefix) == m+4 and 3*len(prefix)+sum(changes) == 2
    assert sum(expected_final) == m*m-4*m-9
    tail = finish_right(state)
    assert tail is not None
    path = prefix+tail
    assert check_path(initial,path) and len(path) == (m*m-m+3)//3 == g_of(ell(initial))
    return dict(m=m,n=n,lift=initial,initial_code=expected_source,length=ell(initial),
                after_sweep_code=after_sweep,final_prefix_code=expected_final,
                prefix=prefix,prefix_length_changes=changes,path=path,moves=len(path),
                tail_moves=len(tail),waste=2,minimum_lift_displacement_range=n)
