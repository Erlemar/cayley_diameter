"""Uniform g(L)+2 upper words for forward cycles with gaps zero, one, or two.

All-size proof: PROFILE_UPPER.md. This module does not alter the completed
all-gap-one construction or the earlier local gadget library.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path('/home/artgor/cayley/theory/diameter')
sys.path.insert(0,str(ROOT/'exact_upper_codex'))
sys.path.insert(0,str(ROOT/'band'))
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell
if __package__:
    from ..low_supply_forward import certificate as all_one_certificate
else:
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
    from low_supply_forward import certificate as all_one_certificate


def certificate(gaps):
    gaps = tuple(gaps)
    m = len(gaps)
    n = 2*m
    if m < 6 or m%3 or any(g not in (0,1,2) for g in gaps) or sum(gaps) != m:
        raise ValueError('Use m>=6 divisible by three, gaps in {0,1,2}, and sum gaps=m')
    if all(g == 1 for g in gaps):
        row = all_one_certificate(m)
        row.update(gaps=gaps,case='all_one',carrier=0,L_cell=1,
                   physical_lower=(m*m-m+3)//3,diameter_allowance=m*m//3+1)
        return row

    points = [0]
    for gap in gaps[:-1]:
        points.append(points[-1]+gap+1)
    exact = [i for i,g in enumerate(gaps) if g == 2 and gaps[(i-1)%m] == 1]
    if exact:
        carrier = exact[0]
        case = 'previous_one'
        L_offset = 2
    else:
        consecutive = [i for i,g in enumerate(gaps) if g == 2 and gaps[(i-1)%m] == 2]
        if consecutive:
            carrier = consecutive[0]
            case = 'previous_two'
            L_offset = 2
        else:
            separated = [i for i,g in enumerate(gaps) if g == 2 and
                         gaps[(i-1)%m] == 0 and gaps[(i-2)%m] > 0]
            assert separated, 'The zero/double-gap balance guarantees an eligible local pattern'
            carrier = separated[0]
            case = 'one_zero_before'
            L_offset = 1

    p = points[carrier]
    L_cell = (p+L_offset)%n
    w = [i+m for i in range(n)]
    for i,point in enumerate(points):
        w[point] = points[(i+1)%m]+m-n*int(i<m-1)
    w[L_cell] -= n
    initial = tuple(w)
    expected_source = [m]*n
    for point in points:
        expected_source[point] = 0
    expected_source[p] = 1
    expected_source[L_cell] = 0
    assert right_code(initial) == expected_source
    assert ell(initial) == m*m-m+1
    assert sum(initial) == n*(n-1)//2 and sorted(x%n for x in initial) == list(range(n))
    d = [initial[i]-i for i in range(n)]
    assert max(d)-min(d) == n

    if case in ('previous_one','previous_two'):
        j = (p-1)%n
        assert tuple(expected_source[(j+k)%n] for k in range(5)) == (m,1,m,0,0)
        prefix = [(j,-1),((j+1)%n,1)]
        if case == 'previous_two':
            prefix.append(((j-1)%n,-1))
            output_start = (j-1)%n
            output = (m+3,m,0,0,0,m-3)
            expected_changes = [-3,-1,3]
        else:
            output_start = (j-1)%n
            output = (0,0,0,m,0,m-3)
            expected_changes = [-3,-1]
    else:
        j = (p-2)%n
        assert tuple(expected_source[(j+k)%n] for k in range(6)) == (m,0,1,0,m,0)
        prefix = [((j+1)%n,-1),(j,1),(j,1),((j+1)%n,-1)]
        output_start = j
        output = (0,0,0,m-3,m,0)
        expected_changes = [3,-1,-3,-3]

    state = initial
    changes = []
    for start,direction in prefix:
        state,change = apply_move(state,start,direction)
        changes.append(change)
    assert changes == expected_changes
    expected = list(expected_source)
    for k,value in enumerate(output):
        expected[(output_start+k)%n] = value
    assert right_code(state) == expected
    assert all(c%3 == 0 for c in expected)
    assert any(all(expected[(i+k)%n] == 0 for k in range(3)) for i in range(n))
    tail = finish_right(state)
    assert tail is not None
    path = prefix+tail
    waste = 3*len(prefix)+sum(changes)
    lower = (m*m-m+3)//3
    target = lower if waste == 2 else lower+2
    assert waste in (2,8) and len(path) == target
    assert check_path(initial,path) and len(path) <= m*m//3+1
    return dict(m=m,n=n,gaps=gaps,case=case,carrier=carrier,L_cell=L_cell,
                lift=initial,initial_code=expected_source,length=m*m-m+1,
                prefix=prefix,prefix_length_changes=changes,final_prefix_code=expected,
                path=path,moves=len(path),waste=waste,physical_lower=lower,
                diameter_allowance=m*m//3+1,minimum_lift_displacement_range=n)
