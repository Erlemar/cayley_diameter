"""Waste-two normalization of two residue-two codes across a zero corridor.

The prefix is uniform in the corridor length. A subsequent perfect finisher
attains the fixed-lift crossing/parity bound; physical optimality additionally
requires that the input affine lift be minimum for its projection.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BRANCH))
from charge_gadget_review.gadgets import pair_prefix,separated_pair_prefix
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell,g_of


def zero_corridor_pair_prefix(code,first_carrier,gap):
    """Return the explicit prefix for (0,U,0^gap,V,0,0).

    first_carrier is the cell of U, not the leading zero. The two carriers
    have positive residue-two codes, U>=gap, and all other codes must be
    divisible by three. At least gap+5 distinct cyclic cells are required.
    """
    code = list(code)
    n = len(code)
    if not isinstance(gap,int) or gap<0 or n<gap+5:
        raise ValueError('Use a nonnegative gap and at least gap+5 distinct cells')
    if not isinstance(first_carrier,int) or any(
            not isinstance(c,int) or c<0 for c in code):
        raise ValueError('Use an integer start and nonnegative integer codes')
    p = first_carrier%n
    second = (p+gap+1)%n
    U,V = code[p],code[second]
    if U<2 or V<2 or U%3!=2 or V%3!=2 or U<gap:
        raise ValueError('Use positive residue-two U,V with U>=gap')
    zeros = [(p-1)%n]+[(p+k)%n for k in range(1,gap+1)]
    zeros += [(p+gap+2)%n,(p+gap+3)%n]
    if any(code[i] for i in zeros):
        raise ValueError('The leading, corridor, and following codes must vanish')
    if any(c%3 for i,c in enumerate(code) if i not in (p,second)):
        raise ValueError('All noncarrier codes must be divisible by three')
    prefix = []
    for _ in range(gap//3):
        head = code[p]
        assert head>=5 and all(code[(p+k)%n]==0 for k in (1,2,3))
        prefix.append((p,1))
        for k in (0,1,2):
            code[(p+k)%n] = 0
        code[(p+3)%n] = head-3
        p = (p+3)%n
    residue = gap%3
    assert code[p]>=2 and code[p]%3==2
    if residue==0:
        prefix += pair_prefix(code,(p-1)%n)
    elif residue==1:
        prefix += separated_pair_prefix(code,(p-1)%n)
    elif code[p]<=code[(p+3)%n]:
        prefix.append((p,1))
    else:
        prefix += [(p,1),((p+2)%n,1),((p+2)%n,1)]
    return prefix


def predicted_code(code,prefix):
    """General adjacent code updates, used only to verify the claimed output."""
    code = list(code)
    n = len(code)
    changes = []
    for start,direction in prefix:
        assert direction==1
        change = 0
        for k in range(3):
            i,j = (start+k)%n,(start+k+1)%n
            a,b = code[i],code[j]
            if a>b:
                code[i],code[j] = b,a-1
                change -= 1
            else:
                code[i],code[j] = b+1,a
                change += 1
        changes.append(change)
    return code,changes


def certificate(w,first_carrier,gap):
    w = tuple(w)
    n = len(w)
    if sum(w)!=n*(n-1)//2 or sorted(x%n for x in w)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation')
    code = right_code(w)
    prefix = zero_corridor_pair_prefix(code,first_carrier,gap)
    expected,expected_changes = predicted_code(code,prefix)
    state = w
    changes = []
    for start,direction in prefix:
        state,change = apply_move(state,start,direction)
        changes.append(change)
    assert changes==expected_changes
    assert right_code(state)==expected
    assert all(c%3==0 for c in expected)
    assert any(all(expected[(i+k)%n]==0 for k in range(3)) for i in range(n))
    waste = 3*len(prefix)+sum(changes)
    assert waste==2
    tail = finish_right(state)
    assert tail is not None
    path = prefix+tail
    length = ell(w)
    assert check_path(w,path)
    assert len(path)==g_of(length)==(length+2)//3
    assert 3*len(path)-length==2
    return dict(n=n,first_carrier=first_carrier%n,gap=gap,lift=w,
                initial_code=code,normalized_code=expected,source_length=length,
                prefix=prefix,prefix_changes=changes,prefix_waste=waste,
                path=path,moves=len(path),
                physical_equality_requires_minimum_source_length=True)
