"""Local waste-two code gadgets with an explicit finisher packet.

The input is an actual degree-zero affine lift. Equality with the physical
permutation distance additionally needs its affine length to be minimum.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path('/home/artgor/cayley/theory/diameter')
sys.path.insert(0,str(ROOT/'exact_upper_codex'))
sys.path.insert(0,str(ROOT/'band'))
from code_finish import right_code,finish_right
from nr_check import apply_move,ell,g_of,check_path


def window(code,start,size):
    return tuple(code[(start+k)%len(code)] for k in range(size))


def pair_prefix(code,start=0):
    """(0,U,V,0,0) -> (0,0,0,U-2,V-2), U,V positive residue two."""
    n = len(code)
    if n < 5:
        raise ValueError('Five distinct cyclic cells are required')
    zero,U,V,z1,z2 = window(code,start,5)
    if zero or z1 or z2 or U < 2 or V < 2 or U%3 != 2 or V%3 != 2:
        raise ValueError('Use the (0,U,V,0,0) code pattern with U,V=2 mod3')
    marked = {(start+1)%n,(start+2)%n}
    if any(c%3 for i,c in enumerate(code) if i not in marked):
        raise ValueError('All other codes must be divisible by three')
    return [((start+1)%n,1),((start+1)%n,1)]


def separated_pair_prefix(code,start=0):
    """(0,U,0,V,0,0) -> (0,0,0,U-2,0,V-2), U,V=2 mod3."""
    n = len(code)
    if n < 6:
        raise ValueError('Six distinct cyclic cells are required')
    z0,U,z1,V,z2,z3 = window(code,start,6)
    if z0 or z1 or z2 or z3 or U < 2 or V < 2 or U%3 != 2 or V%3 != 2:
        raise ValueError('Use the (0,U,0,V,0,0) pattern with U,V=2 mod3')
    marked = {(start+1)%n,(start+3)%n}
    if any(c%3 for i,c in enumerate(code) if i not in marked):
        raise ValueError('All other codes must be divisible by three')
    return [((start+1)%n,1),((start+2)%n,1)]


def single_one_prefix(code,start=0):
    """Normalize a single residue-one code, creating a leading zero triple.

    C=1 needs (A,B,1,0,0). Arbitrary C=1 mod3 needs
    (A,B,C,0,0,0,0), with A,B positive multiples of three.
    """
    n = len(code)
    if n < 5:
        raise ValueError('At least five cells are required')
    A,B,C,z1,z2 = window(code,start,5)
    if A < 3 or B < 3 or A%3 or B%3 or C < 1 or C%3 != 1 or z1 or z2:
        raise ValueError('Use positive multiples A,B and C=1 mod3 followed by zeros')
    if any(c%3 for i,c in enumerate(code) if i != (start+2)%n):
        raise ValueError('All other codes must be divisible by three')
    prefix = [(start%n,-1)]
    if C != 1:
        if n < 7 or window(code,start+5,2) != (0,0):
            raise ValueError('C>=4 requires four following zero codes on seven distinct cells')
        prefix.append(((start+3)%n,1))
    prefix.extend([((start+1)%n,1),((start+1)%n,1)])
    return prefix


def certificate(w,start=0,kind='pair'):
    w = tuple(w)
    n = len(w)
    if sum(w) != n*(n-1)//2 or sorted(x%n for x in w) != list(range(n)):
        raise ValueError('Use a degree-zero affine permutation')
    code = right_code(w)
    if kind == 'pair':
        prefix = pair_prefix(code,start)
        _,U,V,_,_ = window(code,start,5)
        expected_local = (0,0,0,U-2,V-2)
    elif kind == 'pair_gap1':
        prefix = separated_pair_prefix(code,start)
        _,U,_,V,_,_ = window(code,start,6)
        expected_local = (0,0,0,U-2,0,V-2)
    elif kind == 'one':
        prefix = single_one_prefix(code,start)
        A,B,C,_,_ = window(code,start,5)
        expected_local = (0,0,0,A-3,B-3)
        if C != 1:
            expected_local += (0,C-4)
    else:
        raise ValueError('kind must be pair or one')
    state = w
    changes = []
    for i,direction in prefix:
        state,change = apply_move(state,i,direction)
        changes.append(change)
    expected = list(code)
    for k,value in enumerate(expected_local):
        expected[(start+k)%n] = value
    if right_code(state) != expected:
        raise AssertionError('The literal prefix does not have the proved code output')
    waste = 3*len(prefix)+sum(changes)
    if waste != 2:
        raise AssertionError('The prefix must have exactly two wasted crossings')
    tail = finish_right(state)
    if tail is None:
        raise AssertionError('The normalized prefix must create a zero packet')
    path = prefix+tail
    if not check_path(w,path) or len(path) != g_of(ell(w)):
        raise AssertionError('The word must attain the fixed-lift crossing/parity lower bound')
    return dict(kind=kind,n=n,start=start%n,lift=w,initial_code=code,
                final_prefix_code=expected,source_length=ell(w),prefix=prefix,
                prefix_length_changes=changes,path=path,moves=len(path),waste=waste,
                physical_equality_requires_minimum_source_length=True)
