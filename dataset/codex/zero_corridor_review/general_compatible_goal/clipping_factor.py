"""Uniform outgoing-code clipping as an exact reduced affine factorization.

No four-cycle sorter is assumed here. A separately proved word for the
clipped factor can be substituted with the exact same endpoint on w.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
THEORY = Path('/home/artgor/cayley/theory/diameter')
sys.path.insert(0,str(THEORY/'exact_upper_codex'))
sys.path.insert(0,str(THEORY/'band'))
from affine_code_three_probe import lift_from_code
from code_finish import right_code
from nr_check import W,apply_move,check_path,ell


def adjacent(w,start):
    n = len(w)
    out = list(w)
    values = (W(w,start+1),W(w,start))
    for k,value in enumerate(values):
        q,i = divmod(start+k,n)
        out[i] = value-q*n
    return tuple(out)


def inverse_affine(w):
    n = len(w)
    out = [0]*n
    for i,target in enumerate(w):
        q,j = divmod(target,n)
        out[j] = i-q*n
    return tuple(out)


def clipping_factor(w,height):
    """Return v with code min(c,height), and exact remainder w o v^-1."""
    source = tuple(w)
    n = len(source)
    if not n or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation')
    if not isinstance(height,int) or height<1:
        raise ValueError('The clipping height must be a positive integer')
    original = right_code(source)
    clipped = [min(c,height) for c in original]
    factor = lift_from_code(clipped)
    state,small,route = source,factor,tuple(range(n))
    large_code,small_code = original[:],clipped[:]
    path,passes = [],[]
    for k in range(min(height,max(original))):
        assert [i for i,c in enumerate(large_code) if c==0]==[
            i for i,c in enumerate(small_code) if c==0]
        zero = large_code.index(0)
        offsets = []
        for offset in range(1,n):
            start = zero-offset
            i,j = start%n,(start+1)%n
            assert large_code[j]==small_code[j]==0
            assert bool(large_code[i])==bool(small_code[i])
            if large_code[i]:
                assert W(state,start)>W(state,start+1)
                assert W(small,start)>W(small,start+1)
                state = adjacent(state,start)
                small = adjacent(small,start)
                route = adjacent(route,start)
                large_code[i],large_code[j] = 0,large_code[i]-1
                small_code[i],small_code[j] = 0,small_code[i]-1
                path.append(start%n);offsets.append(start%n)
        assert large_code==[max(original[(i-k-1)%n]-k-1,0) for i in range(n)]
        assert small_code==[max(clipped[(i-k-1)%n]-k-1,0) for i in range(n)]
        assert right_code(state)==large_code and right_code(small)==small_code
        passes.append(dict(zero=zero,adjacent_starts=offsets))
    assert small==tuple(range(n))
    inv = inverse_affine(factor)
    assert route==inv
    assert state==tuple(W(source,inv[j]) for j in range(n))
    expected = [max(original[(i-height)%n]-height,0) for i in range(n)]
    assert right_code(state)==expected
    factor_length,remainder_length = sum(clipped),sum(expected)
    assert len(path)==factor_length
    assert factor_length+remainder_length==sum(original)
    source_d = [source[i]-i for i in range(n)]
    factor_d = [factor[i]-i for i in range(n)]
    remainder_d = [state[i]-i for i in range(n)]
    incoming = [original[i]-source_d[i] for i in range(n)]
    factor_incoming = [clipped[i]-factor_d[i] for i in range(n)]
    assert all(factor_incoming[i]<=incoming[i] for i in range(n))
    source_range = max(source_d)-min(source_d)
    factor_range = max(factor_d)-min(factor_d)
    remainder_range = max(remainder_d)-min(remainder_d)
    assert factor_range<=min(max(original),height)-min(source_d)
    assert min(remainder_d)>=min(source_d) and max(remainder_d)<=max(source_d)
    assert remainder_range<=source_range-min(max(original),height)
    if source_range<=n:
        assert factor_range<=n and remainder_range<=n
    return dict(source=source,source_code=original,height=height,factor=factor,
                factor_code=clipped,remainder=state,remainder_code=expected,
                factor_length=factor_length,remainder_length=remainder_length,
                adjacent_path=path,passes=passes,source_range=source_range,
                factor_range=factor_range,remainder_range=remainder_range,
                factor_incoming_subset=True,
                scope='exact source factorization; no four-cycle upper bound assumed')


def substitute_factor_word(w,height,word):
    """Apply any valid word for the clipped lift to w, checking the endpoint."""
    row = clipping_factor(w,height)
    word = [(i%len(w),d) for i,d in word]
    if not check_path(row['factor'],word):
        raise ValueError('The supplied word must sort the clipped fixed lift')
    state = tuple(w)
    changes = []
    for i,d in word:
        state,change = apply_move(state,i,d)
        changes.append(change)
    assert state==row['remainder']
    factor_waste = 3*len(word)-row['factor_length']
    assert 3*len(word)+ell(state)-ell(w)==factor_waste
    return dict(row,path=word,changes=changes,prefix_waste=factor_waste,
                scope='exact word substitution; factor word supplied by caller')
