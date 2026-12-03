"""All-height binary compatible words whose positive runs have length <=2.

This is a complete cyclic arrangement criterion, not a universal binary
sorter. Larger positive runs remain outside its stated domain.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code,motif_word
from r1_pair_core import r1_pair_motif_word,constant_330_word
from r2_core_extension import r2_motif_word
from code_finish import right_code,finish_right
from nr_check import W,apply_move,check_path,ell


def alternating_word(w,anchor):
    """All-height (0,M)^r with one waste-four seed and one waste-two close."""
    source = tuple(w)
    n = len(source)
    anchor %= n
    code = right_code(source)
    if n<6 or n%2 or code[anchor] or code[(anchor+1)%n]<=0:
        raise ValueError('Use alternating 0,M code, n=2r>=6')
    M = code[(anchor+1)%n]
    if M%3 or any(code[(anchor+i)%n]!=(M if i%2 else 0) for i in range(n)):
        raise ValueError('Use a single positive height divisible by three')
    state = source
    word,changes,rounds = [],[],[]

    def perform(i,d,expected):
        nonlocal state,code
        next_code,code_change = jump_code(code,i,d)
        state,change = apply_move(state,i%n,d)
        assert change==code_change==expected
        code = next_code
        word.append((i%n,d));changes.append(change)

    perform(anchor+1,-1,-1)
    perform(anchor,-1,-1)
    height = M
    while True:
        expected = [0]*n
        for i,value in enumerate((1,0,0,height-2,height-1)):
            expected[(anchor+i)%n] = value
        for i in range(5,n,2):
            expected[(anchor+i)%n] = height
        assert code==expected
        before = len(word)
        for offset in range(3,n-4,2):
            perform(anchor+offset,-1,-3)
        if height==3:
            perform(anchor+n-2,1,-1)
            perform(anchor+n-3,-1,-3)
            perform(anchor+n-1,1,-3)
            rounds.append(dict(height=height,anchor=anchor,word_offset=before,action='close'))
            break
        for offset in (n-3,n-2,n-1):
            perform(anchor+offset,-1,-3)
        rounds.append(dict(height=height,anchor=anchor,word_offset=before,action='reduce'))
        height -= 3
        anchor = (anchor-3)%n
    assert state==tuple(range(n)) and right_code(state)==[0]*n
    assert check_path(source,word) and 3*len(word)-ell(source)==6
    assert len(word)==n*M//6+2
    return dict(source=source,source_code=right_code(source),path=word,changes=changes,
                moves=len(word),waste=6,rounds=rounds,
                scope='all-height alternating fixed-lift construction')


def match(code,pattern):
    n = len(code)
    return next((i for i in range(n) if all(code[(i+j)%n]==v for j,v in enumerate(pattern))),None)


def positive_runs(code):
    n = len(code)
    return [(i,next(k for k in range(1,n) if code[(i+k)%n]==0))
            for i,c in enumerate(code) if c and code[(i-1)%n]==0]


def binary_run_two_word(w):
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    heights = {c for c in code if c}
    if n<6 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation of period at least six')
    if not heights:
        return dict(source=source,source_code=code,path=[],changes=[],moves=0,waste=0,case='identity')
    if len(heights)!=1 or next(iter(heights))%3:
        raise ValueError('Use binary code 0,M with M>0 divisible3')
    M = next(iter(heights))
    tail = finish_right(source)
    if tail is not None:
        return dict(source=source,source_code=code,path=tail,changes=[-3]*len(tail),
                    moves=len(tail),waste=0,case='initial_packet')
    runs = positive_runs(code)
    if any(length>2 for _,length in runs):
        raise ValueError('The stated domain has positive runs of length at most two')
    start = match(code,(0,M,0,0,M))
    if start is not None:
        result = r1_pair_motif_word(source,start)
        return dict(result,case='isolated_then_double_zero')
    start = match(code,(0,M,0,M,M,0))
    if start is not None:
        result = motif_word(source,start)
        return dict(result,case='one_run_then_two_run')
    start = match(code,(M,0,0,M,M,0))
    if start is not None:
        result = r2_motif_word(source,start)
        return dict(result,case='two_run_then_double_zero')
    if all(length==1 for _,length in runs):
        result = alternating_word(source,code.index(0))
        return dict(result,case='alternating')
    assert all(length==2 for _,length in runs)
    shift = code.index(0)
    rotated = tuple(W(source,i+shift)-shift for i in range(n))
    assert right_code(rotated)==[0,M,M]*(n//3)
    result = constant_330_word(rotated)
    word = [((i+shift)%n,d) for i,d in result['path']]
    assert check_path(source,word)
    state,changes = source,[]
    for i,d in word:
        state,change = apply_move(state,i,d)
        changes.append(change)
    assert state==tuple(range(n))
    return dict(source=source,source_code=code,path=word,changes=changes,
                moves=len(word),waste=6,case='two_run_then_single_zero',
                scope='all binary arrangements with positive runs <=2; not arbitrary binary coverage')
