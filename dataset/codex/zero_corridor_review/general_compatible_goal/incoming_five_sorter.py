"""Every minimum compatible affine source with maximum incoming<=5 costs W<=6.

The original universal compatible theorem remains open above this capacity.
The P311 motif dependency is a read-only independently audited team module.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
sys.path.insert(0,str(BRANCH/'general_induction_goal'/'strict_source_goal'))
from protected_core import jump_code
from periodic_incoming_five import incoming_five_motif_word
from incoming_five_run_four import incoming_five_run_four_word
from normalized_m6_incoming_five import normalized_m6_word
from thin_incoming_sorter import thin_incoming_word
from binary_run_two_sorter import binary_run_two_word,positive_runs,match
from r1_pair_core import r1_pair_motif_word
from perfect_run_clipping import binary_run_word
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell


def small_p311_word(w):
    source = tuple(w)
    code = right_code(source)
    if len(source)!=8:
        raise ValueError('Use the eight-cell boundary source')
    shift = match(code,(0,3,3,3,0,3,0,3))
    if shift is None:
        raise ValueError('Use a cyclic P311 source at period eight')
    relative = ((1,1),(2,1),(3,-1),(1,1),(7,1),(5,1),(3,-1))
    word = [((i+shift)%8,d) for i,d in relative]
    changes = []
    state = source
    for i,d in word:
        state,change = apply_move(state,i,d)
        changes.append(change)
    assert changes==[1,-1,-3,-3,-3,-3,-3]
    assert state==tuple(range(8)) and check_path(source,word)
    assert 3*len(word)-ell(source)==6
    return dict(source=source,source_code=code,path=word,changes=changes,
                moves=7,waste=6,case='small_p311_boundary')


def height_three_normal_word(w):
    source = tuple(w)
    code = right_code(source)
    n = len(source)
    assert max(code)==3 and all(c in (0,3) for c in code)
    start = match(code,(0,3,0,0,3))
    if start is not None:
        return dict(r1_pair_motif_word(source,start),case='ordered_pair')
    start = match(code,(0,3,3,3,3,0,0,3)) if n>=8 else None
    if start is not None:
        return dict(incoming_five_run_four_word(source,start),case='run_four_core')
    runs = positive_runs(code)
    assert all(length<=4 for _,length in runs)
    for i,length in runs:
        if length==3 and (code[(i-2)%n]==0 or code[(i+4)%n]==0):
            return dict(binary_run_word(code,i,3),case='perfect_run_three')
    if all(length<=2 for _,length in runs):
        result = binary_run_two_word(source)
        return dict(result,case='run_two_'+result['case'])
    if n==8:
        return small_p311_word(source)
    start = match(code,(0,3,3,3,0,3,0,3,0))
    assert start is not None
    return dict(incoming_five_motif_word(source,start),case='p311_six_core')


def incoming_five_word(w):
    source = tuple(w)
    n = len(source)
    if n<6 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation of period at least six')
    code = right_code(source)
    d = [source[i]-i for i in range(n)]
    a = max(code[i]-d[i] for i in range(n))
    if max(d)-min(d)>n or any(c%3 for c in code) or a>5:
        raise ValueError('Use a minimum compatible source with maximum incoming<=5')
    if a<=4:
        result = thin_incoming_word(source)
        return dict(result,case='incoming_four_'+result['case'],
                    scope='every minimum compatible source with maximum incoming <=5')
    state = source
    word,changes = [],[]
    while True:
        tail = finish_right(state)
        if tail is not None:
            result = dict(source=state,path=tail,changes=[-3]*len(tail),waste=0,case='perfect_packet')
            normal_maximum = max(right_code(state))
            break
        head = next((i for i,c in enumerate(code) if c>max(code[(i+j)%n] for j in (1,2,3))),None)
        if head is None:
            normal_maximum = max(code)
            assert normal_maximum in (3,6,9)
            if normal_maximum==3:
                result = height_three_normal_word(state)
            elif normal_maximum==6:
                result = normalized_m6_word(state)
            else:
                assert all(c in (0,9) for c in code)
                start = match(code,(0,9,0,0,9))
                assert start is not None
                result = dict(r1_pair_motif_word(state,start),case='height_nine_pair')
            break
        code,code_change = jump_code(code,head,1)
        state,change = apply_move(state,head,1)
        assert change==code_change==-3
        assert right_code(state)==code
        assert max(code[i]-state[i]+i for i in range(n))<=a
        word.append((head,1));changes.append(change)
    assert tuple(result['source'])==state
    word += result['path'];changes += result['changes']
    assert check_path(source,word) and 3*len(word)-ell(source)==result['waste']<=6
    return dict(source=source,source_code=right_code(source),incoming_maximum=a,
                path=word,changes=changes,moves=len(word),waste=result['waste'],
                normal_maximum=normal_maximum,case=result['case'],
                scope='every minimum compatible source with maximum incoming <=5')
