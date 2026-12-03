"""Uniform-height lifting of finite charged-bank certificates with zero3.

Only positive template entries receive the common multiple-three height.
The exact finite terminal words are checked by full code updates, and the
complete lifted words are replayed on actual affine targets.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell,g_of


TEMPLATES = {
    'p311': dict(base=(1,1,1,4,0,1),terminal=((2,-1),(4,1),(2,1),(0,-1)),
                 changes=(1,-3,-3,-3),waste=4),
    'p401': dict(base=(1,1,1,4,1),terminal=((1,-1),(4,1),(1,1),(0,-1)),
                 changes=(1,-3,-3,-3),waste=4),
    'bank14': dict(base=(1,2,0,2,3,4,2),terminal=((4,-1),(1,-1),(0,-1),(5,1),(4,-1)),
                  changes=(-3,-1,-3,-1,-3),waste=4),
    'bank9': dict(base=(1,2,3,0,3,0),terminal=((1,1),(2,-1),(0,-1)),
                 changes=(1,-1,-3),waste=6),
}


def bank_core_word(w,core,packet,kind):
    source = tuple(w)
    n = len(source)
    if kind not in TEMPLATES:
        raise ValueError('Use one of the certified finite bank templates')
    item = TEMPLATES[kind]
    base = item['base']
    width = len(base)
    if n<width+3 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero source with distinct core and packet cells')
    core,packet = core%n,packet%n
    initial_core = core
    code = right_code(source)
    height = code[core]-base[0]
    if height<0 or height%3 or any(code[(core+i)%n]!=(b+height if b else 0) for i,b in enumerate(base)):
        raise ValueError('Raise every positive base entry by the same nonnegative multiple of three')
    initial_height = height
    protected = {(core+i)%n for i in range(width)}
    if protected.intersection((packet+i)%n for i in range(3)) or any(code[(packet+i)%n] for i in range(3)):
        raise ValueError('Use an actual disjoint shared zero3')
    if any(c%3 for i,c in enumerate(code) if i not in protected):
        raise ValueError('All codes outside the core must be compatible')
    state = source
    word,changes,events = [],[],[]

    def perform(i,d,expected):
        nonlocal state,code
        predicted,code_change = jump_code(code,i,d)
        state,change = apply_move(state,i%n,d)
        assert change==code_change==expected
        code = predicted
        word.append((i%n,d));changes.append(change)

    while True:
        protected = {(core+i)%n for i in range(width)}
        examined = 0
        while (packet-1)%n!=(core+width-1)%n:
            head = (packet-1)%n
            assert head not in protected and code[head]%3==0
            if code[head]:
                perform(head,1,-3)
            packet = head
            examined += 1
            assert examined<=n-width
        assert packet==(core+width)%n
        assert all(code[(core+i)%n]==(b+height if b else 0) for i,b in enumerate(base))
        if height==0:
            break
        old_core = core
        for offset in range(width-1,-1,-1):
            if base[offset]:
                perform(old_core+offset,1,-3)
        expected = [0 if i<3 else (base[i-3]+height-3 if base[i-3] else 0)
                    for i in range(width+3)]
        assert all(code[(old_core+i)%n]==value for i,value in enumerate(expected))
        packet = old_core
        core = (old_core+3)%n
        height -= 3
        events.append(dict(core=old_core,height_after=height,action='perfect_uniform_lowering'))
    before = code[:]
    for (offset,direction),change in zip(item['terminal'],item['changes']):
        perform(core+offset,direction,change)
    assert all(c%3==0 for c in code)
    assert any(all(code[(core+i+j)%n]==0 for j in range(3)) for i in range(width+1))
    assert all(code[i]==before[i] for i in range(n) if i not in {(core+j)%n for j in range(width+3)})
    assert right_code(state)==code
    normalization_moves = len(word)
    waste = item['waste']
    assert 3*len(word)+ell(state)-ell(source)==waste
    tail = finish_right(state)
    assert tail is not None
    for i,d in tail:
        perform(i,d,-3)
    assert state==tuple(range(n)) and check_path(source,word)
    assert 3*len(word)-ell(source)==waste
    assert len(word)==g_of(ell(source))+(2 if waste==6 else 0)
    return dict(source=source,source_code=right_code(source),path=word,changes=changes,
                moves=len(word),waste=waste,kind=kind,core_start=initial_core,
                raised_height=initial_height,events=events,normalization_moves=normalization_moves,
                scope='uniform lifted finite bank with an actual zero packet; no universal gathering claim')


def uniform_p311_word(w,start=0):
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    start %= n
    M = code[(start+1)%n]
    pattern = (0,M,M,M,0,M,0,M,0)
    if n<9 or M<=0 or M%3 or any(c%3 for c in code) or any(code[(start+i)%n]!=c for i,c in enumerate(pattern)):
        raise ValueError('Use the all-height P311 motif and arbitrary compatible outside codes')
    state = source
    prefix = [((start+1)%n,-1),((start+5)%n,1),((start+2)%n,-1)]
    changes = []
    for i,d in prefix:
        state,change = apply_move(state,i,d);changes.append(change)
    assert changes==[-3,-1,-3]
    result = bank_core_word(state,(start+3)%n,start,'p311')
    word = prefix+result['path']
    assert check_path(source,word) and 3*len(word)-ell(source)==6
    return dict(source=source,source_code=code,path=word,changes=changes+result['changes'],
                moves=len(word),waste=6,start=start,maximum_in_motif=M,
                scope='uniform-height P311 motif with arbitrary compatible outside code')


def uniform_p401_word(w,start=0):
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    start %= n
    M = code[(start+1)%n]
    pattern = (0,M,M,M,M,0,0,M)
    if n<8 or M<=0 or M%3 or any(c%3 for c in code) or any(code[(start+i)%n]!=c for i,c in enumerate(pattern)):
        raise ValueError('Use the all-height P401 motif and arbitrary compatible outside codes')
    state = source
    prefix = [((start+4)%n,1),((start+1)%n,-1),((start+2)%n,-1)]
    changes = []
    for i,d in prefix:
        state,change = apply_move(state,i,d);changes.append(change)
    assert changes==[-1,-3,-3]
    result = bank_core_word(state,(start+3)%n,start,'p401')
    word = prefix+result['path']
    assert check_path(source,word) and 3*len(word)-ell(source)==6
    return dict(source=source,source_code=code,path=word,changes=changes+result['changes'],
                moves=len(word),waste=6,start=start,maximum_in_motif=M,
                scope='uniform-height P401 motif with arbitrary compatible outside code')
