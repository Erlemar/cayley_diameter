"""A four-cell mixed charged core and the all-height seven-cell source motif."""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell,g_of


def four_core_word(w,core,packet):
    source = tuple(w)
    n = len(source)
    if n<7 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation with seven distinct cells')
    core,packet = core%n,packet%n
    code = right_code(source)
    X,U,H,V = (code[(core+i)%n] for i in range(4))
    if X<1 or X%3!=1 or H<3 or H%3 or H<X+2 or U!=H+2 or V!=H+2:
        raise ValueError('Use (X,H+2,H,H+2), X>=1=1mod3,H>=X+2 divisible3')
    initial_core = core
    protected = {(core+i)%n for i in range(4)}
    if protected.intersection((packet+i)%n for i in range(3)) or any(code[(packet+i)%n] for i in range(3)):
        raise ValueError('Use a disjoint actual zero packet')
    if any(c%3 for i,c in enumerate(code) if i not in protected):
        raise ValueError('All outside code must be compatible')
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
        protected = {(core+i)%n for i in range(4)}
        examined = 0
        while (packet-1)%n!=(core+3)%n:
            head = (packet-1)%n
            assert head not in protected and code[head]%3==0
            if code[head]:
                perform(head,1,-3)
            packet = head
            examined += 1
            assert examined<=n-4
        assert packet==(core+4)%n
        X,U,H,V = (code[(core+i)%n] for i in range(4))
        assert H>=X+2 and U==V==H+2
        if X==1:
            break
        assert X>=4
        old_core = core
        for offset in (3,2,1,0):
            perform(old_core+offset,1,-3)
        assert [code[(old_core+i)%n] for i in range(7)]==[0,0,0,X-3,H-1,H-3,H-1]
        events.append(dict(core=old_core,minimum_after=X-3,action='perfect_four_carrier_shift'))
        packet = old_core
        core = (old_core+3)%n
    for offset,d,change in ((2,1,-1),(0,-1,-3),(3,-1,-1),(2,-1,-3)):
        perform(core+offset,d,change)
    assert [code[(core+i)%n] for i in range(7)]==[0,0,0,H,0,H,H-3]
    assert all(c%3==0 for c in code) and right_code(state)==code
    normalization_moves = len(word)
    assert 3*len(word)+ell(state)-ell(source)==4
    tail = finish_right(state)
    assert tail is not None
    for i,d in tail:
        perform(i,d,-3)
    assert state==tuple(range(n)) and check_path(source,word)
    assert 3*len(word)-ell(source)==4 and len(word)==g_of(ell(source))
    return dict(source=source,source_code=right_code(source),path=word,changes=changes,
                moves=len(word),waste=4,core_start=initial_core,events=events,
                normalization_moves=normalization_moves,
                scope='four-cell mixed core with an actual shared zero packet')


def four_motif_word(w,start=0):
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    start %= n
    M,P = code[(start+1)%n],code[(start+2)%n]
    expected = (0,M,P,M,0,M,0)
    if n<7 or M<6 or M%3 or P<3 or P%3 or P>=M or any(c%3 for c in code) or any(
            code[(start+i)%n]!=c for i,c in enumerate(expected)):
        raise ValueError('Use (0,M,P,M,0,M,0), positive P<M multiples3, compatible outside')
    state = source
    prefix = [((start+1)%n,-1),((start+3)%n,-1),((start+2)%n,1)]
    changes = []
    for i,d in prefix:
        state,change = apply_move(state,i,d);changes.append(change)
    assert changes==[-3,-3,-1]
    assert [right_code(state)[(start+i)%n] for i in range(7)]==[0,0,0,P-2,M-1,M-3,M-1]
    result = four_core_word(state,(start+3)%n,start)
    word = prefix+result['path']
    assert check_path(source,word) and 3*len(word)-ell(source)==6
    return dict(source=source,source_code=code,path=word,changes=changes+result['changes'],
                moves=len(word),waste=6,start=start,local_maximum=M,local_lower=P,
                normalization_moves=3+result['normalization_moves'],
                scope='seven-cell compatible motif; arbitrary outside heights')
