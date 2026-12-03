"""The missing incoming-five R4/double-zero motif has a five-cell core.

Eight source cells suffice. The terminal active core is (1,1,1,H,1),
H>=4=1mod3, with a disjoint shared zero packet; it costs waste four.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell


def five_core_word(w,core,packet):
    source = tuple(w)
    n = len(source)
    if n<8 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation of period at least eight')
    core,packet = core%n,packet%n
    code = right_code(source)
    values = [code[(core+i)%n] for i in range(5)]
    H = values[3]
    if values!=( [1,1,1,H,1] ) or H<4 or H%3!=1:
        raise ValueError('Use the active five-cell core (1,1,1,H,1), H>=4=1mod3')
    protected = {(core+i)%n for i in range(5)}
    if protected.intersection((packet+i)%n for i in range(3)) or any(code[(packet+i)%n] for i in range(3)):
        raise ValueError('Use a disjoint shared zero3')
    if any(c%3 for i,c in enumerate(code) if i not in protected):
        raise ValueError('All codes outside the core must be compatible')
    state = source
    word,changes = [],[]

    def perform(i,d,expected):
        nonlocal state,code
        predicted,code_change = jump_code(code,i,d)
        state,change = apply_move(state,i%n,d)
        assert change==code_change==expected
        code = predicted
        word.append((i%n,d));changes.append(change)

    examined = 0
    while (packet-1)%n!=(core+4)%n:
        head = (packet-1)%n
        assert head not in protected and code[head]%3==0
        if code[head]:
            perform(head,1,-3)
        packet = head
        examined += 1
        assert examined<=n-5
    assert packet==(core+5)%n
    before = code[:]
    for i,d,change in ((core+1,-1,1),(core+4,1,-3),(core+1,1,-3),(core,-1,-3)):
        perform(i,d,change)
    expected = before[:]
    for i,value in enumerate((0,0,0,0,0,0,0,H-4)):
        expected[(core+i)%n] = value
    assert code==expected and right_code(state)==code
    normalization_moves = len(word)
    assert 3*len(word)+ell(state)-ell(source)==4
    tail = finish_right(state)
    assert tail is not None
    for i,d in tail:
        perform(i,d,-3)
    assert state==tuple(range(n)) and check_path(source,word)
    assert 3*len(word)-ell(source)==4
    return dict(source=source,source_code=right_code(source),path=word,changes=changes,
                moves=len(word),waste=4,normalization_moves=normalization_moves,
                core=core,examined=examined,
                scope='five-cell charged core and arbitrary compatible complement')


def incoming_five_run_four_word(w,start=0):
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    start %= n
    pattern = [0,3,3,3,3,0,0,3]
    if n<8 or any(c%3 for c in code) or any(code[(start+i)%n]!=c for i,c in enumerate(pattern)):
        raise ValueError('Use the eight-cell compatible R4/double-zero motif')
    state = source
    prefix = [((start+4)%n,1),((start+1)%n,-1),((start+2)%n,-1)]
    changes = []
    for i,d in prefix:
        state,change = apply_move(state,i,d)
        changes.append(change)
    assert changes==[-1,-3,-3]
    expected = code[:]
    for i,value in enumerate((0,0,0,1,1,1,4,1)):
        expected[(start+i)%n] = value
    assert right_code(state)==expected
    result = five_core_word(state,(start+3)%n,start)
    word = prefix+result['path']
    assert check_path(source,word) and 3*len(word)-ell(source)==6
    return dict(source=source,source_code=code,path=word,changes=changes+result['changes'],
                moves=len(word),waste=6,start=start,
                normalization_moves=3+result['normalization_moves'],
                scope='eight-cell R4 motif; arbitrary compatible outside codes')
