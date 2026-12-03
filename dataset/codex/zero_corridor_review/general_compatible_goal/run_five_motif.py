"""The parent's all-height nine-cell run-five identity, literally checked."""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
THEORY = Path('/home/artgor/cayley/theory/diameter')
sys.path.insert(0,str(THEORY/'exact_upper_codex'))
sys.path.insert(0,str(THEORY/'band'))
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell


def run_five_word(w,start=0):
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    start %= n
    M = code[start]
    pattern = (M,M,M,M,M,0,0,M,0)
    if n<9 or M<3 or M%3 or any(c%3 for c in code) or any(code[(start+i)%n]!=c for i,c in enumerate(pattern)):
        raise ValueError('Use the nine-cell compatible run-five motif at positive height M divisible3')
    state = source
    word = [((start+i)%n,d) for i,d in ((2,-1),(5,1),(2,-1),(4,-1),(0,-1),(1,1),(1,1))]
    changes = []
    for i,d in word[:4]:
        state,change = apply_move(state,i,d);changes.append(change)
    assert changes==[-3,-1,-1,-3]
    assert [right_code(state)[(start+i)%n] for i in range(9)]==[M,M,1,0,0,M-3,M-3,M,M-3]
    for i,d in word[4:]:
        state,change = apply_move(state,i,d);changes.append(change)
    assert changes[4:]==[-3,-1,-3]
    code = right_code(state)
    assert all(c%3==0 for c in code) and all(code[(start+i)%n]==0 for i in range(3))
    tail = finish_right(state)
    assert tail is not None
    for i,d in tail:
        state,change = apply_move(state,i,d)
        assert change==-3
        changes.append(change)
    word += tail
    assert state==tuple(range(n)) and check_path(source,word)
    assert 3*len(word)-ell(source)==6
    return dict(source=source,source_code=right_code(source),path=word,changes=changes,
                moves=len(word),waste=6,start=start,local_height=M,
                scope='all-height nine-cell run-five motif; arbitrary compatible outside code')
