"""A balanced dense maximum-row insertion above one arbitrary lower child star.

For code M on every other cell, one intervening compatible code P<M and otherwise
zeros, a uniform packet/front compiler sorts with waste six at all heights.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code
from lifted_bank_core import bank_core_word
from code_finish import right_code
from nr_check import apply_move,check_path,ell


def dense_single_star_word(w,anchor=0):
    source = tuple(w)
    n = len(source)
    if n<14 or n%2 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine source of the dense single-star form')
    code = right_code(source)
    anchor %= n
    M = code[anchor]
    P = code[(anchor+1)%n]
    if M<6 or M%3 or n//2<M+1:
        raise ValueError('Use M>=6 divisible3 and n=2r with r>=M+1')
    if P<3 or P%3 or P>=M:
        raise ValueError('The lower star height must be a positive multiple of three below M')
    expected = [M if i%2==0 else (P if i==1 else 0) for i in range(n)]
    if any(code[(anchor+i)%n]!=c for i,c in enumerate(expected)):
        raise ValueError('Use alternating max M, one lower P at offset1, and other zeros')
    d = [source[i]-i for i in range(n)]
    assert max(d)-min(d)==2*M+2<=n
    assert max(code[i]-d[i] for i in range(n))==M+2
    state = source
    word,changes = [],[]

    def perform(offset,direction,expected_change=-3):
        nonlocal state,code
        i = (anchor+offset)%n
        predicted,code_change = jump_code(code,i,direction)
        state,change = apply_move(state,i,direction)
        assert change==code_change==expected_change
        code = predicted
        word.append((i,direction));changes.append(change)

    for offset in range(0,n-3,2):
        perform(offset,-1)
    perform(1,1)
    perform(n-3,-1)
    perform(0,1)
    for offset in range(3,n-6,2):
        perform(offset,-1)
    front = n-5
    actual = [code[(anchor+front+i)%n] for i in range(8)]
    assert actual==[M-5,M-4,0,M-4,M-3,0,P-2,0]
    assert all(code[(anchor+i)%n]==(0 if i%2 else M-6) for i in range(3,n-5))
    if M==6:
        for offset,direction,change in ((front+4,-1,-1),(front+3,1,-1),(front+4,1,-3),
                                         (front+1,-1,-1),(front,-1,-3)):
            perform(offset,direction,change)
        assert state==tuple(range(n))
    elif P==M-3:
        perform(front+6,1,-1)
        for offset in (front+4,front+3,front+1,front):
            perform(offset,1)
        core = (anchor+front+3)%n
        R = M-8
        base = (R,R+1,0,R+1,R+2,R+3,R+1)
        assert all(code[(core+i)%n]==c for i,c in enumerate(base))
        packet = (anchor+front)%n
        assert all(code[(packet+i)%n]==0 for i in range(3))
        result = bank_core_word(state,core,packet,'bank14')
        word += result['path'];changes += result['changes']
        state = tuple(range(n))
    else:
        assert P<=M-6 and M>=9
        for offset in (front+4,front+3,front+1,front):
            perform(offset,1)
        perform(front+2,-1)
        expected = (0,0,0,P-3,M-9,M-8,M-7,M-6)
        assert all(code[(anchor+front+i)%n]==c for i,c in enumerate(expected))
        core = anchor
        assert [code[(core+i)%n] for i in range(6)]==[M-8,M-7,M-6,0,M-6,0]
        packet = (anchor+front)%n
        result = bank_core_word(state,core,packet,'bank9')
        word += result['path'];changes += result['changes']
        state = tuple(range(n))
    assert check_path(source,word) and state==tuple(range(n))
    assert 3*len(word)-ell(source)==6
    assert len(word)==(M*(n//2)+P)//3+2
    X = (n//2)**2
    D = (X+4)//3
    assert X-ell(source)>=4 and len(word)<=D
    return dict(source=source,source_code=right_code(source),path=word,changes=changes,
                moves=len(word),waste=6,maximum=M,lower_star=P,anchor=anchor,incoming_maximum=M+2,
                physical_upper=D,
                scope='all-height dense alternating max row above one arbitrary lower child star')
