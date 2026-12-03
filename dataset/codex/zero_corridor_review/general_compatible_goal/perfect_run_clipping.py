"""A zero-cost general clipping step from a run/packet criterion on support.

A positive run of length divisible3, adjacent to a double zero, makes
the binary height-three clipping factor perfectly sortable.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code
from clipping_factor import clipping_factor,substitute_factor_word,lift_from_code
from code_finish import right_code
from nr_check import apply_move,check_path,ell


def binary_run_word(code,start,length):
    """Perfectly sort a binary source with a 3k run next to zero2."""
    code = list(code)
    n = len(code)
    start %= n
    if n<6 or length<3 or length%3 or length+3>n or any(c not in (0,3) for c in code):
        raise ValueError('Use a binary 0/3 code and 3k run with three outside cells')
    if any(code[(start+i)%n]!=3 for i in range(length)) or code[(start-1)%n] or code[(start+length)%n]:
        raise ValueError('Use an actual maximal positive run')
    before = code[(start-2)%n]==0
    after = code[(start+length+1)%n]==0
    if not before and not after:
        raise ValueError('One neighboring zero run must have length at least two')
    source = lift_from_code(code)
    state = source
    word,changes = [],[]

    def perform(i,d):
        nonlocal state,code
        next_code,code_change = jump_code(code,i,d)
        state,change = apply_move(state,i%n,d)
        assert change==code_change==-3
        code = next_code
        word.append((i%n,d));changes.append(change)

    def hole_pass(core):
        assert code[(core+length)%n]==0
        for offset in range(length-3,-1,-3):
            perform(core+offset,-1)

    if before:
        hole_pass(start)
        core,packet,missing = (start+1)%n,(start-2)%n,2
        side = 'double_zero_before'
        residue = 2
    else:
        hole_pass(start)
        hole_pass(start+1)
        core,packet,missing = (start+2)%n,(start-1)%n,1
        side = 'double_zero_after'
        residue = 1
    assert all(code[(core+i)%n]==residue for i in range(length))
    assert all(code[(packet+i)%n]==0 for i in range(3))
    protected = {(core+i)%n for i in range(length)}
    sweep_moves = examined = 0
    while (packet-1)%n != (core+length-1)%n:
        head = (packet-1)%n
        assert head not in protected and code[head] in (0,3)
        if code[head]:
            perform(head,1)
            sweep_moves += 1
        packet = head
        examined += 1
        assert examined<=n-length
    assert packet==(core+length)%n
    for _ in range(missing):
        hole_pass(core)
        core = (core+1)%n
    assert right_code(state)==code==[0]*n
    assert state==tuple(range(n)) and check_path(source,word)
    assert len(word)==ell(source)//3==sum(c==3 for c in right_code(source))
    return dict(source=source,source_code=right_code(source),path=word,changes=changes,
                moves=len(word),waste=0,start=start,length=length,side=side,
                sweep_moves=sweep_moves,
                scope='perfect binary factor under the 3k-run/double-zero criterion')


def perfect_run_clipping(w,start,length):
    """Perfectly remove one height-three factor from arbitrary compatible w."""
    factor = clipping_factor(w,3)
    if any(c%3 for c in factor['source_code']):
        raise ValueError('The original source must be compatible')
    binary = binary_run_word(factor['factor_code'],start,length)
    result = substitute_factor_word(w,3,binary['path'])
    assert all(change==-3 for change in result['changes'])
    assert result['prefix_waste']==0
    assert max(result['remainder_code'])==max(0,max(result['source_code'])-3)
    return dict(result,run_start=start%len(w),run_length=length,run_side=binary['side'],
                scope='perfect general compatible clipping under a support-run criterion')
