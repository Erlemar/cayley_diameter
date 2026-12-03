"""Protected residue-two cores with one dominating header and arbitrary middle.

The local operation can be merged into the parent's multi-core schedule.
The complete single-core and motif callers check actual affine words.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell,g_of


def r2_core_operation(code,start):
    """One local core step, given a zero packet immediately after the core."""
    n = len(code)
    if n<6:
        raise ValueError('Six distinct cyclic cells are required')
    start %= n
    B,H,R = [code[(start+i)%n] for i in range(3)]
    if B<3 or B%3 or H<0 or H%3 or R<2 or R%3!=2 or B<R+1:
        raise ValueError('Use B>=R+1 divisible3, arbitrary H>=0 divisible3, R=2 mod3')
    if any(code[(start+i)%n] for i in (3,4,5)):
        raise ValueError('Put the zero packet immediately after the core')
    if R>2 and H:
        kind = 'shift_positive_middle'
        prefix = [(start+i,-1) for i in range(3)]
        values = (0,0,0,B-3,H-3,R-3)
        waste,next_core = 0,(start+3)%n
    elif R>2:
        kind = 'shift_zero_middle'
        prefix = [(start+2,1),(start,1)]
        values = (0,0,0,B-3,0,R-3)
        waste,next_core = 0,(start+3)%n
    elif H:
        kind = 'close_positive_middle'
        prefix = [(start,1),(start+1,-1),(start,-1),(start+1,1)]
        values = (0,0,0,B-3,H-3,0)
        waste,next_core = 4,None
    else:
        kind = 'close_zero_middle'
        prefix = [(start,-1),(start+1,-1),(start,-1)]
        values = (0,0,0,B-3,0,0)
        waste,next_core = 4,None
    predicted = list(code)
    changes = []
    for i,d in prefix:
        predicted,change = jump_code(predicted,i,d)
        changes.append(change)
    expected = list(code)
    for i,value in enumerate(values):
        expected[(start+i)%n] = value
    assert predicted==expected
    assert 3*len(prefix)+sum(changes)==waste
    if next_core is not None:
        assert all(change==-3 for change in changes)
    return dict(kind=kind,prefix=[(i%n,d) for i,d in prefix],changes=changes,
                expected_code=expected,next_core=next_core,packet=start,waste=waste)


def r2_core_word(w,core,packet):
    source = tuple(w)
    n = len(source)
    if n<6 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation of period at least six')
    core,packet = core%n,packet%n
    code = right_code(source)
    protected = {(core+i)%n for i in range(3)}
    if protected.intersection((packet+i)%n for i in range(3)) or any(
            code[(packet+i)%n] for i in range(3)):
        raise ValueError('Use a disjoint zero packet')
    B,H,R = [code[(core+i)%n] for i in range(3)]
    if B<3 or B%3 or H<0 or H%3 or R<2 or R%3!=2 or B<R+1:
        raise ValueError('Use the extended residue-two core hypotheses')
    if any(c%3 for i,c in enumerate(code) if i not in protected):
        raise ValueError('All codes outside this core must be compatible')
    state = source
    word,changes,events = [],[],[]
    def perform(i,d,expected=None):
        nonlocal state,code
        next_code,code_change = jump_code(code,i,d)
        state,change = apply_move(state,i%n,d)
        assert change==code_change
        if expected is not None:
            assert change==expected
        code = next_code
        word.append((i%n,d));changes.append(change)
    while True:
        protected = {(core+i)%n for i in range(3)}
        examined = 0
        while (packet-1)%n != (core+2)%n:
            head = (packet-1)%n
            assert head not in protected and code[head]%3==0
            if code[head]:
                perform(head,1,-3)
            packet = head
            examined += 1
            assert examined<=n-3
        assert packet==(core+3)%n
        operation = r2_core_operation(code,core)
        for (i,d),expected in zip(operation['prefix'],operation['changes']):
            perform(i,d,expected)
        assert code==operation['expected_code'] and right_code(state)==code
        events.append(dict(kind=operation['kind'],core=core,examined=examined,
                           word_offset=len(word)-len(operation['prefix'])))
        packet = operation['packet']
        if operation['next_core'] is None:
            break
        core = operation['next_core']
    normalization_moves = len(word)
    assert all(c%3==0 for c in code)
    assert 3*normalization_moves+ell(state)-ell(source)==4
    tail = finish_right(state)
    assert tail is not None
    word += tail
    for i,d in tail:
        state,change = apply_move(state,i,d)
        assert change==-3
        changes.append(change)
    assert state==tuple(range(n)) and check_path(source,word)
    assert 3*len(word)-ell(source)==4
    assert len(word)==g_of(ell(source))
    return dict(source=source,source_code=right_code(source),core_start=core,
                path=word,changes=changes,moves=len(word),waste=4,
                normalization_moves=normalization_moves,events=events,
                scope='one extended r2 core; physical use requires its actual length budget')


def r2_motif_word(w,start):
    """Compatible source motif (A,0,0,B,C,0), B>=max(A,C), total waste six."""
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    if n<6 or any(c%3 for c in code):
        raise ValueError('Use an all-compatible source of period at least six')
    start %= n
    A,z1,z2,B,C,z3 = [code[(start+i)%n] for i in range(6)]
    if z1 or z2 or z3 or min(A,B,C)<=0 or B<max(A,C):
        raise ValueError('Use the stated motif with B>=A,C')
    state = source
    prefix = [(start,1),((start+2)%n,-1)]
    prefix_changes = []
    for i,d in prefix:
        state,change = apply_move(state,i,d)
        prefix_changes.append(change)
    assert prefix_changes==[-1,-3]
    expected = code[:]
    for i,value in enumerate((0,0,0,B,A-3,C-1)):
        expected[(start+i)%n] = value
    assert right_code(state)==expected
    result = r2_core_word(state,(start+3)%n,start)
    word = prefix+result['path']
    assert check_path(source,word)
    assert 3*len(word)-ell(source)==6
    return dict(source=source,source_code=code,start=start,path=word,
                changes=prefix_changes+result['changes'],moves=len(word),waste=6,
                events=result['events'],normalization_moves=2+result['normalization_moves'],
                scope='all-height compatible motif; not arbitrary compatible-source coverage')
