"""A first-position residue-two core with ordered compatible headers.

This complements the parent's last-position core and the relaxed-middle
compiler. A terminal perfect conversion hands its shared packet to an
ordered residue-one pair without adding waste.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code
from r1_pair_core import r1_pair_word
from code_finish import right_code
from nr_check import apply_move,check_path,ell,g_of


def r2_first_operation(code,start):
    n = len(code)
    if n<6:
        raise ValueError('Six distinct cyclic cells are required')
    start %= n
    R,U,V = (code[(start+i)%n] for i in range(3))
    if R<2 or R%3!=2 or min(U,V)<=0 or U%3 or V%3 or U<V+3 or V<R+1:
        raise ValueError('Use R=2mod3, U,V positive divisible3, U>=V+3,V>=R+1')
    if any(code[(start+i)%n] for i in (3,4,5)):
        raise ValueError('Put zero3 immediately after the core')
    if R>2:
        prefix = [(start+i,-1) for i in range(3)]
        values = (0,0,0,R-3,U-3,V-3)
        next_core,pair,kind = (start+3)%n,None,'shift_first_r2'
    else:
        prefix = [(start,-1),(start+1,-1)]
        values = (0,0,0,U-2,V-2,0)
        next_core,pair,kind = None,(start+3)%n,'convert_to_ordered_pair'
    expected = list(code)
    for i,value in enumerate(values):
        expected[(start+i)%n] = value
    predicted = list(code)
    changes = []
    for i,d in prefix:
        predicted,change = jump_code(predicted,i,d)
        changes.append(change)
    assert predicted==expected and all(change==-3 for change in changes)
    return dict(prefix=[(i%n,d) for i,d in prefix],changes=changes,
                expected_code=expected,next_core=next_core,pair=pair,
                packet=start,waste=0,kind=kind)


def r2_first_word(w,core,packet):
    source = tuple(w)
    n = len(source)
    if n<6 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation of period at least six')
    initial_core = core%n
    core,packet = initial_core,packet%n
    code = right_code(source)
    protected = {(core+i)%n for i in range(3)}
    if protected.intersection((packet+i)%n for i in range(3)) or any(
            code[(packet+i)%n] for i in range(3)):
        raise ValueError('Use a disjoint zero packet')
    R,U,V = (code[(core+i)%n] for i in range(3))
    if R<2 or R%3!=2 or min(U,V)<=0 or U%3 or V%3 or U<V+3 or V<R+1:
        raise ValueError('Use the ordered first-r2 core hypotheses')
    if any(c%3 for i,c in enumerate(code) if i not in protected):
        raise ValueError('All codes outside the core must be compatible')
    state = source
    word,changes,events = [],[],[]

    def perform(i,d):
        nonlocal state,code
        predicted,code_change = jump_code(code,i,d)
        state,change = apply_move(state,i%n,d)
        assert change==code_change==-3
        code = predicted
        word.append((i%n,d));changes.append(change)

    while True:
        protected = {(core+i)%n for i in range(3)}
        examined = 0
        while (packet-1)%n!=(core+2)%n:
            head = (packet-1)%n
            assert head not in protected and code[head]%3==0
            if code[head]:
                perform(head,1)
            packet = head
            examined += 1
            assert examined<=n-3
        operation = r2_first_operation(code,core)
        for i,d in operation['prefix']:
            perform(i,d)
        assert code==operation['expected_code'] and right_code(state)==code
        events.append(dict(kind=operation['kind'],core=core,examined=examined,
                           word_offset=len(word)-len(operation['prefix'])))
        packet = operation['packet']
        if operation['pair'] is not None:
            pair = operation['pair']
            break
        core = operation['next_core']
    assert 3*len(word)+ell(state)-ell(source)==0
    conversion_moves = len(word)
    result = r1_pair_word(state,pair,packet)
    word += result['path'];changes += result['changes']
    assert check_path(source,word)
    assert 3*len(word)-ell(source)==4
    assert len(word)==g_of(ell(source))
    return dict(source=source,source_code=right_code(source),core_start=initial_core,
                path=word,changes=changes,moves=len(word),waste=4,
                events=events,pair_events=result['events'],conversion_moves=conversion_moves,
                normalization_moves=conversion_moves+result['normalization_moves'],
                scope='first-position r2 core with ordered headers and a shared packet')


def ordered_intermediate_motif_word(w,start):
    """Compatible (0,A,0,B,C,0), B<A<=C, total waste six."""
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    if n<6 or any(c%3 for c in code):
        raise ValueError('Use an all-compatible source of period at least six')
    start %= n
    z1,A,z2,B,C,z3 = (code[(start+i)%n] for i in range(6))
    if z1 or z2 or z3 or min(A,B,C)<=0 or not B<A<=C:
        raise ValueError('Use the stated motif with B<A<=C')
    state = source
    prefix = [((start+1)%n,1),((start+2)%n,-1)]
    changes = []
    for i,d in prefix:
        state,change = apply_move(state,i,d)
        changes.append(change)
    assert changes==[-1,-3]
    expected = code[:]
    for i,value in enumerate((0,0,0,B-1,C,A-3)):
        expected[(start+i)%n] = value
    assert right_code(state)==expected
    result = r2_first_word(state,(start+3)%n,start)
    word = prefix+result['path']
    assert check_path(source,word) and 3*len(word)-ell(source)==6
    return dict(source=source,source_code=code,start=start,path=word,
                changes=changes+result['changes'],moves=len(word),waste=6,
                events=result['events'],pair_events=result['pair_events'],
                normalization_moves=2+result['normalization_moves'],
                scope='all-height ordered intermediate motif; no universal source coverage')
