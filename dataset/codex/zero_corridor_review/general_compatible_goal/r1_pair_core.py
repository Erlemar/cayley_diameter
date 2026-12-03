"""An ordered residue-one pair with a shared zero packet costs waste four.

The source motif (0,A,0,0,B), 0<A<=B divisible3, seeds that pair at
waste two and therefore has a complete fixed-lift word of waste six.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell,g_of


def r1_pair_operation(code,start):
    """A perfect shift or waste-four closure with zero3 after (U,V)."""
    n = len(code)
    if n<5:
        raise ValueError('Five distinct cyclic cells are required')
    start %= n
    U,V = (code[(start+i)%n] for i in range(2))
    if min(U,V)<1 or U%3!=1 or V%3!=1 or U<V+3:
        raise ValueError('Use U,V=1 mod3, V>=1 and U>=V+3')
    if any(code[(start+i)%n] for i in (2,3,4)):
        raise ValueError('Put the zero packet immediately after the pair')
    if V>1:
        kind = 'shift_pair'
        prefix = [(start+1,1),(start,1)]
        values = (0,0,0,U-3,V-3)
        waste,next_core = 0,(start+3)%n
    else:
        kind = 'close_pair'
        prefix = [(start+1,1),(start,1),(start+1,-1)]
        values = (0,0,0,0,U-4)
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
    assert changes==([-3,-3] if V>1 else [1,-3,-3])
    assert 3*len(prefix)+sum(changes)==waste
    return dict(kind=kind,prefix=[(i%n,d) for i,d in prefix],changes=changes,
                expected_code=expected,next_core=next_core,packet=start,waste=waste)


def r1_pair_word(w,core,packet):
    """Sort one ordered pair, all other codes compatible, using waste four."""
    source = tuple(w)
    n = len(source)
    if n<5 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation of period at least five')
    initial_core = core%n
    core,packet = initial_core,packet%n
    code = right_code(source)
    protected = {(core+i)%n for i in range(2)}
    if protected.intersection((packet+i)%n for i in range(3)) or any(
            code[(packet+i)%n] for i in range(3)):
        raise ValueError('Use a disjoint zero packet')
    U,V = (code[(core+i)%n] for i in range(2))
    if min(U,V)<1 or U%3!=1 or V%3!=1 or U<V+3:
        raise ValueError('Use the ordered residue-one pair hypotheses')
    if any(c%3 for i,c in enumerate(code) if i not in protected):
        raise ValueError('All codes outside the pair must be compatible')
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
        protected = {(core+i)%n for i in range(2)}
        examined = 0
        while (packet-1)%n != (core+1)%n:
            head = (packet-1)%n
            assert head not in protected and code[head]%3==0
            if code[head]:
                perform(head,1,-3)
            packet = head
            examined += 1
            assert examined<=n-2
        assert packet==(core+2)%n
        operation = r1_pair_operation(code,core)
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
    return dict(source=source,source_code=right_code(source),core_start=initial_core,
                final_core=core,path=word,changes=changes,moves=len(word),waste=4,
                normalization_moves=normalization_moves,events=events,
                scope='one ordered r1 pair; physical use requires its actual length budget')


def r1_pair_motif_word(w,start):
    """Compatible motif (0,A,0,0,B), 0<A<=B divisible3, waste six."""
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    if n<5 or any(c%3 for c in code):
        raise ValueError('Use an all-compatible source of period at least five')
    start %= n
    z1,A,z2,z3,B = (code[(start+i)%n] for i in range(5))
    if z1 or z2 or z3 or A<=0 or B<A:
        raise ValueError('Use the stated motif with 0<A<=B')
    state,change = apply_move(source,(start+1)%n,1)
    assert change==-1
    expected = code[:]
    for i,value in enumerate((0,0,0,B+1,A-2)):
        expected[(start+i)%n] = value
    assert right_code(state)==expected
    result = r1_pair_word(state,(start+3)%n,start)
    word = [((start+1)%n,1)]+result['path']
    assert check_path(source,word)
    assert 3*len(word)-ell(source)==6
    return dict(source=source,source_code=code,start=start,path=word,
                changes=[change]+result['changes'],moves=len(word),waste=6,
                events=result['events'],normalization_moves=1+result['normalization_moves'],
                scope='all-height compatible motif; not arbitrary compatible-source coverage')


def inverse_affine(w):
    """The literal periodic affine inverse, with the same period and degree."""
    n = len(w)
    out = [0]*n
    for i,target in enumerate(w):
        q,j = divmod(target,n)
        out[j] = i-q*n
    return tuple(out)


def constant_330_word(w):
    """All-height (0,M,M)^z via its inverse (2M,0,0)^z, waste six."""
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    if n<6 or n%3 or code[0] or code[1]<=0 or code[1]%3:
        raise ValueError('Use code (0,M,M)^z, M>0 divisible3, z>=2')
    M = code[1]
    if code!=[0,M,M]*(n//3):
        raise ValueError('Use exactly the stated periodic code pattern')
    inverse = inverse_affine(source)
    assert right_code(inverse)==[2*M,0,0]*(n//3)
    result = r1_pair_motif_word(inverse,2)
    word = [(i,-d) for i,d in reversed(result['path'])]
    assert check_path(source,word)
    assert 3*len(word)-ell(source)==6
    state = source
    changes = []
    for i,d in word:
        state,change = apply_move(state,i,d)
        changes.append(change)
    assert state==tuple(range(n))
    return dict(source=source,source_code=code,path=word,changes=changes,
                moves=len(word),waste=6,
                scope='constant 330 arrangement via inverse pair core; not general binary coverage')
