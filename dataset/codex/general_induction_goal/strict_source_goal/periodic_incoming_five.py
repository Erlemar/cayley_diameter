"""A nine-cell compatible seed and a perfect eight-cell streaming macro.

The seed gives waste six for arbitrary compatible codes outside its motif.
Its periodic P=(0,3,3,3,0,3,0,3)^k caller has 5k+2 moves for every k>=2.
These are proved conditional sources, not arbitrary-input diameter closure.
"""
from pathlib import Path
import sys

sys.dont_write_bytecode=True
ROOT=Path('/home/artgor/cayley')
sys.path.insert(0,str(ROOT/'theory/diameter/band'))
sys.path.insert(0,str(ROOT/'theory/diameter/exact_upper_codex'))
sys.path.insert(0,str(ROOT/'diameter_codex_2026_11_20/full_goal/binary_front'))
from nr_check import W,apply_move,check_path,ell
from code_finish import right_code
from protected_core import jump_code

MOTIF=(0,3,3,3,0,3,0,3,0)


def validate(w):
    w=tuple(w);n=len(w)
    if sum(w)!=n*(n-1)//2 or sorted(value%n for value in w)!=list(range(n)):
        raise ValueError('Use an actual degree-zero affine permutation')
    return w


def incoming_five_motif_word(w,start=0):
    """Sort a compatible actual source containing MOTIF; outside heights are free."""
    source=validate(w);n=len(source);start%=n
    if n<9:raise ValueError('The motif uses nine distinct cells')
    code=right_code(source)
    if any(value%3 for value in code):raise ValueError('All source codes must be compatible')
    if tuple(code[(start+i)%n] for i in range(9))!=MOTIF:
        raise ValueError('Use the exact nine-cell motif')
    state=source;word=[];changes=[]

    def perform(i,d,expected):
        nonlocal state,code
        updated,code_change=jump_code(code,i,d)
        state,change=apply_move(state,i%n,d)
        assert change==code_change==expected
        code=updated;word.append((i%n,d));changes.append(change)

    # One bootstrap; its sole non-inverted pass costs waste two.
    perform(start+1,-1,-3)
    perform(start+5,1,-1)
    perform(start+2,-1,-3)
    assert tuple(code[(start+i)%n] for i in range(9))==(0,0,0,1,1,1,4,0,1)
    assert right_code(state)==code
    core={(start+i)%n for i in range(3,9)}
    packet=start;examined=0;sweep_jumps=0
    while (packet-1)%n not in core:
        predecessor=(packet-1)%n
        assert code[predecessor]%3==0
        if code[predecessor]:
            perform(predecessor,1,-3);sweep_jumps+=1
        packet=predecessor;examined+=1
        assert examined<=n-6
        assert all(code[(packet+i)%n]==0 for i in range(3))
    assert (packet-1)%n==(start+8)%n
    assert packet==(start+9)%n
    assert tuple(code[(start+i)%n] for i in range(3,9))==(1,1,1,4,0,1)
    closure_offset=len(word)
    perform(start+5,-1,1)
    perform(start+7,1,-3)
    perform(start+5,1,-3)
    perform(start+3,-1,-3)
    assert all(code[(start+i)%n]==0 for i in range(3,11))
    assert all(value%3==0 for value in code)
    assert right_code(state)==code
    packet=(start+3)%n
    remaining=sum(code)
    while remaining:
        predecessor=(packet-1)%n
        if code[predecessor]:
            perform(predecessor,1,-3);remaining-=3
        packet=predecessor
    assert state==tuple(range(n)) and check_path(source,word)
    assert 3*len(word)-ell(source)==6
    return dict(source=source,source_code=right_code(source),start=start,n=n,
                path=word,changes=changes,moves=len(word),waste=6,
                sweep_jumps=sweep_jumps,sweep_cells=examined,
                closure_offset=closure_offset,
                scope='compatible nine-cell motif, arbitrary compatible outside heights')


def perfect_eight_tile(w,start=0):
    """Clear the seven active tile cells using the zero packet after them.

    Cell start is untouched. The period must keep the eleven displayed
    cells distinct. The leading cell may be the bootstrap unit carrier.
    """
    source=validate(w);n=len(source);start%=n
    if n<11:raise ValueError('The tile and following packet need eleven distinct cells')
    code=right_code(source)
    expected=(3,3,3,0,3,0,3,0,0,0)
    if tuple(code[(start+i)%n] for i in range(1,11))!=expected:
        raise ValueError('Use P tile cells1..7 and an actual following zero packet')
    state=source;word=[]
    for offset in (7,5,3,2,1):
        state,change=apply_move(state,(start+offset)%n,1)
        assert change==-3
        word.append(((start+offset)%n,1))
    final_code=right_code(state)
    assert all(final_code[(start+i)%n]==0 for i in range(1,11))
    assert final_code[start]==code[start]
    assert all(final_code[i]==code[i] for i in range(n)
               if i not in {(start+j)%n for j in range(1,11)})
    return dict(source=source,source_code=code,start=start,path=word,changes=[-3]*5,
                final=state,moves=5,waste=0,
                scope='perfect eight-cell tile stream with a following three-zero packet')


def incoming_five_periodic_word(k):
    """The exact all-k fixed-lift word for P^k, k>=2."""
    if not isinstance(k,int) or k<2:raise ValueError('Use k>=2')
    n=8*k
    source=tuple(i+(-5 if i%8 in (0,4,6) else 3) for i in range(n))
    result=incoming_five_motif_word(source,0)
    expected=[(1,-1),(5,1),(2,-1)]
    for block in range(k-1,0,-1):
        expected.extend((8*block+offset,1) for offset in (7,5,3,2,1))
    expected.extend(((5,-1),(7,1),(5,1),(3,-1)))
    assert result['path']==expected and result['moves']==5*k+2
    assert result['source_code']==list(MOTIF[:8])*k and ell(source)==15*k
    assert max(source[i]-i for i in range(n))-min(source[i]-i for i in range(n))==8<n
    return dict(result,k=k,E=15*k,minimum_source=True,
                scope='all k>=2 periodic incoming-five sources P^k; waste six paid once')

