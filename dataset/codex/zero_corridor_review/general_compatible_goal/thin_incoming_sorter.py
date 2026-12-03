"""A complete waste-six sorter for minimum compatible sources with incoming<=4.

Initial positive heights are unrestricted. A perfect right normal form
has max code <=2*max incoming and reduces the remaining case analytically.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import jump_code
from binary_run_two_sorter import binary_run_two_word,positive_runs,match
from r1_pair_core import r1_pair_motif_word
from perfect_run_clipping import binary_run_word
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell


def incoming(code,w):
    return [c-w[i]+i for i,c in enumerate(code)]


def thin_incoming_word(w):
    source = tuple(w)
    n = len(source)
    if n<6 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation of period at least six')
    displacement = [source[i]-i for i in range(n)]
    if max(displacement)-min(displacement)>n:
        raise ValueError('The theorem uses a minimum source')
    code = right_code(source)
    a = max(incoming(code,source))
    if a>4 or any(c%3 for c in code):
        raise ValueError('Use compatible code with maximum incoming at most four')
    state = source
    word,changes = [],[]
    normal_maximum = None
    while any(code):
        tail = finish_right(state)
        if tail is not None:
            word += tail;changes += [-3]*len(tail)
            for i,d in tail:
                state,change = apply_move(state,i,d)
                assert change==-3
            case = 'perfect_packet'
            waste = 0
            break
        head = next((i for i,c in enumerate(code) if c>max(code[(i+j)%n] for j in (1,2,3))),None)
        if head is None:
            normal_maximum = max(code)
            assert normal_maximum<=2*max(incoming(code,state))<=8
            if normal_maximum==6:
                assert all(c in (0,6) for c in code)
                start = match(code,(0,6,0,0,6))
                assert start is not None
                result = r1_pair_motif_word(state,start)
                case = 'height_six_thin_pair'
            else:
                assert normal_maximum==3
                runs = positive_runs(code)
                long = next(((i,length) for i,length in runs if length==3),None)
                assert all(length<=3 for _,length in runs)
                if long is not None:
                    i,length = long
                    assert code[(i-2)%n]==0 or code[(i+length+1)%n]==0
                    result = binary_run_word(code,i,length)
                    case = 'height_three_perfect_run'
                else:
                    result = binary_run_two_word(state)
                    case = 'height_three_'+result['case']
            assert tuple(result['source'])==state
            word += result['path'];changes += result['changes']
            waste = result['waste']
            state = tuple(range(n))
            break
        code,code_change = jump_code(code,head,1)
        state,change = apply_move(state,head,1)
        assert change==code_change==-3
        assert right_code(state)==code and max(incoming(code,state))<=a
        word.append((head,1));changes.append(change)
    else:
        case,waste = 'identity',0
    assert state==tuple(range(n)) and check_path(source,word)
    assert 3*len(word)-ell(source)==waste<=6
    return dict(source=source,source_code=right_code(source),incoming_maximum=a,
                path=word,changes=changes,moves=len(word),waste=waste,
                case=case,normal_maximum=normal_maximum,
                scope='every minimum compatible source with maximum incoming <=4')
