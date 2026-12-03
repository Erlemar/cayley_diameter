"""All normalized minimum {0,3,6} sources with incoming<=5 cost waste<=6.

Maximum-deletion stars and a cyclic run-count argument prove the selector
is input complete in this stated domain. General incoming5 still leaves
additional binary-height3 layouts outside this theorem.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import motif_word
from binary_run_two_sorter import binary_run_two_word,positive_runs,match
from r1_pair_core import r1_pair_motif_word
from r2_core_extension import r2_motif_word
from r2_first_core import ordered_intermediate_motif_word
from perfect_run_clipping import perfect_run_clipping,binary_run_word
from code_finish import right_code,finish_right
from nr_check import apply_move,check_path,ell


def normalized_m6_word(w):
    source = tuple(w)
    n = len(source)
    if n<6 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation')
    code = right_code(source)
    d = [source[i]-i for i in range(n)]
    if max(d)-min(d)>n or any(c not in (0,3,6) for c in code) or max(code)!=6:
        raise ValueError('Use a minimum source with compatible code {0,3,6}, maximum6')
    incoming = [code[i]-d[i] for i in range(n)]
    if max(incoming)>5 or any(code[i]>max(code[(i+j)%n] for j in (1,2,3)) for i in range(n)):
        raise ValueError('Use an incoming-five right-normal source')
    runs = positive_runs(code)
    assert all(length<=3 for _,length in runs)
    long = next(((i,length) for i,length in runs if length==3),None)
    if long is not None:
        i,length = long
        assert code[(i-2)%n]==0
        prefix = perfect_run_clipping(source,i,length)
        state = tuple(prefix['remainder'])
        remaining = right_code(state)
        tail = finish_right(state)
        if tail is not None:
            result = dict(source=state,path=tail,changes=[-3]*len(tail),waste=0)
            terminal = 'perfect_packet'
        else:
            leftover_runs = positive_runs(remaining)
            assert all(length<=3 for _,length in leftover_runs)
            leftover = next(((j,length) for j,length in leftover_runs if length==3),None)
            if leftover is not None:
                j,length = leftover
                assert remaining[(j-2)%n]==0
                result = binary_run_word(remaining,j,length)
                terminal = 'perfect_height_three_run'
            else:
                result = binary_run_two_word(state)
                terminal = 'height_three_'+result['case']
        word = prefix['path']+result['path']
        changes = prefix['changes']+result['changes']
        case = 'perfect_clip_then_'+terminal
        waste = result['waste']
    else:
        candidates = [
            ((0,6,0,0,6),'ordered_pair',r1_pair_motif_word),
            ((0,6,0,6,6,0),'last_r1_core',motif_word),
            ((0,6,0,3,6,0),'first_r2_core',ordered_intermediate_motif_word),
            ((6,0,0,6,6,0),'last_r2_core',r2_motif_word),
            ((6,0,0,6,3,0),'last_r2_core',r2_motif_word),
        ]
        for pattern,case,constructor in candidates:
            start = match(code,pattern)
            if start is not None:
                result = constructor(source,start)
                word,changes,waste = result['path'],result['changes'],result['waste']
                break
        else:
            raise AssertionError('The proved cyclic density grammar missed a permitted source')
    assert check_path(source,word)
    assert 3*len(word)-ell(source)==waste<=6
    return dict(source=source,source_code=code,incoming_maximum=max(incoming),
                path=word,changes=changes,moves=len(word),waste=waste,case=case,
                scope='all minimum right-normal {0,3,6} sources with incoming <=5')
