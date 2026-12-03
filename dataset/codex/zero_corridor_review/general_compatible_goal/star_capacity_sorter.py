"""All-height normalized compatible sources in the quotient-star capacity strip.

Hypotheses: incoming a<=floor((M+4)/2), maximum M divisible3,
minimum source, right-normal. A global density/cluster proof forces
one of the explicit waste-six motifs (M3 uses the checked thin base).
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BRANCH/'full_goal'/'binary_front'))
from protected_core import motif_word
from r1_pair_core import r1_pair_motif_word
from r2_core_extension import r2_motif_word
from r2_first_core import ordered_intermediate_motif_word
from thin_incoming_sorter import thin_incoming_word
from code_finish import right_code
from nr_check import check_path,ell


def star_capacity_word(w):
    source = tuple(w)
    n = len(source)
    if n<6 or sum(source)!=n*(n-1)//2 or sorted(x%n for x in source)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation of period at least six')
    code = right_code(source)
    d = [source[i]-i for i in range(n)]
    M,a = max(code),max(code[i]-d[i] for i in range(n))
    if max(d)-min(d)>n or any(c%3 for c in code) or a>(M+4)//2:
        raise ValueError('Use a minimum compatible source with incoming<=floor((M+4)/2)')
    if any(code[i]>max(code[(i+j)%n] for j in (1,2,3)) for i in range(n)):
        raise ValueError('The source must have no perfect right jump')
    if M==0:
        return dict(source=source,source_code=code,path=[],changes=[],moves=0,waste=0,case='identity')
    if M==3:
        result = thin_incoming_word(source)
        return dict(result,case='height_three_base',
                    scope='all-height normalized quotient-star capacity strip')
    assert M>=6
    for i in range(n):
        q = [code[(i+j)%n] for j in range(6)]
        if q[:5]==[0,M,0,0,M]:
            result = r1_pair_motif_word(source,i)
            case = 'ordered_pair'
        elif q==[0,M,0,M,M,0]:
            result = motif_word(source,i)
            case = 'last_r1_core'
        elif q[0]==q[2]==q[5]==0 and q[1]==q[4]==M and 0<q[3]<M:
            result = ordered_intermediate_motif_word(source,i)
            case = 'first_r2_core'
        elif q[0]==q[3]==M and q[1]==q[2]==q[5]==0 and 0<q[4]<=M:
            result = r2_motif_word(source,i)
            case = 'last_r2_core'
        else:
            continue
        assert tuple(result['source'])==source and check_path(source,result['path'])
        assert 3*len(result['path'])-ell(source)==result['waste']==6
        return dict(result,case=case,maximum=M,incoming_maximum=a,
                    scope='all-height normalized quotient-star capacity strip; not universal compatible coverage')
    raise AssertionError('The all-input star-density proof missed a source in its stated capacity strip')
