"""A controlled alternating maximum insertion over any incoming-one child.

This includes arbitrary numbers and heights of quotient stars. It uses
the actual parent source and one seven-cell seed, rather than lifting a
closed sorting word of its quotient.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parents[2]
from maximum_deletion import delete_maximum
from binary_run_two_sorter import alternating_word
from four_carrier_core import four_motif_word
from code_finish import right_code
from nr_check import check_path,ell


def alternating_maximum_word(w,anchor=None):
    source = tuple(w)
    n = len(source)
    code = right_code(source)
    M = max(code)
    if n<6 or n%2 or M<3 or M%3 or any(c%3 for c in code):
        raise ValueError('Use a minimum compatible source whose max cells alternate with nonmax cells')
    anchor = code.index(M) if anchor is None else anchor%n
    if any(code[(anchor+i)%n]!=(M if i%2==0 else code[(anchor+i)%n]) for i in range(n)) or any(
            code[(anchor+i)%n]>=M for i in range(1,n,2)):
        raise ValueError('Exactly every second cell must have code M')
    row = delete_maximum(source)
    child = tuple(row['quotient'])
    child_code = row['quotient_code']
    incoming_child = [c-child[i]+i for i,c in enumerate(child_code)]
    if max(incoming_child)>1:
        raise ValueError('The maximum-deletion quotient must have incoming capacity at most one')
    identity = max(child_code)==0
    if identity:
        result = alternating_word(source,(anchor-1)%n)
        a = M
    else:
        j = next(i for i,c in enumerate(child_code) if c)
        cell = row['remaining'][j]
        assert child_code[(j-1)%len(child)]==0 and all(child_code[(j+i)%len(child)]==0 for i in (1,2,3))
        result = four_motif_word(source,(cell-2)%n)
        a = M+2
        assert n//2>=M+1
    assert check_path(source,result['path']) and 3*len(result['path'])-ell(source)==6
    d = [source[i]-i for i in range(n)]
    assert max(code[i]-d[i] for i in range(n))==a and max(d)-min(d)==M+a<=n
    X = (n//2)**2
    D = (X+4)//3
    word_fits_D = len(result['path'])<=D
    if not identity or n//2>M:
        assert word_fits_D
    else:
        assert n//2==M and len(result['path'])==M*M//3+2
    return dict(result,quotient=child,quotient_code=child_code,quotient_incoming=max(incoming_child),
                identity_child=identity,maximum=M,incoming_maximum=a,
                physical_upper=D,word_fits_physical_upper=word_fits_D,
                rotation_uses_another_minimum_lift=identity and n//2==M,
                scope='alternating maximum insertion over arbitrary incoming-one compatible quotient')
