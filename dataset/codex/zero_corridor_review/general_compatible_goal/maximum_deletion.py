"""Delete maximum-code fixed points after a common target translation.

This is a structural source reduction. It does not claim a waste-preserving
lift of a sorting word from the quotient.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path('/home/artgor/cayley/theory/diameter')
sys.path.insert(0,str(ROOT/'exact_upper_codex'))
sys.path.insert(0,str(ROOT/'band'))
from code_finish import right_code


def delete_maximum(w):
    w = tuple(w)
    n = len(w)
    if not n or sum(w)!=n*(n-1)//2 or sorted(x%n for x in w)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation')
    displacement = [w[i]-i for i in range(n)]
    if max(displacement)-min(displacement)>n:
        raise ValueError('The source must have minimum displacement range at most n')
    code = right_code(w)
    M = max(code)
    if M==0:
        raise ValueError('The identity has no positive maximum-code layer')
    assert max(displacement)==M
    deleted = [i for i,c in enumerate(code) if c==M]
    remaining = [i for i,c in enumerate(code) if c<M]
    m = len(remaining)
    assert m and all(w[i]-M==i for i in deleted)
    rank = {i:j for j,i in enumerate(remaining)}
    f = []
    for j,i in enumerate(remaining):
        target = w[i]-M
        q,r = divmod(target,n)
        assert r in rank
        value = q*m+rank[r]
        assert j-m<=value<=j-1
        f.append(value)
    assert sum(f[j]-j for j in range(m))==-M*m
    u = tuple(x+M for x in f)
    assert sum(u)==m*(m-1)//2 and sorted(x%m for x in u)==list(range(m))
    quotient_code = right_code(u)
    assert quotient_code==[code[i] for i in remaining]
    span = max(u[j]-j for j in range(m))-min(u[j]-j for j in range(m))
    assert span<=m-1
    assert max(quotient_code)<M
    assert sum(code)-sum(quotient_code)==len(deleted)*M
    if all(c%3==0 for c in code):
        assert all(c%3==0 for c in quotient_code)
        assert max(quotient_code)<=M-3
    return dict(n=n,period=m,source=w,source_code=code,maximum=M,
                deleted=deleted,remaining=remaining,negative_quotient=f,
                quotient=u,quotient_code=quotient_code,quotient_span=span,
                removed_length=len(deleted)*M,
                sorting_word_lift_not_established=True)
