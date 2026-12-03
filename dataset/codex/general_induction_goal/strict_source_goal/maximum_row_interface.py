"""Exact source factorization and the affine length cost of ordinal inflation.

This is a structural diagnostic for a joint compiler. It does not infer a
parent word from an arbitrary quotient word.
"""
from pathlib import Path
import json
import sys

sys.dont_write_bytecode=True
ROOT=Path('/home/artgor/cayley')
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'theory/diameter/band'))
sys.path.insert(0,str(ROOT/'theory/diameter/exact_upper_codex'))
sys.path.insert(0,str(ROOT/'diameter_codex_2026_11_20/zero_corridor_review/general_compatible_goal'))
from nr_check import W,ell,check_path,D_of
from code_finish import right_code,finish_right
from maximum_deletion import delete_maximum


def interface(w):
    w=tuple(w)
    n=len(w)
    displacement=[w[i]-i for i in range(n)]
    if max(displacement)-min(displacement)>=n:
        raise ValueError('Use a strictly bounded minimum source')
    row=delete_maximum(w)
    u=tuple(row['quotient'])
    remaining=tuple(row['remaining'])
    M=row['maximum'];m=len(u);p=n-m;r=m-M
    assert all(j-m+1<=value<=j-1 for j,value in enumerate(row['negative_quotient']))
    def alpha(j):
        q,k=divmod(j,m)
        return remaining[k]+q*n
    ordinal={point:j for j,point in enumerate(remaining)}
    binary=tuple(i+M if i not in ordinal else alpha(ordinal[i]-M)+M for i in range(n))
    inflated=tuple(i if i not in ordinal else alpha(u[ordinal[i]]) for i in range(n))
    assert all(W(binary,inflated[i])==w[i] for i in range(n))
    for state in (binary,inflated):
        assert sum(state)==n*(n-1)//2 and sorted(value%n for value in state)==list(range(n))
    gaps=[(remaining[(i+1)%m]-remaining[i]-1)%n for i in range(m)]
    d=[u[i]-i for i in range(m)]
    outgoing=max(d);incoming=-min(d)
    assert incoming<=r-1
    flux=[]
    for cut in range(m):
        forward=sum(W(u,k)>cut for k in range(cut-outgoing+1,cut+1))
        backward=sum(W(u,k)<=cut for k in range(cut+1,cut+incoming+1))
        assert forward==backward and 0<=forward<=r-1
        flux.append(forward)
    I=sum(g*k for g,k in zip(gaps,flux))
    child_length=ell(u)
    q=M*r-child_length
    assert q>=M and ell(w)+q==M*(n-M)
    assert ell(binary)==p*M and right_code(binary)==[0 if i in ordinal else M for i in range(n)]
    assert ell(inflated)==child_length+2*I
    return dict(n=n,m=m,p=p,M=M,r=r,source=w,source_code=right_code(w),
                quotient=u,quotient_code=right_code(u),remaining=remaining,gaps=gaps,
                flux=flux,extra_crossing_half=I,binary_factor=binary,
                inflated_child=inflated,E=ell(w),q=q,
                binary_length=ell(binary),child_length=child_length,
                inflated_length=ell(inflated),D=D_of(n),
                actual_parity_cap=D_of(n)-(D_of(n)-ell(w))%2,
                source_factorization='source = binary_factor composed with inflated_child')


def main():
    probes=[]
    for name in ('strict_binary_probe.json','strict_general_probe.json'):
        data=json.loads((HERE/name).read_text())
        for row in data['checks'][:10]:probes.append(tuple(row['source']))
    probes.append(tuple(i+(-11 if i%2==0 else 11) for i in range(24)))
    probes.append((-7,1,3,4,5,6,7,8,9))
    example=(3,10,11,12,13,14,15,16,17,18,0,1,2,19,4,5,6,7,8,9)
    row=interface(example)
    assert row['M']==9 and row['r']==2 and row['E']==90 and row['q']==9
    assert row['extra_crossing_half']==9 and row['inflated_length']==27
    assert row['binary_length']==81 and row['D']==34
    assert (row['inflated_length']+row['binary_length'])//3==36>row['actual_parity_cap']
    word=finish_right(example)
    assert len(word)==30 and check_path(example,word)
    row['actual_word']=word
    row['actual_moves']=30
    row['separate_factor_move_lower']=36
    probes.append(example)
    rows=[interface(w) for w in probes]
    (HERE/'maximum_row_interface_example.json').write_text(json.dumps(row,indent=2)+'\n')
    report=dict(complete=True,models=len(rows),checks=rows,
                scope='exact factorization and inflation lengths; no universal word compiler')
    (HERE/'maximum_row_interface_checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(models=len(rows),example_parent_length=row['E'],
                         example_ordinal_child_length=row['child_length'],
                         example_inflated_child_length=row['inflated_length'],
                         example_extra_crossings=2*row['extra_crossing_half'],
                         separate_factor_lower=row['separate_factor_move_lower'],
                         actual_fixed_distance=30,D=row['D'])))


if __name__=='__main__':main()
