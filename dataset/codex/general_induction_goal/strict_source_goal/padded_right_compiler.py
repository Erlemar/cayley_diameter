"""A zero-waste right-child jump compiler with actual header padding.

This covers all 27 internal gap-residue profiles, when the preceding gap has
at most six required headers and their targets dominate the actors. It is a
conditional local word theorem, not general cyclic coverage.
"""
from pathlib import Path
from itertools import product
import json
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,'/home/artgor/cayley/theory/diameter/band')
sys.path.insert(0,'/home/artgor/cayley/theory/diameter/exact_upper_codex')
from nr_check import W,apply_move,ell
from code_finish import right_code
from probe_strict_sources import source


def right_step(w,markers,index=0):
    w=tuple(w);n=len(w);markers=tuple(markers);m=len(markers)
    def marker(j):
        q,k=divmod(j,m)
        return markers[k]+q*n
    points=[marker(index+j) for j in range(4)]
    a,b,c,d=points
    labels=[W(w,point) for point in points]
    if not all(labels[0]>value for value in labels[1:]):return None
    gaps=[b-a-1,c-b-1,d-c-1]
    residues=[gap%3 for gap in gaps]
    total=sum(residues)
    base=2 if total<=2 else 5 if total<=5 else 8
    pad=[base-sum(residues[:j+1]) for j in range(3)]
    assert pad[0]>=pad[1]>=pad[2]>=0 and pad[0]<=6
    if a-marker(index-1)-1<pad[0]:return None
    incoming=[code-(w[i]-i) for i,code in enumerate(right_code(w))]
    marker_cells={point%n for point in markers}
    support=range(a-pad[0],d+1)
    if any(incoming[i%n] for i in support if i%n not in marker_cells):return None
    if any(W(w,i)<=max(labels[1:]) for i in range(a-pad[0],a)):return None
    state=w;path=[]
    for j,old_point in enumerate(points[1:]):
        current=old_point
        destination=a+j-pad[j]
        assert (current-destination)%3==0
        while current>destination:
            state,change=apply_move(state,(current-3)%n,-1)
            assert change==-3
            path.append(((current-3)%n,-1))
            current-=3
    destinations=[a-pad[0],a+1-pad[1],a+2-pad[2],a+3]
    assert [W(state,point) for point in destinations]==labels[1:]+labels[:1]
    assert ell(w)-ell(state)==3*len(path)
    marker_targets={W(w,point)%n for point in markers}
    final_codes=right_code(state)
    for i,target in enumerate(state):
        # Every header is identified by its original target residue.
        if target%n not in marker_targets:
            assert final_codes[i]-(target-i)==0
    return dict(source=w,markers=markers,index=index,gaps=gaps,pad=pad,
                destinations=destinations,path=path,moves=len(path),
                length_drop=ell(w)-ell(state),final=state,
                header_crossings=3*gaps[0]+2*gaps[1]+gaps[2]+sum(pad),
                scope='right perfect child move with unwrapped padding, inventory and target dominance')


def main():
    checks=[]
    profiles=0
    for gap_residues in product(range(3),repeat=3):
        total=sum(gap_residues)
        base=2 if total<=2 else 5 if total<=5 else 8
        pad=[base-sum(gap_residues[:j+1]) for j in range(3)]
        profiles+=1
        for M in (6,9,12):
            m=M+2
            for height in range(3,M,3):
                u=[height]+list(range(height))+list(range(height+1,m))
                tau=tuple((value-M)%m for value in u)
                for carry in (0,3):
                    gaps=[0]*m
                    gaps[:3]=gap_residues
                    gaps[-1]=pad[0]+carry
                    gaps[-2]+=6
                    row=source(tau,tuple(gaps))
                    markers=[];point=0
                    for gap in gaps:
                        markers.append(point);point+=gap+1
                    result=right_step(row['source'],markers)
                    assert result is not None
                    assert result['length_drop']==3+result['header_crossings']
                    checks.append(result)
    assert profiles==27
    report=dict(complete=True,residue_profiles=profiles,words=len(checks),
                moves=sum(row['moves'] for row in checks),checks=checks,
                scope='all 27 gap profiles at several actual source heights; proof is all-size conditional')
    (HERE/'padded_right_compiler_checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2))


if __name__=='__main__':main()
