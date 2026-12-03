"""Lift every reduced child adjacent word with only parent inversions.

The maximum headers may move. This avoids the inflation cost 2I. It is an
exact K=2 compiler and a source for the remaining K=4 packetization problem.
"""
from pathlib import Path
import json
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,'/home/artgor/cayley/theory/diameter/band')
sys.path.insert(0,'/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0,'/home/artgor/cayley/diameter_codex_2026_11_20/zero_corridor_review/general_compatible_goal')
from nr_check import W,ell
from code_finish import right_code
from maximum_deletion import delete_maximum


def adjacent(w,start):
    n=len(w)
    q0,i=divmod(start,n);q1,j=divmod(start+1,n)
    a,b=W(w,start),W(w,start+1)
    out=list(w)
    out[i]=b-q0*n;out[j]=a-q1*n
    return tuple(out)


def compile_adjacent(w):
    source=tuple(w)
    n=len(source)
    d=[source[i]-i for i in range(n)]
    if max(d)-min(d)>=n:raise ValueError('Use a strictly bounded minimum source')
    quotient=delete_maximum(source)
    M=quotient['maximum'];remaining=quotient['remaining'];removed=set(quotient['deleted'])
    m=len(remaining);original_rank={point:i for i,point in enumerate(remaining)}
    state=source;child=tuple(quotient['quotient']);positions=remaining[:]
    initial_child_length=ell(child)
    header_passes={point:0 for point in removed}
    path=[];runs=[]

    def ordinal_label(target):
        q,point=divmod(target-M,n)
        assert point in original_rank
        return q*m+original_rank[point]+M

    def check_headers():
        c=right_code(state)
        for i,target in enumerate(state):
            point=(target-M)%n
            if point in removed:
                assert c[i]==state[i]-i==M-header_passes[point]

    while ell(child):
        i=next(i for i in range(m) if W(child,i)>W(child,i+1))
        x=positions[i]
        y=positions[(i+1)%m]+(n if i==m-1 else 0)
        assert x<y and W(state,x)>W(state,y)
        passed=0
        lower=W(state,y)
        before=ell(state)
        for start in range(y-1,x-1,-1):
            higher=W(state,start)
            assert higher>W(state,start+1)==lower
            point=(higher-M)%n
            if point in removed:
                header_passes[point]+=1;passed+=1
            else:
                assert start==x
            state=adjacent(state,start)
            path.append(start%n)
        assert passed==y-x-1 and ell(state)==before-(y-x)
        child=adjacent(child,i)
        if i==m-1:positions[0]=x+1-n
        else:positions[i+1]=x+1
        assert all(positions[j]<positions[j+1] for j in range(m-1))
        assert positions[-1]<positions[0]+n
        assert [ordinal_label(W(state,positions[j])) for j in range(m)]==list(child)
        check_headers()
        runs.append(dict(child_start=i,parent_start=x,parent_end=y,
                         adjacent_passes=y-x,header_passes=passed))

    assert child==tuple(range(m))
    code=right_code(state)
    assert all(code[position%n]==0 for position in positions)
    L=sum(header_passes.values())
    assert len(runs)==initial_child_length
    assert len(path)==initial_child_length+L
    assert ell(state)==len(removed)*M-L
    assert ell(source)-ell(state)==len(path)
    return dict(source=source,source_code=right_code(source),M=M,
                child_source=quotient['quotient'],child_length=initial_child_length,
                marked_positions=positions,header_passes=header_passes,
                runs=runs,adjacent_path=path,adjacent_moves=len(path),
                final_source=state,final_code=code,final_length=ell(state),
                header_crossings=L,
                scope='general reduced K=2 child compiler; K=4 packetization still required')


def main():
    sources=[]
    for name in ('maximum_row_interface_checks.json','actual_noncrossing_matching_n15.json'):
        data=json.loads((HERE/name).read_text())
        rows=data['checks'][:23] if name.startswith('maximum') else data['checks'][:20]
        sources.extend(tuple(row['source']) for row in rows)
    results=[compile_adjacent(w) for w in sources]
    report=dict(complete=True,models=len(results),
                child_adjacent_moves=sum(row['child_length'] for row in results),
                parent_adjacent_moves=sum(row['adjacent_moves'] for row in results),
                header_crossings=sum(row['header_crossings'] for row in results),
                cyclic_child_swaps=sum(run['child_start']==len(row['child_source'])-1
                                       for row in results for run in row['runs']),
                checks=results,
                scope='targeted literal checks of the general all-inverted adjacent compiler; no K=4 bound')
    (HERE/'joint_adjacent_compiler_checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2))


if __name__=='__main__':main()
