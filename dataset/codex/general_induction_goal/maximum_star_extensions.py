"""General stretched maximum-star motif and perfect boundary source selection.

All words use consecutive cyclic four-cell rotations. The only source
selection changes windings at fixed background cells, preserving projection.
"""
from pathlib import Path
import sys

sys.dont_write_bytecode=True
ROOT=Path('/home/artgor/cayley')
sys.path.insert(0,str(ROOT/'theory/diameter/band'))
sys.path.insert(0,str(ROOT/'theory/diameter/exact_upper_codex'))
sys.path.insert(0,str(ROOT/'diameter_codex_2026_11_20/full_goal/binary_front'))
sys.path.insert(0,str(ROOT/'diameter_codex_2026_11_20/full_goal'))
sys.path.insert(0,str(ROOT/'diameter_codex_2026_11_20/zero_corridor_review/general_compatible_goal'))
from nr_check import W,apply_move,check_path,ell,D_of
from code_finish import right_code,finish_right
from protected_core import jump_code
from maximum_deletion import delete_maximum
from perfect_support import uniform_blocks_word


def validated(w):
    w=tuple(w);n=len(w)
    if n<1 or sum(w)!=n*(n-1)//2 or sorted(value%n for value in w)!=list(range(n)):
        raise ValueError('Use an actual degree-zero affine permutation')
    return w


def core_and_uniform_blocks_word(w,four,blocks,packet):
    """Add the four-core handler to the proved uniform-block tail dispatch."""
    source=validated(w);n=len(source);code=right_code(source)
    if n<7:raise ValueError('Core and packet need seven distinct cells')
    active={};used=set()
    starts=[('four',four,4)]+[('uniform',s,l) for s,l in blocks]
    for identifier,(kind,start,width) in enumerate(starts):
        start%=n
        if kind=='uniform' and (width<3 or width%3 or width+3>n):
            raise ValueError('Uniform block lengths must be positive multiples of three')
        cells={(start+j)%n for j in range(width)}
        if used&cells:raise ValueError('Core modules must be disjoint')
        used|=cells
        values=[code[(start+j)%n] for j in range(width)]
        if kind=='four':
            X,U,H,V=values
            if X<1 or X%3!=1 or H<3 or H%3 or H<X+2 or U!=H+2 or V!=H+2:
                raise ValueError('Use the proved four-core parameters')
        elif values[0]<1 or len(set(values))!=1:
            raise ValueError('Each uniform block must have one equal positive code value')
        active[identifier]=dict(kind=kind,start=start,width=width)
    packet%=n
    if used&{(packet+j)%n for j in range(3)} or any(code[(packet+j)%n] for j in range(3)):
        raise ValueError('Use a disjoint shared zero packet')
    if any(code[i]%3 for i in range(n) if i not in used):
        raise ValueError('Outside codes must be compatible')
    state=source;word=[];changes=[];events=[]
    def perform(i,d,expected):
        nonlocal state,code
        updated,code_change=jump_code(code,i,d)
        state,change=apply_move(state,i%n,d)
        assert change==code_change==expected
        code=updated;word.append((i%n,d));changes.append(change)
    while active:
        if all(data['kind']=='uniform' for data in active.values()):
            # Once the four-core is closed, use the existing proved dispatcher
            # directly, including its final compatible tail.
            tail=uniform_blocks_word(state,[(data['start'],data['width']) for data in active.values()],packet)
            for i,d in tail['path']:perform(i,d,-3)
            events.append(dict(kind='uniform_tail',blocks=len(active),action='delegate'))
            active.clear()
            break
        occupied={(data['start']+j)%n:(identifier,j) for identifier,data in active.items() for j in range(data['width'])}
        scanned=0
        while (packet-1)%n not in occupied:
            head=(packet-1)%n
            assert code[head]%3==0
            if code[head]:perform(head,1,-3)
            packet=head;scanned+=1
            assert scanned<=n
        identifier,offset=occupied[(packet-1)%n]
        data=active[identifier];start=data['start'];width=data['width']
        assert offset==width-1 and packet==(start+width)%n
        assert all(code[(packet+j)%n]==0 for j in range(3))
        before=code[:]
        if data['kind']=='four':
            X,U,H,V=[code[(start+j)%n] for j in range(4)]
            assert H>=X+2 and U==V==H+2
            if X>1:
                for j in (3,2,1,0):perform(start+j,1,-3)
                expected=(0,0,0,X-3,H-1,H-3,H-1)
                data['start']=(start+3)%n
                action='shift'
            else:
                for j,d,change in ((2,1,-1),(0,-1,-3),(3,-1,-1),(2,-1,-3)):
                    perform(start+j,d,change)
                expected=(0,0,0,H,0,H,H-3)
                del active[identifier];action='close'
        else:
            C=code[start]
            assert all(code[(start+j)%n]==C for j in range(width))
            # This is the uniform_blocks_word handler and its tail invariant:
            # min(C,3) complete zero-left passes, each across a 3k block.
            for step in range(min(C,3)):
                for offset in range(width-3,-1,-3):perform(start+step+offset,-1,-3)
            if C>3:
                expected=(0,0,0)+(C-3,)*width
                data['start']=(start+3)%n;action='shift'
            else:
                expected=(0,)*(width+3)
                del active[identifier];action='close'
        assert [code[(start+j)%n] for j in range(width+3)]==list(expected)
        assert all(code[i]==before[i] for i in range(n) if i not in {(start+j)%n for j in range(width+3)})
        packet=start
        events.append(dict(kind=data['kind'],start=start,action=action,scanned=scanned))
        new_used={(item['start']+j)%n for item in active.values() for j in range(item['width'])}
        assert len(new_used)==sum(item['width'] for item in active.values())
        assert not new_used&{(packet+j)%n for j in range(3)}
        assert all(code[(packet+j)%n]==0 for j in range(3))
        assert all(code[i]%3==0 for i in range(n) if i not in new_used)
    normalization_moves=len(word)
    assert 3*normalization_moves+ell(state)-ell(source)==4
    tail=uniform_blocks_word(state,[],packet)
    for i,d in tail['path']:perform(i,d,-3)
    assert state==tuple(range(n)) and check_path(source,word)
    assert 3*len(word)-ell(source)==4
    return dict(source=source,source_code=right_code(source),path=word,changes=changes,
                moves=len(word),waste=4,events=events,normalization_moves=normalization_moves,
                scope='one four-core plus proved uniform 3k block dispatch and one shared zero packet')


def core_and_triples_word(w,four,triples,packet):
    return core_and_uniform_blocks_word(w,four,[(i,3) for i in triples],packet)


def stretched_four_motif_word(w,start,s,t):
    """Sort (0,M^(1+3s),P,M,0,M^(1+3t),0), all other codes compatible."""
    source=validated(w);n=len(source);start%=n
    if not all(isinstance(v,int) and v>=0 for v in (s,t)):
        raise ValueError('Use nonnegative integer run parameters')
    pre=1+3*s;post=1+3*t;width=7+3*(s+t)
    if n<width:raise ValueError('The motif cells must be distinct')
    code=right_code(source);M=code[(start+1)%n];P=code[(start+pre+1)%n]
    expected=(0,)+(M,)*pre+(P,M,0)+(M,)*post+(0,)
    if M<6 or M%3 or P<3 or P%3 or P>=M or any(c%3 for c in code) or tuple(code[(start+j)%n] for j in range(width))!=expected:
        raise ValueError('Use the exact stretched compatible motif')
    state=source;prefix=[];changes=[]
    def perform(i,d,change):
        nonlocal state
        state,actual=apply_move(state,i%n,d)
        assert actual==change
        prefix.append((i%n,d));changes.append(actual)
    perform(start+pre,-1,-3)
    actor=start+pre+post+4
    for _ in range(t+1):actor-=3;perform(actor,-1,-3)
    perform(start+pre+1,1,-1)
    for initial in (start+3*s+1,start+3*s+2):
        actor=initial
        for _ in range(s):actor-=3;perform(actor,-1,-3)
    after=right_code(state)
    expected=(0,0,0)+(M-2,)*(3*s)+(P-2,M-1,M-3,M-1)+(M-1,)*(3*t)
    assert tuple(after[(start+j)%n] for j in range(width))==expected
    assert 3*len(prefix)+ell(state)-ell(source)==2
    four=(start+3+3*s)%n
    blocks=[]
    if s:blocks.append(((start+3)%n,3*s))
    if t:blocks.append(((start+7+3*s)%n,3*t))
    tail=core_and_uniform_blocks_word(state,four,blocks,start)
    word=prefix+tail['path']
    assert check_path(source,word) and 3*len(word)-ell(source)==6
    return dict(source=source,source_code=code,start=start,s=s,t=t,M=M,P=P,
                path=word,changes=changes+tail['changes'],moves=len(word),waste=6,
                prefix_moves=len(prefix),module_events=tail['events'],
                scope='stretched seven-cell motif with arbitrary compatible outside codes')


def boundary_star_packet_source(w):
    """Choose a perfect minimum source for m=M+1, nonidentity incoming-one child."""
    source=validated(w);n=len(source)
    delta=[source[i]-i for i in range(n)]
    if max(delta)-min(delta)>n:raise ValueError('Require displacement width<=n')
    code=right_code(source)
    if any(c%3 for c in code):raise ValueError('Use a compatible source')
    row=delete_maximum(source);M=row['maximum'];u=tuple(row['quotient']);m=len(u)
    c=right_code(u)
    if m!=M+1 or not any(c) or max(c[j]-(u[j]-j) for j in range(m))>1:
        raise ValueError('Require m=M+1 and a nonidentity incoming-one quotient')
    sigma=tuple((source[i]-M)%n for i in range(n))
    markers=[i for i in range(n) if sigma[i]!=i]
    assert all(sigma[point]==markers[(j+1)%len(markers)] for j,point in enumerate(markers))
    old_left={i for i in range(n) if sigma[i]==i and source[i]==i+M-n}
    assert len(old_left)==sum(c)
    new_left=set();counts=[];packets=[]
    for j,point in enumerate(markers):
        next_point=markers[(j+1)%len(markers)]+(n if j==len(markers)-1 else 0)
        gap=[i%n for i in range(point+1,next_point)]
        count=sum(i in old_left for i in gap)
        assert count%3==0 and count==code[point]
        counts.append(count);new_left.update(gap[:count])
        if count>=3:packets.append((point+1)%n)
    assert packets
    selected=tuple(sigma[i]+M-n*(sigma[i]>i) if sigma[i]!=i
                   else i+M-n*(i in new_left) for i in range(n))
    assert sum(selected)==n*(n-1)//2 and tuple(v%n for v in selected)==tuple(v%n for v in source)
    selected_code=right_code(selected)
    assert all(c%3==0 for c in selected_code)
    assert [selected_code[i] for i in markers]==[code[i] for i in markers]
    assert ell(selected)==ell(source)
    assert max(selected[i]-i for i in range(n))-min(selected[i]-i for i in range(n))<=n
    path=finish_right(selected)
    assert path is not None and 3*len(path)==ell(source) and check_path(selected,path)
    assert len(path)<=D_of(n)
    return dict(source=source,selected_source=selected,source_code=code,selected_code=selected_code,
                sigma=sigma,true_markers=markers,left_counts=counts,new_left_cells=sorted(new_left),
                quotient=u,M=M,m=m,E=ell(source),q=M-sum(c),path=path,moves=len(path),waste=0,
                scope='same physical permutation, another minimum source; m=M+1 incoming-one quotient')

