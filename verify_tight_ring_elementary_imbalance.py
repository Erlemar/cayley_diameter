"""All elementary cyclic orders at population difference at least eleven."""
from itertools import product
from functools import cache
from pathlib import Path

from verify_tight_ring_ordered_tiles import (Chart,cost,elementary,join,load_charts,physical,
    read_chart_file,rectangle_cost,rotation_budget,shapes,shifted)


def source_charts():
    charts=load_charts()
    charts.update(read_chart_file(Path(__file__).with_name('tight_ring_offset_tiles.txt.gz')))
    marked={}
    for line in Path(__file__).with_name('tight_ring_isolated_offsets.txt').read_text().splitlines():
        head,a,b=line.split('|')
        name,q,k,price=head.split()
        q,k,price=map(int,(q,k,price))
        length,pos=map(int,name.split('_'))
        widths=tuple(1+(i==pos) for i in range(q))
        v=elementary(widths)
        assert length==q and k==sum(widths) and (q,pos) not in marked
        n=q+k
        chart=Chart(n,q,list(map(int,a.split())),list(map(int,b.split())))
        assert cost(chart)==price and all(1<=abs(g)<=n-3 for g in chart.front+chart.back)
        physical([(x+q)%n for x in v],chart.front+list(shifted(chart.back,q,n)))
        marked[q,pos]=price
        if (q,v) not in charts or cost(chart)<cost(charts[q,v]):
            charts[q,v]=chart
    assert marked=={(7,3):18,(5,0):10,(5,2):10,(5,4):10}
    return charts


def local_tests(charts):
    def charge(q,z):
        return max(3*cost(charts[q,v])-q*(q+z) for v in shapes(q,0,z))
    def surplus(q,z,d):
        return charge(q,z)+2*((q*(d-z))%3)+3-3*z
    for z in range(2,5):
        assert surplus(4,z,11)<=1
    for d in range(11,17):
        delta=d*d//4+4-3*d
        assert delta>=1
        for z in range(2,min(d,11)+1):
            assert surplus(5,z,d)<=delta
        if d>=12:
            assert 2*((5*(d-1))%3)<=delta
    for gap in range(5,100):
        assert any(((gap-5+pos)//3)%2==0 for pos in (0,2,4))
    return [charge(5,z) for z in range(2,12)]


def line_parts(k,charts):
    dp={0:(0,[])}
    for i in range(3,len(k)+1,3):
        opts=[]
        for q in (3,6,12):
            if q>i:continue
            block=k[i-q:i]
            ch=charts.get((q,elementary(block)))
            if ch:
                c,parts=dp[i-q]
                opts.append((c+3*cost(ch)-q*sum(block),parts+[ch]))
        if not opts:return None
        dp[i]=min(opts,key=lambda choice:choice[0])
    return dp[len(k)]


def five_blocks(charts):
    """All bounded-weight five-block circles in the dense-window case."""
    @cache
    def best(k):
        q=len(k)
        if q==1:return 0
        chart=charts.get((q,elementary(k)))
        choices=[cost(chart)] if chart else []
        for a in range(1,q):
            left,right=k[:a],k[a:]
            choices.append(best(left)+best(right)+rectangle_cost(sum(left),q-a)
                           +rectangle_cost(sum(right),a))
        return min(choices)
    rows={d:[] for d in range(11,17)}
    for k in product(range(1,8),repeat=5):
        d=sum(k)-5
        if d not in rows:continue
        rotations=[k[i:]+k[:i] for i in range(5)]
        if k==min(rotations):rows[d].append(min(map(best,rotations)))
    tally=[(len(costs),max(costs)) for d,costs in rows.items()]
    assert tally==[(203,24),(238,28),(266,30),(284,32),(291,34),(284,38)]
    assert all(max(prices)<=rotation_budget(10+d) for d,prices in rows.items())
    return tally


def replay(widths,charts):
    m=len(widths);K=sum(widths);n=m+K
    selected=None
    for start in range(m):
        k=widths[start:]+widths[:start]
        for q in (4,5,7):
            if (m-q)%3 or m<=q:continue
            terminal=charts.get((q,elementary(k[:q])))
            linear=line_parts(k[q:],charts) if terminal else None
            if linear is None:continue
            total,parts=linear
            u=sum(k[:q])
            charge=total+3*cost(terminal)-q*u+2*((q*(K-u))%3)
            if selected is None or charge<selected[0]:
                selected=charge,k,terminal,parts
    assert selected is not None
    charge,k,terminal,parts=selected
    bulk=parts[0]
    for block in parts[1:]:bulk=join(bulk,block)
    result=join(terminal,bulk)
    assert 3*cost(result)==m*K+charge and cost(result)<=rotation_budget(n)
    physical([(x+m)%n for x in elementary(k)],result.front+list(shifted(result.back,m,n)))
    return cost(result)


def verify():
    charts=source_charts()
    print('Worst threefold terminal charges at weights 2 through 11',local_tests(charts))
    print('Five-block cyclic orders and maximum prices',five_blocks(charts))
    examples=[]
    for m in (55,56,58,59,61,62):
        for d in (11,12):
            widths=[1]*m
            for i in range(d):widths[i*m//d]+=1
            examples.append(tuple(widths))
    for m in (16,17,22,23):
        for d in (11,13,16):
            widths=[1]*m
            for i in range(d):widths[(5*i*i+2*i+1)%m]+=1
            examples.append(tuple(widths))
    print('Joined examples',len(examples),'physical turns',sum(replay(k,charts) for k in examples))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    verify()
