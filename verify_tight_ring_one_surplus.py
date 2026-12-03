"""Verify the single-extra-crossing bound on strict balanced lifts of every circumference."""
from argparse import ArgumentParser
from collections import Counter,deque
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from gzip import decompress
from itertools import permutations, product
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_crossing_surplus import Chart, local_action, merge
from verify_tight_ring_ordered_tiles import physical, rectangle_cost, shifted
from wrapped4_bridge import rotate_linear

HERE=Path(__file__).resolve().parent
NEUTRAL=(1,0)
BULK=((0,1),(1,0),(2,1),(1,2),(2,3),(3,2),(4,3),(3,4),(4,5),(5,4),(6,5),(5,6),(6,7),(7,8),(8,7))


def parse_atom(label):
    parts=tuple(map(int,label.split('/')))
    assert len(parts) in (1,2)
    k,j=parts if len(parts)==2 else (parts[0],0)
    assert k>=1 and 0<=j<=k and (not j)==(len(parts)==1)
    return k,j


@cache
def component(k,j):
    if not j:
        return (k,*range(k))
    n=k+2
    values=list(range(n))
    values[0],values[j]=j,n-1
    negative_sources=[i for i in range(n) if i not in (0,j)]
    negative_targets=[i for i in range(n) if i not in (j,n-1)]
    for i,x in zip(negative_sources,negative_targets):
        values[i]=x
    return tuple(values)


@cache
def shape(parts):
    values=[]
    positives=0
    for k,j in parts:
        start=len(values)
        values.extend(start+x for x in component(k,j))
        positives+=1+bool(j)
    return positives,len(values)-positives,tuple(values)


def action_price(action):
    n=len(action); host=max(6,n)
    assert sorted(action)==list(range(n))
    longest=0
    for start in range(host-n+1):
        v=list(range(host));v[start:start+n]=[start+x for x in action]
        path=local_action(action,start,host)
        for g in path:
            assert 1<=abs(g)<=host-3
            rotate_linear(v,g)
        assert v==list(range(host))
        longest=max(longest,len(path))
    return longest


@cache
def charts():
    result={};moves=guards=0
    data=(HERE/'tight_ring_one_surplus_charts.txt.gz').read_bytes()
    for line in decompress(data).decode().splitlines():
        head,f,b=line.split('|')
        kind,raw,*atoms=head.split()
        seq=tuple(map(parse_atom,atoms));q,k,v=shape(seq);n=q+k
        assert seq not in result and sum(j>0 for _,j in seq)<=1
        c=int(raw);f,b=tuple(map(int,f.split())),tuple(map(int,b.split()))
        p=[(y+q)%n for y in v]
        if kind=='word':
            assert c==len(f)+len(b) and all(1<=abs(g)<=n-3 for g in f+b)
            physical(p,list(f)+list(shifted(b,q,n)))
            moves+=c
        else:
            assert kind=='action' and len(f)==len(b)==n and action_price(f)+action_price(b)==c
            mid=[0]*n
            for i,y in enumerate(f):mid[y]=p[i]
            assert tuple((mid[(i+q)%n]-q)%n for i in range(n))==b
            guards+=1
        result[seq]=(c,kind,f,b)
    assert (len(result),moves,guards)==(21670,578942,35) and action_price((1,0))<=5
    print('Literal two-part charts',len(result),'word turns',moves,'guarded actions',guards,flush=True)
    return result


@cache
def choice(seq):
    q,k,_=shape(seq)
    record=charts().get(seq)
    best=(record[0],'literal',0) if record else (10000,'missing',0)
    if len(seq)==1:
        k,j=seq[0]
        if not j:return (0,'elementary',0)
        fallback=5+rectangle_cost(j-1,1)+rectangle_cost(k+1-j,1)
        if fallback<best[0]:best=(fallback,'special',0)
    for i in range(1,len(seq)):
        left,right=seq[:i],seq[i:]
        a,b,_=shape(left);c,e,_=shape(right)
        cost=choice(left)[0]+choice(right)[0]+rectangle_cost(b,c)+rectangle_cost(e,a)
        if cost<best[0]:best=(cost,'join',i)
    return best


def realize(seq,at,n):
    q,k,_=shape(seq);_,rule,cut=choice(seq)
    if rule=='elementary':
        return Chart(1+k,1,[],[])
    if rule=='special':
        j=seq[0][1]
        answer=merge(Chart(j,1,[],[]),Chart(k+2-j,1,[],[]),at,n)
        answer.back.extend(local_action((1,0),at+j-1,n))
        return answer
    if rule=='join':
        left=realize(seq[:cut],at,n)
        return merge(left,realize(seq[cut:],at+left.size,n),at,n)
    _,kind,front,back=charts()[seq]
    if kind=='word':
        front,back=(list(shifted(v,at,n)) for v in (front,back))
    else:
        front,back=(local_action(v,at,n) for v in (front,back))
    return Chart(q+k,q,front,back)


def classification_controls():
    counted=0
    for n in range(2,10):
        rooted=Counter()
        for v in permutations(range(n)):
            if any(i==x for i,x in enumerate(v)):continue
            m=sum(i<x for i,x in enumerate(v));k=n-m
            if sum(max(i-x,0) for i,x in enumerate(v))!=k+1:continue
            counted+=1
            start=0;top=-1;parts=[]
            for i,y in enumerate(v):
                top=max(top,y)
                if top!=i:continue
                part=tuple(x-start for x in v[start:i+1]);start=i+1
                q=sum(x>j for j,x in enumerate(part));width=len(part)-q
                j=part[0] if q==2 else 0
                assert q in (1,2) and 0<=j<=width and component(width,j)==part
                parts.append((width,j))
            assert sum(j>0 for _,j in parts)==1
            rooted[m]+=bool(parts[0][1])
        for m in range(2,n):
            assert rooted[m]==(comb(n-m,m-1) if n-m>=m-1 else 0)
    assert counted==147
    # Attach neutral sixes at an internal join and at the seam. Each application
    # changes the area baseline by a multiple of three, even for a one-row operand.
    turns=examples=0
    for d in range(21):
        width=d+2
        for j in {1,(width+1)//2,width}:
            left=(NEUTRAL,)*2+((width,j),)+(NEUTRAL,)*2
            right=(NEUTRAL,)*6
            for a,b in ((0,0),(1,0),(1,2)):
                seq=left+(NEUTRAL,)*(6*a)+right+(NEUTRAL,)*(6*b)
                q,k,v=shape(seq);n=q+k
                end=realize(left,0,n)
                for _ in range(a):end=merge(end,realize(right,end.size,n),0,n)
                other=realize(right,end.size,n)
                for _ in range(b):other=merge(other,realize(right,end.size+other.size,n),end.size,n)
                ch=merge(end,other,0,n);word=ch.front+list(shifted(ch.back,q,n))
                physical([(x+q)%n for x in v],word)
                if not(a or b):base=len(word);area=q*k
                else:assert 3*len(word)-q*k<=3*base-area
                turns+=len(word);examples+=1
    assert (examples,turns)==(186,42378)
    print('Literal one-extra line permutations',counted,'complete grown circles',examples,'turns',turns,flush=True)


def bulk_bounds():
    """Maximize the cheapest tiling charge over every line of triples, including arbitrarily long neutral runs."""
    words={}
    for line in (HERE/'tight_ring_one_surplus_bulk.txt').read_text().splitlines():
        allowance,*labels=line.split()
        seq=tuple((int(w),0) for w in labels)
        q,k,_=shape(seq);a=int(allowance)
        assert q%3==0 and choice(seq)[0]<=a
        pattern=tuple(tuple(w for w,_ in seq[i:i+3]) for i in range(0,q,3))
        assert pattern not in words
        words[pattern]=a-q*k//3
    simple=sorted(key[0] for key in words if len(key)==1)
    assert len(words)==1041 and max(map(len,words))==4
    grouped=[[a for a in simple if sum(a)-3==w] for w in range(15)]
    assert len(simple)==680 and all(len(g)==(w+1)*(w+2)//2 for w,g in enumerate(grouped))
    prefixes={()}|{word[:i] for word in words for i in range(1,len(word))}
    @cache
    def transition(state,letter):
        prefix,history,parity=state
        end=prefix+(letter,)
        step=min(words[end[i:]]-(history[len(end)-i-2] if len(end)-i>1 else 0)
                 for i in range(len(end)) if end[i:] in words)
        while end not in prefixes:end=end[1:]
        new_history=((step,)+tuple(step+c for c in history))[:len(end)]
        return (end,new_history,1-parity),step
    by_weight=[{} for _ in range(15)]
    by_weight[0][((),(),0)]=0
    for w,states in enumerate(by_weight):
        pending=deque(states)
        while pending:
            st=pending.popleft()
            nxt,diff=transition(st,(1,1,1));score=states[st]+diff
            if score>states.get(nxt,-10000):
                states[nxt]=score
                pending.append(nxt)
        highest=tuple(max(c for st,c in states.items() if st[2]==p) for p in (0,1))
        assert highest==BULK[w]
        for state,cost in states.items():
            for e in range(1,15-w):
                for letter in grouped[e]:
                    nxt,diff=transition(state,letter)
                    dest=by_weight[w+e]
                    dest[nxt]=max(dest.get(nxt,-10000),cost+diff)
    print('Checked all elementary lines up to weight fourteen on both triple-count parities.',flush=True)


def neighborhood(special,left,right,m,remaining,d):
    cap=d*d//4+4
    tests=[]
    for a in range(len(left)+1):
        for b in range(len(right)+1):
            q=a+b+2
            if (m-q)%3:continue
            terminal=left[len(left)-a:]+(special,)+right[:b]
            _,k,_=shape(terminal)
            head=right[b:];tail=left[:len(left)-a]
            weight=remaining+sum(x-1 for x,j in head+tail)
            group_parity=(m-q)%6//3
            charge=3*choice(terminal)[0]-q*k+2*((q*weight)%3)
            bound=weight+group_parity
            if weight<len(BULK):bound=min(bound,BULK[weight][group_parity])
            if charge+3*bound<=cap:return True
            first=[(i-b)%6//3 for i in range(b,len(right)) if right[i][0]>1]
            last=[(m-2-len(left)+i-b)%6//3 for i in range(len(tail)) if tail[i][0]>1]
            tests.append((charge,weight,b,group_parity,first,last))
    phases=[(-1,-1)] if not remaining else [(i,i) for i in range(6)] if remaining==1 else product(range(6),repeat=2)
    for u,v in phases:
        for charge,weight,b,p,first,last in tests:
            inside=[] if u<0 else [(u-b)%6//3,(v-b)%6//3]
            marks=first+inside+last
            if marks:
                loss=(marks[0]==0)+(marks[-1]==(p-1)%2)+sum(a!=b for a,b in zip(marks,marks[1:]))
                bound=weight+1-loss
            else:bound=p
            if charge+3*bound<=cap:break
        else:return False
    return True


def fixed_circle(special,left,right):
    seq=(special,)+right+left
    q,k,_=shape(seq);n=q+k
    if n<=20:return True
    cap=(n*n//4+4)//3
    for i in range(len(seq)):
        p=seq[i:]+seq[:i]
        if choice(p)[0]<=cap:
            chart=realize(p,0,n)
            _,_,v=shape(p)
            word=chart.front+list(shifted(chart.back,q,n))
            assert len(word)<=cap
            physical([(x+q)%n for x in v],word)
            return True
    return False


def contexts(d):
    outstanding=[];counts=Counter();failed=[]
    radius=6 if d==7 else 4 if d<=14 else 2
    def explore(special,left,right,mod,weight):
        if neighborhood(special,left,right,mod,weight,d):
            counts['general']+=1
            return
        idx=len(left)+len(right)
        if not weight and (2+idx)%6==mod:
            if fixed_circle(special,left,right):counts['fixed']+=1
            else:failed.append((special,left,right))
        if idx==2*radius:
            outstanding.append((d,mod,special,left,right,weight))
            return
        for e in range(weight+1):
            v=(e+1,0)
            if idx%2:explore(special,left,right+(v,),mod,weight-e)
            else:explore(special,(v,)+left,right,mod,weight-e)
    for mod in range(6):
        for e in range(d+2):
            for j in range(1,e+2):
                explore((e+1,j),(),(),mod,d+1-e)
    if failed:
        raise ValueError(('Fixed circles above the chart cap',d,failed))
    print('Imbalance',d,'closed contexts',counts['general'],'finite circles',counts['fixed'],
          'middle segments',len(outstanding),flush=True)
    return outstanding


def native_inputs(directory,rows):
    chart_file=directory/'tile-prices.txt'
    jobs=directory/'cases.txt'
    def code(k,j):
        return k if j==0 else 32+k*(k-1)//2+j
    with chart_file.open('w') as out:
        for seq,(cost,*_) in charts().items():
            if max(k for k,_ in seq)>10:continue
            q,k,_=shape(seq)
            print(''.join(f'{code(a,b):02x}' for a,b in seq),q,k,cost,file=out)
    with jobs.open('w') as out:
        for i,(d,m,(k,j),left,right,w) in rows:
            print(i,d,m,code(k,j),k,w,len(left),len(right),*(a for a,b in left+right),file=out)
    return chart_file,jobs


def expected_receipts():
    data={}
    totals=Counter()
    for line in (HERE/'tight_ring_one_surplus_searches.tsv').read_text().splitlines():
        i,d,mod,w,bases,visits,small,uncovered=map(int,line.split())
        assert i==len(data) and 0<=d<=6 and 0<=mod<6 and 0<=w<=d+1
        assert bases==(6*7**(w-1) if w else 1) and visits>=bases and small==uncovered==0
        data[i]=(d,mod,w,bases,visits,small,uncovered)
        for j,x in enumerate((1,bases,visits)):totals[d,j]+=x
    goal=((2,12,18),(14,218,351),(44,1366,3246),(52,11267,46671),
          (49,100220,501312),(21,280602,2425825),(7,1444722,24094285))
    assert tuple(tuple(totals[d,j] for j in range(3)) for d in range(7))==goal
    return data


def run(kernel,first,last,emit,workers,cell):
    receipts=expected_receipts()
    if cell is not None:first=last=receipts[cell][0]
    charts();classification_controls();bulk_bounds()
    rows=[]
    for d in range(first,last+1):
        context=contexts(d)
        ids=[i for i,r in receipts.items() if r[0]==d]
        assert len(ids)==len(context)
        for i,row in zip(ids,context):
            assert receipts[i][:3]==(d,row[1],row[-1])
            if cell is None or cell==i:rows.append((i,row))
    with TemporaryDirectory() as tmp:
        folder=emit or Path(tmp)
        folder.mkdir(exist_ok=True,parents=True)
        prices,jobs=native_inputs(folder,rows)
        if kernel and rows:
            lines=jobs.read_text().splitlines()
            workers=min(workers,len(lines))
            def replay(shard):
                batch=lines[shard::workers]
                path=folder/f'cases-{shard}.txt'
                path.write_text('\n'.join(batch)+'\n')
                output=subprocess.check_output([kernel,prices,path,folder/f'used-{shard}.txt'],text=True)
                records=output.splitlines()
                assert len(records)==len(batch)
                for line,source in zip(records,batch):
                    name,raw_id,*values=line.split()
                    i=int(raw_id)
                    assert name=='Cell' and i==int(source.split()[0]) and tuple(map(int,values))==receipts[i]
            with ThreadPoolExecutor(workers) as executor:list(executor.map(replay,range(workers)))
        total=tuple(sum(receipts[i][j] for i,_ in rows) for j in (3,4,5))
        print('Checked',len(rows),'residual receipts. Base residues, representatives and small circles',*total,flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--kernel',type=Path)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--last',type=int,default=20)
    p.add_argument('--emit',type=Path)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--case',type=int,help='Reproduce one indexed residual cell (0 through 188).')
    args=p.parse_args()
    assert 0<=args.first<=args.last<=20 and args.workers>=1 and (args.case is None or 0<=args.case<189)
    run(args.kernel.resolve() if args.kernel else None,args.first,args.last,args.emit,args.workers,args.case)
