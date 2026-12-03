"""Maximize the certified charge of a line with any number of triples and up to one zero width."""
from collections import deque
from functools import cache
from gzip import decompress
from pathlib import Path

from verify_tight_ring_one_surplus import choice
from verify_tight_ring_ordered_tiles import basic_price, physical, shifted

HERE=Path(__file__).resolve().parent
ROWS=(
    ((0,1),(1,0),(2,1),(1,2),(2,3),(3,2),(4,3),(3,4),(4,5),(5,4),(6,5),(5,6),(6,7),(7,6),(8,7),(9,10),(10,9)),
    ((1,2),(4,3),(3,4),(4,5),(5,4),(6,5),(5,6),(6,7),(7,6),(8,7),(7,8),(8,9),(9,8),(10,9),(9,10),(10,11),(13,12)),
)


def make_dictionary(attach,single):
    words={}
    def add(widths,charge):
        assert len(widths)%3==0
        phrase=tuple(tuple(widths[i:i+3]) for i in range(0,len(widths),3))
        words[phrase]=min(charge,words.get(phrase,10**6))
    for line in (HERE/'tight_ring_one_surplus_bulk.txt').read_text().splitlines():
        turns,*a=map(int,line.split())
        assert choice(tuple((x,0) for x in a))[0]<=turns
        add(a,turns-len(a)*sum(a)//3)
    raw=decompress((HERE/'tight_ring_two_surplus_lines.txt.gz').read_bytes()).decode()
    turns=0
    for line in raw.splitlines():
        head,front,back=line.split('|')
        a=tuple(map(int,head.split()))
        q=len(a)
        k=sum(a)
        v=attach((),a)
        n=q+k
        f,b=tuple(map(int,front.split())),tuple(map(int,back.split()))
        assert q%3==0 and min(a)>=0 and a.count(0)<=1
        assert all(1<=abs(g)<=n-3 for g in f+b)
        physical([(x+q)%n for x in v],list(f)+list(shifted(b,q,n)))
        turns+=len(f)+len(b)
        add(a,len(f)+len(b)-q*k//3)
    for z in range(2):
        for e in range(len(ROWS[z])):
            k=3+e-z
            for a in range(k+1):
                for b in range(k-a+1):
                    widths=(a,b,k-a-b)
                    if widths.count(0)==z:add(widths,min(single(e,z),basic_price(widths)-k))
    # A concatenation of equally cheap or cheaper phrases can always replace a phrase.
    kept={}
    for phrase,val in sorted(words.items(),key=lambda item:len(item[0])):
        dp=[0]
        for end in range(1,len(phrase)+1):
            dp.append(min((dp[i]+kept[phrase[i:end]] for i in range(end) if phrase[i:end] in kept),default=10**6))
        if val<dp[-1]:kept[phrase]=val
    print('Additional line words',len(raw.splitlines()),'physical turns',turns,'retained phrases',len(kept),flush=True)
    return kept


def verify(attach,single):
    words=make_dictionary(attach,single)
    prefixes={()}|{p[:i] for p in words for i in range(1,len(p))}
    active={letter for phrase in words if len(phrase)>1 for letter in phrase}
    group={}
    for phrase in words:
        if len(phrase)!=1:continue
        letter=phrase[0]
        key=(sum(max(a-1,0) for a in letter),letter.count(0))
        group.setdefault(key,[]).append(letter)
    for key,letters in group.items():
        passive=[v for v in letters if v not in active]
        group[key]=[v for v in letters if v in active]
        if passive:group[key].append(max(passive,key=lambda v:words[v,]))
    @cache
    def advance(state,letter):
        prefix,history,parity=state
        end=prefix+(letter,)
        step=min(words[end[i:]]-(history[len(end)-i-2] if len(end)-i>1 else 0)
                 for i in range(len(end)) if end[i:] in words)
        while end not in prefixes:end=end[1:]
        memory=((step,)+tuple(step+c for c in history))[:len(end)]
        return (end,memory,1-parity),step
    cap=len(ROWS[0])-1
    scores={(w,z):{} for w in range(cap+1) for z in range(2)}
    scores[0,0][((),(),0)]=0
    for w in range(cap+1):
        for z in range(2):
            states=scores[w,z]
            pending=deque(states)
            while pending:
                st=pending.popleft()
                nxt,delta=advance(st,(1,1,1))
                score=states[st]+delta
                if score>states.get(nxt,-10**6):
                    states[nxt]=score
                    pending.append(nxt)
            worst=tuple(max(v for st,v in states.items() if st[2]==p) for p in (0,1))
            assert all(v<=c for v,c in zip(worst,ROWS[z][w])),(w,z,worst,ROWS[z][w])
            for extra in range(cap-w+1):
                for zeros in range(2-z):
                    if not(extra or zeros):continue
                    dest=scores[w+extra,z+zeros]
                    for letter in group[extra,zeros]:
                        for st,score in states.items():
                            nxt,delta=advance(st,letter)
                            dest[nxt]=max(dest.get(nxt,-10**6),score+delta)
    print('Verified all 68 line-charge bounds, including arbitrarily many neutral triples.',flush=True)
