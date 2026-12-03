"""Independent periodic targets and inversion replay of the new seed/stream."""
from pathlib import Path
import hashlib
import json
import random
from periodic_incoming_five import incoming_five_motif_word,incoming_five_periodic_word,perfect_eight_tile,MOTIF

HERE=Path(__file__).resolve().parent


def target(w,i):
    q,r=divmod(i,len(w))
    return w[r]+q*len(w)


def literal_code(w):
    n=len(w);lower=min(w[i]-i for i in range(n))
    return [sum(target(w,j)<w[i] for j in range(i+1,w[i]-lower+1)) for i in range(n)]


def move(w,start,direction):
    n=len(w)
    labels=[target(w,start+j) for j in range(4)]
    values=labels[1:]+labels[:1] if direction==1 else labels[-1:]+labels[:-1]
    out=list(w)
    for j,value in enumerate(values):
        q,r=divmod(start+j,n)
        out[r]=value-q*n
    return tuple(out)


def from_code(original):
    n=len(original);c=list(original);swaps=[]
    while any(c):
        i=next(i for i in range(n) if c[i]>c[(i+1)%n])
        j=(i+1)%n
        c[i],c[j]=c[j],c[i]-1
        swaps.append(i)
    w=tuple(range(n))
    for i in reversed(swaps):
        a,b=target(w,i),target(w,i+1)
        out=list(w)
        q,j=divmod(i+1,n)
        out[i]=b;out[j]=a-q*n
        w=tuple(out)
    assert literal_code(w)==list(original)
    return w


def verify(row,complete=True):
    w=tuple(row['source']);n=len(w);initial=sum(literal_code(w));length=initial
    assert sum(w)==n*(n-1)//2 and sorted(value%n for value in w)==list(range(n))
    assert literal_code(w)==row['source_code']
    wrapped=0
    for (start,direction),expected in zip(row['path'],row['changes']):
        w=move(w,start,direction)
        next_length=sum(literal_code(w))
        assert next_length-length==expected
        length=next_length;wrapped+=start+3>=n
    assert len(row['path'])==len(row['changes'])==row['moves']
    assert 3*row['moves']+length-initial==row['waste']
    if complete:assert w==tuple(range(n)) and row['waste']==6
    else:assert w==tuple(row['final']) and row['waste']==0
    return dict(n=n,moves=row['moves'],wrapped_moves=wrapped,
                minimum_width=max(row['source'][i]-i for i in range(n))-min(row['source'][i]-i for i in range(n)))


def main():
    rng=random.Random(5112026);checks=[];examples=[]
    for k in range(2,31):
        row=incoming_five_periodic_word(k)
        checks.append(dict(kind='all_k_words',k=k,**verify(row)))
        if k in (2,3,7):examples.append(row)
    for k in (2,3,7):
        original=incoming_five_periodic_word(k)['source']
        n=len(original)
        for cut in (1,2,n-2,n-1):
            w=tuple(target(original,i+cut)-cut for i in range(n))
            row=incoming_five_motif_word(w,(-cut)%n)
            checks.append(dict(kind='cyclic_motif',**verify(row)))
    for n in (9,10,11,12,17,24,31,50):
        for trial in range(6):
            start=(n-4+trial)%n
            c=[3*rng.randrange(11) for _ in range(n)]
            for i,value in enumerate(MOTIF):c[(start+i)%n]=value
            w=from_code(c)
            row=incoming_five_motif_word(w,start)
            checks.append(dict(kind='arbitrary_outside_heights',**verify(row)))
            if trial==0 and n in (17,31):examples.append(row)
    for n in (11,12,17,24,31):
        for lead in (0,1,4):
            for start in (0,n-3):
                c=[0]*n
                c[start]=lead
                for j,value in enumerate((3,3,3,0,3,0,3,0,0,0),1):c[(start+j)%n]=value
                w=from_code(c)
                row=perfect_eight_tile(w,start)
                checks.append(dict(kind='perfect_tile',**verify(row,False)))
    report=dict(complete=True,checked=len(checks),checks=checks,
                counts={kind:sum(row['kind']==kind for row in checks) for kind in sorted({row['kind'] for row in checks})},
                moves=sum(row['moves'] for row in checks),wrapped_moves=sum(row['wrapped_moves'] for row in checks),
                maximum_period=max(row['n'] for row in checks),
                constructor_sha256=hashlib.sha256((HERE/'periodic_incoming_five.py').read_bytes()).hexdigest(),
                verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                scope='literal checks of the general nine-cell motif and all-k streaming proof; full compatible bound remains open')
    (HERE/'periodic_incoming_five_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'periodic_incoming_five_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2))


if __name__=='__main__':main()
