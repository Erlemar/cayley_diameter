"""Independent literal checks of the new maximum-star extensions and ledger."""
from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'strict_source_goal'))
from verify_periodic_incoming_five import from_code,literal_code,move
from maximum_star_extensions import core_and_uniform_blocks_word,stretched_four_motif_word,boundary_star_packet_source


def replay(row,source_key='source',minimum_preserving=False):
    source=tuple(row[source_key]);n=len(source);state=source
    code=literal_code(source);length=sum(code);initial=length
    low=min(source[i]-i for i in range(n));high=max(source[i]-i for i in range(n))
    if minimum_preserving:assert high-low<=n
    wrapped=0
    for j,(start,direction) in enumerate(row['path']):
        state=move(state,start,direction)
        actual=sum(literal_code(state))
        if 'changes' in row:assert actual-length==row['changes'][j]
        length=actual;wrapped+=start+3>=n
        if minimum_preserving:
            assert all(low<=state[i]-i<=high for i in range(n))
    assert state==tuple(range(n)) and length==0
    assert 3*len(row['path'])-initial==row['waste']
    return dict(n=n,E=initial,moves=len(row['path']),waste=row['waste'],wrapped_moves=wrapped,
                minimum_preserving=minimum_preserving)


def stars(m,heights,shift=0):
    u=list(range(m));at=0
    for h in heights:
        assert at+h<m
        u[at]=at+h
        for j in range(1,h+1):u[at+j]=at+j-1
        at+=h+1
    return tuple(u[(j+shift)%m]+((j+shift)//m)*m-shift for j in range(m))


def parent(u,M,gaps):
    c=literal_code(u);code=[]
    for value,gap in zip(c,gaps):code.extend([value]+[M]*gap)
    w=from_code(code)
    return w


def main():
    rng=random.Random(721112026);checks=[];examples=[]
    for X in (1,4,7):
        for H in (X+2,X+5):
            assert H%3==0
            for lengths in ((3,),(6,3),(9,6,3)):
                for height in (1,2,4,8):
                    c=[X,H+2,H,H+2];blocks=[]
                    for j,length in enumerate(lengths):
                        blocks.append((len(c),length));c +=[height+j]*length
                    c +=[0,6,0,0,0]
                    row=core_and_uniform_blocks_word(from_code(c),0,blocks,len(c)-3)
                    checks.append(dict(kind='mixed_dispatch',**replay(row)))
    for M in (6,9,12):
        for P in sorted({3,M-3}):
            for s,t in ((0,0),(1,0),(0,1),(1,2),(2,3),(5,4)):
                for extra_zeros in (M-3,M):
                    c=(0,)+(M,)*(1+3*s)+(P,M,0)+(M,)*(1+3*t)+(0,)+(0,)*extra_zeros
                    # U inventory gives an incoming-one child and a minimum source.
                    w=from_code(c)
                    assert max(w[i]-i for i in range(len(w)))-min(w[i]-i for i in range(len(w)))<=len(w)
                    row=stretched_four_motif_word(w,0,s,t)
                    checks.append(dict(kind='stretched_minimum',**replay(row,minimum_preserving=True)))
                    if len(examples)<4 and s+t:examples.append(row)
    for M in (6,9,12,18,30):
        m=M+1
        available=[(3,),(M-3,)]
        if M>=9:available.append((3,3))
        if M>=12:available.extend(((3,6),(3,3,3)))
        for heights in available:
            if sum(h+1 for h in heights)>m:continue
            for p in (1,m-1,m,m+3):
                gaps=[0]*m
                for _ in range(p):gaps[rng.randrange(m)]+=1
                u=stars(m,heights,rng.randrange(m))
                w=parent(u,M,gaps)
                row=boundary_star_packet_source(w)
                assert tuple(v%len(w) for v in row['selected_source'])==tuple(v%len(w) for v in w)
                assert sum(literal_code(w))==sum(literal_code(row['selected_source']))==row['E']
                checked=replay(row,'selected_source',True)
                assert checked['waste']==0 and 3*checked['moves']==row['E']
                checks.append(dict(kind='arbitrary_gap_boundary',stars=len(heights),**checked))
                if M in (9,30) and p==m and heights==(3,3):examples.append(row)
    # Audit the new minimum-range invariant on the saved original motifs only.
    old=HERE.parent/'zero_corridor_review/general_compatible_goal/four_core_alternating_stars_examples.json'
    for row in json.loads(old.read_text()):
        if row.get('identity_child') is False:
            checks.append(dict(kind='reviewed_seven_minimum',**replay(row,minimum_preserving=True)))
    report=dict(complete=True,checked=len(checks),checks=checks,
                counts={kind:sum(row['kind']==kind for row in checks) for kind in sorted({row['kind'] for row in checks})},
                moves=sum(row['moves'] for row in checks),wrapped_moves=sum(row['wrapped_moves'] for row in checks),
                maximum_period=max(row['n'] for row in checks),
                constructor_sha256=hashlib.sha256((HERE/'maximum_star_extensions.py').read_bytes()).hexdigest(),
                verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                scope='new stretched motif/mixed dispatcher, perfect arbitrary-gap boundary source, minimum ledger; no universal closure')
    (HERE/'maximum_star_extensions_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'maximum_star_extensions_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2))


if __name__=='__main__':main()
