"""Prove the width-two four-cycle bound with three short fixed gaps by paired insertion."""
from itertools import permutations, product
from pathlib import Path
import argparse
import gzip
from hashlib import sha256
from random import Random

from verify_five_run_steps import replay
from wrapped4_growth import all_cut_bounds, envelope, inflated_permutation, inflate_word
from wrapped4_runs import sorting_word


def layout(dest,gaps,b):
    p,cut=weighted_layout(dest,(2,)*4,gaps,b)
    return p,cut[-1]


def weighted_layout(dest,widths,gaps,b):
    starts=[]; n=0
    for width,g in zip(widths,gaps):
        starts.append(n); n+=width+g
    relative=list(range(n))
    for i,j in enumerate(dest):
        assert widths[i]==widths[j]
        for t in range(widths[i]): relative[starts[i]+t]=starts[j]+t
    cuts=tuple(tuple((s+w+t)%n for t in range(g+1)) for s,w,g in zip(starts,widths,gaps))
    return [(v+b)%n for v in relative],cuts


def gap_sites(gaps):
    n=8+sum(gaps)
    start=0; cuts=[]
    for g in gaps:
        cuts.append(tuple((start+2+t)%n for t in range(g+1)))
        start+=2+g
    return tuple(cuts)


def canonical_slot_chart(dest,gaps,b):
    p,_,g,b=canonical_weighted_chart(dest,(2,)*4,gaps,b)
    return p,g,b


def canonical_weighted_chart(dest,widths,gaps,b):
    n=sum(widths)+sum(gaps)
    slots=len(dest)
    charts=[]
    for inverse in (False,True):
        order=tuple(dest.index(i) for i in range(slots)) if inverse else dest
        for sign in (1,-1):
            for start in range(slots):
                p=tuple(sign*(order[(start+sign*i)%slots]-start)%slots for i in range(slots))
                w=tuple(widths[(start+sign*i)%slots] for i in range(slots))
                g=tuple(gaps[(start+sign*i-(sign<0))%slots] for i in range(slots))
                charts.append((p,w,g,n-b if inverse!=(sign<0) else b))
    return min(charts)


def normalized_profiles(count=4):
    # At most one of the larger gaps keeps one extra triple when the total
    # number available to delete is odd.
    rows=set()
    for g in product(range(1,7),repeat=count):
        rows.add(g)
        for i in range(count):
            if g[i]>=4:
                rows.add((*g[:i],g[i]+3,*g[i+1:]))
    assert len(rows)==6**count+count*3*6**(count-1)
    return sorted(rows)


def multiple_seeds():
    rows=normalized_profiles()
    unique=set()
    for p in permutations(range(4)):
        if any(p[i]==i or p[p[i]]==i for i in range(4)): continue
        for g in rows:
            n=8+sum(g)
            for b in range((n-11+1)//2,(n+11)//2+1):
                unique.add(canonical_slot_chart(p,g,b))
    return sorted(unique)


def seeds():
    for dest in permutations(range(4)):
        if any(p==i or dest[p]==i for i,p in enumerate(dest)): continue
        for g in product(range(1,4),repeat=3):
            for n in range(21,27):
                gaps=(*g,n-8-sum(g))
                for b in range(n):
                    if abs(2*b-n)<=11:
                        yield dest,gaps,b


def admissible(n,b,sites,word):
    pairs=admissible_gaps(n,b,[sites],word)
    return pairs[0] if pairs is not None else None


def admissible_gaps(n,b,cuts,word):
    if len(word)>(n*n//4+4)//3: return None
    bounds=all_cut_bounds(envelope(n,word))
    pairs=[]
    for sites in cuts:
        left=next((i for i in sites if bounds[i][1]<=i+b),None)
        right=next((i for i in sites if bounds[i][0]>=i+b-n),None)
        if left is None or right is None: return None
        pairs.append((left,right))
    return pairs


def standard(p,b,sites,symmetries):
    return standard_gaps(p,b,[sites],symmetries)


def standard_gaps(p,b,cuts,symmetries):
    n=len(p)
    shifts=range(n) if symmetries else [0]
    seen=set()
    for s in shifts:
        for sign in ((1,-1) if symmetries else (1,)):
            q=tuple(sign*(p[(sign*i+s)%n]-s)%n for i in range(n))
            for inv in ((False,True) if symmetries else (False,)):
                board=tuple(q.index(i) for i in range(n)) if inv else q
                raw=sorting_word(board)[0]
                if len(raw)>(n*n//4+4)//3: continue
                if inv: raw=[-x for x in reversed(raw)]
                word=tuple((1 if x>0 else -1)*sign*(1+(s+abs(x)-1 if sign>0 else s-abs(x)-2)%n) for x in raw)
                if word not in seen and admissible_gaps(n,b,cuts,word) is not None: return word
                seen.add(word)
    return None


def verify_word(dest,gaps,b,word):
    p,sites=layout(dest,gaps,b)
    n=len(p)
    pair=admissible(n,b,sites,word)
    assert pair is not None
    replay(p,word)
    packets=[(pair[0],1),(pair[1],-1)]*2
    bigger=inflated_permutation(p,b,packets)
    expected,_=layout(dest,(*gaps[:-1],gaps[-1]+12),b+6)
    assert any(all((expected[(i+s)%len(bigger)]-s)%len(bigger)==x for i,x in enumerate(bigger))
               for s in range(len(bigger)))
    grown=inflate_word(n,b,word,packets)
    assert len(grown)-len(word)==2*n+12
    replay(bigger,grown)
    return len(grown)


def verify_multiple_word(dest,widths,gaps,b,growing,word):
    board,cuts=weighted_layout(dest,widths,gaps,b)
    n=len(board)
    pairs=admissible_gaps(n,b,[cuts[i] for i in growing],word)
    assert pairs is not None
    replay(board,word)
    if not growing: return 0
    additions=list(gaps); packets=[]
    for i,(left,right) in zip(growing,pairs):
        additions[i]+=6
        packets.extend(((left,1),(right,-1)))
    if len(growing)>1:
        additions[growing[0]]+=3; additions[growing[-1]]+=3
        packets.extend(((pairs[0][0],1),(pairs[-1][1],-1)))
    h=len(packets)//2
    expected,_=weighted_layout(dest,widths,additions,b+3*h)
    actual=inflated_permutation(board,b,packets)
    assert any(all((expected[(i+s)%len(actual)]-s)%len(actual)==v for i,v in enumerate(actual))
               for s in range(len(actual)))
    grown=inflate_word(n,b,word,packets)
    assert len(grown)-len(word)==h*(n+3*h)
    replay(actual,grown)
    return len(grown)


def controls():
    # Every possible reduction above 26 ends at the unique representative of
    # the same residue between 21 and 26 without consuming a short gap.
    for g in product(range(1,4),repeat=3):
        for last in range(1,301):
            n=8+sum(g)+last
            if n<21: continue
            base=21+(n-21)%6
            assert 1<=last-(n-base)==base-8-sum(g) and (n-base)%6==0
    print('Four-cycle seeds with one arbitrary fixed gap',sum(1 for _ in seeds()),flush=True)


def multiple_controls():
    rng=Random(692)
    profiles=set(normalized_profiles())
    for _ in range(1200):
        if rng.randrange(2):
            p=rng.choice([(1,0,3,2),(3,2,1,0),(2,3,0,1)])
            widths=[0]*4
            for i in range(4):
                if widths[i]==0: widths[i]=widths[p[i]]=rng.randrange(1,7)
        else:
            p=rng.choice([(1,2,3,0),(1,3,0,2),(2,0,3,1)])
            widths=[rng.randrange(1,6)]*4
        original=tuple(rng.randrange(1,51) for i in range(4))
        base=[g if g<=3 else 4+(g-4)%3 for g in original]
        if sum((g-v)//3 for g,v in zip(original,base))%2:
            base[next(i for i in range(4) if original[i]>base[i])]+=3
        base=tuple(base)
        assert base in profiles and sum(original[i]-base[i] for i in range(4))%6==0
        assert all(g==v or (v>=4 and g>v and (g-v)%3==0) for g,v in zip(original,base))
        n=sum(widths)+sum(base); b=rng.randrange(1,n)
        key=canonical_weighted_chart(p,widths,base,b)
        before,_=weighted_layout(p,widths,base,b)
        after,_=weighted_layout(*key)
        inv=[before.index(i) for i in range(n)]
        assert any(all(sign*(source[(sign*i+start)%n]-start)%n==v for i,v in enumerate(after))
                   for source in (before,inv) for sign in (-1,1) for start in range(n))


def load_words(name,digest):
    bank=Path(__file__).with_name(name)
    assert sha256(bank.read_bytes()).hexdigest()==digest
    saved={}
    with gzip.open(bank,'rt') as f:
        for row in f:
            i,k,*word=map(int,row.split())
            assert i not in saved and len(word)==k
            saved[i]=word
    return saved


def all_gaps():
    multiple_controls()
    cases=multiple_seeds()
    saved=load_words('eight_four_cycle_all_gaps_words.txt.gz',
                     '504ff63ceedbe112c42834bc1b5d4e8f5865fa7f4c7e0a25f6c442d3f58264c3')
    assert len(cases)==19479 and len(saved)==2316
    inherited=turns=grown=0
    for i,(dest,g,b) in enumerate(cases):
        marked=[j for j,v in enumerate(g) if v>3]
        if len(marked)<=1:
            assert i not in saved
            inherited+=1
            continue
        p,cs=weighted_layout(dest,(2,)*4,g,b)
        word=saved.pop(i,None)
        if word is None: word=standard_gaps(p,b,[cs[j] for j in marked],False)
        assert word is not None,i
        turns+=len(word)
        grown+=verify_multiple_word(dest,(2,)*4,g,b,marked,word)
    assert not saved and (inherited,turns,grown)==(3984,845082,3025809)
    print('Four-cycle arbitrary gaps, seed orbits',len(cases),'inherited',inherited,'seed and enlarged turns',
          turns,grown,flush=True)


if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--controls',action='store_true',help='only check the reduction of gap lengths')
    parser.add_argument('--all-gaps',action='store_true',help='also certify arbitrary lengths in all four gaps')
    args=parser.parse_args()
    controls()
    if not args.controls:
        saved=load_words('eight_four_cycle_one_gap_words.txt.gz',
                         '2e9012d3cd9d7476df53e807d8a7df893bf7423da5909f09eddd61e0e4f58285')
        cases=list(seeds())
        assert len(cases)==11178 and len(saved)==3348 and saved.keys()<=set(range(len(cases)))
        turns=grown=0
        for i,(dest,g,b) in enumerate(cases):
            p,sites=layout(dest,g,b)
            word=saved[i] if i in saved else standard(p,b,sites,False)
            assert word is not None, i
            turns+=len(word); grown+=verify_word(dest,g,b,word)
        assert (turns,grown)==(487714,1146730)
        print('All seed and doubled-insertion words',len(cases),'turns',turns,grown)
    if args.all_gaps:
        if args.controls: multiple_controls()
        else: all_gaps()
