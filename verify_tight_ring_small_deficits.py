"""Check every corrected c12 tight ring of deficit at most three in the conjectured range."""
from argparse import ArgumentParser
from collections import Counter
import gzip
from hashlib import sha256
from pathlib import Path

from verify_tight_ring_charts import ring_from_digits
from verify_tight_ring_critical_tiles import Chart, base_charts, join
from verify_triple_tiles import turn
from wrapped4_general import shifted

HERE = Path(__file__).resolve().parent
LEDGER = 'd89ba5d182c263fc6c6cb68853a0a14682cc602def06f0e3bd05c4b812c45b14'
CENSUS = '97bf45a48b7a2d42ad301a9d6de26286207c010f7f7ce7a8d8a1edfe3a95ab1f'
EXCURSIONS = {
    '13131012413124131':0, '13131013535424131241312':1,
    '131310135424131241312':1, '1313101424131241312':1,
    '131310154012413124131':0, '13131024131241312':1,
}
PURE = '24131'  # Digits appended by the cycle rooted at the vertex 12413124131.


def board(word):
    right,left,targets = ring_from_digits(word)
    n = len(targets)
    source = set(right)
    rel = [v-len(left) if i in source else v+len(right) for i,v in enumerate(targets)]
    return right, len(left), [v%n for v in targets], rel


def cut_order(rel, seam):
    n=len(rel)
    u=[rel[i%n]+n*(i//n)-seam for i in range(seam,seam+n)]
    assert sorted(u)==list(range(n))
    return u


def physical(p,moves):
    n=len(p)
    assert all(1<=abs(g)<=n for g in moves)
    q=p.copy()
    for g in moves:
        turn(q,g,cyclic=True)
    assert q==list(range(n))


def chart_word(c,w,n):
    return list(shifted(w.front,c,n))+list(shifted(w.back,c+w.lower,n))


def through_words():
    seeds = {}
    for excursion, phase in EXCURSIONS.items():
        base=excursion+(PURE[phase:] if phase else '')
        for rep in range(6):
            w=base+PURE*rep
            assert w not in seeds
            seeds[w]=rep
    return seeds


def verify(census_path=None):
    raw=gzip.decompress((HERE/'tight_ring_deficit_three_words.txt.gz').read_bytes())
    assert sha256(raw).hexdigest()==LEDGER
    neutral=base_charts()[6]
    _,_,_,v=board('12413'*6)
    neutral_order=cut_order(v,1)
    seen, singles, margins = set(), {}, Counter()
    seeds=through_words()
    for line in raw.decode('ascii').splitlines():
        header,*parts=line.split('|')
        kind,word,*extra=header.split()
        assert word not in seen
        seen.add(word)
        right,b,p,rel=board(word)
        n=len(p)
        cap=(n*n//4+4)//3
        moves=[list(map(int,s.split())) for s in parts]
        if kind=='physical':
            assert len(moves)==1 and not extra and word not in seeds and n>=21
            physical(p,moves[0])
            assert len(moves[0])<=cap
            singles[word]=len(moves[0])
            continue
        assert kind=='chart' and len(extra)==1 and len(moves)==2 and word in seeds
        c=int(extra[0])
        assert c==(right[-1]+1)%n
        u=cut_order(rel,c)
        chart=Chart(n,b,*moves)
        assert all(1<=abs(g)<=n-3 for gs in moves for g in gs)
        physical(p,chart_word(c,chart,n))
        margin=cap-sum(map(len,moves))
        assert margin>=3
        margins[margin]+=1
        # The cut is inside the final gap of the last digit 1. Inserting the
        # six periods appends the same 60-site ordinary permutation at that cut.
        for step in (1,2):
            rr,b2,q,v=board(word+PURE*(6*step))
            seam=(rr[-1]+1)%len(q)
            u += [len(u)+x for x in neutral_order]
            assert cut_order(v,seam)==u
            chart=join(chart,neutral)
            assert chart.lower==b2
            emitted=chart_word(seam,chart,len(q))
            physical(q,emitted)
            assert len(emitted)==(len(q)**2//4+4)//3-margin-4*step
    assert seeds.keys() <= seen and len(seen)==99 and len(singles)==63
    assert sum(singles.values())==4287
    assert margins=={3:3,4:3,5:8,6:7,7:5,8:7,9:2,10:1}
    if census_path:
        data=census_path.read_bytes()
        assert sha256(data).hexdigest()==CENSUS
        census,returns,large=Counter(),{},set()
        for line in data.decode('ascii').splitlines():
            kind,*row=line.split()
            if kind=='Return':
                first,last,deficit,w=row
                assert first=='0' and deficit=='3' and w not in returns
                returns[w]=int(last)
            else:
                assert kind=='Outside'
                a,delta,w=row
                assert len(w)==int(a) and len(w)-sum(int(d)%3 for d in w)==int(delta)
                assert w==min(w[j:]+w[:j] for j in range(len(w)))
                census[int(delta)]+=1
                if 2*int(a)-int(delta)>=21:
                    assert w not in large
                    large.add(w)
        assert census=={1:7,2:130,3:3553} and large==set(singles)
        assert returns==EXCURSIONS
    print('Verified 63 finite words, 36 two-part seeds and 72 physical extensions. '
          'All corrected bad rings of deficit at most three meet the cap in the conjectured range.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--census',type=Path,help='Output of verify_tight_ring_small_deficits.cpp')
    verify(ap.parse_args().census)
