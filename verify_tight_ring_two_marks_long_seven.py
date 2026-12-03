"""Prove the prescribed diameter bound for both long ordinary gaps at population difference seven."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_critical_tiles import Chart,join
from verify_tight_ring_disordered_peaks import SUPPLEMENTS,extra_charts
from verify_tight_ring_middle_two_marks import eight,first_stage,passes,second_stage,two
from verify_tight_ring_small_deficits import chart_word,physical
from verify_tight_ring_two_marks_close_seven import ordinary_order

HERE=Path(__file__).resolve().parent
DIGEST='827794a0bc1a6429c58b60d31676ca698d17657ec22e1dda7059361e0eb1756e'


def inputs(rebuild):
    data=decompress((HERE/'tight_ring_two_long_seven_second.jsonl.gz').read_bytes())
    assert sha256(data).hexdigest()==DIGEST
    rows=[(tuple(row),tuple(map(tuple,ends))) for row,ends in map(json.loads,data.splitlines())]
    assert len(rows)==len(set(rows))==371
    if rebuild:
        parents=[p for p in first_stage(7) if min(p[0][4:6])>=6]
        count,regenerated=second_stage(parents,7)
        assert (len(parents),count)==(684,107161) and regenerated==rows
    return rows


def check_pairs():
    prices=extra_charts('long-seven')
    data=decompress((HERE/SUPPLEMENTS['long-seven'][0]).read_bytes()).decode()
    charts=[]
    for line in data.splitlines():
        header,front,back=line.split('|')
        q,*values=map(int,header.split())
        c=Chart(len(values),q,list(map(int,front.split())),list(map(int,back.split())))
        assert len(c.front)+len(c.back)==prices[q,tuple(values)]
        charts.append((values,c))
    moves=0
    for (v,c),(w,d) in product(charts,repeat=2):
        both=join(c,d)
        order=v+[c.size+x for x in w]
        word=chart_word(0,both,both.size)
        bound=(len(c.front)+len(c.back)+len(d.front)+len(d.back)
               +rectangle_cost(c.size-c.lower,d.lower)+rectangle_cost(d.size-d.lower,c.lower))
        assert len(word)<=bound
        physical([(x+both.lower)%both.size for x in order],word)
        moves+=len(word)
    print('Physical joins of supplementary charts',len(charts)**2,'literal turns',moves,flush=True)


@cache
def word_for(b,a,before,after):
    pieces=tuple((z,0) for z in before)+((b,a),)+tuple((z,0) for z in after)
    return ordinary_order(pieces)


@cache
def options(order):
    prices=extra_charts('long-seven')
    return {q:prices[q,order] for q in range(1,len(order)) if (q,order) in prices}


def fits(row,ends,G,H):
    b,a,x,y,_,_,u,v=row
    ah,at,bh,bt=ends
    if eight.known_gap(G,ah,at,u) is None or eight.known_gap(H,bh,bt,v) is None:
        return True
    limit=two.allowance(row,7)
    for al,ar,am in two.middle(ah,at,G,u):
        for bl,br,bm in two.middle(bh,bt,H,v):
            first=word_for(b,a,br,al)
            second=word_for(x,y,ar,bl)
            total=4+len(al)+len(ar)+len(bl)+len(br)
            assert total+am[0]+bm[0]==4+G+H
            for q,c in options(first).items():
                r=total-q
                if r not in options(second):
                    continue
                k=len(first)-q
                j=len(second)-r
                left=(q,k,3*c-q*k)
                right=(r,j,3*options(second)[r]-r*j)
                if two.circle((left,am,right,bm))<=limit:
                    return True
    return False


def both_lengths(row,ends):
    g,h=row[4:6]
    return all(fits(row,ends,G,H) for G,H in product(eight.representatives(g),eight.representatives(h)))


def fourth_gap(length,weight,first,last):
    # A shortest length of 7 or 8 can have overlapping or exactly meeting ends.
    # Above 8 every admissible ordinary middle is a nonempty multiple of three.
    sizes=(length,length+6) if length<=8 else (length,)
    for G in sizes:
        for head,tail in two.extend(first,last,weight):
            if eight.known_gap(G,head,tail,weight) is not None:
                yield G,head,tail


def verify(rebuild):
    two.prior.verify_line_bounds(two.prior.attach,two.prior.triple_charge)
    check_pairs()
    rows=inputs(rebuild)
    counts=Counter()
    fourth=set()
    for row,ends in rows:
        if both_lengths(row,ends):
            counts['second charts']+=1
            continue
        counts['second refined']+=1
        for new in eight.refinements(row,ends,eight.third_ends):
            counts['third tested']+=1
            if passes(row,new,7):
                continue
            if both_lengths(row,new):
                counts['third charts']+=1
                continue
            counts['third refined']+=1
            b,a,x,y,g,h,u,v=row
            ah,at,bh,bt=new
            assert (b,a,x,y)==(1,1,1,1) and all(t==(1,1,1) for t in new)
            if g>h:
                fourth.add(((x,y,b,a,h,g,v,u),(bh,bt,ah,at)))
            else:
                fourth.add((row,new))
    for row,ends in sorted(fourth):
        ah,at,bh,bt=ends
        g,h,u,v=row[4:]
        for (G,ph,pt),(H,qh,qt) in product(fourth_gap(g,u,ah,at),fourth_gap(h,v,bh,bt)):
            counts['fourth tested']+=1
            assert fits(row,(ph,pt,qh,qt),G,H),(row,ph,pt,qh,qt,G,H)
    print('Long-gap joint quota checks',dict(counts),'distinct fourth-width parents',len(fourth),
          'remaining',0,flush=True)
    assert counts=={'second charts':193,'second refined':178,'third tested':32682,
                    'third charts':76,'third refined':20,'fourth tested':2404}
    assert len(fourth)==10


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--rebuild',action='store_true',help='also regenerate and compare all 371 second-width input rows')
    verify(ap.parse_args().rebuild)
