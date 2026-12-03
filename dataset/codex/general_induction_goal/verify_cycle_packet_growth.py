"""Independent literal validation of the general movable-packet growth operation."""

from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
from cycle_packet_growth import grow,admissible,word_safe_cut
from cycle_chain_insert import packet_parent
from safe_insert import is_safe


def move(w,start,direction):
    n = len(w)
    cells = [start+k for k in range(4)]
    labels = [w[c%n]+(c//n)*n for c in cells]
    result = list(w)
    for k,c in enumerate(cells):
        result[c%n] = labels[(k+direction)%4]-(c//n)*n
    return tuple(result)


def literal_length(w):
    n = len(w)
    stop = n*(2+(max(w)-min(w))//n)
    return sum(w[i]>w[j%n]+(j//n)*n for i in range(n) for j in range(i+1,stop+1))


def verify(row):
    n = row['n']
    w = tuple(row['lift'])
    assert sum(w)==n*(n-1)//2 and sorted(x%n for x in w)==list(range(n))
    E = literal_length(w)
    assert E==row['length']
    for start,direction in row['path']:
        w = move(w,start,direction)
    assert w==tuple(range(n))
    assert 3*len(row['path'])-E==row['waste']
    if row['parent_ordinary']:
        d = [row['lift'][i]-i for i in range(n)]
        assert max(d)-min(d)<=n
    return len(row['path'])


def main():
    rng = random.Random(202611208)
    rows = []
    # Identity lift in every small binary frame, with every anchor, supplies
    # ordinary cuts in both orientations, including extreme and wrapped cuts.
    for n in range(6,11):
        for b in range(1,n):
            sigma = tuple((i-b)%n for i in range(n))
            bits = tuple((sigma[i]+b-i)//n for i in range(n))
            for anchor in range(n):
                for u in range(5):
                    ss,ww,bb,pp,xx = sigma,bits,b,[],anchor
                    for repetition in range(2):
                        assert admissible(ss,ww,bb,pp,xx)
                        row = grow(ss,ww,bb,pp,xx,u)
                        verify(row)
                        rows.append(row)
                        ss,ww,bb,pp,xx = row['sigma'],row['weights'],row['b'],row['path'],row['anchor']
    print(json.dumps(dict(stage='all_small_empty_words',words=len(rows))),flush=True)

    # A nonminimum binary frame with a perfect known word. The operation's
    # affine word guarantee must not silently depend on ordinary child bits.
    fixtures = [(6,(1,4,2,3,0,5),3,[(1,1),(0,-1)]),
                (9,(1,2,3,4,5,6,0,7,8),4,[(3,-1),(0,-1)])]
    for n,w,b,word in fixtures:
        sigma = tuple((x-b)%n for x in w)
        bits = tuple((sigma[i]+b-w[i])//n for i in range(n))
        assert any(bits[i]!=int(sigma[i]>i) for i in range(n) if sigma[i]!=i)
        for anchor in range(n):
            if sigma[anchor]==anchor or bits[anchor]!=int(sigma[anchor]>anchor):
                continue
            if not admissible(sigma,bits,b,word,anchor):
                continue
            for u in range(5):
                row = grow(sigma,bits,b,word,anchor,u)
                verify(row)
                rows.append(row)
    # Nonperfect child loops and short walks test actual ascending intervals;
    # unsuitable pure/safe cuts are rejected, never assumed eligible.
    for n in (6,9,12):
        b = n//2
        for trial in range(60):
            w = tuple(range(n))
            reverse = []
            for _ in range(2+trial%2):
                start,direction = rng.randrange(n),rng.choice((-1,1))
                w = move(w,start,direction)
                reverse.append((start,-direction))
            word = list(reversed(reverse))
            sigma = tuple((x-b)%n for x in w)
            bits = tuple((sigma[i]+b-w[i])//n for i in range(n))
            if any(B not in (0,1) for B in bits):
                continue
            for anchor in range(n):
                if sigma[anchor]==anchor or bits[anchor]!=int(sigma[anchor]>anchor):
                    continue
                ascending = sigma[anchor]>anchor
                q = anchor+1 if ascending else anchor
                domain = anchor if ascending else anchor+1
                target = q-(n-b) if ascending else q+b
                first = packet_parent(w,domain,target)
                assert word_safe_cut(w,word,q+b)==is_safe(first,domain,word)
                if not admissible(sigma,bits,b,word,anchor):
                    continue
                for u in range(5):
                    row = grow(sigma,bits,b,word,anchor,u)
                    verify(row)
                    rows.append(row)
    assert {row['u'] for row in rows}==set(range(5))
    assert {row['orientation'] for row in rows}=={'ascending','descending'}
    assert any(row['waste'] for row in rows)
    assert any(not row['source_ordinary'] for row in rows)
    report = dict(complete=True,words=len(rows),verified_moves=sum(row['moves'] for row in rows),
                  orientations={s:sum(row['orientation']==s for row in rows) for s in ('ascending','descending')},
                  u_counts={u:sum(row['u']==u for row in rows) for u in range(5)},
                  nonordinary_children=sum(not row['source_ordinary'] for row in rows),
                  nonperfect_words=sum(bool(row['waste']) for row in rows),
                  maximum_period=max(row['n'] for row in rows),
                  scope='Conditional all-size growth lemma; universal six-deletion coverage remains unproved.',
                  constructor_sha256=hashlib.sha256(Path('cycle_packet_growth.py').read_bytes()).hexdigest())
    Path('cycle_packet_growth_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    examples = [next(row for row in rows if row['u']==u and row['orientation']==orientation)
                for u in range(5) for orientation in ('ascending','descending')]
    examples += [next(row for row in rows if not row['source_ordinary']),
                 next(row for row in rows if row['waste'])]
    Path('cycle_packet_growth_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
