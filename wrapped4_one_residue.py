"""Sort a minimum affine lift with exactly one outgoing count nonzero modulo three.

Return physical signed one-based starts. The tuple of integers also sorts the
supplied affine lift, including the translates of tokens crossing site zero.
"""

from functools import cache
from random import Random

from verify_compatible_stages import template_bank
from wrapped4_bridge import apply_affine, compatible_word, source_from_code
from wrapped4_general import SHORT_LEFT, outgoing_counts, undo
from wrapped4_three_zeros import stable_side, three_zero_word, turn_at


@cache
def templates():
    return template_bank()


def above(code, ceiling):
    return [max(0,code[(i-ceiling)%len(code)]-ceiling) for i in range(len(code))]


def local_correction(start, residue, n):
    return [turn_at(start+abs(move)-1, 1 if move>0 else -1, n)
            for move in undo(SHORT_LEFT[residue])]


def gathered_time(moves, labels, n):
    """Locate the actual translates of all three labeled sites along a bridge."""
    tags = list(range(n))
    for step in range(len(moves)+1):
        j = next(i for i,x in enumerate(tags) if (x-labels[0])%n==0)
        start = j+labels[0]-tags[j]
        if all(tags[(start+k)%n]+n*((start+k)//n)==v for k,v in enumerate(labels)):
            return step,start
        if step<len(moves):
            tags = apply_affine(tags, [moves[step]])
    return None


def mixed_layer(code):
    """One height-three factor with a single low label crossing one or two others."""
    n=len(code)
    anchor=next(i for i,v in enumerate(code) if v%3)
    residue=code[anchor]
    if max(code)<3:
        return local_correction(anchor,residue,n)
    virtual=[3 if v==3 else 0 for v in code]
    labels=[anchor+j for j in range(n) if not virtual[(anchor+j)%n]][:3]
    if len(labels)!=3:
        raise ValueError("A minimum mixed layer with a full row needs three low labels")
    moves=three_zero_word(virtual,anchor)
    gathering=gathered_time(moves,labels,n)
    if gathering is None:
        # Padding is restored after each stable shuffle, independently of its labels.
        a,b=(v-u-1 for u,v in zip(labels,labels[1:]))
        gather=stable_side((a,b),True)
        finish=stable_side((a,b),False)
        assert len(gather)+len(finish)<=a+b+8
        moves=[turn_at(anchor+j,sign,n) for j,sign in gather]
        gathering=len(moves),anchor
        moves.extend(turn_at(anchor+j,1,n) for j in range(n-1,a+b+2,-1) if virtual[(anchor+j)%n])
        moves.extend(turn_at(anchor+3+j,-sign,n) for j,sign in reversed(finish))
    step,site=gathering
    return moves[:step]+local_correction(site,residue,n)+moves[step:]


def one_residue_word(code):
    n=len(code)
    bad=[v for v in code if v%3]
    if n<12 or min(code)<0 or len(bad)!=1:
        raise ValueError("Expected at least twelve sites and one nondivisible outgoing count")
    cut=3*(bad[0]//3)
    first,stages1=compatible_word([min(v,cut) for v in code],templates())
    rest=above(code,cut)
    mixed=[min(v,3) for v in rest]
    middle=mixed_layer(mixed)
    last,stages2=compatible_word(above(rest,3),templates())
    return first+middle+last, stages1, stages2


@cache
def paid_before_last(n,z):
    # Before the last paid stage the compatible bridge calculation has at
    # most 2n/3 eligible sites; each counted prior stage multiplies z by 9/7.
    gain,scale,steps=z,1,0
    while 3*gain*9<=2*n*scale*7 and 2*gain<=n*scale:
        gain*=9
        scale*=7
        steps+=1
    return steps


def excess(n,z,maximum):
    prior=paid_before_last(n,max(3,z))
    if maximum%3:
        return 20+6*prior
    return (38 if z<4 else 26)+6*(2+prior)


def possible_radii(limit):
    # M clockwises and q the relative area defect. Three lower fixeds in a
    # single gap give a correcting path with just one short jump.
    answer=[]
    for n in range(21,limit+1):
        T=n*n//4
        cap=(T+4)//3
        for maximum in range(1,n):
            area=maximum*(n-maximum)
            upper=area-3*cap+excess(n,2,maximum)
            for q in range(1,upper):
                z=max(2,maximum-q)
                if area-q+excess(n,z,maximum)<=3*cap:
                    continue
                if maximum%3==0:
                    if q%3==0:
                        continue
                    support=(4*q+2)//3
                    least_winding=max(1,support-q)
                    if maximum+least_winding>3*support:
                        continue
                else:
                    winding=n-maximum-1
                    if not 1<=winding<=q or n-1>6*q:
                        continue
                answer.append((n,maximum,q))
    return answer


def verify():
    rng=Random(781645)
    count=turns=0
    for n in range(12,67):
        for j in range(25):
            code=[3*rng.randrange(0,max(2,n//4)) for _ in range(n)]
            zeros=rng.sample(range(n),rng.randint(3,max(3,n//2)))
            for i in zeros:code[i]=0
            at=rng.choice([i for i in range(n) if i not in zeros])
            code[at]+=rng.choice((1,2))
            original=source_from_code(code)
            assert outgoing_counts(original)==code
            word,left,right=one_residue_word(code)
            assert apply_affine(original,word)==list(range(n))
            assert 3*len(word)-sum(code)<=excess(n,code.count(0),max(code))
            count+=1;turns+=len(word)
    bounds=possible_radii(1000)
    print(count,"affine sorts,",turns,"turns; last numerical size",max(row[0] for row in bounds))


if __name__=="__main__":
    verify()
