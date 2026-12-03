"""Sort a compatible lift using a prescribed triple of zeros with maximum-height gaps.

Signed starts are one-based. Any other positive heights may occur outside the
two internal gaps. The three-zero word uses at most four extra turns.
"""

from functools import cache
import gzip
from pathlib import Path
from random import Random

from wrapped4_bridge import (Bridge, apply_affine, clipped_word, compatible_word,
                             rotate_linear, source_from_code)
from wrapped4_general import outgoing_counts, undo
from wrapped4_perfect_binary import perfect_bridge
from wrapped4_shuffles import local_words


@cache
def bridge_seeds():
    pairs = {(1,4), (4,1), (1,7), (4,4)}
    seeds = {}
    with gzip.open(Path(__file__).with_name("uniform_bridge_words.txt.gz"), "rt") as records:
        for row in records:
            bits, _, left, right, split, *letters = row.split()
            if bits.count('0') != 3 or bits[0]!='0' or bits[-1]!='0':
                continue
            a,b = map(len, bits.split('0')[1:3])
            if (a,b) not in pairs:
                continue
            first,second = [],[]
            for part,pad,dest in ((letters[:int(split)],int(left),first),
                                  (letters[int(split):],int(right),second)):
                for raw in map(int,part):
                    start = abs(raw)-1-pad
                    assert 0<=start<=len(bits)-4
                    dest.append((1 if raw>0 else -1)*(start+1))
            moves = tuple(undo(first)+second)
            mid = len(first)
            assert len(moves)==a+b+4
            positions = list(range(len(bits)))
            clean = set(positions[3:])
            for j in range(len(moves)+1):
                if j==mid:
                    middle = positions.copy()
                if j==len(moves):
                    break
                turn=moves[j]
                pos=abs(turn)-1
                clean.difference_update(positions[pos:pos+1] if turn>0 else positions[pos:pos+3])
                rotate_linear(positions, turn)
            assert positions==list(range(3,len(bits)))+[0,1,2]
            assert [middle[i] for i,c in enumerate(bits) if c=='0']==[0,1,2]
            chosen = tuple(next((v for v in interval if v in clean),None)
                           for interval in (middle[1:1+a],middle[2+a:-1]))
            seeds[a,b]=Bridge(len(bits),mid,moves,(0,a,b,0),chosen)
    assert set(seeds)==pairs
    return seeds


def turn_at(start, sign, period):
    return sign*(1+start%period)


def stable_side(gaps, zeros_first):
    """Stably gather one side. Store unrestricted integer starts for later translation."""
    bits = list('0'+'1'*gaps[0]+'0'+'1'*gaps[1]+'0')
    origin = 0
    moves = []
    while '111' in ''.join(bits):
        i = ''.join(bits).index('111')
        if zeros_first:
            for j in range(i,len(bits)-3):
                if bits[j+3]=='0':
                    moves.append((origin+j,-1))
                    bits[j:j+4]=list('0111')
            del bits[-3:]
        else:
            for j in range(i-1,-1,-1):
                if bits[j]=='0':
                    moves.append((origin+j,1))
                    bits[j:j+4]=list('1110')
            del bits[:3]
            origin+=3
    target = ''.join(bits)
    if not zeros_first:
        target = target.translate(str.maketrans('01','10'))
    bank = local_words()
    pad = min(range(13-len(bits)), key=lambda j:len(bank['0'*j+target+'1'*(12-len(bits)-j)]))
    for turn in bank['0'*pad+target+'1'*(12-len(bits)-pad)]:
        moves.append((origin-pad+abs(turn)-1, 1 if turn>0 else -1))
    return moves


def stable_stage(code, anchor, a, b, maximum):
    n=len(code)
    gather = stable_side((a,b),True)
    finish = stable_side((a,b),False)
    assert len(gather)+len(finish)<=a+b+4
    moves = [turn_at(anchor+j,sgn,n) for j,sgn in gather]
    width = a+b+3
    outside = [(j,code[(anchor+j)%n]) for j in range(n-1,width-1,-1)]
    for low in range(0,maximum-3,3):
        moves.extend(turn_at(anchor+j,1,n) for j,c in outside if c>low)
        moves.extend(turn_at(anchor+j,1,n) for j in range(width-1,2,-1))
        anchor+=3
    moves.extend(turn_at(anchor+j,1,n) for j,c in outside if c>=maximum)
    moves.extend(turn_at(anchor+3+j,-sgn,n) for j,sgn in reversed(finish))
    return moves


def three_zero_word(code, anchor):
    """The anchor is the site of the first chosen zero, read clockwise."""
    n, maximum = len(code), max(code)
    if n<12 or minimum_invalid(code) or code[anchor%n]!=0:
        raise ValueError("Expected a compatible code on at least twelve sites and a zero anchor")
    if not maximum:
        return []
    zero = [j for j in range(n) if not code[(anchor+j)%n]][:3]
    if len(zero)<3 or any(code[(anchor+j)%n] not in (0,maximum) for j in range(zero[-1]+1)):
        raise ValueError("The three selected zeros must have only maximum-height rows between them")
    a,b=zero[1]-1,zero[2]-zero[1]-1
    ra,rb=a%3,b%3
    if not (ra or rb):
        return clipped_word(code,maximum,anchor,perfect_bridge(a,b),(0,0))
    if ra==rb==1 and (a,b)!=(1,1):
        if a==1:
            small=(1,4 if b==4 else 7)
        else:
            small=(4,1 if b==1 else 4)
        seed=bridge_seeds()[small]
        return clipped_word(code,maximum,anchor,seed,(a-small[0],b-small[1]))
    if (ra,rb) not in ((1,0),(0,1),(1,1)):
        return stable_stage(code,anchor,a,b,maximum)
    if n-a-b-3<2:
        # At most one outside row and hence at most two positive levels.
        return compatible_word(code)[0]

    current=list(code)
    tags=list(range(n))
    labels=[(anchor+j)%n for j in zero]
    moves=[]
    def push_after(label):
        pivot=(tags.index(label)+1)%n
        start=pivot-3
        sites=[(start+d)%n for d in range(4)]
        for row in (current,tags):
            values=[row[j] for j in sites]
            for j,v in zip(sites,values[-1:]+values[:-1]):
                row[j]=v
        current[start%n]+=3
        moves.append(turn_at(start,-1,n))
    if (ra,rb)==(1,0):
        push_after(labels[0])
    elif (a,b)==(1,1):
        push_after(labels[0])
        push_after(labels[1])
    else:
        push_after(labels[1])
        if a:
            push_after(labels[0])
    ends=[tags.index(v) for v in labels]
    g,h=((j-i-1)%n for i,j in zip(ends,ends[1:]))
    assert g%3==h%3==0
    moves+=clipped_word(current,maximum,ends[0],perfect_bridge(g,h),(0,0))
    remaining=[max(0,current[(i-maximum)%n]-maximum) for i in range(n)]
    first=next(i for i in range(n) if not any(remaining[(i+j)%n] for j in range(3)))
    if max(remaining):
        moves+=clipped_word(remaining,max(remaining),first,perfect_bridge(0,0),(0,0))
    return moves


def minimum_invalid(code):
    return any(v<0 or v%3 for v in code)


def verify():
    rng=Random(39133)
    count=turns=0
    for a in range(15):
        for b in range(15):
            for extra in (0,1,2,5,11):
                n=3+a+b+extra
                if n<12:
                    continue
                M=3*rng.randrange(1,10)
                base=[0]+[M]*a+[0]+[M]*b+[0]
                base += [3*rng.randrange(M//3+1) for _ in range(extra)]
                offset=rng.randrange(n)
                code=base[-offset:]+base[:-offset] if offset else base
                source=source_from_code(code)
                assert outgoing_counts(source)==list(code)
                moves=three_zero_word(code,offset)
                assert apply_affine(source,moves)==list(range(n))
                assert 3*len(moves)<=sum(code)+12
                count+=1;turns+=len(moves)
    print(count,'complete affine words and',turns,'four-turns checked')


if __name__=='__main__':
    verify()
