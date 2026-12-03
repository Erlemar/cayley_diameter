"""Verify the strict run maxima at sizes congruent to three modulo six."""

from pathlib import Path

from verify_three_run_diameter import board, two_rectangles
from verify_four_run_diameter import at_offset, deficit, price, routes
from wrapped4_growth import all_cut_bounds, envelope, inflated_permutation, inflate_word
from wrapped4_single_site import turn


def needed_three():
    result=set()
    for x in range(1,27):
        for y in range(1,27):
            if x*y>26: continue
            for c in range(40):
                for d in range(40):
                    n=x+y+c+d
                    if n<15 or n%6!=3 or not c+d or (min(c,d)>4 and n!=15): continue
                    if not 6<=x*y+(x+c-y-d)**2//4<=26: continue
                    costs=(price(two_rectangles(x,y,c+d,x+c,side)) for side in (False,True))
                    if min(costs)>=(n*n//4+4)//3:
                        result.add((3,x,y,c,d))
    return result


def needed_four():
    result=set()
    for x in range(1,7):
        for z in range(x,41):
            for y in range(1,20 if x==z else 41):
                q=deficit(x,y,z)
                if q>40: continue
                for c in range(56):
                    for d in range(56):
                        n=x+y+z+c+d
                        if n<15 or n%6!=3 or not c+d or (min(c,d)>4 and n!=15): continue
                        if not 6<=q+(x+y+c-z-d)**2//4<=40: continue
                        if min(map(price,routes(x,y,z,c,d)))>=(n*n//4+4)//3:
                            result.add((4,x,y,z,c,d))
    return result


def check_word(p, moves):
    n=len(p)
    assert len(moves)<(n*n//4+4)//3
    test=list(p)
    for move in moves:
        assert 1<=abs(move)<=n
        turn(test,abs(move)-1,4,1 if move>0 else -1)
    assert test==list(range(n))


def replay_enlargement(p,b,word,packets,expected):
    grown=inflated_permutation(p,b,packets)
    n=len(grown)
    assert len(expected)==n
    assert any(all((expected[(i+r)%n]-r)%n==grown[i] for i in range(n)) for r in range(n))
    moves=inflate_word(len(p),b,word,packets)
    assert len(moves)-len(word)==(n*n//4-len(p)**2//4)//3
    check_word(grown,moves)
    return len(moves)


def verify_four(case,word):
    _,x,y,z,c,d=case
    w=c+d
    n=x+y+z+w
    b=x+y+c
    p=at_offset(x,y,z,w,b)
    check_word(p,word)
    sparse=case in {(4,2,1,2,2,8),(4,2,1,2,7,3)}
    if sparse:
        assert n==15 and min(b,n-b)+3>=6
        # Every positive balanced enlargement has two transpositions and
        # interior widths, where the four-site matching classification is exact.
        return 0,0
    bounds=all_cut_bounds(envelope(n,word))
    def cuts(sites,sign):
        return [j for j in sites if (bounds[j][1]<=j+b if sign==1 else bounds[j][0]>=j-(n-b))]
    exterior=[*range(x+y+z,n),0]
    right=cuts(exterior,1)
    left=cuts(exterior,-1)
    grow_w=min(c,d)>=2
    grow_y=x==z and y>=17
    pairs=[]
    if grow_w:
        assert right and left
        pairs.append(([(right[0],1),(left[-1],-1)],0,6))
    if grow_y:
        middle=list(range(x,x+y+1))
        rmid,lmid=cuts(middle,1),cuts(middle,-1)
        assert (rmid and left) or (lmid and right)
        add=[(rmid[0],1),(left[-1],-1)] if rmid and left else [(right[0],1),(lmid[-1],-1)]
        pairs.append((add,3,3))
    if len(pairs)==2:
        pairs.append((pairs[0][0]+pairs[1][0],3,9))
    turns=0
    for packets,dy,dw in pairs:
        expected=at_offset(x,y+dy,z,w+dw,b+(dy+dw)//2)
        turns+=replay_enlargement(p,b,word,packets,expected)
    return len(pairs),turns


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    expected=needed_three() | needed_four()
    assert len(expected)==103
    used=set()
    total=expanded=extra=0
    for line in Path(__file__).with_name('strict_run_words.txt').read_text().splitlines():
        data=list(map(int,line.split()))
        k=data[0]
        key=tuple(data[:k+2])
        length=data[k+2]
        word=data[k+3:]
        assert key in expected-used and len(word)==length
        used.add(key)
        if k==3:
            _,x,y,c,d=key
            assert min(c,d)==1 and x+y+c+d==15
            check_word(board(x,y,c+d,x+c),word)
        else:
            count,turns=verify_four(key,word)
            expanded+=count
            extra+=turns
        total+=len(word)
    assert used==expected
    print('Strict caps:',len(used),'seed words,',total,'physical turns,',expanded,
          'grown layouts,',extra,'replayed enlarged turns.',flush=True)
