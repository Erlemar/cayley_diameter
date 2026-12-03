"""Verify physical upper-bound criteria from the lengths and displacements of disjoint runs."""
from random import Random

from verify_binary_adjacent_maxima import adjacent_bfs
from verify_partial_adjacent_maxima import defect
from verify_separated_prescribed_blocks import physical_cap
from wrapped4_general import minimum_lift, outgoing_counts


def distance(n,x,y):
    return min((x-y)%n,(y-x)%n)


def runs(board):
    n=len(board)
    starts=[i for i in range(n) if board[i]!=(board[i-1]+1)%n]
    if not starts:
        return [(n,board[0])]
    return [((j-i)%n,(board[i]-i)%n) for i,j in zip(starts,starts[1:]+starts[:1])]


def charge(n,blocks,width):
    return sum(k*k-max(0,k-distance(n,e,width))**2 for k,e in blocks)


def all_phase_loss(n,blocks):
    return (min(charge(n,blocks,e) for _,e in blocks)+1)//2


def check_board(board,adjacent):
    n=len(board)
    w=minimum_lift(board)
    b=max(x-i for i,x in enumerate(w))
    assert any(board[i]==(i+b)%n for i in range(n))
    relative=[(x-b)%n for x in board]
    q=defect(relative)
    assert adjacent==b*(n-b)-q
    blocks=runs(board)
    assert sum(k for k,_ in blocks)==n
    assert 2*q>=charge(n,blocks,b)
    loss=all_phase_loss(n,blocks)
    assert min(charge(n,blocks,j) for j in range(n))==min(charge(n,blocks,e) for _,e in blocks)
    assert adjacent<=n*n//4-loss
    for e in {e for _,e in blocks}:
        widths=[k for k,offset in blocks if offset==e]
        h,odd=divmod(n,2)
        d=h-distance(n,0,e)
        for k in range(1,max(widths)+1):
            copies=sum(w//k for w in widths)
            if copies>=2:
                bound=min(d*(d+odd),(copies*k*k+1)//2)
                assert adjacent<=n*n//4-bound


def examples():
    # The three target intervals 0..39, 240..279 and 580..619 are disjoint.
    n=1000
    blocks=[(40,0),(40,40),(40,80)]
    assert all_phase_loss(n,blocks)==1600
    assert physical_cap(n,1600)==83_311 and physical_cap(n,1600-70)==83_334
    assert all_phase_loss(n,[(57,0),(57,57)])==1625
    assert physical_cap(n,1625)==83_303
    assert physical_cap(n,1625-95)==83_334


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    total=0
    for n in range(4,9):
        for p,d in adjacent_bfs(n).items():
            check_board(p,d)
            total+=1
    rng=Random(211127)
    for _ in range(500):
        n=rng.randrange(9,55)
        # Randomly reorder intervals of an arbitrary composition and rotate.
        cuts=sorted(rng.sample(range(1,n),rng.randrange(1,min(n,12))))
        edges=[0,*cuts,n]
        parts=[list(range(a,b)) for a,b in zip(edges,edges[1:])]
        rng.shuffle(parts)
        offset=rng.randrange(n)
        p=tuple((x+offset)%n for part in parts for x in part)
        check_board(p,sum(outgoing_counts(minimum_lift(p))))
    examples()
    print('Verified',total,'small labeled boards, 500 larger interval orders and the 1000-site examples.')
