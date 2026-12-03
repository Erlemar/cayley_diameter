"""Six-cell cycle growth with a movable second packet domain cut.

The operation is conditional on a pure, word-safe ordinary anchor.
It does not assert that every permutation has a reduction of this shape.
"""

import sys

sys.dont_write_bytecode = True
OLD = '/home/artgor/cayley/theory/diameter/exact_upper_codex'
BAND = '/home/artgor/cayley/theory/diameter/band'
sys.path.insert(0,OLD)
sys.path.insert(0,BAND)
from cycle_chain_insert import packet_parent,pure_cut
from safe_insert import insert,is_safe,ascents
from nr_check import check_path,ell,apply_move


def word_safe_cut(child,word,cut):
    """Check that every actual ascending comparison avoids cut modulo n."""
    n = len(child)
    state = tuple(child)
    for start,direction in word:
        if direction not in (-1,1):
            return False
        for low,high in ascents(state,start,direction):
            if (high-cut)//n > (low-cut)//n:
                return False
        state,_ = apply_move(state,start,direction)
    return state==tuple(range(n))


def admissible(sigma,weights,b,word,anchor):
    """Decide the stated pure/word-safe anchor hypotheses, not universal growth."""
    n = len(sigma)
    if n<6 or sorted(sigma)!=list(range(n)) or not 0<b<n:
        return False
    if len(weights)!=n or any(B not in (0,1) for B in weights) or sum(weights)!=b:
        return False
    if not 0<=anchor<n or sigma[anchor]==anchor:
        return False
    if weights[anchor]!=int(sigma[anchor]>anchor):
        return False
    q = anchor+1 if sigma[anchor]>anchor else anchor
    if pure_cut(sigma,weights,q)!=(0,0):
        return False
    child = tuple(sigma[i]+b-n*weights[i] for i in range(n))
    return word_safe_cut(child,word,q+b)


def statistics(sigma):
    points = [i for i,x in enumerate(sigma) if x!=i]
    rank = {x:i for i,x in enumerate(points)}
    tau = tuple(rank[sigma[x]] for x in points)
    m = len(tau)
    A = sum(tau[i]>i for i in range(m))
    E = sum(abs(int(tau[i]>i)-int(tau[j]>j)-int(tau[j]<tau[i]))
            for i in range(m) for j in range(i+1,m))
    seen = set()
    cycles = 0
    for i in range(len(sigma)):
        if i in seen:
            continue
        cycles += 1
        while i not in seen:
            seen.add(i)
            i = sigma[i]
    return dict(support=m,cycle_distance=len(sigma)-cycles,q=A*(m-A)-E)


def ordinary(sigma,weights):
    return all(B==int(x>i) for i,(x,B) in enumerate(zip(sigma,weights)) if x!=i)


def _ascending(sigma,weights,b,word,anchor,u):
    n = len(sigma)
    a = n-b
    if sigma[anchor]<=anchor or weights[anchor]!=1:
        raise ValueError('Use an ascending anchor with its ordinary weight')
    q = anchor+1
    if pure_cut(sigma,weights,q)!=(0,0):
        raise ValueError('The anchor cut is not pure')
    child = tuple(sigma[i]+b-n*weights[i] for i in range(n))
    if not check_path(child,word):
        raise ValueError('The child word must sort its actual affine source')

    # The first packet has zero outgoing code and degree a-1. The target
    # of the second packet is a periodic copy of its left boundary.
    target = q-a
    middle = packet_parent(child,anchor,target)
    assert is_safe(middle,anchor,word)
    middle_word = insert(middle,anchor,word)
    assert ell(middle)-ell(child)==3*(a-1)
    assert len(middle_word)-len(word)==a-1
    second_domain = anchor+u
    parent = packet_parent(middle,second_domain,target+n+3)
    assert is_safe(parent,second_domain,middle_word)
    parent_word = insert(parent,second_domain,middle_word)
    assert ell(parent)-ell(middle)==3*(b+4-u)
    assert len(parent_word)-len(middle_word)==b+4-u

    nn,bb = n+6,b+3
    enlarged = tuple((x-bb)%nn for x in parent)
    bits = tuple((enlarged[i]+bb-parent[i])//nn for i in range(nn))
    assert all(B in (0,1) for B in bits) and sum(bits)==bb
    assert parent==tuple(enlarged[i]+bb-nn*bits[i] for i in range(nn))
    next_anchor = anchor+(6 if u<=3 else 3)
    assert enlarged[next_anchor]>next_anchor and bits[next_anchor]==1
    assert pure_cut(enlarged,bits,next_anchor+1)==(0,0)
    next_probe = packet_parent(parent,next_anchor,next_anchor+1-(a+3))
    assert is_safe(next_probe,next_anchor,parent_word)
    assert check_path(parent,parent_word)

    return enlarged,bits,bb,parent_word,next_anchor


def grow(sigma,weights,b,word,anchor,u):
    """Add six cells with exact word increment n+3-u, u in 0..4.

    An ascending anchor uses the direct construction; a descending anchor
    is reflected by c -> n-1-c. Source and target reflections preserve the
    binary bits as complements and swap both generator directions.
    """
    sigma,weights = tuple(sigma),tuple(weights)
    word = [tuple(move) for move in word]
    n = len(sigma)
    if n<6 or sorted(sigma)!=list(range(n)) or not 0<b<n:
        raise ValueError('Use a nontrivial binary rotation model of period at least six')
    if len(weights)!=n or any(B not in (0,1) for B in weights) or sum(weights)!=b:
        raise ValueError('Use degree-zero binary source weights')
    if u not in range(5) or not 0<=anchor<n or sigma[anchor]==anchor:
        raise ValueError('Use u in 0..4 and a nonfixed anchor')
    if weights[anchor]!=int(sigma[anchor]>anchor):
        raise ValueError('The anchor must have its ordinary weight')
    if not admissible(sigma,weights,b,word,anchor):
        raise ValueError('The child needs a pure anchor cut and a word avoiding its target cut')
    child = tuple(sigma[i]+b-n*weights[i] for i in range(n))
    source_stats = statistics(sigma)
    source_ordinary = ordinary(sigma,weights)
    if sigma[anchor]>anchor:
        result = _ascending(sigma,weights,b,word,anchor,u)
        orientation = 'ascending'
    else:
        reflected = tuple(n-1-sigma[n-1-i] for i in range(n))
        reflected_bits = tuple(1-weights[n-1-i] for i in range(n))
        reflected_word = [((n-4-start)%n,-direction) for start,direction in word]
        rr = _ascending(reflected,reflected_bits,n-b,reflected_word,n-1-anchor,u)
        ss,ww,rb,rp,rx = rr
        nn = n+6
        result = (tuple(nn-1-ss[nn-1-i] for i in range(nn)),
                  tuple(1-ww[nn-1-i] for i in range(nn)),nn-rb,
                  [((nn-4-start)%nn,-direction) for start,direction in rp],nn-1-rx)
        orientation = 'descending'
    enlarged,bits,bb,parent_word,next_anchor = result
    nn = n+6
    parent = tuple(enlarged[i]+bb-nn*bits[i] for i in range(nn))
    target_stats = statistics(enlarged)
    expected = ((6,6,6),(3,3,3),(6,6,6),(6,5,9),(6,6,12))[u]
    assert tuple(target_stats[k]-source_stats[k] for k in ('support','cycle_distance','q'))==expected
    increment = n+3-u
    assert ell(parent)-ell(child)==3*increment
    assert len(parent_word)-len(word)==increment
    assert check_path(parent,parent_word)
    assert 3*len(parent_word)-ell(parent)==3*len(word)-ell(child)
    if source_ordinary and u>=1:
        assert ordinary(enlarged,bits)
        assert ell(parent)==bb*(nn-bb)-target_stats['q']
    return dict(n=nn,sigma=enlarged,weights=bits,b=bb,path=parent_word,anchor=next_anchor,
                u=u,orientation=orientation,lift=parent,source_length=ell(child),
                length=ell(parent),source_moves=len(word),moves=len(parent_word),
                increment=increment,source_ordinary=source_ordinary,
                parent_ordinary=ordinary(enlarged,bits),source_stats=source_stats,
                target_stats=target_stats,waste=3*len(parent_word)-ell(parent))
