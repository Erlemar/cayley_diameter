"""Count triple-free even boards which a single legal turn takes into a straight five."""
from functools import cache
from itertools import permutations
from math import factorial


def sign(p):
    return sum(a>b for i,a in enumerate(p) for b in p[i+1:])%2


def has_triple(p,n):
    return any(i in p and (i+1)%n in p and (i+2)%n in p
               and p[(i+1)%n]==(p[i]+1)%n and p[(i+2)%n]==(p[i]+2)%n for i in range(n))


def bond_completions(n,pins,bonds):
    full=(1<<n)-1
    if bonds==full:
        shift=(pins[0]-0)%n
        if any((i+shift)%n!=x for i,x in pins.items()):return 0,0
        parity=shift*(n-1)%2
        return int(not parity),parity
    fixed={}
    occupied=set()
    free=[]
    for start in range(n):
        if bonds>>( (start-1)%n )&1:continue
        block=[start]
        while bonds>>block[-1]&1:block.append((block[-1]+1)%n)
        anchors={(pins[i]-j)%n for j,i in enumerate(block) if i in pins}
        if len(anchors)>1:return 0,0
        if not anchors:
            free.append(block)
            continue
        first=anchors.pop()
        for j,i in enumerate(block):
            x=(first+j)%n
            if x in occupied:return 0,0
            occupied.add(x)
            fixed[i]=x
    gaps=[]
    for i in occupied:
        if (i+1)%n in occupied:continue
        x=(i+1)%n
        gap=[]
        while x not in occupied:
            gap.append(x)
            x=(x+1)%n
        gaps.append(gap)
    gaps.sort(key=len)
    assert len(gaps)<=2
    small=gaps[0] if len(gaps)==2 else []
    def first_gap(left,used=()):
        if left==0:
            yield used
            return
        for i,b in enumerate(free):
            if i not in used and len(b)<=left:
                yield from first_gap(left-len(b),used+(i,))
    result=[0,0]
    for chosen in first_gap(len(small)):
        remaining=[b for j,b in enumerate(free) if j not in chosen]
        total=factorial(len(remaining))
        if sum(len(b)%2 for b in remaining)>=2:
            result[0]+=total//2
            result[1]+=total//2
        else:
            board=fixed.copy()
            board.update(zip((i for j in chosen for i in free[j]),small))
            sequence=[i for b in remaining for i in b]
            targets=gaps[-1] if gaps else []
            assert len(sequence)==len(targets)
            board.update(zip(sequence,targets))
            parity=sign([board[i] for i in range(n)])
            result[parity]+=total
    return tuple(result)


def triple_free(n,p):
    # Inclusion-exclusion on triple starts. A start forces its two succession bonds.
    pins=dict(enumerate(p))
    impossible=sum(1<<i for i in pins if (i+1)%n in pins and pins[(i+1)%n]!=(pins[i]+1)%n)
    full=(1<<n)-1
    coefficients={}
    for starts in range(full+1):
        bonds=starts|((starts<<1)&full)|(starts>>(n-1))
        if bonds&impossible:continue
        coefficients[bonds]=coefficients.get(bonds,0)+(1 if starts.bit_count()%2==0 else -1)
    result=[0,0]
    for bonds,weight in coefficients.items():
        if weight:
            for i,v in enumerate(bond_completions(n,pins,bonds)):result[i]+=weight*v
    return tuple(result)


def patterns(shifts):
    n=21
    result=set()
    for e in shifts:
        for start in range(n):
            for d in (-1,1):
                def step(x):
                    j=(x-start)%n
                    return (start+(j+d)%4)%n if j<4 else x
                p=tuple(step((i+e)%n) for i in range(5))
                if not has_triple(dict(enumerate(p)),n):result.add(p)
    return result


def unused_target_count(n,p):
    """Independently append the exterior labels and track the parity of the free order."""
    free=sorted(set(range(n))-set(p))
    @cache
    def fill(mask,last,latest_bond):
        if not mask:
            closing=(last+1)%n==p[0]
            forbidden=closing and (latest_bond or p[1]==(p[0]+1)%n)
            return int(not forbidden),0
        even=odd=0
        rest=mask
        while rest:
            bit=rest&-rest
            rest-=bit
            x=free[bit.bit_length()-1]
            bond=x==(last+1)%n
            if bond and latest_bond:continue
            a,b=fill(mask^bit,x,bond)
            if (mask&(bit-1)).bit_count()%2:a,b=b,a
            even+=a
            odd+=b
        return even,odd
    result=fill((1<<len(free))-1,p[-1],p[-1]==(p[-2]+1)%n)
    fill.cache_clear()
    return result[::-1] if sign(tuple(p)+tuple(free)) else result


def union_bound(shifts,even):
    n=21
    lists=patterns(shifts)
    canonical=(0,1,5,2,3)
    orbit={tuple((e+y)%n for y in x) for e in range(n)
           for x in (canonical,tuple(-y for y in reversed(canonical)))}
    assert lists<=orbit and len(lists)==2*len(shifts)
    first=len(lists)*even
    overlap=0
    for d in range(1,11):
        for p in lists:
            for q in lists:
                cells=dict(enumerate(p))
                other={(d+i)%n:(d+y)%n for i,y in enumerate(q)}
                if any(i in cells and cells[i]!=v for i,v in other.items()):continue
                cells.update(other)
                if len(set(cells.values()))!=len(cells) or has_triple(cells,n):continue
                overlap+=factorial(n-len(cells))//2
    return len(lists),first,n*(first-overlap)


def run():
    p=(0,1,5,2,3)
    for n in range(7,13):
        literal=[0,0]
        for rest in permutations(sorted(set(range(n))-set(p))):
            board=p+rest
            if not has_triple(dict(enumerate(board)),n):literal[sign(board)]+=1
        assert triple_free(n,p)==tuple(literal)
    even,odd=triple_free(21,p)
    assert (even,odd)==unused_target_count(21,p)==(8749740206202,8749740206543)
    print('Triple-free completions at one fixed pattern, even and odd',even,odd,flush=True)
    for shifts,wanted in (((10,-10),(4,34998960824808,734813879772168)),
                          (tuple(range(21)),(42,367489088660484,7713688588529364))):
        observed=union_bound(shifts,even)
        assert observed==wanted
        print('Shift count, lists, even one-start count, even union lower bound',len(shifts),*observed)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    run()
