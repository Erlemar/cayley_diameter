"""Finite closure for centered doubled noncrossing matchings, with arbitrary fixed sites."""
from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement


def residue_monoid(one_loss):
    pairs=[next((a,c) for a,c in combinations_with_replacement(range(3),2)
                if (a+c)%3==s and int(a==c)==e) for s in range(3) for e in range(2)]

    def index(a,c):
        return 2*((a+c)%3)+int(a%3==c%3)

    identity=tuple((j,j) for j in range(6))
    opening=tuple((index(a+1,c+1),)*2 for a,c in pairs)
    fixed=tuple((index(a,c+1),index(a+1,c) if one_loss else index(a,c+1)) for a,c in pairs)

    def multiply(x,y):
        rows=[]
        for a,b in x:
            common,alternate=y[a]
            other=y[b][0]
            assert len({common,alternate,other})<=2
            rows.append((common,alternate if alternate!=common else other))
        return tuple(rows)

    transforms=[identity]
    indices={identity:0}
    for x in transforms:
        for letter in (opening,fixed):
            y=multiply(x,letter)
            if y not in indices:
                indices[y]=len(transforms)
                transforms.append(y)
    product=[[indices[multiply(x,y)] for y in transforms] for x in transforms]
    assert len(transforms)==(96 if one_loss else 33)
    return transforms,product,indices[opening],indices[fixed]


def compatible(left,right):
    # 0 ordinary chord component, 1 fixed site, 2 double chord, 3 empty.
    return not (left==right==1 or (left==2 and right!=1) or (right==2 and left!=1))


def verify(one_loss):
    transforms,product,opening,fixed=residue_monoid(one_loss)
    size=len(transforms)
    accept=[(x[1][0]//2!=0 and (x[1][0]%2==1 or x[1][1]%2==1))
            if one_loss else x[1][0]==1 for x in transforms]

    @cache
    def boundary(prefix,suffix):
        return sum(1<<i for i in range(size) if accept[product[product[prefix][i]][suffix]])

    @cache
    def contexts(mask,prefix,suffix):
        return sum(1<<i for i in range(size) if mask>>product[product[prefix][i]][suffix]&1)

    def wrap_profile(p,mask):
        normal=product[opening][p]
        return normal,contexts(mask,opening,0)|boundary(normal,0)|boundary(0,normal)

    def join_profile(p,q,first,last):
        return product[p][q],contexts(first,q,0)|contexts(last,0,p)

    # Keep each orientation's transformation and acceptance mask. In the
    # nonzero residues the forward orientation alone suffices.
    def enclose(item):
        (p,r,e,left,right,single),forward,reverse=item
        if 2 in (left,right,single):
            return None
        normal,a=wrap_profile(p,forward)
        other,b=(0,0) if one_loss else wrap_profile(r,reverse)
        end=2 if single else 0
        tag=1 if left==right and left in (1,3) else 2
        return (normal,other,e,end,end,tag),a,b

    def join(x,y):
        (p,r,e,left,right,_),a,b=x
        (q,s,f,head,tail,_),c,d=y
        if head==3:
            return x
        if not compatible(right,head):
            return None
        norm,g=join_profile(p,q,a,c)
        rev,h=(0,0) if one_loss else join_profile(s,r,d,b)
        return (norm,rev,e^f,left,tail,0),g,h

    bank=defaultdict(set)

    def add(item):
        if item is None:
            return False
        key,a,b=item
        rows=bank[key]
        if any(c&a==c and d&b==d for c,d in rows):
            return False
        rows.difference_update([(c,d) for c,d in rows if c&a==a and d&b==b])
        rows.add((a,b))
        return True

    mask=boundary(0,0)
    add(((0,0,0,3,3,0),mask,0 if one_loss else mask))
    mask=boundary(fixed,0)|boundary(0,fixed)
    dot=((fixed,0 if one_loss else fixed,1,1,1,0),mask,0 if one_loss else mask)
    add(dot)
    while True:
        rows=[(key,a,b) for key,values in bank.items() for a,b in values]
        components=[row for row in rows if row[0][-1]]+[dot]
        changes=0
        for row in rows:
            changes+=add(enclose(row))
            for first in components:
                changes+=add(join(first,row))
        if changes==0:
            break
    for (p,r,parity,left,right,single),forward,reverse in rows:
        target=(transforms[p][1][0]//2!=0)==one_loss
        if parity==0 and target and (single or compatible(left,right)):
            assert (forward|reverse)&1,((p,r,parity,left,right,single),forward,reverse)
    return size,len(bank),len(rows)


if __name__=='__main__':
    for mode in (True,False):
        print('Allow one loss' if mode else 'Use both circle directions',verify(mode),flush=True)
