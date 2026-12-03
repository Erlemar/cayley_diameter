"""Directed edge traffic of a degree-zero lift of a wrapped permutation."""
from fractions import Fraction


def clockwise_lengths(order):
    n = len(order)
    if n < 4 or sorted(order) != list(range(n)):
        raise ValueError('Expected a permutation of at least four sites')
    return [(target-i)%n for i,target in enumerate(order)]


def cycles_of(order):
    seen = set()
    for i in range(len(order)):
        if i in seen:
            continue
        cycle = []
        while i not in seen:
            seen.add(i)
            cycle.append(i)
            i = order[i]
        yield cycle


def traffic(order, selected):
    """Return the signed displacements and the two exact directed edge loads."""
    n = len(order)
    lengths = clockwise_lengths(order)
    disp = [d if i in selected else d-n for i,d in enumerate(lengths)]
    if sum(disp):
        raise ValueError('Source choices have nonzero net winding')
    # Counts of all complete laps and of the two endpoints of a partial lap.
    def count(arcs):
        diff = [0]*(n+1)
        for start,width in arcs:
            laps,width = divmod(width,n)
            diff[0] += laps
            if width:
                if start+width<=n:
                    diff[start] += 1
                    diff[start+width] -= 1
                else:
                    diff[start] += 1
                    diff[0] += 1
                    diff[start+width-n] -= 1
        acc = 0
        result = []
        for value in diff[:-1]:
            acc += value
            result.append(acc)
        return result
    forward = count((i,d) for i,d in enumerate(disp) if d>0)
    reverse = count((order[i],-d) for i,d in enumerate(disp) if d<0)
    assert forward==reverse
    return disp,forward


def balanced_window_cover(order):
    """Return a lift and consecutive three-edge windows covering its exact traffic."""
    n = len(order)
    lengths = clockwise_lengths(order)
    winding = sum(lengths)//n
    quota = n-winding
    selected = set()
    for cycle in sorted(cycles_of(order), key=lambda c: Fraction(sum(lengths[i] for i in c),len(c))):
        if quota>=len(cycle):
            selected.update(cycle)
            quota -= len(cycle)
        elif quota:
            # A consecutive orbit fragment follows a single clockwise path.
            first = sum(lengths[i] for i in cycle[:quota])
            cost = best = first
            index = 0
            for j in range(1,len(cycle)):
                cost += lengths[cycle[(j+quota-1)%len(cycle)]]-lengths[cycle[j-1]]
                if cost<best:
                    best,index = cost,j
            selected.update(cycle[(index+j)%len(cycle)] for j in range(quota))
            break
        else:
            break
    disp,loads = traffic(order,selected)
    distance = sum(loads)
    assert distance<=winding*(n-winding)
    low = min(loads)
    start = next((i for i in range(n) if loads[i]>loads[i-1]),0)
    assert all(loads[i]==low+int((i-start)%n<distance%n) for i in range(n))
    windows = [(start+j)%n for j in range(0,distance,3)]
    served = [0]*n
    for s in windows:
        for j in range(3):
            served[(s+j)%n] += 1
    assert all(a<=b for a,b in zip(loads,served))
    return disp,windows


def minimum_lift_lanes(order):
    """Find a minimum adjacent lift whose traffic in each edge residue is at most ceil(T/3)."""
    n = len(order)
    lengths = clockwise_lengths(order)
    if n%3:
        raise ValueError('The three edge residues require a period divisible by three')
    quota = n-sum(lengths)//n
    cap = (n*n//4+2)//3
    cutoff = sorted(lengths)[quota-1]
    fixed = {i for i,d in enumerate(lengths) if d<cutoff}
    ties = [[],[],[]]
    room = quota-len(fixed)
    part = cutoff%3
    base = [sum(lengths[i]//3+int((r-i)%3<lengths[i]%3) for i in fixed)+room*(cutoff//3)
            for r in range(3)]
    for i,d in enumerate(lengths):
        if d==cutoff:
            # For a two-edge residual arc, index its unique missing residue.
            ties[(i+2*(part==2))%3].append(i)
    if part==1:
        lower = [0]*3
        upper = [min(len(ids),cap-value) for ids,value in zip(ties,base)]
    elif part==2:
        lower = [max(0,value+room-cap) for value in base]
        upper = list(map(len,ties))
    else:
        lower = [0]*3
        upper = list(map(len,ties))
    assert all(0<=a<=b for a,b in zip(lower,upper)) and sum(lower)<=room<=sum(upper)
    pick = list(lower)
    left = room-sum(pick)
    for j in range(3):
        extra = min(left,upper[j]-pick[j])
        pick[j] += extra
        left -= extra
    assert not left
    for ids,count in zip(ties,pick):
        fixed.update(ids[:count])
    disp,loads = traffic(order,fixed)
    assert max(disp)-min(disp)<=n and max(sum(loads[i::3]) for i in range(3))<=cap
    return disp,loads
