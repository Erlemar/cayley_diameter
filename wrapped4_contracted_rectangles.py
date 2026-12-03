"""Correcting exchanges of intervals in a degree-zero periodic order.

A step (i,a,b) exchanges consecutive blocks of positive widths a,b starting
at i. With b=0 it exchanges just the two endpoints i and i+a. Starts are
zero-based on the current circle.
"""

from wrapped4_contract_triples import compress, sparse_cycle_word, value
from wrapped4_general import SHORT_LEFT, shifted, undo
from wrapped4_runs import rectangle


def apply_step(lift, step):
    i, a, b = step
    n = len(lift)
    width = a+b if b else a+1
    assert 0 < a and b >= 0 and width <= n
    run = [value(lift,i+j) for j in range(width)]
    if b:
        assert min(run[:a]) > max(run[a:])
        after = run[a:] + run[:a]
    else:
        assert run[0] == max(run) and run[-1] == min(run)
        after = [run[-1], *run[1:-1], run[0]]
    for j,v in enumerate(after,i):
        lift[j % n] = v - (j//n)*n


def area(step):
    _, a, b = step
    return a*b if b else 2*a-1


def excess(step):
    """Upper bound for three times the physical price less the affine area."""
    _, a, b = step
    if not b:
        return {1:14,2:12}.get(a,(10,8,6)[a % 3])
    r = a*b % 3
    if not r or min(a,b) >= 2:
        return 2*r
    return 14 if max(a,b) == 1 else 6+2*r


def expand_steps(fine, path):
    """Reinsert the last three consecutive labels of the source window."""
    fine = list(fine)
    n = len(fine)
    m = n-3
    assert fine[m:] == list(range(fine[m],fine[m]+3))
    packets = {v % n for v in fine[m:]}
    slots = list(range(m))
    result = []

    def act(i,a,b):
        step = i % n,a,b
        apply_step(fine,step)
        result.append(step)

    def inside(i):
        return fine[i % n] % n in packets

    for s,a,b in path:
        width = a+b if b else a+1
        first = slots[s]
        last = first+(slots[(s+width-1) % m]-first) % n
        if last-first+1 == width:
            act(first,a,b)
            continue
        assert last-first+1 == width+3
        t = next(i for i in range(first,last) if inside(i))
        lower, upper = value(fine,t), value(fine,t+2)
        k = t-first
        regular = [value(fine,j) for j in range(first,last+1) if not inside(j)]
        if not b and regular[-1] < lower and upper < regular[0]:
            act(first,a+3,0)
        elif b and k <= a and lower > max(regular[a:]):
            act(first,a+3,b)
        elif b and k >= a and upper < min(regular[:a]):
            act(first,a,b+3)
        else:
            left = k < a if b else upper < regular[-1]
            if left:
                while t > first:
                    act(t-1,1,3)
                    t -= 1
                act(first+3,a,b)
            else:
                while t+2 < last:
                    act(t,3,1)
                    t += 1
                act(first,a,b)
        regular = [i % n for i in range(first,last+1) if not inside(i)]
        for j,i in enumerate(regular):
            slots[(s+j) % m] = i

    while True:
        i = next((j for j in range(n) if value(fine,j) > value(fine,j+1)),None)
        if i is None:
            assert fine == list(range(n))
            return result
        if inside(i):
            act(i-2,3,1)
        else:
            assert inside(i+1)
            act(i,1,3)


def two_pass_route(lift):
    """Choose the least charged of the two-pass routes of a simple lift."""
    n = len(lift)
    if n <= 1:
        return []
    best_charge, best = None,None
    for s in range(n):
        window = [value(lift,i) for i in range(s,s+n)]
        if max(window)-min(window) >= 2*n:
            raise ValueError("The window contains targets more than two periods apart")
        for c in range(max(window)-n+1,min(window)+n+1):
            low = sorted(x for x in window if x < c)
            high = [x for x in window if x >= c]
            assert c == s+len(low)
            path = []
            order = list(window)
            for j,x in enumerate(low):
                h = order.index(x,j)
                if h != j:
                    path.append(((s+j) % n,h-j,1))
                    order.insert(j,order.pop(h))
            second = []
            target = list(range(c,c+n))
            for j,x in enumerate(high):
                h = target.index(x,j)
                if h != j:
                    second.append(((c+j) % n,1,h-j))
                    target.insert(j,target.pop(h))
            path.extend(reversed(second))
            charge = sum(map(excess,path))
            if best_charge is None or charge < best_charge:
                best_charge,best = charge,path
                if not charge:
                    return path
    return best


def contracted_route(lift):
    """Construct an affine sorting path and return its terminal core size."""
    n = len(lift)
    if n >= 4:
        for i in range(n):
            if value(lift,i+1) == value(lift,i)+1 and value(lift,i+2) == value(lift,i)+2:
                seam,fine,child = compress(lift,i)
                path, size = contracted_route(child)
                return [((s+seam) % n,a,b) for s,a,b in expand_steps(fine,path)],size
    return two_pass_route(lift),n


def physical_word(n,path):
    """Realize the exchanges on the original labeled circle."""
    if n < 7:
        raise ValueError("The physical circle must have at least seven sites")
    moves = []
    for s,a,b in path:
        if not b:
            moves.extend(sparse_cycle_word(n,(s,s+a)))
            continue
        if min(a,b) == 1 and max(a,b) <= 2:
            local = SHORT_LEFT[max(a,b)]
            # SHORT_LEFT moves the last item to the start of this small interval.
            if b != 1:
                local = undo(local)
        else:
            local = rectangle(a,b,0)
        moves.extend(shifted(local,s,n))
    return moves
