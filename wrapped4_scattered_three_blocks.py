"""Certify three marked ranks per nine-site bin at every physical rotation."""
from collections import deque
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
from random import Random
import argparse
import subprocess

from verify_triple_tiles import turn
from wrapped4_antipodal_thirds import inversions
from wrapped4_bridge import apply_affine
from wrapped4_general import inverse_lift, minimum_lift, outgoing_counts, shifted, target, undo
from wrapped4_rotation_words import rotation_word
from wrapped4_runs import gather, rectangle
from wrapped4_triple_inflation import sorting_word as triple_word


ORDERS = tuple(permutations(range(3)))
IDENTITY = ORDERS[0]
BLANKS = (1, 2, 4, 5, 7, 8)


def turns(p):
    for i in range(6):
        a,b,c,d = p[i:i+4]
        yield i+1,p[:i]+(b,c,d,a)+p[i+4:]
        yield -(i+1),p[:i]+(d,a,b,c)+p[i+4:]


def layout(blank_groups, slot, order):
    groups = list(blank_groups)
    groups.insert(slot, tuple(3*i for i in order))
    return sum(groups, ())


@cache
def progress(e, left, right, swap):
    choices = []
    for a in range(max(0,e-3),min(3,e)+1):
        counts = (a,e-a)
        mixed = sum(3*(2*w-3)*(int(i<left)-int((i^swap)<right)) for i,w in enumerate(counts))
        blanks = 2*a*(3-counts[1])-9 if swap else 0
        choices.append((mixed+blanks,counts))
    return max(choices)


class NineSiteBank:
    def __init__(self):
        initial = tuple(range(9))
        self.dist = {initial: 0}
        queue = deque([initial])
        while queue:
            p = queue.popleft()
            for _,child in turns(p):
                if child not in self.dist:
                    self.dist[child] = 1+self.dist[p]
                    queue.append(child)
        assert len(self.dist) == 362880
        self.entries = {}
        for beta in permutations(BLANKS):
            groups = (beta[:3],beta[3:])
            costs = [[self.dist[layout(groups,s,o)] for o in ORDERS] for s in range(3)]
            for swap in (False,True):
                back = groups[::-1] if swap else groups
                back_costs = [[self.dist[layout(back,t,o)] for o in ORDERS] for t in range(3)]
                for s,t in product(range(3),repeat=2):
                    credits = [progress(e,s,t,swap) for e in range(7)]
                    for i,j in product(range(6),repeat=2):
                        cost = 3*(costs[s][i]+back_costs[t][j])
                        for e,(credit,counts) in enumerate(credits):
                            key = (e,i,j)
                            price = cost-credit
                            if key not in self.entries or self.entries[key][0] > price:
                                self.entries[key] = (price,groups,s,t,swap,counts)
        parity = [inversions(o)%2 for o in ORDERS]
        assert [[self.entries[3,i,j][0] for j in range(6)] for i in range(6)] == [
            [6,3,3,6,6,3], [3,6,6,3,3,6], [3,6,6,3,3,6],
            [6,3,3,6,6,9], [6,3,3,6,6,9], [3,6,6,9,9,6]]
        for e,i,j in self.entries:
            price = self.entries[e,i,j][0]
            assert price <= 18
            if e in (0,3,6):
                assert all(v in (0,3) for v in self.entries[e,i,j][-1])
            same = parity[i] == parity[j]
            if e == 3 and 5 not in (i,j):
                assert price <= 3+3*same
            if e == 3 and same:
                assert price <= 6
            if e in (0,6):
                assert price <= 9+3*same
            if e in (1,2,4,5) and parity[i] and parity[j]:
                assert price <= 12
            if e in (1,2) and i in (1,5) and j in (3,4):
                assert price <= 9
            if e in (4,5) and i in (3,4) and j in (1,5):
                assert price <= 9

    @cache
    def prepare(self, p):
        """Move the identity to the requested array of distinct physical labels."""
        back = []
        while self.dist[p]:
            move,p = next((m,q) for m,q in turns(p) if self.dist[q] < self.dist[p])
            back.append(move)
        return tuple(undo(back))

    def words(self,e,i,j):
        price,groups,s,t,swap,counts = self.entries[e,i,j]
        first = self.prepare(layout(groups,s,ORDERS[i]))
        last = self.prepare(layout(groups[::-1] if swap else groups,t,ORDERS[j]))
        lower = {v for g,w in zip(groups,counts) for v in g[:w]}
        return price,first,last,lower


def local_pair_order(a,b):
    result = list(range(18))
    for i in range(3):
        result[3*i] = 9+3*ORDERS[a][i]
        result[9+3*i] = 3*ORDERS[b][i]
    return result


def pair_words():
    bank = {}
    filename = Path(__file__).with_name('scattered_three_pair_words.txt')
    for line in filename.read_text().splitlines():
        e,a,b,n,*rest = map(int,line.split())
        left = tuple(rest[:n])
        m,*right = rest[n:]
        p = local_pair_order(a,b)
        identity = list(range(18))
        assert len(right) == m and n+m <= 28
        for m in left:
            assert 1 <= abs(m) <= 15
            turn(p,m)
        for m in right:
            assert 1 <= abs(m) <= 15
            turn(identity,m)
        assert p == identity[-e:]+identity[:-e]
        # These are target labels. Positive marked arrows end in the second bin.
        assert {9,12,15} <= set(p[:e]) and not {0,3,6}.intersection(p[:e])
        bank[e,a,b] = left,tuple(right)
        ia,ib = (ORDERS.index(tuple(o.index(v) for v in IDENTITY)) for o in (ORDERS[a],ORDERS[b]))
        bank[18-e,ib,ia] = tuple(right),left
    assert len(bank) == 13*36
    return bank


def cycles(g):
    remaining = {i for i,j in enumerate(g) if i != j}
    while remaining:
        i = min(remaining)
        row = []
        while i in remaining:
            row.append(i)
            remaining.remove(i)
            i = g[i]
        yield row


def common_orders(bank,cycle,quotas,internal):
    """Minimize the finite prices around a cycle by conditioning on its last order."""
    best = None
    for last in range(6):
        states = {last:(0,())}
        for j,i in enumerate(cycle):
            prev = cycle[j-1]
            dest = {}
            for s in ([last] if j == len(cycle)-1 else range(6)):
                choices = []
                for u,(charge,orders) in states.items():
                    t = ORDERS.index(tuple(internal[prev][v] for v in ORDERS[u]))
                    choices.append((charge+bank.entries[quotas[i],s,t][0],orders+(s,)))
                dest[s] = min(choices)
            states = dest
        if best is None or states[last] < best:
            best = states[last]
    assert best[0] <= 3*len(cycle)+3+6*sum(quotas[i] != 3 for i in cycle)
    return dict(zip(cycle,best[1]))


def signed_quota(g,b,whole_fixed=False):
    moved = [i for i,v in enumerate(g) if i != v]
    fixed = [i for i,v in enumerate(g) if i == v]
    w = b-3*sum(i<v for i,v in enumerate(g))
    assert 0 <= w <= 6*len(moved)+9*len(fixed)
    choices = []
    for free in range(0,9*len(fixed)+1,3 if whole_fixed else 1):
        need = w-free-3*len(moved)
        if abs(need) <= 3*len(moved):
            choices.append(((abs(need)+2)//3, bool(need%3), abs(need), free, need))
    _,_,_,free,need = min(choices)
    q = {}
    for i in moved:
        v = max(-3,min(3,need))
        q[i] = 3+v
        need -= v
    for i in fixed:
        q[i] = min(9,free)
        free -= q[i]
    return q


@cache
def stationary_word(width,e):
    return tuple(rectangle(width-e,e,0)) if 0 < e < width else ()


def stationary_choice(m,f,p,b,width):
    best = None
    for e in range(b%3,width+1,3):
        rest = b-3*p-e
        if not 0 <= rest <= 6*m+9*f:
            continue
        changed = max(0,(3*m-rest)//3,(rest-3*m-9*f)//3)
        cost = 3*len(stationary_word(width,e))-e*(width-e)
        row = (6*changed+cost,e)
        if best is None or row < best:
            best = row
    assert best is not None
    return best


def mixed_middle(w,b,widths):
    n = len(w)
    lengths,source,lo,hi = {},[],[],[]
    j = 0
    for k in widths:
        values = w[j:j+k]
        y = (values[0]-b)%n
        assert values == list(range(values[0],values[0]+k)) and y+k <= n
        lengths[y] = k
        source.append(y)
        (lo if values[0]<b else hi).append(y)
        j += k
    front = gather(source,sorted(lo),lengths)
    back = gather(sorted(source),hi,lengths)
    assert all(a%3 == 0 or k%3 == 0 for _,a,k in front+back)
    word = [m for start,a,k in front for m in rectangle(a,k,start)]
    rear = [m for start,a,k in back for m in rectangle(a,k,start)]
    word += list(shifted(undo(rear),b,n))
    assert 3*len(word) == sum(outgoing_counts(w))
    return word


def build(bank,pairs,g,internal,b,buffer=0):
    """Construct a physical sorting word at every ordinary offset."""
    r,n = len(g),9*len(g)+buffer
    b %= n
    assert sorted(g) == list(range(r)) and all(tuple(o) in ORDERS for o in internal)
    assert all(tuple(internal[i]) == IDENTITY for i,j in enumerate(g) if i==j)
    rows = list(cycles(g))
    if not rows:
        return rotation_word(n,b)
    m = sum(map(len,rows))
    q = sum(abs(i-v) for i,v in enumerate(g))-inversions(g)
    special = not buffer and m == r and 2*q == m and abs(2*b-n) in (2,4)
    if not buffer and r == 2 and 3 <= b <= 15:
        special = True
    if special:
        seam = next(i for i in range(r-1) if g[i]==i+1 and g[i+1]==i)
        a,bb = (ORDERS.index(tuple(internal[i])) for i in (seam,seam+1))
        e = b-9*(r-2)//2
        fword,tword = pairs[e,a,bb]
        loc = list(range(18))
        for v in fword:
            turn(loc,v)
        special_lower = set(loc[:e])
        quotas = {i:3 for i in range(r)}
    elif buffer:
        assert buffer >= 7
        p = sum(i<v for i,v in enumerate(g))
        _,e = stationary_choice(m,r-m,p,b,buffer)
        quotas = signed_quota(g,b-e,whole_fixed=True)
    else:
        quotas = signed_quota(g,b)
    orders = {}
    for row in rows:
        if not special or seam not in row:
            orders.update(common_orders(bank,row,quotas,internal))
    relative,wind,front,back,widths = [],[],[],[],[]
    charge = 0
    for i,j in enumerate(g):
        lo = 9*i
        if special and i in (seam,seam+1):
            if i == seam:
                front.extend(shifted(fword,lo,n))
                back.extend(shifted(tword,b+lo,n))
                widths.extend((e,18-e))
            lower = {v-9*(i-seam) for v in special_lower}
        elif i == j:
            lower = set(range(quotas[i]))
            widths.extend((3,3,3))
        else:
            prev = g.index(i)
            t = ORDERS.index(tuple(internal[prev][v] for v in ORDERS[orders[prev]]))
            cost,fw,bw,lower = bank.words(quotas[i],orders[i],t)
            charge += cost
            front.extend(shifted(fw,lo,n))
            back.extend(shifted(bw,b+lo,n))
            lower.update(k for k in (0,3,6) if i<j)
            widths.extend((3,3,3))
        for k in range(9):
            relative.append(9*j+3*internal[i][k//3] if k%3==0 else lo+k)
            wind.append(int(k in lower))
    if buffer:
        origin = 9*r
        front.extend(shifted(stationary_word(buffer,e),origin,n))
        relative.extend(range(origin,n))
        wind.extend(int(j >= buffer-e) for j in range(buffer))
        widths.extend(k for k in (e,buffer-e) if k)
    assert sum(wind) == b
    w = [v+b-n*s for v,s in zip(relative,wind)]
    tar = inverse_lift(apply_affine(list(range(n)),back))
    remaining = [target(tar,v) for v in apply_affine(w,front)]
    phys = [(v+b)%n for v in relative]
    area = b*(n-b)-9*q+sum(map(inversions,internal))
    assert sum(outgoing_counts(w)) == area
    paid = 3*(len(front)+len(back))+sum(outgoing_counts(remaining))
    if special:
        limit = b*(n-b)-9*(q-1)+charge+3*(len(fword)+len(tword))-e*(18-e)
        assert paid == limit
        middle = mixed_middle(remaining,b,widths)
    elif buffer:
        local = 3*len(stationary_word(buffer,e))-e*(buffer-e)
        assert paid == b*(n-b)-9*q+charge+local
        middle = mixed_middle(remaining,b,widths)
    else:
        assert paid == b*(n-b)-9*q+charge
        middle = triple_word([v%n for v in remaining])
    word = front+middle+undo(back)
    for v in word:
        turn(phys,v,True)
    assert phys == list(range(n)) and len(word) <= (n*n//4+4)//3, (g,internal,b,len(word))
    return word


def exterior():
    finite = []
    for r in range(3,16):
        n = 9*r
        threshold = n/6+4
        candidates = [int(threshold**2)]
        for a in range(1,n//2+1):
            for residue in range(3):
                first = [i for i in range(n-a) if i%3 != residue]
                last = [i for i in range(n-a,n) if i%3 != residue]
                z = sum(v-u<a for u,v in combinations(first,2))+sum(v-u<n-a for u,v in combinations(last,2))
                candidates.append(int(max(0,threshold-a)**2)+n//3+z)
        finite.append(min(candidates))
        if r >= 4:
            top = n*n//4
            assert top-min(candidates)+(16*n+204)//9 <= 3*((top+4)//3)
    least,count = 1000,0
    for g in permutations(range(3)):
        m = sum(i!=j for i,j in enumerate(g))
        p = sum(i<j for i,j in enumerate(g))
        for orders in product(*(ORDERS if i!=j else (IDENTITY,) for i,j in enumerate(g))):
            relative = local_physical(g,orders)
            for b in range(27):
                if 3*p <= b <= 3*p+6*m+9*(3-m):
                    continue
                x = [(v+b)%27 for v in relative]
                least = min(least,182-sum(outgoing_counts(minimum_lift(x))))
                count += 1
    assert (count,least) == (3996,72)
    return finite,count,least


def local_physical(g,orders):
    return [9*g[i]+3*orders[i][k//3] if k%3==0 else 9*i+k for i in range(len(g)) for k in range(9)]


def check_stationary_parameters():
    count = 0
    worst = -1000
    for w in range(7,21):
        for f in range(2):
            if 9*f+w >= 21:
                continue
            for m in range(2,43):
                n = 9*(m+f)+w
                cap = 3*((n*n//4+4)//3)
                for p in range(1,m):
                    if abs(2*p-m) > 18:
                        continue
                    for b in range(n//2-5,n//2+6):
                        if abs(2*b-n) >= 10 or not 3*p <= b <= 3*p+6*m+9*f+w:
                            continue
                        allowance,_ = stationary_choice(m,f,p,b,w)
                        margin = 2*(b*(n-b)+allowance-cap)-9*abs(2*p-m)-3*(m%2)
                        worst = max(worst,margin)
                        count += 1
    assert worst == 0
    return count


def stationary_exterior():
    def near(sites,limit):
        l = total = 0
        for j,v in enumerate(sites):
            while v-sites[l] >= limit:
                l += 1
            total += j-l
        return total
    count = 0
    margin = 1000
    for n in range(25,84):
        for r in range(2,(n-7)//9+1):
            base = n-6*r+8  # twice the guaranteed distance from the central offset
            top = n*n//4
            need = (16*n+204)//9-(3*((top+4)//3)-top)
            gap = base*base//4
            for cut in range(n):
                blanks = [i for i in range(n) if (i+cut)%n >= 9*r or ((i+cut)%n)%3]
                for a in range(1,n//2+1):
                    split = n-a
                    pairs = near([v for v in blanks if v<split],a)+near([v for v in blanks if v>=split],n-a)
                    deficit = max(0,base-2*a)**2//4+(len(blanks)+1)//2+pairs
                    gap = min(gap,deficit)
                    count += 1
            margin = min(margin,gap-need)
    assert margin >= 0
    return count,margin


def replay_exterior(executable,table_directory):
    """Run the ordinary two-band constructor on the exterior inputs in one batch."""
    inputs = []
    for g in permutations(range(3)):
        p = sum(i<j for i,j in enumerate(g))
        m = sum(i!=j for i,j in enumerate(g))
        for orders in product(*(ORDERS if i!=j else (IDENTITY,) for i,j in enumerate(g))):
            z = local_physical(g,orders)
            for b in range(27):
                if not 3*p <= b <= 3*p+6*m+9*(3-m):
                    inputs.append([(v+b)%27 for v in z])
    assert len(inputs) == 3996
    rng = Random(81683)
    for r in range(2,15):
        for width in (0,7,8,9,14,19):
            n = 9*r+width
            g = list(range(r))
            while all(i==j for i,j in enumerate(g)):
                rng.shuffle(g)
            orders = [rng.choice(ORDERS) if i!=j else IDENTITY for i,j in enumerate(g)]
            z = local_physical(g,orders)+list(range(9*r,n))
            p = sum(i<j for i,j in enumerate(g))
            m = sum(i!=j for i,j in enumerate(g))
            for b in (3*p-1,3*p+6*m+9*(r-m)+width+1):
                inputs.append([(v+b)%n for v in z])
    payload = ''.join(' '.join(map(str,(len(x),*x)))+'\n' for x in inputs)
    project = Path(__file__).resolve().parent
    command = [executable,'ordered',table_directory,str(project/'stable_residue_bounds.txt'),
               str(project/'stable_order_rules.txt')]
    rows = subprocess.run(command,input=payload,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(rows) == len(inputs)
    total = 0
    for x,row in zip(inputs,rows):
        area,length,*word = map(int,row.split())
        n = len(x)
        assert area == sum(outgoing_counts(minimum_lift(x)))
        assert len(word) == length <= (n*n//4+4)//3
        for move in word:
            turn(x,move,True)
        assert x == list(range(n))
        total += length
    return len(rows),total


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exterior',nargs=2,metavar=('STABLE_PACKETS_EXECUTABLE','TABLE_DIRECTORY'))
    args = parser.parse_args()
    bank,pairs = NineSiteBank(),pair_words()
    print('Nine-site matrix entries and eighteen-site two-cut charts:',len(bank.entries),len(pairs),flush=True)
    rng = Random(97481)
    cases = []
    for r in range(2,18):
        for _ in range(9):
            g = list(range(r))
            rng.shuffle(g)
            if not any(i!=j for i,j in enumerate(g)):
                continue
            m = sum(i!=j for i,j in enumerate(g))
            p = sum(i<j for i,j in enumerate(g))
            orders = [rng.choice(ORDERS) if i!=j else IDENTITY for i,j in enumerate(g)]
            for b in {rng.randrange(3*p,3*p+6*m+9*(r-m)+1),9*r//2,9*r//2+1}:
                cases.append((g,orders,b))
    for r in (4,6,8,10,12):
        for g in ([i^1 for i in range(r)], list(reversed(range(r)))):
            orders = [rng.choice(ORDERS) for _ in g]
            for delta in (-2,-1,1,2):
                cases.append((g,orders,9*r//2+delta))
    sizes = [len(build(bank,pairs,*case)) for case in cases]
    print('Complete labeled words and turns:',len(sizes),sum(sizes),flush=True)
    print('Exterior minima, 27-site count and least deficit:',*exterior())
    buffered = []
    for r in range(2,17):
        for w in range(7,25):
            g = list(range(r))
            rng.shuffle(g)
            if not any(i!=j for i,j in enumerate(g)):
                continue
            internal = [rng.choice(ORDERS) if i!=j else IDENTITY for i,j in enumerate(g)]
            m = sum(i!=j for i,j in enumerate(g))
            p = sum(i<j for i,j in enumerate(g))
            for b in {(9*r+w)//2, rng.randrange(3*p,3*p+6*m+9*(r-m)+w+1)}:
                buffered.append(len(build(bank,pairs,g,internal,b,buffer=w)))
    print('Words with a stationary interval and turns:',len(buffered),sum(buffered),flush=True)
    print('Stationary interval arithmetic cases, exterior counts and least margin:',
          check_stationary_parameters(),*stationary_exterior())
    if args.exterior:
        print('Exterior labeled words and turns:',*replay_exterior(*args.exterior))
