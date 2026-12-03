"""Check the prefix choices and stable adjacent accounting on complete physical charts."""
from fractions import Fraction
from itertools import combinations, groupby
from random import Random

from verify_stable_rate import ordered_band_bound as H
from verify_zoned_gather import layout, placed_cost, prefix_charge, residue_table
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_shuffles import local_cost


def cut_at_six(relative):
    n = len(relative)
    fixed = [i for i,v in enumerate(relative) if i == v]
    seam = min(range(len(fixed)), key=lambda j: (fixed[(j+5) % len(fixed)]-fixed[j]) % n)
    s = fixed[seam]
    return [(relative[(s+i) % n]-s) % n for i in range(n)]


def prefix_cost(positions):
    if not positions:
        return 0
    if positions == sorted(positions) and positions[-1] < 12:
        bits = ''.join('0' if i in positions else '1' for i in range(positions[-1]+1))
        return min(H(len(positions)), 3*local_cost(bits)-sum(v-j for j,v in enumerate(positions)))
    return H(len(positions))


def run_band(rows, prefix_end, suffix_start, zones, first_band):
    """A row gives the order coordinate, original source slot and fixed status."""
    size = len(rows)
    placed = 0
    adjacent = 0
    total_excess = 0

    def take(k, method, tail=0):
        nonlocal placed, adjacent, total_excess
        group = [pos for _,pos,_ in rows[placed:placed+k]]
        old = [pos for _,pos,_ in rows[:placed]]
        active = [i-sum(v<i for v in old) for i in group]
        advances = [v-sum(u<v for u in active[:j]) for j,v in enumerate(active)]
        adjacent += sum(advances)
        if method == 'prefix':
            total_excess += prefix_cost(group)
        elif method == 'ordinary':
            total_excess += H(k)
        elif method == 'seven':
            code = 0
            for v in advances:
                code = 3*code+v % 3
            total_excess += residue_table()[7][code]
        else:
            d = k-tail
            marked = sorted((x,i) for i,x in enumerate(active[:d]))
            assert active[d:] == list(range(active[d],active[d]+tail))
            assert not marked or marked[-1][0] < active[d]
            ordered = [x for x,_ in marked]+[active[d]]
            assert ordered[0] >= 2
            gaps = [(y-x-1) % 3 for x,y in zip(ordered,ordered[1:])]
            terminal = layout([i for _,i in marked], gaps, 2+(tail-2) % 3,
                              2+(ordered[0]-2) % 3)
            total_excess += placed_cost(terminal)
        placed += k

    p = sum(c <= prefix_end for c,_,_ in rows)
    take(p,'prefix')
    stop = sum(c < suffix_start for c,_,_ in rows)
    for j,(begin,end,band) in enumerate(zones):
        finish = placed+sum(begin <= c < end for c,_,_ in rows[placed:stop])
        final = j+1 == len(zones)
        if band is not None and band != first_band:
            take((size if final else finish)-placed, 'ordinary')
            continue
        point = placed
        while point < finish:
            coord, pos, fixed = rows[point]
            if pos <= prefix_end:
                take(point+1-placed, 'ordinary')
                point = placed
                continue
            last = point+1
            if fixed:
                while last < finish and rows[last][2] and rows[last][0] == rows[last-1][0]+1:
                    last += 1
            if last-point >= 2:
                while point-placed >= 7:
                    take(7,'seven')
                take(last-placed,'anchor',last-point)
            point = last
        take((size if final else finish)-placed, 'ordinary')
    assert placed == size
    return adjacent, total_excess


def check_chart(relative, b, zoned):
    relative = cut_at_six(relative)
    n = len(relative)
    fixed = [i for i,v in enumerate(relative) if i == v]
    h = fixed[5]-5
    f = len(fixed)
    m = n-f
    assert h <= 5*m//f
    positive = {i for i,v in enumerate(relative) if v > i}
    lower = b-len(positive)
    core = fixed[6:-2]
    assert 4 <= lower <= f-4 and core
    p = [(v+b) % n for v in relative]
    adjacent = sum(outgoing_counts(minimum_lift(p)))
    defect = sum(abs(v-i) for i,v in enumerate(relative)) - sum(
        v>w for i,v in enumerate(relative) for w in relative[i+1:])
    assert adjacent == b*(n-b)-defect
    total, trials = 0, 0
    for cut in (range(len(core)) if zoned else (0,)):
        selected_core = {core[(cut+i) % len(core)] for i in range(lower-4)}
        if zoned:
            colors = [next((v for v in core if v >= i), core[0]) in selected_core
                      for i in range(fixed[5]+1,fixed[-2])]
            zones = []
            start = fixed[5]+1
            for color, group in groupby(colors):
                end = start+sum(1 for _ in group)
                zones.append((start,end,color))
                start = end
            # When the core has no strict sites, it still has at least one fixed site.
            assert 1 <= len(zones) <= 3
        else:
            zones = [(fixed[5]+1, fixed[-2], None)]
        for phase in (0,1,2):
            choices = []
            for s in combinations(fixed[:6], 2+phase):
                chosen = positive | selected_core | set(s) | set(fixed[-2:][:2-phase])
                assert len(chosen) == b
                front = sorted((relative[i],i,i==relative[i]) for i in chosen)
                back = [(i,v,i==v) for i,v in enumerate(relative) if i not in chosen]
                price = sum(prefix_cost([s for c,s,_ in rows if c<=fixed[5]]) for rows in (front,back))
                choices.append((price,front,back))
            _,front,back = min(choices)
            a,e = run_band(front,fixed[5],fixed[-2],zones,True)
            c,g = run_band(back,fixed[5],fixed[-2],zones,False)
            assert a+c == adjacent
            total += e+g
            trials += 1
    if zoned:
        bound = Fraction(35*m+670+prefix_charge(h,16),9) + Fraction((n-2*b)**2,36*(f-8))
    else:
        bound = 4*m+32+Fraction(prefix_charge(h,18),9)
    assert total <= trials*bound, (n,m,b,total,trials,bound)
    return trials


def check():
    rng = Random(21112026)
    counts = [0,0]
    for i in range(85):
        n = rng.randrange(20,85)
        m = rng.randrange(2,min(30,n-9)+1)
        sites = sorted(rng.sample(range(n),m))
        shuffled = sites[:]
        while any(x==y for x,y in zip(sites,shuffled)):
            rng.shuffle(shuffled)
        p = list(range(n))
        for s,v in zip(sites,shuffled):
            p[s] = v
        u = sum(i < v for i,v in enumerate(p))
        b = rng.randrange(u+4,u+n-m-3)
        zoned = i < 15
        counts[zoned] += check_chart(p,b,zoned)
    print('Checked phase and seam choices on 85 complete charts:',counts)


if __name__ == '__main__':
    check()
