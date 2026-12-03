"""Exact circular adjacent extrema for any prescribed images of consecutive source blocks."""
from collections import defaultdict
from itertools import permutations

from verify_fixed_label_bound import q_value


def chart_order(widths, labels, offset):
    """The unique minimum-defect relative order when target labels are shifted by -offset."""
    n = sum(widths)
    if min(widths) < 1 or len(labels) != n:
        raise ValueError('The source blocks must partition the circle.')
    starts = []
    owner = []
    for block, width in enumerate(widths):
        starts.append(len(owner))
        owner.extend([block]*width)
    if sorted(labels) != owner:
        raise ValueError('Each target class must have its specified source width.')
    left = [[] for _ in widths]
    right = [[] for _ in widths]
    relative = [-1]*n
    for j in reversed(range(n)):
        block = labels[(j+offset) % n]
        if owner[j] == block:
            relative[j] = j
        elif j < starts[block]:
            left[block].append(j)
        else:
            right[block].append(j)
    for block, start in enumerate(starts):
        available = iter(left[block]+right[block])
        for i in range(start,start+widths[block]):
            if relative[i] < 0:
                relative[i] = next(available)
    return tuple(relative)


def fast_defect(order):
    """Footrule minus inversions, using a prefix sum of the already seen targets."""
    n = len(order)
    tree = [0]*(n+1)
    defect = 0
    for i,v in enumerate(order):
        j = v+1
        seen_before = 0
        while j:
            seen_before += tree[j]
            j -= j & -j
        defect += abs(v-i)-i+seen_before
        j = v+1
        while j <= n:
            tree[j] += 1
            j += j & -j
    return defect


def widths_and_scores(widths, labels):
    n = len(labels)
    for shift in range(n):
        defect = fast_defect(chart_order(widths,labels,shift))
        yield shift, shift*(n-shift)-defect


def maximum(widths, labels):
    return max(score for _,score in widths_and_scores(widths,labels))


def exhaustive():
    from collections import deque
    groups = extremizers = 0
    for n in range(2,8):
        identity = tuple(range(n))
        distance = {identity: 0}
        queue = deque([identity])
        while queue:
            p = queue.popleft()
            for i in range(n):
                q = list(p)
                j = (i+1)%n
                q[i],q[j] = q[j],q[i]
                key = tuple(q)
                if key not in distance:
                    distance[key] = distance[p]+1
                    queue.append(key)
        defects = {p:q_value(p) for p in distance}
        assert all(fast_defect(p)==v for p,v in defects.items())
        for cuts in range(1 << (n-1)):
            ends = [0]+[j+1 for j in range(n-1) if cuts >> j & 1]+[n]
            widths = tuple(b-a for a,b in zip(ends,ends[1:]))
            subsets = defaultdict(list)
            for p in distance:
                labels = [0]*n
                for block, (a,b) in enumerate(zip(ends,ends[1:])):
                    for j in p[a:b]:
                        labels[j] = block
                subsets[tuple(labels)].append(p)
            for labels, boards in subsets.items():
                optimum = min(map(defects.__getitem__,boards))
                best = chart_order(widths,labels,0)
                assert [p for p in boards if defects[p]==optimum] == [best]
                if n > 6 and len(widths)>3:
                    continue
                true_max = max(map(distance.__getitem__,boards))
                candidates = set()
                for shift in range(n):
                    relative = chart_order(widths,labels,shift)
                    if shift*(n-shift)-defects[relative] == true_max:
                        candidates.add(tuple((v+shift)%n for v in relative))
                assert candidates == {p for p in boards if distance[p]==true_max}
                groups += 1
                extremizers += len(candidates)
    print('Exact metric maxima over', groups, 'target partitions,', extremizers, 'maximizing boards.')


def examples():
    n = 21
    maxima = []
    for bins in permutations(range(3)):
        labels = tuple(bins.index(j//7) for j in range(n))
        maxima.append(maximum((7,7,7),labels))
    assert maxima == [63,103,103,103,103,103]
    print('Three aligned bins of seven in lexicographic coarse order', maxima)
    translated = [maximum((7,7,7),tuple(((j-shift)%21)//7 for j in range(21)))
                  for shift in range(11)]
    assert translated == [63,71,78,84,90,95,99,103,106,108,110]
    print('Translated triple of seven-site blocks, adjacent maxima', translated)
    offsets = []
    for shift in range(n//2+1):
        labels = tuple(int((j-shift)%n>=7) for j in range(n))
        offsets.append(maximum((7,14),labels))
    assert offsets == [103,103,103,103,104,105,106,107,108,109,110]
    print('Seven-site interval at each unsigned offset', offsets)
    for count, width in ((3,7),(7,3),(20,20),(25,40)):
        n = count*width
        labels = tuple(j%count for j in range(n))
        scores = list(widths_and_scores((width,)*count,labels))
        four_turn = max((45*d+min(5*(16*(n-1)+220),67*n+1046+13*abs(2*s-n)))//135
                        for s,d in scores)
        print('Source blocks, ranks per block, adjacent maximum, four-turn upper bound',
              count,width,max(d for _,d in scores),four_turn,flush=True)


def replay_seven_bins(filename):
    """Rebuild actual 21-site words from two independently recovered local front/back paths."""
    from wrapped4_general import shifted, undo
    from wrapped4_runs import rectangle
    from wrapped4_uniform_bridges import physical_action
    records = replays = moves = 0
    with open(filename) as rows:
        for line in rows:
            if not line.startswith('Sample '):
                continue
            values = iter(map(int,line.split()[1:]))
            offset,head,cut,price = (next(values) for _ in range(4))
            left,right = 7+head,14-head
            local = [next(values) for _ in range(21)]
            initial = [(7*(i//7)+v+offset)%21 for i,v in enumerate(local)]
            gather,lf,lb,rf,rb = ([next(values) for _ in range(next(values))] for _ in range(5))
            assert next(values,None) is None
            first = lf+list(shifted(rf,left,21))+rectangle(left-cut,offset-cut,cut)
            last = rectangle(right-offset+cut,cut,left-cut)+lb+list(shifted(rb,left,21))
            path = list(shifted(gather,7,21))+first+list(shifted(last,offset,21))
            assert len(path) == price
            for inverse in (False,True):
                p = [initial.index(i) for i in range(21)] if inverse else initial
                word = list(undo(path)) if inverse else path
                for mirror in (False,True):
                    source = [20-p[20-i] for i in range(21)] if mirror else p
                    steps = [(-1 if g>0 else 1)*(1+(18-abs(g))%21) for g in word] if mirror else word
                    for origin in range(21):
                        start = [(source[(i-origin)%21]+origin)%21 for i in range(21)]
                        assert physical_action(start,shifted(steps,origin,21)) == list(range(21))
                        replays += 1
                        moves += len(steps)
            records += 1
    assert records == 168
    print('Seven-bin-cut samples', records, 'signed physical replays', replays, 'four-turns', moves)


if __name__ == '__main__':
    import sys
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    if len(sys.argv)==3 and sys.argv[1]=='--words':
        replay_seven_bins(sys.argv[2])
    elif len(sys.argv)==1:
        exhaustive()
        examples()
    else:
        raise SystemExit('Usage: verify_interval_target_extrema.py [--words SAMPLE_FILE]')
