"""Check the charge argument with arbitrary fixed runs and overlapping short moving runs."""

from itertools import accumulate, permutations
from random import Random

from verify_five_run_steps import replay
from wrapped4_general import shifted, undo
from wrapped4_runs import gather, rectangle


def expanded(order, widths, gap_rule):
    starts = list(accumulate(widths, initial=0))
    target = list(accumulate((widths[i] for i in order), initial=0))
    destination = [target[order.index(i)] for i in range(len(order))]
    plain = [destination[i]+j for i, w in enumerate(widths) for j in range(w)]
    common = sorted(set(starts[1:]) & set(target[1:]))
    gaps = {s: gap_rule[j % len(gap_rule)] for j, s in enumerate(common)}
    gaps[len(plain)] = max(1, gaps[len(plain)])
    occupied = []
    for i in range(len(plain)):
        occupied.append(i+sum(g for s, g in gaps.items() if s <= i))
    board = list(range(len(plain)+sum(gaps.values())))
    for i, v in enumerate(plain):
        board[occupied[i]] = occupied[v]
    return board


def check(board, do_words, unit_statistics=None):
    n = len(board)
    breaks = [i for i in range(n) if board[i] != (board[i-1]+1) % n]
    if not breaks:
        return (0,)*9
    circular = [(i, (breaks[(j+1) % len(breaks)]-i) % n) for j, i in enumerate(breaks)]
    length, start = max((w, i) for i, w in circular if board[i] == i)
    seam = (start+length) % n
    relative = [(board[(i+seam) % n]-seam) % n for i in range(n)]
    edges = [0, *(i for i in range(1, n) if relative[i] != relative[i-1]+1), n]
    runs = [(a, relative[a], b-a, relative[a]-a) for a, b in zip(edges, edges[1:])]
    assert runs[-1][2:] == (length, 0)
    short = [r for r in runs if r[2] <= 5 and abs(r[3]) >= r[2]]
    z = sum(d == 0 for _, _, _, d in runs)
    fast = [r for r in runs if abs(r[3]) >= 5 and r not in short]
    slow = [r for r in runs if 0 < abs(r[3]) < 5 and r not in short]
    slow_and_fixed = [r for r in runs if r in slow or r[3] == 0]
    two = sum(w == 2 for _, _, w, _ in slow)
    assert slow_and_fixed == sorted(slow_and_fixed, key=lambda r: r[1])
    assert 2*len(fast)+4*len(short) >= 2*z+len(slow)+two
    first = [runs[0], next(r for r in runs if r[1] == 0)]
    assert first[0] != first[1]
    if not short:
        assert all(r[2] >= 6 and abs(r[3]) >= 6 for r in first)

    inversions = sum(w*v for i, (_, x, w, _) in enumerate(runs)
                     for _, y, v, _ in runs[i+1:] if x > y)
    q = sum(w*abs(d) for _, _, w, d in runs)-inversions
    def own_max(w):
        if w == 1:
            return 14
        return 6+2*(w % 3) if w % 3 else 0
    moving_max = sum(own_max(r[2]) for r in fast+slow+short if r not in first)
    local = 0
    for item in fast+slow+short:
        _, _, w, d = item
        charge = w+max(0, w-abs(d))+2*sum(w-j for j in range(1, min(w, abs(d))))
        net = charge-(0 if item in first else 2*own_max(w))
        if item in short:
            assert charge == w*w
        elif item in fast:
            assert net >= (36 if item in first and not short else 28)
        else:
            assert net >= (-17 if w == 2 else -11)
        local += charge
    assert 2*q >= local
    penalty = sum((83, 72, 47, 56, 51)[r[2]-1] for r in short)
    separates = 2*q-local+3*len(slow)+8*two >= penalty+20
    fixed = sum(w for _, _, w, d in runs if not d)
    positive = sum(w for _, _, w, d in runs if d > 0)
    charts = words = moves = splits = 0
    quotas = range(fixed+1) if unit_statistics is not None else sorted({0, 1, fixed//2, fixed-1, fixed})
    singletons = sum(w == 1 for _, _, w, _ in runs)
    for quota in quotas:
        remaining = quota
        pieces = []
        for a, image, w, d in runs:
            if d:
                pieces.append((image, w, d > 0))
                continue
            # Reserve the terminal longest fixed run as the only possible split.
            take = remaining if a+w == n else w if remaining > length else 0
            remaining -= take
            assert 0 <= take <= w
            if take:
                pieces.append((image, take, True))
            if take < w:
                pieces.append((image+take, w-take, False))
            splits += 0 < take < w
        assert remaining == 0
        widths = {i: w for i, w, _ in pieces}
        front = gather(list(widths), sorted(i for i, _, c in pieces if c), widths)
        back = gather(sorted(widths), [i for i, _, c in pieces if not c], widths)
        b = positive+quota
        area = b*(n-b)
        assert sum(v*w for _, v, w in front+back) == area-q
        excess = 0
        for _, v, w in front+back:
            r = (v*w) % 3
            excess += 2*r+6*(min(v, w) == 1 and r != 0)+6*(v*w == 1)
        units = sum(v == w == 1 for _, v, w in front+back)
        assert units <= singletons and excess <= 10*(len(runs)-1)+4*singletons
        if unit_statistics is not None:
            unit_statistics[0] += 1
            unit_statistics[1] += units > 0
            unit_statistics[2] += units
        assert excess <= moving_max+14*z+(14 if short else 6)
        assert 2*(q-excess) >= 2*q-local+3*len(slow)+8*two-penalty-28
        if not short:
            assert 2*(q-excess) >= 4+3*len(slow)+8*two
        if separates:
            assert excess <= q+4
        charts += 1
        if do_words:
            first_word = [v for at, x, y in front for v in rectangle(x, y, at)]
            second_word = [v for at, x, y in back for v in rectangle(x, y, at)]
            word = list(shifted(first_word, seam, n))+list(shifted(undo(second_word), seam+b, n))
            assert 3*len(word) <= area-q+excess
            replay([(v+b) % n for v in board], word)
            words += 1
            moves += len(word)
    return (charts, words, moves, splits, bool(slow), two, bool(short), bool(short) and separates,
            bool(short) and separates and q < 14*(len(runs)-1)-4)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    rng = Random(6662106)
    layouts = set()
    for k in range(2, 7):
        for p in permutations(range(k)):
            for ws in ((6,)*k, (7,)*k, tuple(6+i % 3 for i in range(k))):
                for gs in ((1,), (2,), (3, 1, 2)):
                    layouts.add(tuple(expanded(p, ws, gs)))
    for _ in range(900):
        k = rng.randint(4, 13)
        p = rng.sample(range(k), k)
        ws = [rng.randint(6, 12) for _ in p]
        gs = [rng.randrange(6) for _ in p]
        layouts.add(tuple(expanded(p, ws, gs)))
    for copies in range(1, 5):
        target = [3*i+j for i in range(copies) for j in (2, 1, 0)]
        for t in range(2, 6):
            for u in range(6, 10):
                widths = [v for _ in range(copies) for v in (u, t, u+1)]
                for gaps in ((1,), (2,), (3, 2, 1)):
                    layouts.add(tuple(expanded(target, widths, gaps)))
    checks = [check(board, i % 37 == 0) for i, board in enumerate(sorted(layouts))]
    totals = list(map(sum, zip(*[r[:6] for r in checks])))
    assert all(totals)
    print('Relative layouts', len(layouts), 'quota charts, physical words and turns, split donors,',
          'layouts with slow movers, overlapping width-two movers', *totals, flush=True)
    mixed = set()
    for _ in range(4000):
        k = rng.randint(4, 15)
        p = rng.sample(range(k), k)
        ws = [rng.randint(1, 10) for _ in p]
        gs = [rng.randrange(5) for _ in p]
        board = tuple(expanded(p, ws, gs))
        if len(board) >= 12:
            mixed.add(board)
    # Exchanging a singleton and six labels leaves one disjoint short mover.
    # Reversing [6,2,7] moves the pair one place. Separate components by fixed sites.
    for copies in range(7, 13):
        target = [1, 0, *(2+3*i+j for i in range(copies) for j in (2, 1, 0))]
        widths = [1, 6]+[6, 2, 7]*copies
        for gap in (1, 2, 3):
            mixed.add(tuple(expanded(target, widths, (gap,))))
    trials = [check(board, i % 47 == 0) for i, board in enumerate(sorted(mixed))]
    totals = list(map(sum, zip(*trials)))
    assert all(totals[-3:])
    print('Mixed layouts', len(mixed), 'quota charts', totals[0], 'physical words', totals[1],
          'turns', totals[2], 'with disjoint short movers, meeting the criterion,',
          'and meeting it beyond the basic run excess', *totals[-3:], flush=True)
    sparse = set()
    for k in range(2, 7):
        for p in permutations(range(k)):
            for ws in ((1,)*k, tuple(1+i%2 for i in range(k)), tuple(1+i%3 for i in range(k))):
                for gs in ((1, 2), (2, 3, 1), (5, 1, 2)):
                    board = expanded(p, ws, gs)
                    if len(board) >= 12:
                        sparse.add(tuple(board))
    unit_statistics = [0, 0, 0]
    totals = [check(board, i%101 == 0, unit_statistics) for i, board in enumerate(sorted(sparse))]
    assert all(unit_statistics)
    print('Singleton test, charts, charts with unit pairs, unit rectangles', *unit_statistics,
          'physical words and turns', sum(v[1] for v in totals), sum(v[2] for v in totals), flush=True)
