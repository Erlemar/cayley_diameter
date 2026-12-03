"""Construct and verify sharp diameter bounds for half-turns of reversed even blocks."""

import argparse
from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import combinations, permutations
from math import comb
from pathlib import Path
from random import Random

from verify_triple_tiles import turn
from wrapped4_bridge import apply_affine
from wrapped4_general import shifted, undo
from wrapped4_intervals import check, common_cut, concatenate, insert_many, physical_word
from wrapped4_six_chord_join import build as six_chart
from wrapped4_three_chord_join import decorate, missing_crossings, skeleton, target_slots
from wrapped4_two_chord_join import permanent_two_chord_charge, two_chord_plan


def matching(arms):
    mates = []
    for size in arms:
        start = len(mates)
        mates.extend(reversed(range(start, start+2*size)))
    return tuple(mates)


def read_words():
    result = {}
    for line in Path(__file__).with_name('layered_half_turn_words.txt').read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        arms, *letters = line.split()
        p = matching(tuple(map(int, arms)))
        h = len(p)//2
        word = tuple(map(int, letters))
        assert h in (6, 9, 12) and p not in result and 3*len(word) == comb(h, 2)
        state = [min(i, mate) for i, mate in enumerate(p)]
        for letter in word:
            assert 1 <= abs(letter) <= 2*h-3
            turn(state, letter)
        assert state[:h] == state[h:]
        result[p] = word
    return result


PERFECT = read_words()


def restriction(p, start, end):
    return tuple(v-start for v in p[start:end])


@dataclass(frozen=True)
class Plan:
    charge: int
    split: int = 0
    kept: tuple = ()
    core: tuple = ()


@cache
def plan(p):
    """Find a certified upper charge, with the original starting cut fixed."""
    n = len(p)
    closed = [[b for b in range(a, n+1, 6) if all(a <= v < b for v in p[a:b])]
              for a in range(n+1)]
    options = []
    for r in closed[0]:
        if 0 < r < n:
            left, right = plan(p[:r]), plan(restriction(p, r, n))
            if left is not None and right is not None:
                options.append(Plan(left.charge+right.charge, split=r))

    def choose(size, at, kept, children_charge):
        for end in closed[at]:
            if end-at == n:
                continue
            if end + 2*size-len(kept) > n:
                break
            cost = children_charge
            if end > at:
                child = plan(restriction(p, at, end))
                if child is None:
                    continue
                cost += child.charge
            if len(kept) < 2*size:
                choose(size, end+1, kept+(end,), cost)
            elif end == n:
                rank = {site: i for i, site in enumerate(kept)}
                core = tuple(rank[p[v]] for v in kept)
                if core in PERFECT:
                    own = -size
                elif size in (3, 6):
                    own = 3 if size == 3 else 0
                else:
                    continue
                options.append(Plan(cost+own, kept=kept, core=core))

    for size in (3, 6, 9, 12):
        if 2*size <= n:
            choose(size, 0, (), 0)
    return min(options, key=lambda v: v.charge, default=None)


def charge(tile):
    _, h, front, back = tile
    return 3*(len(front)+len(back))-h*h


def prepare_children(p, extra, kept):
    children = {}
    for j, (last, end) in enumerate(zip((-1,)+kept, kept+(len(p),))):
        a = last+1
        if a < end:
            inside = {d-a: t for d, t in extra.items() if a <= d <= end}
            children[j] = assemble(restriction(p, a, end), inside)
        elif a in extra:
            children[j] = extra[a]
    return children


def assemble(p, extra, choice=None):
    """Apply a plan with independently prepared charts at any of its original gaps."""
    if choice is None:
        choice = plan(p)
    assert choice is not None and (choice.split or choice.kept)
    if choice.split:
        r = choice.split
        left = assemble(p[:r], {d: t for d, t in extra.items() if d <= r})
        right = assemble(restriction(p, r, len(p)), {d-r: t for d, t in extra.items() if d > r})
        return concatenate((left, right))
    children = prepare_children(p, extra, choice.kept)
    core = choice.core
    if len(core) == 2:
        return decorate(core, children, perfect=())[0]
    if core in PERFECT or len(core) == 6:
        return decorate(core, children, perfect=PERFECT.get(core))[0]
    return six_chart(core, children)


def simple_residue_paths(target):
    inside = sorted(set(range(1, 6))-{target})
    for k in range(int(target == 0), len(inside)+1):
        for intermediate in permutations(inside, k):
            path = (0, *intermediate, target)
            yield tuple((b-a) % 6 for a, b in zip(path, path[1:]))


def rotate(p, start):
    n = len(p)
    return tuple((p[(i+start) % n]-start) % n for i in range(n))


@cache
def one_chord_ending(p):
    """Find a cut and one surviving chord. All skipped intervals use rooted charts."""
    target = -1 if len(p)//2 % 6 == 1 else 2
    for start in range(len(p)):
        row = rotate(p, start)
        for a, b in enumerate(row):
            if a >= b:
                continue
            cost = -1
            for left, right in ((0, a), (a+1, b), (b+1, len(p))):
                if left == right:
                    continue
                if (right-left) % 6 or any(not left <= v < right for v in row[left:right]):
                    break
                child = plan(restriction(row, left, right))
                if child is None:
                    break
                cost += child.charge
            else:
                if cost <= target:
                    return start, Plan(cost, kept=(a, b), core=(1, 0))
    raise ValueError('No certified one-chord ending')


def rebase(p, extra, start):
    """Choose the seam immediately before the retained site, after its attachments."""
    at = start+sum(len(tile[0]) for d, tile in extra.items() if d <= start)
    gaps = dict(extra)
    end = gaps.pop(len(p), None)
    if end is not None:
        gaps[0] = concatenate((end, gaps[0])) if 0 in gaps else end
    rotated = {(d-start) % len(p) or len(p): tile for d, tile in gaps.items()}
    return rotate(p, start), rotated, at


def before_attachments(p, extra, start):
    row, gaps, at = rebase(p, extra, start)
    last = gaps.pop(len(p), None)
    if last is not None:
        gaps[0] = last
        at -= len(last[0])
    size = len(p)+sum(len(tile[0]) for tile in gaps.values())
    return row, gaps, at % size


def arm_gaps(arms):
    cuts, at = {0}, 0
    for a in arms:
        cuts.update((at+a, at+2*a))
        at += 2*a
    return tuple(sorted(cuts-{at}))


@cache
def terminal_words():
    literals, anchors = {}, {}
    for filename, table in (('layered_half_turn_endings.txt', literals),
                            ('layered_five_chord_anchors.txt', anchors)):
        for line in Path(__file__).with_name(filename).read_text().splitlines():
            if not line or line.startswith('#'):
                continue
            shape, *fields = line.split()
            arms = tuple(map(int, shape))
            numbers = tuple(map(int, fields))
            h = sum(arms)
            if table is literals:
                start, *word = numbers
                tile = (rotate(matching(arms), start), h, word, undo(word))
                check(tile)
                assert charge(tile) <= (2 if h % 6 == 2 else -1)
                assert all(common_cut(tile, (d-start) % (2*h)) for d in arm_gaps(arms))
                assert arms not in literals
                literals[arms] = start, tile
            else:
                d, start, after, *word = numbers
                assert h == 5 and d in arm_gaps(arms) and after in (0, 1)
                pick = (d-start) % 10
                gaps = tuple(sorted((v-start) % 10 for v in arm_gaps(arms)))
                row, src = skeleton(rotate(matching(arms), start), gaps,
                                    (pick,), (pick,) if after else ())
                assert 3*len(word)-missing_crossings(row) == 2
                assert target_slots(row, word, False, src) is not None
                assert (arms, d) not in anchors
                anchors[arms, d] = start, after, word
    return literals, anchors


def protected_shapes(residue):
    for largest in range(2, 6):
        end = (residue-largest) % 6
        for tail in simple_residue_paths(end) if end else ((),):
            if all(a <= largest for a in tail):
                yield (largest, *tail)


@cache
def two_chord_ending(p):
    best = None
    for start in range(len(p)):
        row = rotate(p, start)
        chords = [(a, b) for a, b in enumerate(row) if a < b]
        for pair in combinations(chords, 2):
            kept = tuple(sorted(v for chord in pair for v in chord))
            ranks = {v: i for i, v in enumerate(kept)}
            core = tuple(ranks[row[v]] for v in kept)
            cost, gaps = 0, []
            for j, (last, b) in enumerate(zip((-1,)+kept, kept+(len(p),))):
                a = last+1
                if a == b:
                    continue
                if (b-a) % 6 or any(not a <= v < b for v in row[a:b]):
                    break
                sub = plan(restriction(row, a, b))
                if sub is None:
                    break
                cost += sub.charge
                gaps.append(j)
            else:
                cost += permanent_two_chord_charge(core, tuple(gaps))
                if best is None or cost < best[1].charge:
                    best = start, Plan(cost, kept=kept, core=core)
    if best is None:
        raise ValueError('No certified two-chord ending')
    return best


def finish_two_chords(core, children):
    if not children:
        raise ValueError('A positive child is required for the two-chord terminal.')
    # Keep distinct endpoint packets when the selected original seam separates them.
    charts = [(core, children, 0)]
    charts.extend(rebase(core, children, t) for t in range(4))
    for excess in (2, 5):
        for row, gaps, at in charts:
            receipt = two_chord_plan(row, tuple(sorted(gaps)), excess)
            if receipt is not None:
                return decorate(row, gaps, plan=receipt)[0], at
    raise ValueError('No two-chord packet lift at this charge')


def finish_residue_two(arms, extra):
    p = matching(arms)
    literals, anchors = terminal_words()
    if arms in literals:
        start, base = literals[arms]
        _, gaps, at = before_attachments(p, extra, start)
        return insert_many(base, gaps.items()), at
    for d in sorted(extra):
        key = arms, d % len(p)
        if key in anchors:
            start, after, word = anchors[key]
            core, gaps, at = before_attachments(p, extra, start)
            pick = (d-start) % len(p)
            row, src = skeleton(core, tuple(sorted(gaps)), (pick,), (pick,) if after else ())
            ordered, dst = target_slots(row, word, False, src)
            receipt = (pick,), word, False, src, ordered, dst, 2
            return decorate(core, gaps, plan=receipt)[0], at
    start, choice = two_chord_ending(p)
    row, gaps, at = rebase(p, extra, start)
    children = prepare_children(row, gaps, choice.kept)
    tile, cut = finish_two_chords(choice.core, children)
    return tile, (at+cut) % len(tile[0])


def layered_chart(arms):
    """Return the chart and its physical starting seam in the input circle."""
    assert arms and min(arms) > 0 and sum(arms) != 2
    reduced, extra = [], {}
    at = 0
    six = matching((6,))
    for a in arms:
        blocks, r = divmod(a, 6)
        nested = None
        for _ in range(blocks):
            nested = decorate(six, {6: nested} if nested else {}, perfect=PERFECT[six])[0]
        if nested:
            d = at+r
            extra[d] = concatenate((extra[d], nested)) if d in extra else nested
        if r:
            reduced.append(r)
            at += 2*r
    protect = int(sum(arms) % 3 == 2 and max(reduced, default=0) >= 2)
    origin = 0
    if protect:
        first = reduced.index(max(reduced))
        _, extra, origin = before_attachments(matching(reduced), extra, 2*sum(reduced[:first]))
        reduced = reduced[first:]+reduced[:first]
    while reduced:
        seen = {0: protect}
        residue = 0
        for stop, r in enumerate(reduced[protect:], protect+1):
            residue = (residue+r) % 6
            if residue in seen:
                start = seen[residue]
                break
            seen[residue] = stop
        else:
            residue = sum(reduced) % 6
            assert residue and len(reduced) <= 5+protect
            p = matching(reduced)
            if residue == 3:
                return assemble(p, extra), 0
            if residue in (2, 5):
                tile, cut = finish_residue_two(tuple(reduced), extra)
                return tile, (origin+cut) % len(tile[0])
            start, choice = one_chord_ending(p)
            row, gaps, at = rebase(p, extra, start)
            return assemble(row, gaps, choice), at
        left = 2*sum(reduced[:start])
        width = 2*sum(reduced[start:stop])
        inside = {d-left: t for d, t in extra.items() if left <= d <= left+width}
        removed = matching(reduced[start:stop])
        # If the last return surrounds a single four-site block, an optimal
        # terminal can use both that block and the return's original endpoints.
        if (protect and reduced[0] == 2 and start == 1 and stop == len(reduced)
                and max(arms) < 6 and plan(removed).charge == 0):
            tile, cut = finish_residue_two(tuple(reduced), extra)
            return tile, (origin+cut) % len(tile[0])
        tile = assemble(removed, inside)
        extra = {(d if d < left else d-width): t for d, t in extra.items()
                 if d < left or d > left+width}
        extra[left] = tile
        del reduced[start:stop]
    return extra[0], 0


def layered_word(arms):
    if sum(arms) >= 6 and sum(arms) % 3 == 2 and all(k == 1 for k in arms):
        from wrapped4_alternating import alternating_word
        return alternating_word(sum(arms), sum(arms)-1)
    chart, at = layered_chart(arms)
    return list(shifted(physical_word(chart), at, len(chart[0])))


def final_certificate(arms, target):
    literals, anchors = terminal_words()
    if arms in literals:
        assert charge(literals[arms][1]) <= target
        return 'guarded word'
    if all((arms, d) in anchors for d in arm_gaps(arms)):
        assert sum(arms) == 5 and target == -1
        return 'five chords with a child'
    assert two_chord_ending(matching(arms))[1].charge <= target
    return 'two retained chords'


def replay_last_residue(arms):
    h = sum(arms)
    assert h >= 6 and h % 3 == 2
    word = layered_word(arms)
    board = [(h+v) % (2*h) for v in matching(arms)]
    for m in word:
        turn(board, m, cyclic=True)
    assert board == list(range(2*h))
    t = sum(a//6 for a in arms)
    signed_charge = 2 if h % 6 == 2 else -1
    assert 3*len(word) <= h*h+signed_charge-6*max(0, t-1)
    return len(word)


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    total = turns = 0
    for residue, expected in ((0, 325), (3, 65)):
        charges = Counter()
        for arms in simple_residue_paths(residue):
            p = matching(arms)
            choice = plan(p)
            assert choice is not None
            c = choice.charge
            assert c <= residue
            tile = assemble(p, {})
            assert tile[0] == p and charge(tile) <= c
            check(tile)
            charges[c] += 1
            total += 1
            turns += len(tile[2])+len(tile[3])
        assert sum(charges.values()) == expected
        print('Residue', residue, 'certified charges', dict(sorted(charges.items())))
    rng = Random(629)
    examples = [(6,), (6, 12), (3, 5, 3, 5, 3, 5), (5, 3, 5, 3, 5, 3)]
    for _ in range(90):
        arms = [rng.randrange(1, 16) for _ in range(rng.randrange(1, 8))]
        arms[-1] += -sum(arms) % 3
        examples.append(arms)
    for arms in examples:
        tile, at = layered_chart(arms)
        h = sum(arms)
        assert at == 0 and tile[0] == matching(arms) and tile[1] == h
        assert charge(tile) <= 3*((h//3) % 2)-6*sum(k//6 for k in arms)
        check(tile)
        total += 1
        turns += len(tile[2])+len(tile[3])
    # Exercise attachments whose front and back perform different permutations.
    for target in (0, 3):
        for arms in rng.sample(list(simple_residue_paths(target)), 15):
            p = matching(arms)
            children = {}
            for d in rng.sample(range(len(p)+1), 3):
                front, back = [rng.choice((-2, 1, 3))], [rng.choice((-1, 2, -3)), 1]
                v = apply_affine(range(6), undo(back))
                sigma = tuple(apply_affine(v[3:]+v[:3], undo(front)))
                children[d] = sigma, 3, front, back
                check(children[d])
            tile = assemble(p, children)
            assert charge(tile) <= plan(p).charge+sum(map(charge, children.values()))
            check(tile)
            total += 1
            turns += len(tile[2])+len(tile[3])
    for residue, bound in ((1, -1), (4, 2)):
        charges = Counter()
        for arms in simple_residue_paths(residue):
            p = matching(arms)
            start, choice = one_chord_ending(p)
            charges[choice.charge] += 1
            assert choice.charge <= bound
            for expanded in (arms, tuple(k+6*rng.randrange(3) for k in arms)):
                tile, at = layered_chart(expanded)
                h = sum(expanded)
                assert tile[1] == h and tile[0] == rotate(matching(expanded), at)
                assert charge(tile) <= bound-6*sum(k//6 for k in expanded)
                check(tile)
                word = layered_word(expanded)
                board = [(v+h) % (2*h) for v in matching(expanded)]
                for move in word:
                    turn(board, move, cyclic=True)
                assert board == list(range(2*h))
                total += 1
                turns += len(word)
        assert sum(charges.values()) == 65
        print('Residue', residue, 'one-chord charges', dict(sorted(charges.items())))
    for core in ((1, 0, 3, 2), (3, 2, 1, 0)):
        for mask in range(1, 32):
            antipode = tuple((i+3) % 6 for i in range(6))
            gaps = {d: (antipode, 3, (), ()) for d in range(5) if mask >> d & 1}
            tile, _ = finish_two_chords(core, gaps)
            assert charge(tile) <= 8+sum(map(charge, gaps.values()))
            check(tile)
    trials = []
    for residue, expected, bound in ((2, 106, 2), (5, 40, -1)):
        kinds = Counter()
        for arms in protected_shapes(residue):
            kind = 'four-site residual' if arms == (2,) else final_certificate(arms, bound)
            kinds[kind] += 1
            trials.extend((arms, (6, 1, 5, *arms, 2, 1, 3),
                           tuple(k+6*rng.randrange(2) for k in arms)))
        assert sum(kinds.values()) == expected
        print('Residue', residue, 'protected terminals', dict(kinds))
    neutral = [a for a in simple_residue_paths(0)
               if max(a) <= 2 and plan(matching(a)).charge == 0]
    assert len(neutral) == 12
    print('Neutral returns beside a four-site block',
          dict(Counter(final_certificate((2, *a), 2) for a in neutral)))
    for a in neutral:
        trials.extend(((2, *a), (1, 5, 2, *a), (2, *a, *a)))
    for a in ((1, 1), (1,)*5):
        assert two_chord_ending(matching(a))[1].charge <= (8 if len(a) == 2 else 5)
    trials.extend((1,)*k for k in (8, 11, 14, 17, 20, 23, 26, 29))
    for _ in range(160):
        arms = [rng.randrange(1, 17) for _ in range(rng.randint(1, 9))]
        arms[-1] += (2-sum(arms)) % 3
        trials.append(arms)
    for arms in trials:
        if sum(arms) < 6:
            continue
        turns += replay_last_residue(arms)
        total += 1
    print('Perfect witnesses', len(PERFECT), 'physical word replays', total, 'four-turns', turns)


def exhaustive(limit):
    count = moves = 0
    for h in range(6, limit+1):
        for mask in range(1 << (h-1)):
            cuts = [0]+[i for i in range(1, h) if mask >> (i-1) & 1]+[h]
            arms = tuple(b-a for a, b in zip(cuts, cuts[1:]))
            word = layered_word(arms)
            board = [(h+v) % (2*h) for v in matching(arms)]
            for m in word:
                turn(board, m, cyclic=True)
            assert board == list(range(2*h)) and len(word) <= (h*h+3)//3
            count += 1
            moves += len(word)
    print('All ordered partitions on 12 through', 2*limit, 'sites,', count,
          'labeled word replays,', moves, 'four-turns')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through-half-size', type=int, help='also replay every ordered partition up to this half-size')
    args = parser.parse_args()
    main()
    if args.through_half_size is not None:
        if args.through_half_size < 6:
            parser.error('Use a half-size of at least six.')
        exhaustive(args.through_half_size)
