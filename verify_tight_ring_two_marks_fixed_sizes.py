"""Verify literal words and simultaneous neutral extensions for the finite two-mark cases."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from pathlib import Path

from verify_tight_ring_middle_two_marks import EXPECTED, first_stage, second_stage, two
from verify_tight_ring_two_marks_close_seven import completions, eight, ordinary_order
from verify_tight_ring_two_marks_finite import canonical
from verify_tight_ring_small_deficits import physical
from wrapped4_growth import all_cut_bounds, envelope
from wrapped4_intervals import check, concatenate, insert_physical_many


HERE = Path(__file__).resolve().parent
NEUTRAL = (1, 0)
SIX_PAIRS = (tuple(i ^ 1 for i in range(12)), 6, [-2, -5, -6, 4, -8, -9, -6, 3, -6], [6, 5, -2])
# Each entry authenticates one line per surviving cyclic order, followed by any
# additional sorting words that protect an incomparable collection of gaps.
FILES = {
    31: ('78d0a32e58e91dd23c60a1ca4edebd801feafff3e93f85bed549bfe3d3c060ef', 6316, 2055, 2055, 156414, 428),
    33: ('c116aa19f9b3803455140e0e20ee7a4d00f00448161eb67a92846c57bb1a174a', 6620, 1793, 1793, 156521, 249),
    34: ('d12d2e2eb02fecb3bbb1edfd6cb3da9639dc573f24e6f6c42980bb3601b1e275', 35142, 12147, 13041, 1236316, 2690),
    35: ('680e1bc9097e65bc666c18c50cd8599b80907455b4ae78e0ea3f28710c314857', 18930, 5089, 5378, 544320, 1409),
    36: ('1f20796f9b973405102484889fb441bd01de2d078edd96d89ac9a6369f45ea48', 13776, 3496, 3611, 381382, 718),
}


def written(parts):
    result = []
    for width, mark in parts:
        start = len(result)
        result.extend(start+v for v in two.prior.component(width, mark))
    return tuple(result)


def orient(parts, order):
    if written(parts) == order:
        return parts
    dual = tuple((k, k+1-a if a else 0) for k, a in reversed(parts))
    assert written(dual) == order
    return dual


def gaps(parts):
    """Free physical cuts in each gap after a non-neutral component, in cyclic order."""
    sites = [0]
    for width, mark in parts:
        sites.append(sites[-1] + width + 1 + bool(mark))
    result = []
    for i, part in enumerate(parts):
        if part == NEUTRAL:
            continue
        j = (i + 1) % len(parts)
        group = [sites[j]]
        while parts[j] == NEUTRAL:
            j = (j + 1) % len(parts)
            group.append(sites[j])
        result.append(group)
    return result


def protected(parts, q, moves):
    groups = gaps(parts)
    bounds = all_cut_bounds(envelope(sum(w + 1 + bool(a) for w, a in parts), moves))
    cuts = []
    for group in groups:
        cuts.append(next((s for s in group if bounds[s][0] >= s + q - len(bounds)
                          and bounds[s][1] <= s + q), None))
    mask = sum(1 << i for i, s in enumerate(cuts) if s is not None)
    return mask, cuts


def remaining(d, selected):
    parents = [p for p in first_stage(d) if min(p[0][4:6]) < 6]
    count, rows = second_stage(parents, d)
    assert (count, len(rows)) == EXPECTED[d][3:]
    states = defaultdict(dict)
    checks = Counter()
    # Two gaps of length at least six force q >= 16. Every q tested here is <= 15.
    for (b, a, x, y, g, h, u, v), (head, tail, other_head, other_tail) in rows:
        for n in selected:
            q = (n - d) // 2
            assert 2*q+d == n and q <= 15
            for first in ((g,) if g < 6 else range(g, q-3, 6)):
                other = q-4-first
                if other != h and (h < 6 or other < h or (other-h) % 6):
                    continue
                left = eight.known_gap(first, head, tail, u)
                right = eight.known_gap(other, other_head, other_tail, v)
                if left is None or right is None:
                    continue
                for one in completions(left, u):
                    for two in completions(right, v):
                        seq = canonical(((b, a),) + tuple((k, 0) for k in one) +
                                        ((x, y),) + tuple((k, 0) for k in two))
                        order = ordinary_order(seq)
                        assert len(order) == n
                        if order not in states[n]:
                            states[n][order] = orient(seq, order)
                        checks[n] += 1
    return {n: sorted(states[n].items()) for n in selected}, checks


def growing_example(q, order, word, cuts):
    n = len(order)
    positions = [c for c in cuts if c is not None]
    if not positions:
        return 0
    # Two copies in one gap and one in every other selected gap.
    pieces = [(c, concatenate([SIX_PAIRS, SIX_PAIRS]) if i == 0 else SIX_PAIRS)
              for i, c in enumerate(positions)]
    board, enlarged = insert_physical_many(order, q, word, pieces)
    copies = len(pieces) + 1
    bigger_q = q + 6*copies
    new_order = []
    at = 0
    for s, tile in sorted(pieces):
        shift = len(new_order)-at
        new_order.extend(v+shift for v in order[at:s])
        start = len(new_order)
        new_order.extend(start+v for v in tile[0])
        at = s
    shift = len(new_order)-at
    new_order.extend(v+shift for v in order[at:])
    assert board == [(v+bigger_q) % len(board) for v in new_order]
    assert len(board) == n+12*copies
    assert len(enlarged) == len(word)+2*n*copies+12*copies**2
    physical(board, enlarged)
    return len(enlarged)


def verify(n, orders, observed, grow):
    digest, assignments, seeds, expected_words, expected_turns, expected_all = FILES[n]
    assert (observed, len(orders)) == (assignments, seeds)
    data = (HERE/f'tight_ring_two_mark_fixed_{n}.txt.gz').read_bytes()
    assert sha256(data).hexdigest() == digest
    q = (n - (5 if n % 2 else 6)) // 2
    cap = (n*n+15)//12
    masks = defaultdict(set)
    tested = turns = growth_turns = 0
    samples = set()
    for line in decompress(data).decode().splitlines():
        i, mask, *word = map(int, line.split())
        assert 0 <= i < seeds and len(word) <= cap
        order, parts = orders[i]
        physical([(z+q) % n for z in order], word)
        actual, cuts = protected(parts, q, word)
        assert actual == mask and mask not in masks[i]
        masks[i].add(mask)
        if grow and mask and mask.bit_count() not in samples:
            samples.add(mask.bit_count())
            growth_turns += growing_example(q, order, word, cuts)
        tested += 1
        turns += len(word)
    assert set(masks) == set(range(seeds))
    full = 0
    for i in range(seeds):
        choices = masks[i]
        assert all(a == b or a & b != a for a in choices for b in choices)
        full += ((1 << len(gaps(orders[i][1])))-1) in choices
    assert (tested, turns, full) == (expected_words, expected_turns, expected_all)
    print('Sites', n, 'assignments', observed, 'physical seeds', seeds, 'words', tested,
          'turns', turns, 'seeds protecting every neutral gap', full,
          'enlarged controls', len(samples), 'enlarged turns', growth_turns, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--size', type=int, choices=sorted(FILES))
    parser.add_argument('--growth-controls', action='store_true')
    args = parser.parse_args()
    check(SIX_PAIRS)
    for d in (5, 6):
        selected = [n for n in sorted(FILES) if n % 2 == d % 2 and (not args.size or n == args.size)]
        if selected:
            states, visits = remaining(d, selected)
            for n in selected:
                verify(n, states[n], visits[n], args.growth_controls)
