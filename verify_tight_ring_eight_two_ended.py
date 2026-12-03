"""Close the two-extra-crossing, height-two cases at population difference eight."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache

import verify_tight_ring_two_surplus as prior
from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_disordered_peaks import (
    HERE, chart, extra_charts, one_end, signed_controls, superpose,
)
from verify_tight_ring_one_surplus import component
from verify_tight_ring_peak_gaps import DIGEST, catalog, read_chart_file


@cache
def peak_charts():
    atoms = catalog()
    bank, turns, guards = read_chart_file(HERE/'two_surplus_peak_gap_charts.txt.gz', atoms, DIGEST)
    assert (len(bank), turns, guards) == (18659, 566881, 19)
    return {tuple(atoms[i] for i in ids): cost for ids, (_, _, cost, *_) in bank.items()}


@cache
def joint_price(seq):
    q, k, c = chart(seq, False)
    c = min(c, peak_charts().get(seq, 10**6))
    permutation = []
    for atom in seq:
        start = len(permutation)
        permutation.extend(start+x for x in atom)
    key = q, tuple(permutation)
    for group in (8, 'ordered-eight'):
        c = min(c, extra_charts(group).get(key, 10**6))
    for i in range(1, len(seq)):
        a, b, left = joint_price(seq[:i])
        x, y, right = joint_price(seq[i:])
        c = min(c, left+right+rectangle_cost(a,y)+rectangle_cost(x,b))
    return q, k, c


def reflected(atom):
    return tuple(len(atom)-1-x for x in reversed(prior.inverse(atom)))


def excess(ws):
    return sum(ws)-len(ws)


def compatible_ends(rights, lefts, slots, weight):
    """Index reflected overlaps and their weight, then check each hit literally."""
    h = len(next(iter(rights)))
    overlap = max(0, 2*h-slots)
    by_suffix = defaultdict(list)
    for left in lefts:
        assert len(left)==h
        shared = left[-overlap:][::-1] if overlap else ()
        by_suffix[shared, excess(left)].append(left)
    for right in rights:
        shared = right[-overlap:] if overlap else ()
        free_weight = weight-excess(right)+excess(shared)
        weights = range(free_weight+1) if slots>2*h else (free_weight,)
        for left_weight in weights:
            for left in by_suffix[shared,left_weight]:
                pair = superpose(right, left, slots, weight)
                assert pair is not None
                yield pair


def accepts(m, peak, cells, h, unused, limit, group, *, force=False, joint=False, difference=8):
    slots = len(cells)
    if force and unused==0:
        cells = [1 if x is None else x for x in cells]
    weight = difference+2-(len(peak)-2)
    for length in range(slots%3, slots+1, 3):
        for u in range(length+1):
            v = length-u
            if slots>2*h and max(0,u-h)+max(0,v-h)>slots-2*h:
                continue
            before, after = cells[slots-u:], cells[:v]
            if None in before+after:
                continue
            remaining = weight-excess(before)-excess(after)
            if length==slots and remaining:
                continue
            seq = tuple(component(x,0) for x in before)+(peak,)+tuple(component(x,0) for x in after)
            prices = (chart(seq,group),) if not joint else (
                joint_price(seq), joint_price(tuple(reflected(a) for a in reversed(seq))),
            )
            for q, k, c in prices:
                bound = 3*c-q*k if length==slots else prior.overhead(m,q,k,c,remaining,0)
                if bound<=limit:
                    return True
    return False


def replay(ordered):
    pairings = ((False,False),) if ordered else prior.DISORDER
    group = 'ordered-eight' if ordered else 8
    controls = signed_controls(8, pairings)
    failures, one_counts = one_end(8, pairings)
    counts = Counter()
    for (m,k,a,sx,sy,limit), rights in failures.items():
        lefts = failures.get((m,k,k-a,sx,sy,limit), ())
        peak = prior.ordinary_peak(k,a,sx,sy)
        assert reflected(peak)==prior.ordinary_peak(k,k-a,sx,sy)
        h = len(next(iter(rights)))
        weight = 10-k
        for slots in range(m-2, 2*h+7, 6):
            for cells, used in compatible_ends(rights,lefts,slots,weight):
                counts['compatible'] += 1
                args = m, peak, cells, h, weight-used, limit
                if accepts(*args,False):
                    counts['baseline'] += 1
                elif accepts(*args,group):
                    counts['supplement'] += 1
                elif used==weight and accepts(*args,group,force=True):
                    counts['forced'] += 1
                elif slots<=2*h and 2*(slots+2)+8<=20:
                    counts['small'] += 1
                else:
                    assert accepts(*args,False,force=True,joint=True), (m,k,a,sx,sy,cells)
                    counts['combined'] += 1
    compatible, first_open, second_open = ((43742,8325,7) if ordered else (78780,21356,33))
    assert counts['compatible']==compatible
    assert counts['baseline']==compatible-first_open
    assert counts['supplement']==first_open-second_open
    assert counts['forced']+counts['small']+counts['combined']==second_open
    print(group, 'signed boards', controls, 'one-ended lists',one_counts,
          'matched pairs and prices',dict(counts),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--pairing',choices=('all','ordered','disordered'),default='all')
    args=parser.parse_args()
    prior.verify_line_bounds(prior.attach,prior.triple_charge)
    if args.pairing!='disordered':
        replay(True)
    if args.pairing!='ordered':
        replay(False)
