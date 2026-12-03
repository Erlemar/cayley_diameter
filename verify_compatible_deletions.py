"""Rebuild and exhaust the remaining height histograms for compatible minimum lifts.

Compile verify_compatible_deletions.cpp with C++17 and optimization, then pass
the executable as the sole argument. --parameters prints the search cases without
running the enumerator. --defect restricts an independent part of the calculation.
"""

import argparse
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
import subprocess

from verify_compatible_intervals import local_orders, local_ranks, possible_sizes
from verify_compatible_stages import verify as stage_parameters


def sliced_histogram(counts, n, budget):
    """Return whether these counts can pass every area test and the slab prices."""
    prefix = []
    sizes = []
    for h, count in enumerate(counts):
        prefix.append(count + (prefix[-1] if prefix else 0))
        sizes.append(3*h*count + (sizes[-1] if sizes else 0))
    upper = len(counts)-1
    for a in range(upper):
        for b in range(a+1, upper+1):
            if not counts[b]:
                continue
            height = 3*(b-a)
            zero = prefix[a]
            middle = prefix[b-1]-zero
            winding = middle+zero-height
            length = sizes[b-1]-sizes[a]-3*a*middle
            defect = height*winding-length
            demand = sum(counts[j]*max(3, 3*(j-a)-prefix[j-1]+zero) for j in range(a+1,b))
            if winding < 0 or 4*defect < 3*middle or demand > zero*winding:
                return False
    best = {0: 0}
    for b in range(1,upper+1):
        if not counts[b]:
            continue
        choices = []
        for a, paid in best.items():
            zero = prefix[a]
            middle = prefix[b-1]-zero
            if zero > 2*(n-zero):
                choices.append(paid)
            elif not middle or zero > 5*middle:
                choices.append(paid+1)
            elif zero > 2*middle:
                choices.append(paid+2)
        best[b] = min(choices)
    return best[upper] > budget


@cache
def histograms(n, zero, maximum, middle, defect, budget):
    """Counts by height in units of three, excluding the two endpoints."""
    top = maximum//3
    area = top*(middle+zero-maximum)-defect//3
    answer = []

    def distribute(height, left, weight, partial):
        if weight < height*left or weight > (top-1)*left:
            return
        if height == top:
            counts = [zero, *partial, n-zero-middle]
            if not left and not weight and sliced_histogram(counts,n,budget):
                answer.append(tuple(partial))
            return
        for count in range(left+1):
            distribute(height+1, left-count, weight-height*count, (*partial,count))

    distribute(1,middle,area,())
    return tuple(answer)


def interval_price(order, gaps, heights, maximum):
    """Guaranteed extra pairs of turns from one closed interval, with arbitrary padding."""
    target = [0]*len(order)
    for i,j in enumerate(order):
        target[j] = heights[i]
    top = maximum//3
    result = top
    for values in (heights, target):
        costs = [[100]*(top+1) for _ in range(top+1)]
        for a in range(top):
            costs[a][a+1] = 1
        for i, height in enumerate(values):
            before = gaps[i-1] if i else 0
            after = gaps[i] if i<len(gaps) else 0
            if before+after >= 2:
                costs[height//3][top] = 0
        rows = []
        for i,height in enumerate(values):
            rows.append(height//3)
            if i<len(gaps):
                rows.extend([0]*gaps[i])
        for a in range(top):
            eligible = [i for i,v in enumerate(rows) if v<=a]
            for first,last in zip(eligible,eligible[2:]):
                ceiling = min((v for v in rows[first:last+1] if v>a),default=top)
                for b in range(a+1,ceiling+1):
                    costs[a][b] = min(costs[a][b],2)
        best = [100]*top+[0]
        for a in reversed(range(top)):
            best[a] = min(costs[a][b]+best[b] for b in range(a+1,top+1))
        result = min(result,best[0])
    return result


def verify_leaves(maxima):
    totals = Counter()
    for order, components in local_orders():
        for gaps, base in local_ranks(order,components):
            for maximum in maxima:
                heights = [v+maximum*(j<i) for i,(v,j) in enumerate(zip(base,order))]
                if min(heights)<0 or max(heights)>=maximum:
                    continue
                zeros = sum(gaps)+heights.count(0)
                assert zeros>=3
                if zeros<=10:
                    assert interval_price(order,gaps,heights,maximum)<=3
                    totals[maximum]+=1
    return totals


def parameters(wanted):
    cases = [row for row in stage_parameters() if row[0]>=21 and row[4] in wanted]
    groups = defaultdict(set)
    leaf_maxima = set()
    for q,n,z,M,m,s,budget in possible_sizes(cases,wanted):
        for middle_counts in histograms(n,z,M,m,q,budget):
            if s>q+1 and 4*q//3-s<=5:
                assert 3<=budget and z<=13
                leaf_maxima.add(M)
            else:
                groups[q,s,z,M,m,budget,middle_counts].add(n)
    checked = verify_leaves(leaf_maxima)
    assert set(checked)==leaf_maxima
    print("Verified interval orientations and lower residues:", dict(sorted(checked.items())), flush=True)
    return [(q,s,z,M,m,K,min(sizes),max(sizes),*hist) for (q,s,z,M,m,K,hist),sizes in sorted(groups.items())]


def two_leaf_bound(row):
    """Apply the independent two-component proof on page 335 of the note."""
    q,s,z,maximum,m,budget = row[:6]
    if (q,s,z,maximum,m,budget) != (24,26,9,24,26,4):
        return False
    # Both leaves must have deficiency three, since the smaller types
    # were priced in verify_leaves. At deficiency three h<=9 or h=13.
    possible_sizes = [*range(2,10),13]
    winding = z+m-maximum
    for left in possible_sizes:
        for right in possible_sizes:
            if left+right > s:
                continue
            for fixed_left in range(3,z-2):
                for fixed_right in range(3,z-fixed_left+1):
                    def forward_bound(size,fixed):
                        return size//2 if fixed <= 5 else size-1
                    a = forward_bound(left,fixed_left)
                    b = forward_bound(right,fixed_right)
                    if min(fixed_left+a,fixed_right+b) <= 9:
                        continue
                    if s-winding <= a+b+s-left-right:
                        raise AssertionError("Unresolved allocation of leaf populations")
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?")
    parser.add_argument("--parameters", type=Path, metavar="FILE")
    parser.add_argument("--defect", type=int, choices=(15,18,24), action="append")
    parser.add_argument("--threads", type=int, choices=range(1,33), default=4, metavar="1..32")
    parser.add_argument("--closed-leaves", action="store_true",
                        help="Use the independent counting proof for the 554 applicable histograms.")
    args = parser.parse_args()
    if not args.binary and not args.parameters:
        parser.error("Specify the verifier or a parameter output file.")
    rows = parameters(set(args.defect or (15,18,24)))
    if args.closed_leaves:
        earlier = len(rows)
        rows = [row for row in rows if not two_leaf_bound(row)]
        print("Histograms settled by the two-leaf count:",earlier-len(rows),flush=True)
    data = "".join(" ".join(map(str,row))+"\n" for row in rows)
    print("Histogram and support cases:",dict(sorted(Counter(r[0] for r in rows).items())), flush=True)
    if args.parameters:
        args.parameters.write_text(data)
    if args.binary:
        binary = args.binary.resolve()
        subprocess.run([binary,"--audit"],check=True)
        subprocess.run([binary,str(args.threads)],input=data,text=True,check=True)


if __name__ == "__main__":
    main()
