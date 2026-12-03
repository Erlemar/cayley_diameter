"""Reconstruct and subdivide the open two-mark endpoint descriptions at differences five through seven."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json

import verify_tight_ring_height_one_two_marks as two
import verify_tight_ring_two_marks_eight as eight
import verify_tight_ring_two_marks_ten as ten

# Counts of compatible end pairs, failures of the four-piece test, failures after transfers,
# second-width refinements with a gap shorter than six, and their remaining descriptions.
EXPECTED={5:(15525,10834,3128,14354,298),6:(20062,14627,4094,22670,290),
          7:(4438,2689,738,2646,36)}


def passes(row,ends,d):
    return (ten.worst_layout(row,ends)<=two.allowance(row,d)
            or eight.covers(row,ends,d) or eight.single_between(row,ends,d))


def first_stage(d):
    all_ends=two.both_ends(two.coarse(d,ten.marked),d,ten.marked)
    four_fail=[(r,e) for r,e in all_ends if ten.worst_layout(r,e)>two.allowance(r,d)]
    open_ends=sorted((r,e) for r,e in four_fail
                     if not eight.covers(r,e,d) and not eight.single_between(r,e,d))
    assert (len(all_ends),len(four_fail),len(open_ends))==EXPECTED[d][:3]
    return open_ends


def second_stage(rows,d):
    visits=0
    residual=[]
    for row,ends in rows:
        for refined in eight.refinements(row,ends,eight.second_ends):
            visits+=1
            if not passes(row,refined,d):
                residual.append((row,refined))
    return visits,residual


def write_rows(path,rows):
    path.write_text(''.join(json.dumps(rec,separators=(',',':'))+'\n' for rec in rows))


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--difference',type=int,choices=tuple(EXPECTED),default=7)
    parser.add_argument('--write-long',type=Path,help='export the first-stage pairs with both gaps at least six')
    parser.add_argument('--write-short',type=Path,help='export the remaining short-gap second-width pairs')
    parser.add_argument('--long-shard',nargs=2,type=int,metavar=('INDEX','COUNT'),
                        help='also refine one zero-based round-robin shard of the long pairs')
    parser.add_argument('--write-shard',type=Path,help='export the second-width survivors of this long shard')
    args=parser.parse_args()
    if args.write_shard and not args.long_shard:
        parser.error('--write-shard requires --long-shard')
    d=args.difference
    two.prior.verify_line_bounds(two.prior.attach,two.prior.triple_charge)
    first=first_stage(d)
    short=[p for p in first if min(p[0][4:6])<6]
    long=[p for p in first if min(p[0][4:6])>=6]
    visits,residual=second_stage(short,d)
    assert (visits,len(residual))==EXPECTED[d][3:]
    print('Difference',d,'compatible ends, four-piece failures, transfer failures',EXPECTED[d][:3],
          'long pairs',len(long),'short second-width cases',visits,'remaining',len(residual),flush=True)
    if args.write_long:
        write_rows(args.write_long,long)
    if args.write_short:
        write_rows(args.write_short,residual)
    if args.long_shard:
        index,count=args.long_shard
        if not 0<=index<count:
            parser.error('require 0 <= INDEX < COUNT')
        selected=long[index::count]
        visits,remaining=second_stage(selected,d)
        if (d,index,count)==(7,0,1):
            widths=Counter((row[0],row[2]) for row,ends in remaining)
            assert (len(selected),visits,len(remaining))==(684,107161,371)
            assert widths=={(1,1):280,(1,2):58,(2,2):33}
            print('Negative widths of the two marks',dict(sorted(widths.items())),flush=True)
        if (d,index,count)==(6,0,256):
            assert (len(selected),visits,len(remaining))==(15,1047,7)
        print('Long shard',index,'of',count,'parents',len(selected),'refinements',visits,
              'remaining',len(remaining),flush=True)
        if args.write_shard:
            write_rows(args.write_shard,remaining)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
