"""Certify mixed-width nine-run defect ranges using a streaming enumeration of moving orders."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_adjacent_layers import PROJECT, build


# Full censuses quoted in the research note. The eight entries give the orders,
# orbits, assignments, first two certificates, residual, two-ended sorts and
# assignments covered by the earlier defect theorem.
CLAIMS = {
    (15,16,1,-1): (3194738,800813,19219512,1052500,18167012,0,0,0),
    (15,16,2,-1): (1821392,455559,80178384,5783206,74395178,0,0,0),
    (15,16,3,-1): (130412,32933,45052344,3417904,41634439,1,1,0),
    (17,18,1,-1): (7201196,1803992,43295808,3336633,39959175,0,0,0),
    (17,18,2,-1): (3006480,751882,132331232,11867528,120463704,0,0,0),
    (17,18,3,-1): (173660,43935,60103080,5095356,55007724,0,0,0),
    (19,20,1,-1): (13945064,3492034,83808816,9255725,74553091,0,0,0),
    (19,20,2,-1): (4604376,1151403,202646928,22478177,180168751,0,0,0),
    (19,20,3,-1): (222246,56173,76844664,7274472,69570191,1,1,0),
    (15,33,1,6): (10847464,2716770,65202480,19463861,45738619,0,0,0),
    (6,39,2,5): (9095108,2274151,400250576,93675302,306574794,480,449,31),
    (6,39,3,4): (924714,232870,318566160,40175843,278388218,2099,2025,74),
    (6,37,3,1): (880626,222607,304526376,207130304,97396072,0,0,0),
    (6,39,3,2): (1968792,496880,679731840,303161140,376570700,0,0,0),
    (6,39,3,3): (1959682,493795,675511560,123046075,552465402,83,63,20),
}


def moving_units(line):
    fixed, _, m, *tail = map(int, line.split())
    p, cuts = tail[:m], tail[m:]
    starts = [0] + [i for i in range(1,m) if p[i] != p[i-1]+1 or i in cuts or p[i] in cuts]
    assert len(starts)+fixed == 9
    return sum(b-a == 1 for a,b in zip(starts,starts[1:]+[m]))


def verify(work, programs, fixed, low, high, singles):
    stream, literal, prices, compatible = programs
    case=f'{fixed}-{low}-{high}-{singles}'
    short = work / f'short-{case}'
    old_rows = work / f'old-open-{case}'
    new_rows = work / f'new-open-{case}'
    with short.open('wb') as out:
        source = subprocess.Popen([literal,'--nine-defect-control',str(fixed),str(high),str(low)],
                                  stdout=subprocess.PIPE,cwd=PROJECT)
        with source.stdout:
            for line in source.stdout:
                if singles < 0 or moving_units(line)==singles:
                    out.write(line)
        assert source.wait() == 0
    old = subprocess.check_output([prices,'--nine-refined',short,old_rows,'-1'],text=True,cwd=PROJECT).split()
    args = [stream,str(fixed),str(low),str(high),new_rows,str(singles)]
    short_counts = subprocess.check_output([*args,str(15-fixed)],text=True,cwd=PROJECT).split()
    assert tuple(int(old[i]) for i in (1,3,7,9,12,14)) == tuple(map(int,short_counts[1::2]))
    assert sorted(old_rows.read_bytes().splitlines()) == sorted(new_rows.read_bytes().splitlines())
    counts = tuple(map(int,subprocess.check_output(args,text=True,cwd=PROJECT).split()[1::2]))
    unresolved = work / f'final-{case}'
    with new_rows.open() as inp, unresolved.open('w') as out:
        result = subprocess.run([compatible],stdin=inp,stdout=out,stderr=subprocess.PIPE,text=True,check=True,cwd=PROJECT)
    fields = result.stderr.split()
    visited, closed, improved, left = (int(fields[j]) for j in (3,5,7,9))
    assert visited == counts[-1] and closed+left == visited
    remaining = [int(row.split()[1]) for row in unresolved.read_text().splitlines()]
    assert len(remaining) == left
    # The separately certified theorem (717) applies to every remaining family
    # with relative defect at most fourteen, including arbitrary fixed-gap growth.
    above = sum(q > 14 for q in remaining)
    claim = CLAIMS.get((low,high,fixed,singles))
    if claim is not None:
        assert (*counts,closed,left-above) == claim
    print('Fixed runs',fixed,'defects',low,high,'stream counts',*counts,'two-ended closures',closed,
          'earlier defect theorem',left-above,'unproved',above,flush=True)
    if above:
        raise SystemExit(f'{above} assignments above the certified defect range still need a sorting construction.')
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('low',type=int,nargs='?')
    parser.add_argument('high',type=int,nargs='?')
    parser.add_argument('--three-fixed',action='store_true',help='cover all mixed widths with three fixed runs')
    parser.add_argument('--fixed',type=int,choices=(1,2,3))
    parser.add_argument('--moving-singletons',type=int,default=-1)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    if args.workers < 1: parser.error('Choose a positive worker count.')
    if args.three_fixed:
        if args.low is not None or args.high is not None or args.fixed or args.moving_singletons!=-1:
            parser.error('--three-fixed already selects all four mixed classes.')
        cases=[(3,6,37 if s==1 else 39,s) for s in (1,2,3,4)]
    else:
        if args.low is None or args.high is None or not 6<=args.low<=args.high<=39:
            parser.error('Choose a defect range inside 6 through 39.')
        fixed = (args.fixed,) if args.fixed else (1,2,3)
        if args.moving_singletons != -1 and any(not 1 <= args.moving_singletons <= 7-f for f in fixed):
            parser.error('The mixed class requires a moving singleton and two longer runs.')
        cases=[(f,args.low,args.high,args.moving_singletons) for f in fixed]
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        programs = []
        for name in ('verify_nine_mixed_defects','verify_seven_long_runs','verify_eight_multiple_gaps',
                     'verify_nine_compatible_routes'):
            program = work/name
            build(PROJECT/(name+'.cpp'),program)
            programs.append(program)
        with ThreadPoolExecutor(args.workers) as pool:
            parts = list(pool.map(lambda case:verify(work,programs,*case),cases))
        if args.three_fixed:
            assert tuple(map(sum,zip(*parts)))==(5733814,1446152,1978335936,673513362,1304820392,2182)
        print('Total assignments',sum(part[2] for part in parts),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
