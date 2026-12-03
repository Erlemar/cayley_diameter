"""Check bounded ten-run defects and the protected physical words for their growing gaps."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import gzip
from hashlib import sha256
from math import isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_eight_gap_diameter import check_arbitrary_cuts, literal_small
from verify_eight_packet_endpoints import seeds, verify_paired_word
from verify_twentyone_adjacent_layers import PROJECT, build


# Orders, orbits, quota assignments, cutoff, ordinary sorts, two-ended input,
# two-ended sorts, remaining, already covered by the six-site theorem, seeds.
CLAIMS={
    (2,6,6):(10901,2771,487696,0,481163,6533,5547,986,0,1572),
    (3,6,6):(15876,3997,5467896,0,5392083,75813,71638,4175,0,9042),
    (4,6,6):(3218,860,9315520,98,9226835,88587,86545,2042,696,2768),
    (5,6,6):(12,4,345216,91,343179,1946,1943,3,3,0),
    (2,7,8):(179364,45082,7934432,0,7926784,7648,6681,967,0,1052),
    (3,7,8):(121944,30626,41896368,0,41848886,47482,45306,2176,0,2544),
    (4,7,8):(11298,2880,31196160,4196,31129962,62002,59634,2368,266,2645),
    (1,9,10):(80186,20147,483528,4255,479270,3,3,0,0,0),
    (2,9,10):(975168,244224,42983424,568328,42413736,1360,1215,145,0,150),
    (3,9,10):(368184,92397,126399096,2902335,123488230,8531,8313,218,0,227),
    (4,9,10):(18418,4718,51105376,1630300,49465536,9540,9268,272,0,325),
    (1,11,11):(308248,77288,1854912,112243,1742669,0,0,0,0,0),
    (2,11,11):(1217790,304736,53633536,4681236,48952149,151,141,10,0,10),
    (3,11,11):(331524,83146,113743728,8794652,104948157,919,912,7,0,7),
    (4,11,11):(11994,3069,33243408,2248225,30993919,1264,1236,28,0,28),
    (1,12,13):(3099470,776170,18628080,1541128,17086952,0,0,0,0,0),
    (2,12,13):(5383237,1346614,237004064,23624104,213379945,15,15,0,0,0),
    (3,12,13):(1107348,277591,379744488,35706379,344037999,110,110,0,0,0),
    (4,12,13):(29658,7549,81770768,6278039,75492445,284,284,0,0,0),
}

NONUNIT={
    1:(41510,255060,64305,1543320,497071,1046249),
    2:(84809,315859,79423,13978448,3390747,10587701),
    3:(60744,175134,44159,60409512,10165078,50244434),
    4:(8408,20174,5298,57387936,6409004,50978932),
}

ONE_LONG={
    # direct small-support control, orders, orbits, assignments, cutoff, ordinary, two-ended.
    3:(69960,606330,151975,207901800,101620812,106280947,41),
    4:(656,35480,8875,96134000,19980142,76153734,124),
}

ONE_UNIT={
    1:(1599300,11498614,2880250,69126000,22237711,46888289,0),
    2:(1635988,9004792,2251721,396302896,91121400,305181496,0),
    3:(393666,1773066,445181,609007608,95404987,513602621,0),
    4:(14720,52356,13155,142494960,14317155,128177805,0),
}


def verify_nonunit(work,exe,f):
    expected=NONUNIT[f]
    sample=subprocess.check_output([exe,'--nonunit-control',str(f)],text=True).split()
    assert sample[:3]==['Independent','nonunit','layouts'] and int(sample[-1])==expected[0]
    out=work/f'nonunit-{f}'
    result=subprocess.check_output([exe,'--nonunit-movers',str(f),out],text=True).split()
    assert result[::2]==['Orders','orbits','assignments','cutoff','packet','residual']
    assert tuple(map(int,result[1::2]))==(*expected[1:],0)
    assert not out.read_bytes()
    print('Fixed runs',f,'direct control and complete nonunit counts',*expected,flush=True)


def verify_width_class(work,exe,f,run_flag,control_flag,expected):
    sample=subprocess.check_output([exe,control_flag,str(f)],text=True).split()
    assert sample[:3]==['Independent','mixed','layouts'] and int(sample[-1])==expected[0]
    out=work/f'quotes-{f}'
    result=subprocess.check_output([exe,run_flag,str(f),out],text=True).split()
    assert result[::2]==['Orders','orbits','assignments','cutoff','packet','residual']
    assert tuple(map(int,result[1::2]))==expected[1:]
    with out.open() as inp:
        check=subprocess.run([exe,'--price'],stdin=inp,capture_output=True,text=True,check=True)
    assert not check.stdout and check.stderr.split()==[
        'Lifted','assignments',str(expected[-1]),'two-ended','closures',str(expected[-1]),'remaining','0']
    print(run_flag,'fixed runs',f,'control and exact counts',*expected,flush=True)


def verify_group(work,exe,fixed,low,high,unit=False):
    args=list(map(str,(fixed,low,high)))
    small=subprocess.check_output([exe,'--small-cores',*args],text=True).splitlines()
    layouts=set()
    for row in small:
        q,m,*fields=map(int,row.split())
        layouts.add((q,tuple(fields[:m]),tuple(fields[m:])))
    assert len(small)==len(layouts) and layouts==literal_small(fixed,runs=10,low=low,high=high)
    check_arbitrary_cuts([(p,c) for _,p,c in sorted(layouts)[:12]],fixed)
    left=work/f'initial-{fixed}'
    command=['--moving-singletons',str(fixed)] if unit else args
    fields=subprocess.check_output([exe,*command,left],text=True).split()
    first=tuple(map(int,fields[1::2]))
    with left.open() as inp:
        result=subprocess.run([exe,'--price'],stdin=inp,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                              text=True,check=True)
    fields=result.stderr.split()
    seen,closed,remaining=map(int,(fields[2],fields[5],fields[7]))
    assert first[-1]==seen and first[2]==sum(first[3:]) and remaining==seen-closed
    rows=result.stdout.splitlines()
    assert len(rows)==remaining
    points=set();small=0;by_defect=Counter()
    for row in rows:
        _,q,m,*tail=map(int,row.split())
        by_defect[q]+=1
        if unit:
            assert m==10-fixed
            if q<=8:continue
        if m<=6:
            small+=1;continue
        # If the original packet charge still fails, q + floor(e²/4) + 4
        # is strictly less than that charge. This gives the last imbalance.
        imbalance=isqrt(4*(tail[-1]-q-5)+3)
        points.update(seeds(row,pair_requests=True,imbalance_bound=imbalance))
    counts=(*first,closed,remaining,small,len(points))
    if unit:
        expected={2:(44543,11276,1984576,0,1981318,3258,2703,555,0,90),
                  3:(10248,2585,3536280,0,3527625,8655,7607,1048,0,0)}
        assert counts==expected[fixed]
        assert by_defect==({7:360,8:104,9:88,10:2,11:1} if fixed==2 else {7:1037,8:11})
    else:
        assert counts==CLAIMS[fixed,low,high]
    print('Fixed runs',fixed,'relative defects',low,high,'counts',*counts,flush=True)
    return points


def verify_bank(points,path):
    keys=sorted(points)
    turns=grown=0
    with gzip.open(path,'rt') as words:
        for i,key in enumerate(keys):
            index,length,*word=map(int,next(words).split())
            assert index==i and length==len(word)
            grown+=verify_paired_word(*key,word);turns+=length
        assert not words.readline()
    print('Protected seed words',len(keys),'seed and enlarged turns',turns,grown,
          'SHA-256',sha256(path.read_bytes()).hexdigest(),flush=True)
    return len(keys),turns,grown


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--two-fixed-seven-eight',action='store_true')
    mode.add_argument('--three-four-fixed-seven-eight',action='store_true')
    mode.add_argument('--moving-singletons',action='store_true')
    mode.add_argument('--defects-nine-ten',action='store_true')
    mode.add_argument('--defect-eleven',action='store_true')
    mode.add_argument('--defects-twelve-thirteen',action='store_true')
    mode.add_argument('--nonunit-movers',action='store_true')
    mode.add_argument('--one-long-mover',action='store_true')
    mode.add_argument('--one-moving-singleton',action='store_true')
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.workers<1:parser.error('Worker count must be positive.')
    groups=[2,3,4,5];low=high=6
    bank='ten_relative_six_words.txt.gz'
    expected=(13382,712551,2193368)
    digest='47cb4787ac3e0e55cd3365e81e5f91f3863a126f5f7779728cba24c4f2fa7f37'
    if args.two_fixed_seven_eight:
        groups=[2];low,high=7,8;bank='ten_two_fixed_seven_eight_words.txt.gz'
        expected=(1052,53117,136059);digest='fc297621a6da07ac59aa0ffb561040aa74c5abcab7b9b2006d11e4e3722c5c33'
    elif args.three_four_fixed_seven_eight:
        groups=[3,4];low,high=7,8;bank='ten_three_four_fixed_seven_eight_words.txt.gz'
        expected=(5189,304100,904777);digest='df61b65c0b7601fe5ca9b31d193d575d7571b5708210b2116ec22fb8effe67c3'
    elif args.moving_singletons:
        groups=[2,3];low=7;bank='ten_moving_singleton_words.txt.gz'
        expected=(90,4156,10787);digest='43e4e95d6047f8be8c8bec65fb67fef70eef16bdc72527fd595095c1cd66e548'
    elif args.defects_nine_ten:
        groups=[1,2,3,4];low,high=9,10;bank='ten_relative_nine_ten_words.txt.gz'
        expected=(702,48969,119088);digest='ebb6a7ccf41a561ae121cec03ebf650d6e75034ef01ceaa04e909298b1036494'
    elif args.defect_eleven:
        groups=[1,2,3,4];low=high=11;bank='ten_relative_eleven_words.txt.gz'
        expected=(45,3983,8799);digest='521db5b506b12409347cbac18af5c8cfbc72bc9413f29d6f8ab8cb2343a3aaa9'
    elif args.defects_twelve_thirteen:
        groups=[1,2,3,4];low,high=12,13;bank=None
    with TemporaryDirectory() as tmp:
        work=Path(tmp);exe=work/'ten';build(PROJECT/'verify_ten_low_defects.cpp',exe)
        with ThreadPoolExecutor(args.workers) as pool:
            if args.nonunit_movers:
                list(pool.map(lambda f:verify_nonunit(work,exe,f),range(1,5)))
                raise SystemExit(0)
            if args.one_long_mover:
                list(pool.map(lambda f:verify_width_class(work,exe,f,'--one-long-mover','--one-long-control',
                                                          ONE_LONG[f]),ONE_LONG))
                raise SystemExit(0)
            if args.one_moving_singleton:
                list(pool.map(lambda f:verify_width_class(work,exe,f,'--one-moving-singleton','--one-unit-control',
                                                          ONE_UNIT[f]),ONE_UNIT))
                raise SystemExit(0)
            parts=list(pool.map(lambda f:verify_group(work,exe,f,low,(10-f)**2//4 if args.moving_singletons else high,
                                                       args.moving_singletons),groups))
        points=set.union(*parts)
        assert len(points)==sum(map(len,parts))
        if bank is None:
            assert not points
            print('Every assignment closes with the two-ended price or an earlier bound.',flush=True)
            raise SystemExit(0)
        assert sha256((PROJECT/bank).read_bytes()).hexdigest()==digest
        assert verify_bank(points,PROJECT/bank)==expected
