"""Verify the diameter certificates for balanced lifts with a unique height-two peak."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
from gzip import decompress
from hashlib import sha256
from pathlib import Path

import verify_tight_ring_two_surplus as prior
from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_one_surplus import action_price, component
from verify_tight_ring_ordered_tiles import physical, shifted


HERE = Path(__file__).resolve().parent
SUPPLEMENTS = {
    'long-seven': ('tight_ring_middle_two_long_seven.txt.gz', 'a237af1abd0faa43f62032703992b955f1648fb0e7473e9e28d847ee4d618268', 26, 265),
    'middle-two-finite': ('tight_ring_middle_two_finite.txt.gz', 'ac403ec1bd75cda52bf79955508de33400c53b85d932fa328d27d939b70eae6e', 118, 7502),
    'close-seven': ('tight_ring_middle_two_close_seven.txt.gz', '1686274302da552199f23e546d2d5171bd82fdb86cd04821845d1e624fec71a2', 15, 318),
    'middle-phases': ('tight_ring_middle_phase_words.txt.gz', '60ef757c6a38ca99b38683f0e7ce7d53c4fdec141268350ed7374c7c0375da3c', 23, 610),
    'middle-5': ('tight_ring_middle_three_5.txt.gz', 'c83bf36f9a7872cab5f8d2023cab6f3c8bfa657cb0b4d3c525c83178601ba4c3', 160, 5131),
    'middle-6': ('tight_ring_middle_three_6.txt.gz', 'bbdcc235e5cf11e0a027d9a4536a2781eacef1ef398fe4378bfbb05b83411b89', 196, 6886),
    'middle-7': ('tight_ring_middle_three_7.txt.gz', '532df0b203422b57954230d6c35a01f81c913ef98feaa7cf98ed37118d17c22c', 21, 294),
    'three-eight': ('tight_ring_height_one_three_eight_words.txt.gz', 'df717c915fd7acfbcab3ab0b91dc0534d7a9dccda8c44c559fe7b58fd7dff9a2', 158, 2253),
    'three-nine': ('tight_ring_height_one_three_nine_words.txt.gz', '46a0c974b5812cfe0f8c33e591134be34c5e11a67badb7beb7260fcd3e1b5c68', 95, 1349),
    'three-ten': ('tight_ring_height_one_three_ten_words.txt.gz', '2ef6672d51805f85f49bda3997a198556f3be6daa28d5d14fb4fefb90a63e33d', 56, 968),
    'three-eleven': ('tight_ring_height_one_three_eleven_words.txt.gz', '3e99ebeed35062f932b3e749abf96d7463fd7ba4b71453d1edb53018b81c179d', 6, 95),
    8: ('tight_ring_two_ended_eight_words.txt.gz', 'd8c3f7d5c44e5522c8c387bd91f48bec6cd0d77c43b528fe03a2a1a105bc4232', 14516, 596436),
    'ordered-eight': ('tight_ring_two_ended_ordered_eight_words.txt.gz', '0ddf2c35728ffc1ccdda115daaa662050b2250fd331d05250c746d7d483d6f0b', 5670, 227867),
    9: ('tight_ring_two_ended_nine_words.txt.gz', 'd37dee7a55368080b1a13542002c8c4ef3c84c1d3cfa327767ca6aa9b2159c97', 3063, 121154),
    10: ('tight_ring_two_ended_ten_words.txt.gz', 'ec22e4ad3ba27ccb1c19d9a953d98b042d786df63cec1c1e4c1ef62bdaa7fd11', 778, 27081),
    11: ('tight_ring_two_ended_peak_words.txt', 'faa2d15e84f8dcc2c6bf073a0b13af17eef7c2b2d0272e1749769c970b6ff681', 15, 431),
    'ordered-ten': ('tight_ring_two_ended_ordered_ten_words.txt.gz', 'cfc1b34334490360bc15b304f7ee9be307ec0da8c0936b003c7ecf6bff5274e8', 92, 2521),
    'ordered-nine': ('tight_ring_two_ended_ordered_nine_words.txt.gz', '809091b330d5b009d64e87ff469e7517e94af868e8aba4beec68ee7e540fc7fe', 1349, 48447),
}


@cache
def extra_charts(d):
    if isinstance(d,tuple):
        combined={}
        for group in d:
            for key,price in extra_charts(group).items():
                combined[key]=min(combined.get(key,price),price)
        return combined
    filename, expected, number, turns = SUPPLEMENTS[d]
    path = HERE/filename
    data = path.read_bytes()
    assert sha256(data).hexdigest() == expected
    if path.suffix == '.gz':
        data = decompress(data)
    bank = {}
    for line in data.decode().splitlines():
        head, f, b = line.split('|')
        q, *values = map(int, head.split())
        v = tuple(values)
        n = len(v)
        front, back = tuple(map(int, f.split())), tuple(map(int, b.split()))
        assert sorted(v) == list(range(n)) and 0 < q < n and (q, v) not in bank
        assert all(1 <= abs(t) <= n-3 for t in front+back)
        physical([(x+q)%n for x in v], list(front)+list(shifted(back,q,n)))
        bank[q,v] = len(front)+len(back)
    assert (len(bank),sum(bank.values())) == (number,turns)
    return bank


@cache
def chart(sequence, supplement):
    v = []
    q = 0
    for atom in sequence:
        at = len(v)
        v.extend(at+x for x in atom)
        q += sum(x > i for i,x in enumerate(atom))
    v = tuple(v)
    n = len(v)
    cost = prior.price(v,q)
    if supplement:
        cost = min(cost,extra_charts(supplement).get((q,v),10**6))
    if n <= 8:
        cost = min(cost,action_price(tuple((x+q)%n for x in v)))
    for cut in range(1,len(sequence)):
        a,b,c = chart(sequence[:cut],supplement)
        x,y,z = chart(sequence[cut:],supplement)
        cost = min(cost,c+z+rectangle_cost(a,y)+rectangle_cost(b,x))
    return q,n-q,cost


def signed_allowance(m, d, sx, sy):
    n = 2*m+d
    area = m*(m+d)
    budget = (n*n//4+4)//3
    parity = (m*(n-1)+m+d+2+sx+sy)%2
    return 3*budget-area+2+3*(budget%2==parity)


def one_end(d, pairings=prior.DISORDER, terminal_price=None):
    failures = defaultdict(set)
    counters = []
    for m in range(5,11):
        initial = extended = 0
        wanted = (3,4,2)[m%3]
        for k in range(2,d+3):
            excess = d+2-k
            for a in range(1,k):
                for sx,sy in pairings:
                    peak = prior.ordinary_peak(k,a,sx,sy)
                    limit = signed_allowance(m,d,sx,sy)
                    def allows(widths):
                        seq = (peak,) + tuple(component(x,0) for x in widths)
                        q,t,c = chart(seq,False) if terminal_price is None else terminal_price(seq)
                        remaining = excess-sum(x-1 for x in widths)
                        return prior.overhead(m,q,t,c,remaining,0) <= limit
                    for widths in prior.tails(excess,0,wanted-2,d+2):
                        initial += 1
                        if (sx or sy) and prior.disordered(d,m,k,a,widths[0] if widths else 1)<=limit:
                            continue
                        if allows(widths):
                            continue
                        left = excess-sum(x-1 for x in widths)
                        for more in prior.tails(left,0,3,d+2):
                            extended += 1
                            if not allows(widths+more):
                                failures[m,k,a,sx,sy,limit].add(widths+more)
        count = sum(len(e) for key,e in failures.items() if key[0]==m)
        counters.append((initial,extended,count))
    return failures,counters


def superpose(right, left, slots, excess):
    cells = [None]*slots
    for j, w in (*enumerate(right), *((slots-1-i,x) for i,x in enumerate(left))):
        if cells[j] is not None and cells[j]!=w:
            return None
        cells[j] = w
    used = sum(x-1 for x in cells if x is not None)
    if used>excess or (None not in cells and used!=excess):
        return None
    return cells,used


def two_ends(d, failures, supplement):
    compatible = base_ok = charts_ok = forced_ok = 0
    for (m,k,a,sx,sy,limit), rights in failures.items():
        reflected = failures.get((m,k,k-a,sx,sy,limit), ())
        peak = prior.ordinary_peak(k,a,sx,sy)
        inv = prior.inverse(peak)
        assert tuple(len(inv)-1-i for i in reversed(inv)) == prior.ordinary_peak(k,k-a,sx,sy)
        excess = d+2-k
        for right in rights:
            for left in reflected:
                h = len(right)
                assert len(left)==h and m-2>=h
                for slots in range(m-2,2*h+7,6):
                    pair = superpose(right,left,slots,excess)
                    if pair is None:
                        continue
                    compatible += 1
                    cells,used = pair
                    unbounded = slots>2*h
                    def best(supplement, fill):
                        works = list(cells)
                        if fill and used==excess:
                            works = [x if x is not None else 1 for x in works]
                        bound = 10**6
                        for u in range(slots+1):
                            for v in range(slots-u+1):
                                if (slots-u-v)%3:
                                    continue
                                if unbounded and max(0,u-h)+max(0,v-h)>slots-2*h:
                                    continue
                                before, after = works[slots-u:],works[:v]
                                if None in before+after:
                                    continue
                                remaining = excess-sum(x-1 for x in before+after)
                                if u+v==slots and remaining:
                                    continue
                                seq = (tuple(component(x,0) for x in before)+(peak,)+
                                       tuple(component(x,0) for x in after))
                                q,t,c = chart(seq,supplement)
                                price = 3*c-q*t if u+v==slots else prior.overhead(m,q,t,c,remaining,0)
                                bound = min(bound,price)
                        return bound
                    if best(False,False)<=limit:
                        base_ok += 1
                    elif best(supplement,False)<=limit:
                        charts_ok += 1
                    else:
                        assert used==excess and best(supplement,True)<=limit
                        forced_ok += 1
    return compatible,base_ok,charts_ok,forced_ok


def signed_controls(d, pairings=prior.DISORDER):
    count = 0
    for k in range(2,d+3):
        for a in range(1,k):
            for sx,sy in pairings:
                for m in range(5,11):
                    # One ordinary width carries all remaining excess. Other ordinary widths are one.
                    seq = ((prior.ordinary_peak(k,a,sx,sy),component(1+d+2-k,0))+
                           (component(1,0),)*(m-3))
                    v = []
                    for atom in seq:
                        at = len(v)
                        v.extend(at+x for x in atom)
                    n = len(v)
                    assert n==2*m+d
                    board = [(x+m)%n for x in v]
                    actual = sum(x>y for i,x in enumerate(board) for y in board[i+1:])%2
                    assert actual==(m*(n-1)+m+d+2+sx+sy)%2
                    count += 1
    return count


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--difference',type=int,choices=(9,10,11))
    parser.add_argument('--pairing',choices=('all','ordered','disordered'),default='all')
    args=parser.parse_args()
    prior.verify_line_bounds(prior.attach,prior.triple_charge)
    for d in ((args.difference,) if args.difference else (9,10,11)):
        if args.pairing in ('all','ordered'):
            pairings = ((False,False),)
            controls = signed_controls(d,pairings)
            failures,counts = one_end(d,pairings)
            supplement = {9:'ordered-nine',10:'ordered-ten',11:False}[d]
            totals = two_ends(d,failures,supplement)
            if d==10:
                assert counts==[(66,0,0),(286,70,19),(1001,1982,219),(66,112,7),(286,0,0),(1001,282,30)]
                assert len(failures)==20 and totals==(2045,2018,27,0)
            elif d==11:
                assert counts==[(78,0,0),(364,0,0),(1365,450,16),(78,0,0),(364,0,0),(1365,0,0)]
                assert len(failures)==3 and totals==(8,8,0,0)
            else:
                assert counts==[(55,470,135),(220,40,19),(715,2852,728),(55,70,3),(220,0,0),(715,1189,191)]
                assert len(failures)==45 and totals==(15310,13848,1462,0)
            print('Ordered difference',d,'signed example boards',controls,'one-ended lists',counts,
                  'two-ended cases and resolutions',totals,flush=True)
        if args.pairing=='ordered':
            continue
        controls = signed_controls(d)
        failures,counts = one_end(d)
        totals = two_ends(d,failures,d)
        if d == 11:
            assert counts == [(234,235,26),(1092,375,26),(4095,1579,101),(234,0,0),(1092,10,2),(4095,1225,152)]
            assert len(failures)==39 and sum(map(len,failures.values()))==307
            assert totals == (576,570,5,1)
        elif d==10:
            assert counts == [(198,886,177),(858,1065,240),(3003,2282,382),(198,999,103),(858,837,216),(3003,2780,448)]
            assert len(failures)==130 and sum(map(len,failures.values()))==1566
            assert totals==(5162,4292,870,0)
        else:
            assert counts==[(165,480,120),(660,953,291),(2145,4891,1425),(165,635,192),(660,1533,427),(2145,5734,1612)]
            assert len(failures)==201 and sum(map(len,failures.values()))==4067
            assert totals==(22914,19514,3400,0)
        print('Disordered difference',d,'signed example boards',controls,'one-ended lists',counts,
              'two-ended cases and resolutions',totals,'supplementary charts and moves',
              len(extra_charts(d)),sum(extra_charts(d).values()),flush=True)
