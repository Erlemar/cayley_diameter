"""Check the stationary residues for arbitrary matchings of marked triples."""

from pathlib import Path
from random import Random

from verify_exchange_matchings import crossings, noncrossing
from verify_mobile_triples import check_ranks, compatible_ranks, finish_panels
from wrapped4_all_exchange_matchings import attach, center_sequence, centered_core, crosses, ranked
from wrapped4_exchange_intervals import (
    HARD, ORDERS, SHAPES, TWIST, ExchangePrices, adjacent_pairs, check, flat,
    guarded_pairs, inverse_key, invert, local, relative, shifted, undo,
)
from wrapped4_intervals import join_two
from wrapped4_scattered_three_blocks import stationary_word


def read_anchors(joint):
    result = {}
    path = Path(__file__).with_name('irregular_stationary_anchor_words.txt')
    singletons = path.with_name('irregular_singleton_anchor_words.txt')
    for line in (path.read_text()+singletons.read_text()).splitlines():
        n, i, j, a, b, c, *moves = map(int, line.split())
        p = moves[:c]
        l, *q = moves[c:]
        quota = 8 if n == 19 else n//2
        assert l == len(q) and 3*(l+c) <= quota*(n-quota)-1
        key = i,j,a,b
        patch = n-18
        z = tuple(range(patch))+tuple(patch+x for x in relative(key))
        tile = z,quota,p,undo(q)
        assert (patch, key) not in result
        assert all(1 <= abs(move) <= n-3 for move in p+q)
        check(tile)
        ranks = compatible_ranks(tile, [0, patch, patch+9, n])
        check_ranks(tile,ranks)
        result[patch,key] = tile,ranks
    assert set(result) == {(w,k) for w in (1,2,4) for k in joint}
    return result


def odd_root(seq):
    start = 0
    while start < len(seq):
        end = seq.index(seq[start], start+1)
        if (end-start+1) % 4 == 2:
            return start,end
        start = end+1
    raise AssertionError("An odd forest has an odd root component.")


def checked_word(bank, joint, pairs, anchors, chords, keys, spacers, w, b, short_gap=False):
    r = len(chords)
    width = w+3*sum(spacers)
    n = 18*r+width
    omitted = {i for i,key in enumerate(keys) if key in joint}
    for i in range(r):
        if i in omitted:
            j = next((j for j in sorted(omitted) if crosses(chords[i],chords[j])), None)
            if j is not None:
                omitted.difference_update((i,j))
    if not omitted or (len(omitted) % 2 == 0 and not short_gap):
        return None
    seq = center_sequence(chords, omitted)
    first,last = odd_root(seq) if len(omitted) % 2 else (0, seq.index(seq[0], 1))
    selected = keys[seq[first]]
    patch = w if short_gap else (0 if n % 3 == 0 else n % 6)
    if patch:
        assert patch in (1,2,4) and 2*b == n
        host = anchors[patch,selected]
        stationary = b-9*(r-1)-host[0][1]
        assert 0 <= stationary <= width-patch and stationary % 3 == 0
        tail, extra_quota = w-patch, 0
    else:
        assert b % 3 in (1,2) and w % 3 == 0
        delta = 1 if b % 3 == 1 else -1
        tile = (local(bank, joint, selected, 8) if delta == -1
                else invert(local(bank, joint, inverse_key(selected), 8)))
        host = ranked(tile)
        assert 3*(len(tile[2])+len(tile[3]))-tile[1]*(18-tile[1]) <= 1
        need = b-9*r-delta
        extra_quota = next(e for e in range(3,w,3) if 0 <= need-e <= width-w)
        stationary,tail = need-extra_quota,0
    child_charge = 0
    for d, indices in ((patch+18, seq[last+1:]), (patch+9, seq[first+1:last]),
                       (patch, seq[:first])):
        child = centered_core(bank, joint, pairs, keys, indices)
        if child is not None:
            tile = child[0]
            charge = 3*(len(tile[2])+len(tile[3]))-tile[1]*(len(tile[0])-tile[1])
            assert charge <= 3*(len(indices)//2 % 2)
            child_charge += charge
        host = attach(host,d,child)
    assert child_charge <= (3 if len(omitted) % 2 == 0 else 0)
    tile,ranks = host
    core_bins = {v for j in omitted for v in chords[j]}
    starts,size = [],patch
    for gap in spacers:
        starts.append(size)
        size += 9+3*gap
    size += tail
    z = list(range(size))
    for (l,h),(i,j,a,bperm) in zip(chords,keys):
        for k in range(3):
            z[starts[l]+SHAPES[i][k]] = starts[h]+SHAPES[j][ORDERS[a][k]]
            z[starts[h]+SHAPES[j][k]] = starts[l]+SHAPES[i][ORDERS[bperm][k]]
    lower_labels = set()
    bins, external = {},[]
    outer_charge = 0
    for ix, ((l,h), key) in enumerate(zip(chords,keys)):
        if ix in omitted:
            continue
        external.append((l,h))
        i,j,a,bperm = key
        value,x,y,s,t = bank.plan(key,9)
        outer_charge += 3*value-81
        lower_labels.update(starts[h]+v for v in SHAPES[j])
        for cell, entry in ((l,(i,x,s,TWIST[bperm,t])),(h,(j,y,t,TWIST[a,s]))):
            f,g,blanks = bank.witness[entry]
            lower_labels.update(starts[cell]+v for v in blanks)
            bins[cell] = f,g
    panels = [[(j,) for j in range(patch)] for _ in range(2)]
    home,prefix = [{},{}],[[],[]]
    lowers = [set(),set()]
    cut = patch
    def append_packet(packet, side):
        low = packet[0] in lower_labels
        assert all((v in lower_labels)==low for v in packet)
        if low:
            lowers[side].add(packet)
        u = cut-ranks[cut]
        if side:
            home[side][packet] = len(tile[0])-tile[1]+ranks[cut] if low else u
        else:
            home[side][packet] = ranks[cut] if low else tile[1]+u
        panels[side].append(packet)
    def stationary_groups(start,length):
        nonlocal stationary
        for k in range(start,start+length,3):
            item = tuple(range(k,k+3))
            if stationary:
                lower_labels.update(item)
                stationary -= 3
            append_packet(item,0)
            append_packet(item,1)
    for cell,origin in enumerate(starts):
        if cell in core_bins:
            for side in range(2):
                panels[side].extend(((j if side else z[j]),) for j in range(origin,origin+9))
            cut += 9
        else:
            for side,order in enumerate(bins[cell]):
                prefix[side].extend(shifted(bank.line.prepare(flat(order)), origin, size))
                for packet in order:
                    labels = tuple((origin+j if side else z[origin+j]) for j in packet)
                    for k in range(0,len(labels),3):
                        append_packet(labels[k:k+3],side)
        stationary_groups(origin+9,3*spacers[cell])
    stationary_groups(size-tail,tail)
    assert stationary == 0 and lowers[0] == lowers[1]
    offset = b-extra_quota
    result = finish_panels(z,tile,panels,home,lowers[0],prefix,offset)
    core_charge = 3*(len(tile[2])+len(tile[3]))-tile[1]*(len(tile[0])-tile[1])
    assert 3*(len(result[2])+len(result[3]))-offset*(size-offset) == core_charge+outer_charge-18*crossings(external)
    if not patch:
        result = join_two(result,(tuple(range(w)),extra_quota,stationary_word(w,extra_quota),()))
    check(result)
    length = len(result[2])+len(result[3])
    assert len(result[0]) == n and result[1] == b and length <= (n*n//4+4)//3
    return length


def verify():
    bank = ExchangePrices()
    joint = adjacent_pairs(bank.census())
    anchors = read_anchors(joint)
    pairs = [guarded_pairs(),guarded_pairs(True)]
    for n in range(100,112):
        area = n*n//4
        cap = (area+4)//3
        for b in range(n+1):
            if abs(b-n/2) >= 5:
                continue
            over = b*(n-b)+2*(b*(n-b)%3)+3 > 3*cap
            assert over == ((n%6==0 and abs(2*b-n)==2) or (n%6==3 and abs(2*b-n)==1)
                            or (n%6 in (2,4) and 2*b==n))
    rng = Random(200422)
    cases = turns = 0
    for it in range(120):
        r = rng.randrange(2,8)
        chords = noncrossing(list(range(2*r)),rng)
        keys = [rng.choice(sorted(HARD if rng.randrange(2) else joint)) for _ in chords]
        if r % 2 == 0:
            keys[rng.randrange(r)] = (1,2,0,0)
        gaps = [rng.randrange(2) for _ in range(2*r)]
        w = 21+it%16
        n = 18*r+w+3*sum(gaps)
        if n%6 in (2,4):
            offsets = [n//2]
        elif n%3 == 0:
            offsets = [j for j in range(n//2-1,n//2+2) if j%3 and abs(j-n/2)<2]
        else:
            continue
        for b in offsets:
            length = checked_word(bank,joint,pairs,anchors,chords,keys,gaps,w,b)
            if length is not None:
                turns += length
                cases += 1
    print('All 606 short stationary templates meet the signed length and cut conditions.')
    print(f'{cases} assembled buffered matching words, {turns} physical turns')
    short_cases = short_turns = 0
    for it in range(96):
        r = rng.randrange(2, 9)
        if it % 3:
            chords = noncrossing(list(range(2*r)), rng)
        else:
            endpoints = list(range(2*r))
            rng.shuffle(endpoints)
            chords = sorted(tuple(sorted(p)) for p in zip(endpoints[::2], endpoints[1::2]))
        keys = [rng.choice(sorted(joint)) for _ in chords]
        gaps = [rng.randrange(3) for _ in range(2*r)]
        w = 1+it % 2
        n = 18*r+w+3*sum(gaps)
        if n % 2:
            gaps[-1] += 1
            n += 3
        length = checked_word(bank, joint, pairs, anchors, chords, keys, gaps, w, n//2, True)
        if length is not None:
            short_cases += 1
            short_turns += length
    print(f'{short_cases} assembled matching words with one or two extra sites, {short_turns} turns')


if __name__ == '__main__':
    verify()
