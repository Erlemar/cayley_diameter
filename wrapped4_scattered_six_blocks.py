"""Sort rotations of any rearrangement of participating six-mark groups."""
from functools import cache
from itertools import combinations, permutations
from random import Random
import argparse

from verify_triple_tiles import turn
from verify_weighted_bins import TwelveSiteWords
from verify_scattered_gather_words import recover
from wrapped4_antipodal_thirds import inversions, local_path
from wrapped4_bridge import apply_affine, rotate_linear
from wrapped4_general import inverse_lift, minimum_lift, outgoing_counts, shifted, target, undo
from wrapped4_runs import rectangle
from wrapped4_rotation_words import rotation_word
from wrapped4_triple_inflation import sorting_word as translated_triple_word


ORDERS = tuple(permutations(range(6)))
SPLIT_CHARGE = (0,0,0,0,12,12,0,12,12,0,0,0)


def split_layout(e):
    """Source and target packing types and the lower-winding blank ranks."""
    if e in (1,2):
        return (0,False),(14,False),range(9,9+e)
    if e in (10,11):
        return (14,False),(0,False),range(e)
    if e in (4,5):
        return (0,False),(9,False),range(6,6+e)
    if e in (7,8):
        return (9,False),(0,False),range(e)
    if e == 3:
        return (5,False),(5,True),range(3)
    if e == 9:
        return (5,True),(5,False),range(3,12)
    if e == 6:
        return (9,False),(9,True),range(6)
    assert e == 0
    return None,None,()


class Packing:
    """Finite words on a physical eighteen-site bin, with all padding restored."""
    def __init__(self, table_directory):
        self.tables = TwelveSiteWords(table_directory)

    @cache
    def sort_local(self, order, start):
        area = inversions(order)
        lo,hi = 0,len(order)
        while lo < hi and order[lo] == lo:
            lo += 1
        while hi > lo and order[hi-1] == hi-1:
            hi -= 1
        if hi-lo <= 12:
            word = self.tables.word([v-lo for v in order[lo:hi]],start+lo,18)
        else:
            for allowance in range(2*area%6,33,6):
                witness = local_path(order,allowance)
                if witness is not None:
                    word = list(shifted(witness,start,18))
                    break
            else:
                raise AssertionError('uncovered local order')
        state = list(range(18))
        state[start:start+len(order)] = [start+v for v in order]
        for move in word:
            turn(state,move)
        assert state == list(range(18))
        return tuple(word)

    def fragment(self,start,stop,visit,left):
        sites = list(range(start,stop))
        marks = [j for j in sites if j%3 == 0]
        blanks = [j for j in sites if j%3]
        final = [marks[i] for i in visit]
        final = final+blanks if left else blanks+final
        order = tuple(final.index(i) for i in sites)
        mixed = inversions(order)-inversions(visit)
        return self.sort_local(order,start),mixed

    @cache
    def bank(self,cut,swap):
        # Each row gives a word, its cost beyond the compulsory unmarked
        # crossings, and the actual packed order of all eighteen labels.
        result = {}
        if cut == 0:
            for visits in ORDERS:
                # Pack the sixteen-site core, then pass the exterior blanks.
                word,mixed = self.fragment(0,16,visits,not swap)
                if swap:
                    word += tuple(rectangle(6,2,10))
                    mixed += 12
                result[visits] = (3*len(word)-mixed,word)
        else:
            blanks = [j for j in range(18) if j%3]
            lo,hi = [j for j in blanks if j<cut],[j for j in blanks if j>=cut]
            for visits in ORDERS:
                marks = [3*i for i in visits]
                goal = hi+marks+lo if swap else lo+marks+hi
                order = tuple(goal.index(i) for i in range(18))
                area = inversions(order)
                word = local_path(order,2*area%6)
                if word is not None:
                    result[visits] = (3*len(word)-area+inversions(visits),word)
            local_path.cache_clear()
        for visits,(_,word) in result.items():
            trial = list(range(18))
            for move in word:
                turn(trial,move)
            marks = [3*i for i in visits]
            blanks = [j for j in range(18) if j%3]
            if not cut:
                goal = blanks+marks if swap else marks+blanks
            else:
                lo,hi = [j for j in blanks if j<cut],[j for j in blanks if j>=cut]
                goal = hi+marks+lo if swap else lo+marks+hi
            assert trial == goal
        return result

    @cache
    def joint(self,source_type,target_type,relative):
        source = self.bank(*source_type)
        dest = self.bank(*target_type)
        best = 1000
        for visits,(price,first) in source.items():
            target_visits = tuple(relative[i] for i in visits)
            if target_visits not in dest:
                continue
            other,last = dest[target_visits]
            if price+other < best:
                best,words = price+other,(first,last)
        assert best < 1000
        return best,words

    def certify(self):
        # Inverting the internal permutation exchanges the two end types.
        maxima = []
        for cut,swap in ((0,False),(0,True),(5,False),(5,True),(9,False),(9,True),(14,False)):
            row = []
            for other in (False,True):
                charges = [self.joint((cut,swap),(0,other),p)[0] for p in ORDERS]
                assert all((c-inversions(p))%2 == 0 for c,p in zip(charges,ORDERS))
                if cut == 0:
                    assert max(c for c,p in zip(charges,ORDERS) if inversions(p)%2) <= 15
                if cut == 14:
                    assert max(c for c,p in zip(charges,ORDERS) if not inversions(p)%2) <= 16
                row.append(max(charges))
            maxima.append(row)
        assert maxima == [[18,18],[18,18],[19,19],[17,17],[18,18],[18,18],[19,19]]
        return maxima


def triple_word(p):
    """Sort a prescribed lift of ordered triples, reducing one coarse inversion per swap."""
    n = len(p)
    m = n//3
    units = [x//3 for x in p[::3]]
    assert p == [3*x+j for x in units for j in range(3)]
    word = []
    block_swap = rectangle(3,3,0)
    while True:
        for i in range(m):
            j = (i+1)%m
            period = m if not j else 0
            if units[i] > units[j]+period:
                units[i],units[j] = units[j]+period,units[i]-period
                word.extend(shifted(block_swap,3*i,n))
                break
        else:
            assert units == list(range(m))
            return word


def stable_sixes(tables,source,wanted):
    """Gather up to six ranks per batch with at most fourteen excess units."""
    n = len(source)
    active = source[:]
    output = []
    for done in range(0,len(wanted),6):
        batch = wanted[done:done+6]
        k = len(batch)
        unmarked = [v for v in active if v not in batch]
        rank = {v:j for j,v in enumerate(batch+unmarked)}
        q = [len(active)-1-rank[v] for v in reversed(active)]
        base = 0
        right = []
        # Pass a blank triple left across the preceding marks, then discard it.
        while len(q) > 12:
            blanks = len(q)-k
            if blanks and q[0] == 0:
                q = [v-1 for v in q[1:]]
                base += 1
                continue
            pos = next((j for j in range(len(q)-2) if max(q[j:j+3]) < blanks),None)
            if pos is None:
                break
            for j in range(pos-1,-1,-1):
                if q[j] >= blanks:
                    rotate_linear(q,j+1)
                    right.append(base+j+1)
            assert q[:3] == [0,1,2]
            q = [v-3 for v in q[3:]]
            base += 3
        rest = recover(tables,q,k,base,n,14)
        if rest is None:
            # Exhaust the proven budget on the host, including temporary padding.
            # Each trial turn decreases inversions plus remaining budget by three.
            host = list(range(n))
            host[base:base+len(q)] = [base+v for v in q]
            rest = local_path(tuple(host),14)
        assert rest is not None
        right.extend(rest)
        left = [(-1 if move>0 else 1)*(n-2-abs(move)) for move in right]
        assert 3*len(left)-inversions([rank[v] for v in active]) <= 14
        output.extend(left)
        active = unmarked
    trial = source[:]
    for move in output:
        turn(trial,move)
    assert trial == wanted+[v for v in source if v not in wanted]
    return output


def exterior_word(packing,physical):
    n = len(physical)
    lift = minimum_lift(physical)
    b = max(x-i for i,x in enumerate(lift))
    relative = [(x-b)%n for x in physical]
    chosen = {i for i,v in enumerate(relative) if i<v}
    ties = [i for i,v in enumerate(relative) if i == v]
    chosen.update(ties[:b-len(chosen)])
    assert len(chosen) == b
    left = sorted(relative[i] for i in chosen)
    right = [v for i,v in enumerate(relative) if i not in chosen]
    word = stable_sixes(packing.tables,relative,left)
    back = stable_sixes(packing.tables,list(range(n)),right)
    word.extend(shifted(undo(back),b,n))
    assert 3*len(word) <= sum(outgoing_counts(lift))+14*(n//6+1) <= n*n//4
    trial = physical[:]
    for move in word:
        turn(trial,move,True)
    assert trial == list(range(n))
    return word


def build(packing,coarse,internal,b):
    """Return signed one-based turns sorting the given relative order and rotation."""
    r = len(coarse)
    n = 18*r
    b %= n
    p = sum(i<v for i,v in enumerate(coarse))
    assert sorted(coarse) == list(range(r))
    moved = [i for i,j in enumerate(coarse) if i != j]
    fixed = [i for i,j in enumerate(coarse) if i == j]
    m = len(moved)
    assert all(tuple(internal[i]) == tuple(range(6)) for i in fixed)
    if not m:
        return rotation_word(n,b)
    if not 6*p <= b <= 6*p+12*m+18*len(fixed):
        physical = [(i+b)%n for i in range(n)]
        for i,j in enumerate(coarse):
            for a,v in enumerate(internal[i]):
                physical[18*i+3*a] = (18*j+3*v+b)%n
        return exterior_word(packing,physical)
    quota = b-6*p
    off_grid = b%3 != 0
    _,fixed_count = min((SPLIT_CHARGE[(quota-18*j)%12],j) for j in range(len(fixed)+1)
                        if 0 <= quota-18*j <= 12*m)
    full,rem = divmod(quota-18*fixed_count,12)
    extra = SPLIT_CHARGE[rem]
    part_source,part_target,selected_ranks = split_layout(rem)
    odd = next((i for i in moved if inversions(internal[i])%2),moved[0])
    special = (coarse[odd] if rem in (10,11) else odd) if rem else None
    lower = set([i for i in moved if i != special][:full]) | set(fixed[:fixed_count])
    sigma,wind = [],[]
    for i,j in enumerate(coarse):
        for t in range(18):
            if i == j:
                sigma.append(18*i+t)
                wind.append(int(i in lower))
            elif t%3 == 0:
                sigma.append(18*j+3*internal[i][t//3])
                wind.append(int(i < j))
            else:
                sigma.append(18*i+t)
                blank_rank = t-1-t//3
                selected = i in lower or (i == special and blank_rank in selected_ranks)
                wind.append(int(selected))
    assert sum(wind) == b
    w = [b+v-n*z for v,z in zip(sigma,wind)]
    source_word,target_word = [],[]
    for i,j in enumerate(coarse):
        if i == j:
            continue
        src = part_source if i == special else (0,i in lower)
        dst = part_target if j == special else (0,j not in lower)
        _,(a,c) = packing.joint(src,dst,internal[i])
        source_word.extend(shifted(a,18*i,n))
        target_word.extend(shifted(c,b+18*j,n))
    packed_source = apply_affine(w,source_word)
    inverse_target = inverse_lift(apply_affine(list(range(n)),target_word))
    remaining = [target(inverse_target,v) for v in packed_source]
    packed = [v%n for v in remaining]
    middle = translated_triple_word(packed) if off_grid else triple_word(remaining)
    word = source_word+middle+undo(target_word)
    q = sum(abs(j-i) for i,j in enumerate(coarse))-inversions(coarse)
    area = b*(n-b)-36*q+sum(map(inversions,internal))
    physical = [(b+v)%n for v in sigma]
    assert sum(outgoing_counts(minimum_lift(physical))) == area
    assert 3*(len(source_word)+len(target_word))+sum(outgoing_counts(remaining)) <= b*(n-b)+18*m-36*q+extra
    if off_grid:
        unit = packed[0] in (1,n-1) and all((x-i)%n == packed[0] for i,x in enumerate(packed))
        if unit:
            assert len(word) <= 40*r+14 <= n*n//12
        else:
            assert 3*len(word) <= b*(n-b)+18*m-36*q+extra+4
    else:
        assert 3*len(word) <= b*(n-b)+18*m-36*q+extra <= n*n//4
    assert len(word) <= n*n//12 + (2*q == m and abs(b-9*r) == 1)
    replay_cyclic = physical[:]
    for move in word:
        turn(replay_cyclic,move,True)
    assert replay_cyclic == list(range(n))
    return word


def finite_offsets():
    largest = 0
    for r in range(2,14):
        for p in range(1,r):
            for b in range(6*p,6*p+12*r+1):
                epsilon = SPLIT_CHARGE[(b-6*p)%12]
                for q in range(max(p,r-p),r+1):
                    excess = epsilon+4*(b%3 != 0)-(b-9*r)**2-18*(2*q-r)
                    largest = max(largest,excess)
                    if excess > 0:
                        assert 2*q == r and abs(b-9*r) == 1
    assert largest == 3
    return largest


def check_split_crossings():
    blanks = [j for j in range(18) if j%3]
    counts = []
    for e in range(1,12):
        source,dest,lower = split_layout(e)
        wrong = 0
        for (cut,swap),source_side in ((source,True),(dest,False)):
            for j,i in enumerate(blanks):
                before = (i < cut) != swap
                wanted_before = (j in lower) == source_side
                if before != wanted_before:
                    marks_before = 1+j//2
                    wrong += marks_before if before else 6-marks_before
        counts.append(wrong)
    assert counts == [1,1,0,6,6,0,6,6,0,1,1]
    return counts


def outside_thresholds():
    result = []
    for r in (2,3,4,5):
        n = 18*r
        candidates = [(3*r+7)**2]
        for displacement in range(1,n//2+1):
            for residue in range(3):
                first = [i for i in range(n-displacement) if i%3 != residue]
                last = [i for i in range(n-displacement,n) if i%3 != residue]
                crossings = (sum(b-a < displacement for a,b in combinations(first,2))
                             +sum(b-a < n-displacement for a,b in combinations(last,2)))
                width = max(0,3*r+7-displacement)
                candidates.append(width**2+n//3+crossings)
        result.append(min(candidates))
        assert min(candidates) >= 14*(n//6+1)
    assert result == [118,214,325,449]
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table_directory')
    bank = Packing(parser.parse_args().table_directory)
    print('Local maximum extra costs:',bank.certify(),flush=True)
    print('Wrong mark--blank crossings:',check_split_crossings(),flush=True)
    print('Largest integral three-turn upper excess at unaligned offsets:',finite_offsets(),flush=True)
    print('Small outer-offset margins:',outside_thresholds(),flush=True)
    rng = Random(32641)
    cases = turns = extra_cases = extra_turns = 0
    for r in range(2,15):
        for j in range(14):
            perm = list(range(r))
            while any(i==v for i,v in enumerate(perm)):
                rng.shuffle(perm)
            p = sum(i<v for i,v in enumerate(perm))
            b = 9*r if j < 4 else 6*p+3*rng.randrange(4*r+1)
            inner = [rng.choice(ORDERS) for _ in perm]
            turns += len(build(bank,perm,inner,b))
            cases += 1
            if j%2 == 0:
                other = 6*p+3*rng.randrange(4*r)+rng.choice((1,2))
                extra_turns += len(build(bank,perm,inner,other))
                extra_cases += 1
    print(cases,'complete physical words;',turns,'turns')
    print(extra_cases,'further words at offsets off the triple grid;',extra_turns,'turns')
    difficult = []
    for r in (2,4,8):
        match = list(reversed(range(r)))
        for parity_pattern in range(3):
            even = (4,5,3,2,1,0)
            odd = (5,4,3,2,1,0)
            inner = [odd if parity_pattern == 2 or (parity_pattern == 1 and i == 0) else even
                     for i in range(r)]
            for delta in (-4,-2,-1,1,2,4):
                difficult.append(len(build(bank,match,inner,9*r+delta)))
    print(len(difficult),'near-half-turn parity cases;',sum(difficult),'turns')
    partial = []
    for r in range(3,13):
        for delta in range(-4,5):
            m = rng.randrange(2,r)
            subset = rng.sample(range(r),m)
            dest = subset[:]
            while any(i == j for i,j in zip(subset,dest)):
                rng.shuffle(dest)
            coarse = list(range(r))
            internal = [tuple(range(6)) for _ in coarse]
            for i,j in zip(subset,dest):
                coarse[i],internal[i] = j,rng.choice(ORDERS)
            partial.append(len(build(bank,coarse,internal,9*r+delta)))
    print(len(partial),'partial rearrangements;',sum(partial),'turns')
    outer = []
    for r in (2,3,4,5,7):
        coarse = list(range(1,r))+[0]
        inner = [rng.choice(ORDERS) for _ in coarse]
        for b in (0,1,6*(r-1)-1,18*r-1):
            outer.append(len(build(bank,coarse,inner,b)))
    print(len(outer),'outer-offset words;',sum(outer),'turns')
