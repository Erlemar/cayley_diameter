"""Replay the two-pass, rectangular, and multiple-packet affine constructions."""

from collections import Counter
from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_contracted_rectangles import (
    apply_step, area, contracted_route, excess, expand_steps, physical_word, two_pass_route,
)
from wrapped4_contract_triples import centered, compile_word, value
from wrapped4_general import minimum_lift, outgoing_counts, undo


def simple_lifts(n):
    """Generate reduced adjacent words crossing each pair of residues at most once."""
    start = tuple(range(n))
    seen = {start}
    stack = [(start, frozenset())]
    while stack:
        w, used = stack.pop()
        yield w
        for i in range(n):
            a, b = value(w,i), value(w,i+1)
            pair = tuple(sorted((a % n,b % n)))
            if a >= b or pair in used:
                continue
            v = list(w)
            v[i], v[(i+1) % n] = b, a-((i+1)//n)*n
            v = tuple(v)
            if v not in seen:
                seen.add(v)
                stack.append((v,used | {pair}))


def check_path(w,path,physical=True):
    initial = sum(outgoing_counts(w))
    assert sum(map(area,path)) == initial
    y = list(w)
    for step in path:
        apply_step(y,step)
    assert y == list(range(len(w)))
    if physical:
        moves = physical_word(len(w),path)
        assert 3*len(moves) <= initial+sum(map(excess,path))
        assert apply_affine(w,moves) == y
        return len(moves)
    return 0


def test_two_pass():
    stats = []
    for n in range(2,7):
        counts = Counter()
        worst = 0
        for w in simple_lifts(n):
            route = two_pass_route(w)
            check_path(w,route,False)
            charge = sum(map(excess,route))
            assert charge <= 14*(n-1)
            span = max(x-i for i,x in enumerate(w))-min(x-i for i,x in enumerate(w))
            counts[span>n] += 1
            worst = max(worst,charge)
        stats.append((n,sum(counts.values()),counts[True],worst))
    return stats


def insert_packet(w,path,rng):
    n = len(w)
    s,t = rng.randrange(n),rng.randrange(n)
    w = [value(w,i+s)-s for i in range(n)]
    path = [((i-s) % n,a,b) for i,a,b in path]

    def inflate(v):
        q,r = divmod(v-t,n)
        return t+3+q*(n+3)+r

    fine = centered([inflate(v) for v in w]+[t,t+1,t+2])
    lifted = expand_steps(fine,path)
    assert sum(map(excess,lifted)) <= sum(map(excess,path))
    return fine,lifted


def test_nested(rng):
    counts = Counter()
    for trial in range(360):
        n = rng.randrange(3,12)
        start = rng.randrange(n)
        u = rng.randrange(1,n)
        v = 0 if trial % 3 == 0 else rng.randrange(1,n+1-u)
        w = list(range(n))
        # Construct the affine source by acting on identity in the reverse order.
        width = u+v if v else u+1
        old = list(range(start,start+width))
        after = old[v:]+old[:v] if v else [old[-1],*old[1:-1],old[0]]
        for i,label in enumerate(after,start):
            w[i % n] = label-i//n*n
        path = [(start,u,v)]
        check_path(w,path,False)
        for _ in range(5):
            w,path = insert_packet(w,path,rng)
            counts["turns"] += check_path(w,path,len(w)>=7)
            counts["insertions"] += 1
    return counts


def test_compiler(rng):
    counts = Counter()
    for perfect in (True,False):
        for _ in range(300):
            m = rng.randrange(4,12)
            child,forward = list(range(m)),[]
            for _ in range(rng.randrange(2,16)):
                choices = [sg*(i+1) for i in range(m) for sg in (1,-1)]
                if perfect:
                    before = sum(outgoing_counts(child))
                    choices = [z for z in choices if sum(outgoing_counts(
                        apply_affine(child,[z]))) == before+3]
                if not choices:
                    break
                z = rng.choice(choices)
                forward.append(z)
                child = apply_affine(child,[z])

            k = rng.randrange(1,7)
            n = m+3*k

            def layout():
                gaps = [[] for _ in range(m)]
                for p in range(k):
                    gaps[rng.randrange(m)].append(p)
                singles,starts,at = [],[0]*k,0
                for gap in gaps:
                    singles.append(at)
                    at += 1
                    for p in gap:
                        starts[p] = at
                        at += 3
                return singles,starts

            src,ss = layout()
            target,ts = layout()
            w = [None]*n
            for i,j in enumerate(src):
                lap,rank = divmod(child[i],m)
                w[j] = lap*n+target[rank]
            for j,t in zip(ss,ts):
                t += rng.randrange(-1,2)*n
                w[j:j+3] = range(t,t+3)
            shift = -rng.randrange(n-src[-1])
            w = centered([value(w,i+shift) for i in range(n)])
            starts = [(i-shift) % n for i in ss]
            word,actual,bound = compile_word(w,starts,undo(forward))
            assert 0 <= actual <= bound and apply_affine(w,word) == list(range(n))
            if perfect:
                assert actual == 0
            counts["words"] += 1
            counts["extra"] += actual > 3*len(forward)-sum(outgoing_counts(child))
    return counts


if __name__ == "__main__":
    stats = test_two_pass()
    print("Two-pass simple lifts (size, cases, nonminimum, worst charge)",stats,flush=True)
    nested = test_nested(Random(235122))
    all_words = test_compiler(Random(7962))
    print(f"Replayed {nested['insertions']} rectangular or transposition lifts and "
          f"{nested['turns']} physical turns")
    print(f"Replayed {all_words['words']} simultaneous multiple-packet words, "
          f"including {all_words['extra']} with excess above the child's")
    rng = Random(6592)
    for _ in range(400):
        n = rng.randrange(7,20)
        p = list(range(n))
        rng.shuffle(p)
        w = minimum_lift(p)
        path,k = contracted_route(w)
        assert sum(map(excess,path)) <= 14*(k-1)
        check_path(w,path)
