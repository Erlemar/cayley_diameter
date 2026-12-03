"""Replay the archive's 372-site obstruction and audit the 12-site gathering obstruction."""

from collections import Counter
from functools import cache
import json
from pathlib import Path

from wrapped4_bridge import apply_affine
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_uniform_bridges import physical_action


X = (7,6,8,11,10,9,1,0,2,5,4,3)
N = len(X)
IDENTITY = bytes(range(N))


def neighbors(order):
    for i in range(N-3):
        a,b,c,d = order[i:i+4]
        yield order[:i]+bytes((b,c,d,a))+order[i+4:]
        yield order[:i]+bytes((d,a,b,c))+order[i+4:]


@cache
def ball():
    distances = {IDENTITY: 0}
    front = [IDENTITY]
    for depth in range(1,5):
        following = []
        for x in front:
            for y in neighbors(x):
                if y not in distances:
                    following.append(y)
                    distances[y] = depth
        front = following
    return distances


@cache
def lower(order):
    i = sum(x > y for j,x in enumerate(order) for y in order[j+1:])
    return ball().get(order,max(i//3+i%3,5+(i%2==0)))


@cache
def within(order, budget):
    if lower(order) > budget:
        return False
    if order in ball():
        return True
    return any(within(other,budget-1) for other in neighbors(order))


def arms(request):
    left = sorted(request)
    right = [i for i in range(N) if i not in request]
    full = bytes((request+right).index(i) for i in range(N))
    mask = bytes((left+right).index(i) for i in range(N))
    inner = bytes(full[i] for i in left+right)
    return full,mask,inner


def target_orders(seam,mask):
    selected = {i for i in range(N) if mask & (1 << i)}
    offset = len(selected)
    y = [(X[(i+seam) % N]-seam-offset) % N for i in range(N)]
    canonical = all(y[i]>=i if i in selected else y[i]<=i for i in range(N))
    front = arms(sorted(selected,key=y.__getitem__))
    rear = arms([y[i] for i in range(N) if i not in selected])
    return canonical,front,rear


def rejects(orders,budget):
    bounds = list(map(lower,orders))
    for i,order in enumerate(orders):
        left = budget-sum(bounds)+bounds[i]
        for k in range(bounds[i],left+1,2):
            if within(order,k):
                bounds[i] = k
                break
        else:
            return True
    return False


def replay(mask,front_words,rear_words,separated):
    _,front,rear = target_orders(0,mask)
    for data,words in ((front,front_words),(rear,rear_words)):
        orders = data[1:] if separated else data[:1]
        assert len(orders)==len(words)
        for order,word in zip(orders,words):
            assert all(1<=abs(g)<=N-3 for g in word)
            assert physical_action(order,word) == list(IDENTITY)
    first = [g for word in front_words for g in word]
    second = [g for word in rear_words for g in word]
    physical = first+list(shifted(undo(second),mask.bit_count(),N))
    assert physical_action(X,physical) == list(IDENTITY)
    return len(physical)


def verify():
    screened, searches = Counter(),Counter()
    for seam in range(N):
        for mask in range((1 << N)-1):
            canonical,front,rear = target_orders(seam,mask)
            screened[canonical] += 1
            budget = 14 if canonical else 12
            orders = front[1:]+rear[1:]
            if sum(map(lower,orders)) <= budget:
                searches[canonical] += 1
                assert rejects(orders,budget)
    assert replay(78,((1,-4),()),((-8,5,3,-7,-9,6),(1,1,-4,3,-2,-4)),True)==14
    assert replay(845,((2,-4,-6,-7,5),()),((2,2,-4,-7,-8,5,5),(-2,3,2,-3)),True)==16
    assert replay(845,((2,-4,-6,-7,5),),((-2,4,-7,5,3,-8,-5),),False)==12
    assert sum(screened.values()) == 49140 and searches == {False:24}
    print(f"{sum(screened.values()):,} charts, {screened[True]} canonical, {len(ball()):,} permutations in the radius-four ball.")
    print("24 residual charts excluded. Shortest separated words have 14 turns overall and 16 at a canonical chart.")
    print("The merged canonical route replays in 12 turns.")


def verify_large():
    base = Path(__file__).resolve().parent
    data = json.loads((base/"dataset/codex/dense_bank_goal/cyclic_rejected_word.json").read_text())
    state = list(data["physical_permutation"])
    n = len(state)
    assert n == 372 and sorted(state) == list(range(n))
    assert all((label//3-site//3) % 124 == 62 for site,label in enumerate(state))
    word = [int(g) for line in (base/"archive_372_word.txt").read_text().splitlines()
            if not line.startswith("#") for g in line.split()]
    assert all(1 <= abs(g) <= n for g in word)
    # Each allowed turn moves exactly two labels across one fixed bin boundary.
    # Each label needs at least 62 boundary crossings to reach its antipodal bin.
    assert len(word) == n*62//2 and physical_action(state,word) == list(range(n))
    ordinary = data["ordinary_minimum_lift"]
    induced = apply_affine(range(n),undo(word))
    lengths = [sum(outgoing_counts(w)) for w in (minimum_lift(state),ordinary,induced)]
    assert [v % n for v in induced] == [v % n for v in ordinary] == state
    assert lengths == [34474,34474,34510]
    changes = Counter((v-u)//n for u,v in zip(ordinary,induced))
    assert changes == {0:288, 1:42, -1:42}
    print(f"The 372-site input has exact distance {len(word):,}. Its witness changes 84 windings and uses affine length {lengths[-1]:,}.")


if __name__ == "__main__":
    verify()
    verify_large()
