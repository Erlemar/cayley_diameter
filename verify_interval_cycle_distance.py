"""Exact physical and fixed-lift distances for a one-place cycle on an interval."""

from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_rotation_words import parity_bound
from wrapped4_runs import rectangle


def interval_words(n, t):
    """Send particle 0 to t and shift particles 1 through t one place left."""
    if not 1 <= t < n or n < 9:
        raise ValueError("Use a nonempty insertion on at least nine circular sites")
    a, r = divmod(t, 3)
    if t == 1:
        fixed, head = [1, 3, 2, 3, 3], 1
    elif r == 1:
        fixed, head = [-1, -2, -1, -2], 4
    elif r == 2:
        fixed, head = [-2, -2, -1, -2], 2
    else:
        fixed, head = [], 0
    fixed.extend(1 + j for j in range(head, t, 3))
    assert len(fixed) == a + r + 2*(r != 0) + 2*(t == 1)
    physical = fixed
    if (n-t, r) == (2, 1):
        physical = [1 + (n-1+j) % n for j in range(0, n, 3)]
    elif (n-t, r) == (3, 2):
        physical = [-(n-2)] + [1 + (n-2+j) % n for j in range(0, n-2, 3)]
    return fixed, physical


def step(state, start, direction, affine):
    """Apply a turn directly to an integer window, retaining its winding if requested."""
    n = len(state)
    line = [state[(start+j) % n] + (n if affine and start+j >= n else 0) for j in range(4)]
    line = line[direction:] + line[:direction]
    out = list(state)
    for j, v in enumerate(line):
        out[(start+j) % n] = v - (n if affine and start+j >= n else 0)
    return tuple(out)


def ball(start, radius, affine, wrap=True):
    seen = frontier = {start}
    windows = range(len(start) if wrap else len(start)-3)
    for _ in range(radius):
        layer = {step(s, i, d, affine) for s in frontier for i in windows for d in (1, -1)}
        frontier = layer - seen
        seen = seen | frontier
    return seen


def check_powers():
    count = 0
    for m in range(4, 51):
        for u in range(2, m-1):
            v = m-u
            word = list(rectangle(u, v, 0))
            target = list(range(u, m)) + list(range(u))
            assert max(abs(g) for g in word) <= m-3
            assert len(word) == parity_bound(u*v)
            assert apply_affine(range(m), word) == target
            count += 1
    for n in range(9, 121):
        longest = max(len(interval_words(n, t)[1]) for t in range(1, n))
        longest = max(longest, max(parity_bound(u*(m-u))
                                   for m in range(4, n+1) for u in range(2, m-1)))
        area = n*n//4
        assert longest == (area+4)//3 - (n % 2 == 1 and area % 3 == 0)
    print(f"{count:,} exact block exchanges replayed; interval maxima checked through 120 sites.")


def check_sums():
    fixed_checks = physical_checks = 0
    for shapes in (((2, 2),)*3, ((2, 2),)*4, ((2, 2), (2, 4)),
                   ((2, 2), (2, 5)), ((2, 4), (3, 2)), ((2, 2), (2, 2), (3, 2))):
        n = max(9, sum(a+b for a, b in shapes))
        ident = tuple(range(n))
        word, start = [], 0
        for a, b in shapes:
            word.extend(rectangle(a, b, start))
            start += a+b
        target = tuple(apply_affine(ident, word))
        radius = len(word)-2
        residues = sum(a*b % 3 for a, b in shapes)
        max_degree = max(a for a, b in shapes) + max(b for a, b in shapes)
        for affine in (True, False):
            if not affine and residues > 3 and n < 2*max_degree+2*residues:
                continue
            assert ball(ident, radius//2, affine).isdisjoint(ball(target, radius-radius//2, affine))
            fixed_checks += affine
            physical_checks += not affine
    random = Random(4287)
    for _ in range(300):
        n = random.randrange(9, 45)
        x = list(range(n))
        random.shuffle(x)
        k = [0]*n
        for _ in range(random.randrange(1, n)):
            i, j = random.sample(range(n), 2)
            k[i] += 1
            k[j] -= 1
        incoming = [0]*n
        outgoing = [0]*n
        length = pair_sum = removed = 0
        for i in range(n):
            for j in range(i+1, n):
                inv = x[i] > x[j]
                incoming[j] += inv
                outgoing[i] += inv
                length += abs(k[j]-k[i]-inv)
                pair_sum += abs(k[j]-k[i])
                removed += inv and k[i] < k[j]
        flow = sum(v for v in k if v > 0)
        assert length == sum(incoming)+pair_sum-2*removed
        assert pair_sum >= n*flow and removed <= (max(incoming)+max(outgoing))*flow
    print(f"{fixed_checks} affine and {physical_checks} physical product distances checked by search.")


def verify():
    count = shortcuts = 0
    for n in range(9, 121):
        ident = list(range(n))
        for t in range(1, n):
            target = ident[1:t+1] + [0] + ident[t+1:]
            fixed, physical = interval_words(n, t)
            assert apply_affine(ident, fixed) == target
            end = apply_affine(ident, physical)
            assert [v % n for v in end] == target
            if len(physical) < len(fixed):
                assert len(physical) + 2 == len(fixed) and end != target
                shortcuts += 1
            count += 1
    print(f"{count:,} pairs of physical and affine words replayed, {shortcuts} strict shortcuts.")

    for n, wrap in ((9, True), (10, True), (10, False)):
        ident = tuple(range(n))
        states = ball(ident, 3, False, wrap)
        for j in range(n if wrap else n-1):
            target = list(ident)
            k = (j + 1) % n
            target[j], target[k] = target[k], target[j]
            assert tuple(target) not in states

    checks = 0
    for n in range(9, 19):
        ident = tuple(range(n))
        for affine in (False, True):
            cache = {}
            for t in range(1, n):
                fixed, physical = interval_words(n, t)
                length = len(fixed if affine else physical)
                radius = length - 2
                if radius < 0:
                    continue
                front = (radius + 1) // 2
                if front not in cache:
                    cache[front] = ball(ident, front, affine)
                target = ident[1:t+1] + (0,) + ident[t+1:]
                assert cache[front].isdisjoint(ball(target, radius-front, affine))
                checks += 1
    print(f"{checks:,} shorter-word exclusions in the physical and affine graphs through 18 sites.")
    check_powers()
    check_sums()


if __name__ == "__main__":
    verify()
