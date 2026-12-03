"""Exact background-capacity test for the compatible-cycle perfect sorter.

This extends CYCLE_RESIDUE_UPPER.md. It proves a conditional family result,
not the arbitrary-input diameter upper bound.
"""

from itertools import product
from pathlib import Path
import sys

sys.dont_write_bytecode = True
SOURCE = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0, str(SOURCE))
from code_finish import finish_right, right_code


def cycle_blocks(tau):
    unseen = set(range(len(tau)))
    out = []
    while unseen:
        start = min(unseen)
        block, at = [], start
        while at in unseen:
            unseen.remove(at)
            block.append(at)
            at = tau[at]
        assert at == start
        out.append(tuple(block))
    return out


def problem(tau, b, gaps):
    tau, gaps = tuple(tau), tuple(gaps)
    m = len(tau)
    if m < 2 or sorted(tau) != list(range(m)) or any(tau[i] == i for i in range(m)):
        raise ValueError('tau must be an ordinal derangement')
    if len(gaps) != m or any(not isinstance(g, int) or g < 0 for g in gaps):
        raise ValueError('one nonnegative integer background gap per marked point is required')
    n = m + sum(gaps)
    if n < 5 or not isinstance(b, int) or not 0 < b < n or b % 3:
        raise ValueError('use n>=5 and an interior rotation offset divisible by three')
    A = sum(tau[i] > i for i in range(m))
    D = m - A
    marked = tuple(tau[i] + A - m * int(tau[i] > i) for i in range(m))
    e = right_code(marked)
    q = A * D - sum(e)
    v = b - A
    blocks = cycle_blocks(tau)
    constants = [e[i] + v * int(tau[i] < i) for i in range(m)]
    charges = [b * sum(tau[i] < i for i in block) - sum(constants[i] for i in block)
               for block in blocks]
    assert sum(charges) == q
    return dict(tau=tau, gaps=gaps, m=m, n=n, a=n-b, b=b,
                A=A, D=D, q=q, v=v, e=e, blocks=blocks,
                constants=constants, charges=charges)


def packet_placement(data, counts):
    """Place the L backgrounds iff some three-cell window can have zero code.

    Marked codes depend on the gap counts, not the positions chosen within gaps.
    A window needs only zero marked codes and enough L inventory in its gaps.
    """
    tau, gaps = data['tau'], data['gaps']
    n, m = data['n'], data['m']
    points = [0]
    for gap in gaps[:-1]:
        points.append(points[-1]+gap+1)
    cumulative = [0]
    for count in counts[:-1]:
        cumulative.append(cumulative[-1]+count)
    marked_codes = [data['constants'][i] + cumulative[tau[i]] - cumulative[i]
                    for i in range(m)]
    assert all(c >= 0 and c % 3 == 0 for c in marked_codes)
    markers = dict(zip(points, range(m)))
    gap_cells = [tuple(range(p+1,p+1+g)) for p,g in zip(points,gaps)]
    cell_gap = {cell:i for i,cells in enumerate(gap_cells) for cell in cells}
    for start in range(n):
        needed = {}
        for offset in range(3):
            cell = (start+offset) % n
            if cell in markers:
                if marked_codes[markers[cell]]:
                    break
            else:
                needed.setdefault(cell_gap[cell],set()).add(cell)
        else:
            if any(len(cells) > counts[i] for i,cells in needed.items()):
                continue
            left = set().union(*needed.values()) if needed else set()
            for i,cells in enumerate(gap_cells):
                remaining = counts[i]-len(needed.get(i,()))
                for cell in cells:
                    if remaining and cell not in left:
                        left.add(cell)
                        remaining -= 1
                assert remaining == 0
            return sorted(left),start
    return None


def count_witness(tau, b, gaps, background_only=False):
    """Exact count/phase test for an ordinary lift with a zero-code packet.

    With background_only=True the packet must be three L backgrounds inside
    one gap. A negative result rules out only the specified code/packet
    condition, not other perfect words or the diameter upper bound.
    """
    data = problem(tau, b, gaps)
    m, v, blocks = data['m'], data['v'], data['blocks']
    if v < 0 or v > sum(gaps) or any(c % 3 for c in data['charges']):
        return None
    base = [None] * m
    owner = [None] * m
    for k, block in enumerate(blocks):
        start = min(block)
        base[start] = 0
        at = start
        while True:
            owner[at] = k
            nxt = tau[at]
            value = (base[at] - data['constants'][at]) % 3
            if nxt == start:
                assert value == 0
                break
            base[nxt] = value
            at = nxt
    assert owner[0] == 0 and base[0] == 0
    phases_checked = 0
    for tail in product(range(3), repeat=len(blocks)-1):
        phases_checked += 1
        phases = (0,) + tail
        residues = [(base[i] + phases[owner[i]]) % 3 for i in range(m)]
        low = [(residues[i+1] - residues[i]) % 3 for i in range(m-1)]
        low.append((v - residues[-1]) % 3)
        if any(low[i] > gaps[i] for i in range(m)):
            continue
        t = sum(low)
        assert (v - t) % 3 == 0
        K = (v - t) // 3
        if K < 0 or (background_only and K == 0):
            continue
        caps = [(gaps[i] - low[i]) // 3 for i in range(m)]
        if K > sum(caps):
            continue
        counts, left = list(low), K
        for i in range(m):
            used = min(caps[i], left)
            counts[i] += 3 * used
            left -= used
        assert left == 0 and sum(counts) == v
        assert all(0 <= counts[i] <= gaps[i] for i in range(m))
        if K:
            points = [0]
            for gap in gaps[:-1]:
                points.append(points[-1]+gap+1)
            cells = sorted(cell for p,count in zip(points,counts)
                           for cell in range(p+1,p+1+count))
            start = next(p+1 for p,count in zip(points,counts) if count >= 3)
        else:
            packet = packet_placement(data,counts)
            if packet is None:
                continue
            cells,start = packet
        return dict(data, phases=phases, residues=residues, minimum_counts=low,
                    minimum_total=t, extra_triples=K, triple_capacities=caps,
                    left_counts=counts, left_cells=cells, packet_start=start,
                    phases_checked=phases_checked)
    return None


def make_lift(tau, b, gaps, counts, left_cells=None):
    n, m = len(tau) + sum(gaps), len(tau)
    points = [0]
    for g in gaps[:-1]:
        points.append(points[-1] + g + 1)
    sigma = dict(zip(points, (points[tau[i]] for i in range(m))))
    left = set(left_cells) if left_cells is not None else set()
    if left_cells is None:
        for start, count in zip(points, counts):
            left.update(range(start + 1, start + 1 + count))
    assert len(left) == sum(counts) and not left.intersection(points)
    return tuple(sigma[i] + b - n * int(sigma[i] > i) if i in sigma
                 else i + b - n * int(i in left) for i in range(n))


def certificate(tau, b, gaps):
    row = count_witness(tau, b, gaps)
    if row is None:
        return None
    w = make_lift(tau, b, gaps, row['left_counts'],row['left_cells'])
    n = len(w)
    assert sum(w) == n * (n-1) // 2
    displacements = [w[i]-i for i in range(n)]
    assert max(displacements) - min(displacements) <= n
    code = right_code(w)
    length = row['a'] * b - row['q']
    assert sum(code) == length and all(c % 3 == 0 for c in code)
    path = finish_right(w)
    assert path is not None and 3 * len(path) == length
    assert len(path) <= (n*n//4 + 4)//3
    return dict(row, lift=w, path=path, length=length, moves=len(path))
