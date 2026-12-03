"""Reproduce the scoped input audits in the research note using the standard library."""

from functools import lru_cache
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import runpy

from wrapped4_bridge import apply_affine


DATA = Path(__file__).resolve().parent / "dataset"


def check_manifest():
    records = json.loads((DATA / "codex_manifest.json").read_text())["files"]
    for record in records:
        payload = (DATA / "codex" / record["path"]).read_bytes()
        assert len(payload) == record["bytes"]
        assert sha256(payload).hexdigest() == record["sha256"]
    return len(records)


def physical_ball(start, radius=None):
    seen = {start}
    frontier = seen.copy()
    layers = [1]
    while radius is None or len(layers) <= radius:
        nxt = set()
        for perm in frontier:
            for i in range(len(start)):
                x = perm[i:] + perm[:i]
                for y in (x[1:4] + x[:1] + x[4:], x[3:4] + x[:3] + x[4:]):
                    child = y[-i:] + y[:-i] if i else y
                    if child not in seen:
                        nxt.add(child)
        if not nxt:
            break
        seen.update(nxt)
        layers.append(len(nxt))
        frontier = nxt
    return seen, layers


def affine_length(w):
    return sum(abs((b - a) // len(w)) for i, a in enumerate(w) for b in w[i + 1:])


def check_lift_obstruction():
    first = (-5, 6, 8, -1, 10, 9, 1, 12, 2, 5, 4, 15)
    other = (-5, 6, -4, -1, 10, 9, 1, 12, 2, 5, 16, 15)
    word = (-10, -12, -1, -4, 8, -5, 2, 11, 1, 8, -6, 8)
    n = len(first)
    assert all((a - b) % n == 0 for a, b in zip(first, other))
    for source in (first, other):
        disp = [value - i for i, value in enumerate(source)]
        assert sum(disp) == 0 and max(disp) - min(disp) <= n
        assert affine_length(source) == 32

    @lru_cache(None)
    def possible(w, remaining):
        h = affine_length(w)
        if h == 0:
            return True
        if h > 3 * remaining:
            return False
        for i in range(n):
            window = [w[j % n] + (j // n) * n for j in range(i, i + 4)]
            for direction in (1, -1):
                if direction == 1:
                    removed = sum(window[0] > v for v in window[1:])
                else:
                    removed = sum(v > window[3] for v in window[:3])
                if h + 3 - 2 * removed <= 3 * (remaining - 1):
                    child = apply_affine(w, (direction * (i + 1),))
                    if possible(tuple(child), remaining - 1):
                        return True
        return False

    assert not possible(first, 12)
    assert apply_affine(other, word) == list(range(n))
    return possible.cache_info().currsize


def check_frozen_table():
    bank = DATA / "codex" / "dense_bank_goal"
    routines = runpy.run_path(str(bank / "verify_cyclic_obstruction.py"))
    payload = (bank / "frozen_bank_tile_tables.txt").read_bytes()
    assert sha256(payload).hexdigest() == routines["EXPECTED"]
    tables = routines["load_tables"](payload)
    word = (bank / "cyclic_rejected_word.txt").read_text().strip()
    assert len(word) == 124
    assert not routines["cyclic_normal_paths"](word, tables)
    assert not routines["cyclic_anchor_paths"](word, tables, 1)
    assert not routines["cyclic_anchor_paths"](word, tables, 2)


if __name__ == "__main__":
    print(f"{check_manifest()} manifest records verified")
    states, layers = physical_ball(bytes(range(9)))
    assert len(states) == factorial(9) and len(layers) - 1 == 8
    print("S9 sphere sizes", layers)
    target = bytes((1, 0, 8, 9, 7, 6, 5, 4, 3, 2))
    left, _ = physical_ball(bytes(range(10)), 4)
    right, _ = physical_ball(target, 4)
    assert len(left) == len(right) == 50803 and left.isdisjoint(right)
    print("The even ten-cell child has disjoint radius-four balls of size 50,803")
    print(f"Twelve-cell fixed lift excluded at depth 12 in {check_lift_obstruction()} cached states")
    check_frozen_table()
    print("The 124-letter word admits no frozen normal or anchored tiling")
