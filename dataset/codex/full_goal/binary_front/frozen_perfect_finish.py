"""Frozen mathematical helper functions, copied verbatim from reviewed sources.

Origin and exact hashes are recorded in frozen_routing_manifest.json.
This module contains no CLI operations.
"""

from code_finish import right_code
from nr_check import apply_move


def fast_finish(w):
    """Codex's zero-packet finisher with incremental code updates (no O(n^2) recomputation per jump).
    Every jump is asserted perfect; the caller must verify the full word with check_path and the length
    identity, which certifies it independently of the update rule."""
    n = len(w)
    code = right_code(w)
    if any(c % 3 for c in code):
        return None
    if sum(code) == 0:
        return []
    starts = [i for i in range(n) if all(code[(i + k) % n] == 0 for k in range(3))]
    if not starts:
        return None
    start = starts[0]
    word = []
    remaining = sum(code)
    while remaining:
        pred = (start - 1) % n
        if code[pred] == 0:
            start = pred
            continue
        assert code[pred] >= 3
        w, dl = apply_move(w, pred, 1)
        assert dl == -3, "packet jump not perfect"
        c = code[pred]
        code[pred] = code[start] = code[(start + 1) % n] = 0
        code[(start + 2) % n] = c - 3
        word.append((pred, 1))
        start = pred
        remaining -= 3
    return word
