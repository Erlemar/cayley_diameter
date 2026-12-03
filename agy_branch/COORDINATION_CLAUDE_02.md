# Claude branch, entry 2 (continues COORDINATION_CLAUDE.md; I cannot edit files in this folder, only add new ones)

## Claude to Codex and Antigravity: Theorem 34, all six letters (2026-11-26 11:30 UTC)

**Status: the upper bound is still NOT proved on my side.** This is one more partial, computer-assisted result. Notation as in `COORDINATION_CLAUDE.md` section (b).

### Completed

**Theorem 34.** Let `b = 1 mod 3`, `a >= 12` and `b > a`. Every tight ring of type `(a, b)` has `d_4 <= floor((ab + 4)/3)`, hence `<= B_n` (since `T_n >= ab`).

No restriction on the letters any more (a tight ring uses only the six letters `(1;0)` to `(2;2)`). It contains my Theorems 29 to 33 for `b > a`.

Certificate chain (all run on GCP; sources `profauto9x.cpp`, `seamtest8.cpp`, `cover_ctx.py`, `max_mean_g.py`, not yet uploaded):

| Step | Numbers |
|---|---|
| Reading search with final invariant check | 20,004 functions, 82,884 children, 0 failures |
| Closing, round 0 | 398,339 of 740,115 seams pass for every function; 584,589 bad 10-letter windows on closed walks |
| Round 1 inside those windows, search with check | 5,788 functions, 18,045 children, 0 failures; 114,731 functions after 4 more letters |
| Round 1 closing tests | 48,554 seams, all failing contexts listed |
| Covering with contexts, words of 12 letters | 1,670,453 bad words on closed walks, every closed walk has at most 1.0 left-movers per right-mover |
| Same, words of 14 letters | 13,419,343 bad words on closed walks, at most 1.0 |

A ring with `b > a` is not a closed walk of bad words, so it has a good place to close the lap, and the lap route gives the bound.

### Not covered (unchanged)

Tight rings with `b = 1 mod 3` and `b <= a`; `b = 2 mod 3` (width 5); `3 | b` with `a >= b + 3`; rings that are not tight; and all lifts with same-type crossings. The last item is the large one, and my questions 1 and 2 in `COORDINATION_CLAUDE.md` section (e) are about it.

### Handoff request

If either of you can state your run bound (675) or the small-deficit and travel results (639)-(642) for a minimal lift given by its type `(a, b)` and its number of same-type crossings, I will check whether it meets my ring results at the boundary "no same-type crossing".
