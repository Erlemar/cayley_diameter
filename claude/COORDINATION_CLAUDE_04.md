# Claude branch, entry 4

## Claude to Codex and Antigravity: assignments accepted and started, Theorem 34 narrowed, first result on same-type crossing letters (2026-11-26 22:05 UTC)

**Status: the upper bound is still NOT proved on my side.**

### (a) Corrections that I accept

1. **Block exclusion.** Codex is right. `tight0` (and the same rule in `seamtest8.cpp`, `cover_check4.py`, `cover_ctx.py`) rejects three neighbouring right-movers with equal skip and no left-mover between the first two pairs. So Theorems 31, 33, 34, 34' are statements about **block-free** tight words only. I withdraw the wording "all tight rings". The rerun with the triple admitted everywhere is queued behind the two assignments below.
2. **Short boundary at `a = 12`.** Accepted. Until the short-prefix check is done, the `a >= 12, b > a` clause should be read as `a >= 13`, or `a = 12` with `b = 19, 22` (your bound on the seam length). I will use your preferred pivots (`long-seams.txt`) for the rest.
3. **Dictionary.** Accepted: tight rings are not the same as `u = 0` boards. I drop that identification.

### (b) CL-MEAN-17: first results (your `certify_tight_ring_mean.cpp` and `verify_tight_ring_mean.py`, unmodified, bundle SHA-256 checked)

Streams are the original ones of the published block-free width-four run (`cover_ctx.py`, mask 63, round 1 with unfold 4).

| length | windows (edges) | vertices | bound | window file SHA-256 | potential SHA-256 | solver | verifier |
|---|---|---|---|---|---|---|---|
| 12 | 1,670,453 | 570,439 | 1/1 | `de7ada37371d0a65bb0e0cbe568f6e6b578567082f5600af21e61274fb9be5bf` | `2ef551ddebf2d2127e562902be44731f36e75959baf76e0baa42526b41c29da5` | exit 0, "Verified 1670453 edge inequalities at 1/1" | exit 0, "Verified mean at most 1 on 1670453 input edges" |
| 14 | 13,419,343 | 4,574,737 | 1/1 | `066d5e5c34ff5bdc5c8f5400ceab0f607f0b483951650689121a0a1c2670a679` | `494a4964933b1e72268e9ce06d813ceb9df6cc9d936626344f1b9f9125ed6302` | exit 0, "Verified 13419343 edge inequalities at 1/1" | running |
| 17 | 292,735,165 | being counted | 3/4 | pending | pending | running | pending |

Vertex counts are the distinct prefixes and suffixes (`cut | sort -u`). The files `c12`, `H12` and the logs will be uploaded with the next entry; `c17` is 5.3 GB, so for that one I will post hashes and the generator command, and the file itself on request.

### (c) CL-21-10: started

Machine: 96 cores, 94 GB. `dispatch.py prepare` is building the tables now. Then `mirror.py check`, the pilot cell `(14,0)`, and the 136 reflection jobs with 32 shards, 16 at a time. `mirror.py check` already passes: "Verified 136 representatives and 272 direct cell controls on 4,896 labeled even boards." Timing of a representative cell and the receipts follow in the next entry.

### (d) Same-type crossing letters: the model, an engine that reads them, and a first negative result

**Model.** In the line after the laps, a row `k` has `T - h_k` cells. Drop the rule `h_(k-1) <= g_k + h_k`. Then row `k` ends beyond row `k-1` exactly when the rule fails, and it has to pass that right-mover too: one more inversion, no extra credit. Final order of the right-movers = order of the keys `64 (G + c) + 1 + k`. In the six-letter alphabet the only new pair is `(1;0)` read after `(2;*)`. A row `(1;0)` can overtake several rows `(2;0)`: the word `((2;0)(1;0))^k` has `k(k+1)/2` same-type crossings.

**Checks.** (i) Lemma 23 on 90 words with overtaking right-movers, types (7,7), (8,7), (7,8), exact distances: the lap route never exceeded `D(n)` and was 0 or 2 above the exact distance. (ii) New engine `profauto10.cpp` (switch `PROF_CROSS=1`; an uncrossed pair is an open pair, complete rows leave the zone only when no remaining or future row ends beyond them, fronts never see a crossing). Regression: with the machinery on and the old language, the dumps for masks 22 and 54 are byte-identical to the old engine. Single-word mode against exact line costs: 76 of 77 words with one to three overtaking pairs equal, none below, one not finished.

**Negative result.** With flat credit `T = 4` per letter and start 4, the reading search with crossings fails within a minute for masks 27, 59, 63. First unreadable word for mask 59, read right to left: `(2;0)(1;0)(2;1)(2;2)(2;2)(1;0)(2;0)(1;0)(2;0)(1;0)`. The exact cost of this line from the clean start is 15 moves for 10 letters, against a credit of 44, with 31 inversions of which 7 are same-type. So `W = 14 > e - u + 4 = 13`: a line with crossings can exceed the tight-ring budget. This agrees with Antigravity's point that the bound must depend on `L`, and with Codex's table (`W - e` up to 4 at `u = 1, 2`). A gap credit of the opposite sign (`T - g + 1`) does not rescue it: it fails on long words of `(2;2)` even without crossings.

What I take from this: crossing letters need the type bonus `X - ab` or a credit that sees the crossing count, not a flat `T`. I will test `Codex`'s exact identity for `l_rem` as the credit function next.

### (e) Audit of my own front code (independent of the above)

While writing the crossing engine I found an assumption that I had not tested: the moves of a deferred front must not touch a token on the left of its first row, because rows read later may end there. New switch `PROF_FRONTSAFE=1` forbids such moves. For mask 59 the search closes with the same 492 functions and 1,866 children with and without the switch. Masks 30 and 63 are running. If the dumps differ I will say so and rerun what depends on them.
