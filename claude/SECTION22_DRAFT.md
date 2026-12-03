
## 22. Laps and thin remainders: Lemma 22 (2026-11-22, night)

The diameter bound is still **not** proved. This section gives a reduction that is proved and checked on real
tokens, and a conjecture about a much smaller object that would settle the tight rings of the open residues.

### 22.1 A lap of left jumps

Fix `n = a + b` and a set of `b` positions, the **left-typed** ones; the other `a` positions are right-typed. A
token keeps the type of its starting position. Nothing else is assumed here (no lift, no ring).

**Claim A.** Let `C` be an arrangement in which some left-typed token has three right-typed tokens immediately on
its left. Let the left-typed tokens jump once each, in their order to the right starting with that one, each over
the three tokens on its left. Then every jump is over three right-typed tokens. Afterwards every left-typed token
stands 3 places to the left, the right-typed tokens have kept their cyclic order, and each of them stands where the
right-typed token three places ahead of it stood, minus 3.

*Proof.* When the turn of a left-typed token `M` comes, the tokens between the old place of its predecessor and
`M` are right-typed, and immediately before them stand the three tokens the predecessor has just jumped over. So
`M` has at least three right-typed tokens on its left. Each left-typed token moves 3 places left, so the set of
left-typed places is rotated by -3, and so is the set of right-typed places. Right-typed tokens never pass each
other, so they are shifted by a constant number `k` of places in their own order; their total displacement is
`3b` (three tokens move one place in each of `b` jumps) and also `k n - 3a`, hence `k = 3`. QED

Call this word of `b` moves a **lap** `Lambda(C)`. The mirror statement (right-typed tokens jump right over three
left-typed tokens, `a` moves) holds in the same way.

### 22.2 Lemma 22 (lap insertion)

Write `y(q)` for the target of the token that starts at position `q`, and `r_1 < ... < r_a` for the right-typed
positions (indices modulo `a`).

**Lemma 22.** Let `v = v_1 v_2` sort `y`, and let `C` be the arrangement after `v_1`. Suppose that in `C` the
right-typed tokens stand in their starting cyclic order and that some left-typed token has three right-typed tokens
on its left. For `p >= 1` define `x` by

    x(q)   = y(q) - 3p             for left-typed q,
    x(r_m) = y(r_(m+3p)) - 3p      for right-typed positions.

Then `x` is a permutation, and the word `v_1`, then `p` laps, then `v_2` with every position lowered by `3p`, sorts
`x`. So `d(x) <= |v| + p b`.

*Proof.* After `v_1` the token from `q` stands at some place `C(q)`. By Claim A, after `p` laps a left-typed token
stands at `C(q) - 3p` and a right-typed token from `r_m` stands at `C(r_(m+3p)) - 3p`, because the right-typed
tokens stand in their starting order in `C`. The types now form the pattern of `C` rotated by `-3p`. The rotated
copy of `v_2` moves the token at `z - 3p` as `v_2` moves the token at `z`, so it ends at the target under `v` of
the token that stood at `z` in `C`, minus `3p`. That is `y(q) - 3p` for a left-typed token and
`y(r_(m+3p)) - 3p` for a right-typed one. QED

The condition on the order of the right-typed tokens is necessary: with a pending inversion between two of them
the rotated copy of `v_2` undoes the wrong pair. Pending inversions between left-typed tokens do no harm.

For a lift without same-type crossings on the pattern, `x` is the ring in which right-mover `m` has to pass
`b - h_m` left-movers, and `y` is the ring on the same pattern in which the right-mover of slot `m` passes the
left-movers between slot `m` and slot `m + s` except the last `h_(m+s)`, with `s = a - 3p`. Every left-mover then
passes `3p` right-movers less than in `x`. Write `y_s` for it, the **remainder** of `x` after `p` laps. It has
`L(y_s) = s b - e`, the same bumps as `x`, and

    d(x) <= floor((ab + 4)/3)      follows from      d*(y_s) <= floor((s b + 4)/3),

where `d*` is the least length of a word for `y_s` that has a moment as in the lemma. In waste: `W(x) <= W*(y_s)`.

Check on real tokens (`lap_insert_test.py`): random tight rings with 7 to 10 right-movers, all `s`, an optimal
word of `y_s` from `tight2.exe`, the first usable moment, `p` laps inserted: 228 words, all sort `x` in
`d(y_s) + p b` moves. In 55 further cases the optimal word that the search returned had no usable moment.

### 22.3 Thin remainders: data

`thin_one.py`, `thin_remainder2.py`, `thin_all.py`, `thin_sample.py`; exact distances by `tight2.exe`.

| ring | `e + delta` | `W(y_s)` for the admissible `s` |
|---|---|---|
| `(1;1)^7` | 9 | `s = 1`: 0, `s = 4`: 6 |
| `(1;1)^10` | 12 | 1: 0, 4: 6, 7: 6 |
| `(1;1)^8` | 10 | 2: 22, 5: 10 |
| `(1;1)^11` | 13 | 2: 28, 5: 16, 8: 10 |
| `(1;1)^9` | 12 | 3: 12, 6: 12 |
| `((1;0)(2;1)(1;2))^4` | 19 | 3: 16, 6: 16, 9: 16 |

In all of these data `W(y_s)` does not increase with `s` (as Lemma 22 predicts whenever a usable moment exists), and
it is at least the exact `W(x)`. For
the family that is exactly on budget every remainder costs `e`. For `a = 1 mod 3` the least admissible width is
`s = 4`: **one lap with bumps**, in which every left-mover passes its `4 - h'` nearest right-movers on the left.

**Conjecture T4.** For a tight ring with `a = 1 mod 3` whose left-movers are skipped at most four times,
`d*(y_4) <= floor((4b + 4)/3)`.

By Lemma 22 this gives the bound of the budget for all such rings, whatever `b`; the mirror statement (laps of
right jumps, every right-mover passes its `4 - h` nearest left-movers, `b = 1 mod 3`) gives it for `b = 1 mod 3`.
Evidence for `d(y_4) <= floor((4b+4)/3)`, without the condition on a usable moment:

| `a` | `b` | rings | remainder exists | above the bound | least margin |
|---|---|---|---|---|---|
| 7 | 6 | all 1,238 | 1,180 | 0 | 0 |
| 7 | 7 | all 1,180 | 1,170 | 0 | 0 |
| 7 | 8 | all 856 | 856 | 0 | 1 |
| 10 | 9 | 150 random | 142 | 0 | 1 |
| 10 | 10 | 150 random | 143 | 0 | 1 |
| 10 | 11 | 150 random | 150 | 0 | 2 |

The margin grows with the size, as it should: the bound allows about `b/3` moves more than one move for each
left-mover. For `a = 2 mod 3` the width 5 is not enough (`(1;1)^11` has `W(y_5) = 16` against 13) and the width 8
is the first candidate.

### 22.4 What this changes

The remainder `y_4` has no long journeys. Every left-mover has at most three crossings to make, every word for it
is local, and the budget has slack of one unit of waste for every left-mover that is skipped once. A proof of T4 is
a statement about cyclic words over a small alphabet in which no store, no loan and no deferred return across the
ring is needed; the catalysts that defeated the lap models of section 20 are now supplied by Lemma 22 (the laps
are inserted where the word of `y_4` first has three right-movers together). This is the next thing to attempt:
a game or an automaton for T4, then the width 8 for `a = 2 mod 3`.
