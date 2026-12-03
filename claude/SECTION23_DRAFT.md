
## 23. Laps first, in a typing with a block (2026-11-22, night)

The diameter bound is still **not** proved. This section gives a reduction that needs no usable moment and no
seam, and data which say that it stays inside the budget in the classes where neither Theorem 20 nor Theorem 21
applies.

### 23.1 Laps as elements, and Lemma 23

Fix any set `T` of `b` positions (left-typed), `a = n - b`. If the pattern has a right-typed position followed by
three left-typed positions, Claim A (mirror form) applies to the start arrangement of every permutation: the
right-typed tokens can jump once each over three left-typed tokens, `a` moves. The result does not depend on the
permutation: every right-typed token stands 3 places to the right, and the left-typed token from the `m`-th
left-typed position `l_m` stands at `l_(m-3) + 3`. The pattern is the old one moved by 3, so the lap can be
repeated. With `rho` the rotation by one place and `sigma_T` the cyclic shift of the left-typed tokens by one
slot, `p` laps are the element `rho^(3p) sigma_T^(-3p)`, of distance at most `p a`.

**Lemma 23.** Let the pattern `T` contain a right-typed position followed by three left-typed positions. For every
permutation `x` and every `p >= 1`

    d(x) <= p a + d(y),     y(q) = x(q) - 3p  (q right-typed),     y(l_m) = x(l_(m+3p)) - 3p.

*Proof.* Lemma 22 (mirror form) with the empty word before the laps: at the start the left-typed tokens stand in
their starting order. Equivalently, the triangle inequality for the element above. QED

The mirror statement: if the pattern contains three right-typed positions followed by a left-typed one, then
`d(x) <= p b + d(y)` with laps of left jumps. Nothing is assumed about `x`: no lift, no ring, no tightness. The
typing is a free choice, and so is `p`.

### 23.2 The retyped lift of a ring

For a tight ring take the typing of its lift and change two tokens: one right-mover `rho*` becomes left-typed and
one left-mover `lambda*` becomes right-typed. This is the typing of the lift in which these two tokens go the
other way round (longer by twice the bumps in the row of `rho*` and the column of `lambda*`, so by 4 at least).
If `rho*` has a left-mover on each side, the three tokens are a block of left-typed tokens and Lemma 23 applies at
time 0. In the remainder `y` every right-typed token passes its `c - 3p` nearest left-typed tokens (`c` its code
in the retyped lift), the same-type crossings of `lambda*` stay where they are, and those of `rho*` move `3p`
slots along the left-typed tokens. No token has to pass the block from the other side once `c - 3p <= 3`, so the
remainder is a problem on a line that starts at the block.

### 23.3 Data (`retyped_laps.py`, `retyped_laps2.py`; exact distances by `tight3.exe`)

For each ring: all choices of `(rho*, lambda*)` that give a block, the exact distance of the remainder, and the
total `p a + d(y)` against the budget `floor((ab + 4)/3)`.

| ring | `(a, b)` | exact `d` | budget | `p` | best total | choices within the budget |
|---|---|---|---|---|---|---|
| `(1;1)^7` | (7,7) | 16 | 17 | 1 | 16 | 21 of 35 |
| `((1;1)(1;1)(2;1))^2 (1;1)` | (7,7) | 16 | 17 | 1 | 16 | 25 of 35 |
| 8 random tight rings | (7,7) | | 17 | 1 | 15 or 16 | 25 of 31 in one ring, all in the other seven |
| `(1;1)^10` | (10,10) | 32 | 34 | 2 | 32 | 80 of 80 |
| `((1;1)(1;1)(2;1))^3 (1;1)` | (10,10) | 31 | 34 | 2 | 33 | 69 of 80 |
| one random tight ring | (10,10) | 30 | 34 | 2 | 32 | 60 of 60 |
| `(1;1)^8` | (8,8) | 20 | 22 | 1 | 22 | 48 of 48 |
| 5 random tight rings | (8,8) | 18 to 20 | 22 | 1 | equal to the exact distance | all |
| 4 random tight rings | (7,8) | 14 to 17 | 20 | 1 | 16 to 18 | all |
| 4 random tight rings | (8,7) | 14 to 17 | 20 | 1 | 16 or 17 | all |
| 3 random tight rings | (8,10) | 23 to 25 | 28 | 1 or 2 | 24 or 25 | all, or 59 of 61 |
| `(1;1)^6` (both sides divisible by 3) | (6,6) | 12 | 13 | 1 | 14 | none |
| 6 random tight rings | (6,6) | 10 to 12 | 13 | 1 | equal to the exact distance | 12 to 21 of 18 to 21 |
| `(1;1)^5` | (5,5) | 8 | 9 | 1 | 10 | none |

So in the classes `b = 1` and `b = 2` modulo 3 the retyped lap route was inside the budget for every ring tried,
for most or all choices of the two tokens, and often gives the exact distance. It fails for the flat ring with
`3 | a, 3 | b`, which sits on its budget in the minimal lift (Theorem 20 covers it), and for the small flat ring
with 5 right-movers.

### 23.4 What a proof along this route needs

1. A bound `d(y) <= floor((t a + 4)/3)` for the remainder of width `t = b - 3p` (4 for `b = 1 mod 3`, 5 for
   `b = 2 mod 3`), for a suitable choice of the two tokens, for all tight rings. The remainder is a line: the
   stream search of 22.7 applies without the flag and without a seam, but with a few special tokens near the two
   ends of the line (the retyped left-mover, one or two right-movers with a code larger by 1, one pair of
   left-movers that has to change order), and with the condition that the line ends sorted.
2. A rule for the choice of the two tokens, or a proof that some choice works in every ring. In the data most
   choices work, but not all (for example not when `lambda*` is skipped by two right-movers).
3. Small sizes by enumeration, and then the rings that are not tight and the lifts with same-type crossings.
   Lemma 23 itself applies to them without change.
