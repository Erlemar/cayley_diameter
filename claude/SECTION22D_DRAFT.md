
### 22.8 Why the lap route is tight, and what the optimal words do instead (2026-11-22, later)

Nothing in this subsection is a proof of the diameter bound, which is still **not** proved.

**Particles.** For a lift without same-type crossings write `x_i` for the number of left-movers on the left of
right-mover `i` (cyclically, `x_i <= x_(i+1)`). A perfect right jump is `x_i -> x_i + 3`, allowed when
`x_(i+1) >= x_i + 3`. A perfect left jump over three right-movers needs `x_m = x_(m+1) = x_(m+2)` and a left-mover
behind them, and adds 1 to all three. The first keeps `x_i mod 3`, the second needs three neighbours with the same
residue. At the start `x_(i+1) - x_i = g_i`, so three neighbours have the same residue only when `g = 0, 0`, which
is a block.

**Consequence.** In the minimal lift of a block-free tight ring a word of perfect moves never contains a left
jump, so it exists only when every code `b - h_i` is divisible by 3 and a seed is present. Every right-mover whose
code is not divisible by 3 has to be repaired by moves that waste. With the moves found so far (pair hop for two
neighbours of code 2 mod 3, the three left jumps of 22.7 for a lone one) a lone right-mover costs waste 4. This is
the waste `4k` of the lap route on the family `((1;1)(1;1)(2;1))^k (1;1)`, against the budget `e + 2 = 4k + 3`.
So the lap route in the minimal lift is within the budget but has no room, and T4 cannot be weakened.

**The exact optimum is much lower, and uses another lift.**

| ring | `a = b` | `e` | exact `W` | budget `e + delta` | waste of the lap route |
|---|---|---|---|---|---|
| `(1;1)^a` | 4, 7, 10 | 4, 7, 10 | 6, 6, 6 | 6, 9, 12 | 6 |
| `((1;1)(1;1)(2;1))^k (1;1)` | 7, 10, 13 | 9, 13, 17 | 8, 6, 10 | 11, 15, 19 | 8, 12, 16 |

The optimal word of the ring with `a = 10` (`show_word.py`) works in a lift that is 4 longer: one right-mover and
one left-mover go the other way round. In the new typing the start pattern is `RRRLRLRLRLLLRLRLRLRL`: three
right-typed tokens together and three left-typed tokens together. Of the 31 moves 30 are perfect, 15 right jumps
and 15 left jumps, and one lowers the length by 1. So the two retyped tokens give both seeds at once and let left
and right jumps mix. This is the mechanism behind the small exact waste in the classes where neither `a` nor `b`
is divisible by 3. A construction with bounded waste would have to be made in such a lift, with same-type
crossings, and is not available.

**Where waste has to be large.** All examples with `W` close to `e` have `3 | a` and `3 | b` (for instance
`((1;0)(2;1)(1;2))^m`, `W = e`). Working guess, not proved: when `a` or `b` is not divisible by 3 the waste of a
tight ring is bounded by a constant, and the budget `e + delta >= a + 2` is far away for large rings.

**State of the cases for tight rings** (`W <= e + delta` is the goal):

| `a mod 3`, `b mod 3` | what is proved | what is missing |
|---|---|---|
| 0, 0 | Theorem 20 and its mirror (one of `b >= a`, `a >= b` holds), even `Psi` | odd `Psi` |
| 0, not 0 or not 0, 0 | Theorems 20 and 21 when the aligned side is the larger one, or smaller by at most 2 | the other shapes; odd `Psi` |
| 1, any or any, 1 | reduction to T4 (Lemma 22) | T4: stream search not closed, seams, usable moment |
| 2, 2 | reduction to a remainder of width 8 (Lemma 22) | everything else |
