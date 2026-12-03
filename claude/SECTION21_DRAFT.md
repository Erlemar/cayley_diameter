
## 21. Theorem 21: tight rings with one or two more right-movers than left-movers (2026-11-22, late)

The diameter bound is still **not** proved. This section extends Theorem 20 by two types and records what the
same day showed about the residues that stay open.

### 21.1 Statement

**Theorem 21 (computer-assisted).** Let a lift without same-type crossings have `a` right-movers and `b`
left-movers with `3 | b`, `b >= 6` and `a = b + 1` or `a = b + 2`. Suppose every right-mover skips one or two
left-movers, every left-mover is skipped (blocks allowed), and `Psi = sum of (h_i mod 3)` is even. Then the lift
is sorted by `ab/3` right jumps, so `W <= e`.

With Theorem 20 and the mirror statement this covers, among tight rings, both balanced types for
`n = 1 mod 6` (`(3k+1, 3k)` and its mirror) and the types `(3k+2, 3k)` for `n = 2 mod 6`, in the parity class
that the diameter needs (section 8.1). Nothing in Lemma 19 uses `b >= a`: its proof needs `3 | b` and
`b >= 11` only. What used `b >= a` in Theorem 20 was the cover argument, and that is what is redone here.

### 21.2 Proof for `b >= 12`

The seam files, the automaton dumps and the avoiding graph are those of Theorem 20 (`sx_l5_83.txt` with
`xdfa_l5.bin` for block-free words, `sx_blk.txt` with `xdfa_blk.bin` when blocks are allowed).

1. A ring that contains a universal seam is accepted when cut there (definition of a universal seam, 20.5), and
   Lemma 19 turns the accepted lap into `ab/3` right jumps.
2. A ring without a universal seam is a closed walk in the avoiding graph. `avoid.exe` finds one component with
   a cycle for each alphabet (381,655 and 908,450 nodes), largest cycle mean 0, with integer potentials `X` such
   that every edge has reduced weight `r = w + X(head) - X(tail) <= 0`. A ring with `a = b + K` has weight `-K`,
   hence total reduced weight `-K`.
   * `K = 1`: exactly one edge with `r = -1`; all others have `r = 0`. The rings are "one closing edge plus a
     path of zero edges back" (271 closing edges for block-free words, 298 with blocks).
   * `K = 2`: one edge with `r = -2` and a zero path (72 / 81 closing edges), or two edges with `r = -1` joined
     by two zero paths (14,473 / 18,077 closing edges; every such ring is seen twice).
3. `avoidneg2.exe` explores, for each closing edge, the product of the zero paths with the automaton (plain lap
   and all leftover gadgets), read from every origin `0 .. 16` letters after the closing edge at once. The product
   is finite (at most 1,875 states for `K = 1`, about one million for `K = 2`), so the check covers rings of every
   length. Rings shorter than 25 letters are kept letter by letter, so each failure among them is one explicit
   ring.

   | alphabet | `K` | ring classes checked | not accepted from these origins | lengths of the failures |
   |---|---|---|---|---|
   | block-free | 1 | 411 | 2 | 13 |
   | blocks allowed | 1 | 414 | 2 | 13 |
   | block-free | 2 | 2,137 + 203,613 | 149 (76 rings) | 14, 17, 20 |
   | blocks allowed | 2 | 2,222 + 223,039 | 155 (79 rings) | 14, 17, 20 |

   So every ring of the theorem with at least 23 letters is accepted, and so is every shorter one except 2
   rings with `(a, b) = (13, 12)` and 79 rings with `(14, 12)`, `(17, 15)`, `(20, 18)` (72, 5 and 2 of them).
4. The 81 exceptional rings have no accepted origin at all (`xscan.exe`), but each has a word of exactly `ab/3`
   right jumps under the potential rule (`jonly.exe`, exhaustive search; files `neg1b_noorigin.jonly`,
   `neg2b_noorigin.jonly`).

Independent check of steps 1 to 3 by plain enumeration (block-free words): all 1,390,952 rings with
`(a, b) = (13, 12)` were run through the automaton from every origin, and exactly 2 have no accepted origin; all
4,395,202 rings with `(14, 12)`, exactly 69. These are the numbers the family analysis gives. At `(16, 15)`
(86,477,568 rings) 14 rings contain no universal seam and all 14 are accepted.

### 21.3 Small sizes

`b = 9` and `b = 6` are below the range of Lemma 19 and were searched directly (`jonly_batch.py`, every tight
ring with blocks allowed and even `Psi`):

| `a` | `b` | rings | with a word of `ab/3` right jumps |
|---|---|---|---|
| 7 | 6 | 473 | 473 |
| 8 | 6 | 1,157 | 1,157 |
| 10 | 9 | 24,100 | 24,100 |
| 11 | 9 | 69,151 | 69,151 |

For `b = 3` (`n = 7, 8`, outside the range of the conjecture) the search does not find such a word for every ring,
which is why the theorem starts at `b = 6`.

### 21.4 Tools

`avoidneg.cpp` (first version, one origin), `avoidneg2.cpp` (built by `mk_avoidneg2.py` from the head of
`avoid.cpp` and `avoidneg2_tail.txt`; usage
`avoidneg2 seamfile dumpfile ALLOWBLK MINLEN maxshow SHIFT failfile K`), `dedupe_rings.py`, `jonly_rings2.py`,
`jonly_batch.py`, `xscan_ab.py`, `jonly_ab.py`.

### 21.5 What the same day showed about the open residues

Exact distances of tight rings (`tight_exact.py`, `tight2.exe`), random samples:

| `a = b` | residue of `b` | rings | largest `W` | least `e` | largest `W - e` |
|---|---|---|---|---|---|
| 6 | 0 | 60 | 10 | 7 | 0 |
| 7 | 1 | 80 | 10 | 8 | -1 |
| 8 | 2 | 60 | 8 | 10 | -4 |
| 9 | 0 | 30 | 12 | 11 | 0 |
| 10 | 1 | 40 | 10 | 12 | -4 |
| 11 | 2 | 30 | 8 | 15 | -7 |
| 12 | 0 | 24 | 12 | 16 | -6 |

1. **Where the bound is sharp.** The family `((1;0)(2;1)(1;2))^m` (`a = b = 3m`) has class-flow bound `W >= e`
   over all binary lifts for `m = 2..5` (`ring_lb.py`), and `W = e` by Theorem 20. For `b = 1, 2 mod 3` no such
   family was found, and the samples above show `W` staying near 10 while `e` grows with `a`.
2. **Optimal words often leave the minimal lift.** `(1;1)^8` (`n = 16`) has `W = 4`, reached by a PERFECT word in
   a lift 4 longer: one right-mover and one left-mover retyped. `(1;1)^9` has `W = 6` = 4 for the lift plus one
   move of type -1. Inside the minimal lift the best monotone word of `(1;1)^8` has `W = 10`, exactly the budget
   `e + delta`, and `(1;1)^11` has `W = 10` again, `(1;1)^10` has 6 (`mono_lift.exe`, `minlift_flat.py`): five
   moves of type -1 whatever the size, spread over the word, with returns that come much later. So the
   minimal lift is enough for flat rings, but only with returns deferred across the whole word.
3. **Cost of retyping.** For a tight ring, retyping a set `A` of right-movers as left-movers and a set `B` of
   left-movers as right-movers (`|A| = |B|`) gives a lift longer by twice the number of bump cells in the rows of
   `A` and the columns of `B` (counted once; derived by counting crossing pairs, checked on the examples of item
   2). A pair with `h = h' = 1` that is not a bump pair costs 4.
4. **A second way to pay 4.** `(2;1)(1;1)^6` (`n = 14`, one needy right-mover among free ones) has `W = 4` in
   the minimal lift: one left jump and one right jump of type -1 at the very start create one inversion of each
   kind, an `LLL` and an `RRR` appear, everything else is perfect, and the two inversions are undone by perfect
   moves much later (the last move of the word undoes one of them). Deferred returns act as catalysts in the same
   way as retyped tokens.
5. **Phase model.** Phases of right-movers mod 3, `P` = pair hop on two consecutive ones done at once (`+2` each,
   cost 2), `V` = left jump over three consecutive right-movers with equal phases (`+1` each, free). Its optimum
   (`phase_model.py`, `phasemin.cpp`) equals the exact `W` for most random tight rings and differs by 6 or 12
   otherwise, in both directions. For flat rings with `b = 2 mod 3` it gives `2a` where the truth is 10 at most:
   immediate pair hops are too weak, the two halves of a pair hop have to be separated in time.
6. **Group form.** With `x` = left-mover, `y` = right-mover in `Gamma = Z_3 * Z_3`, the band of a ring is an annular
   diagram between the pattern word `w0 = prod (y x^(g_k))` and the same word with each `y` replaced by
   `x^(m_k) y x^(-m_k)`, `m_k = b - h_k`. Perfect sortability inside the lift needs
   `gamma = prod (y x^(g_k)) * (prod (x^(m_k) y x^(g_k - m_k)))^(-1) = 1`; a pair hop done at once is a conjugate
   of `[x^(-1), y x^p y]`. For a rotation `gamma = [w0, x^b]`.
7. **Hub decomposition.** If some right-mover skips exactly the left-movers of its own gap, the state "all
   right-movers in one gap" lies inside the band and splits it into two Young diagrams; bar tilings of simply
   connected regions are always executable. A staircase with unit steps needs a number of defects linear in its
   size (colouring by diagonals), so the hub alone is not enough.

Consequence for the plan of 20.16: for residues 1 and 2 the waste to be proved is far below the budget, and
words inside the minimal lift exist with a bounded number of imperfect moves, but their returns are deferred
beyond any window. That is what the lap models with a bounded list cannot express, and it is the reason every
game on them ended with an empty safe set. The next model has to carry one inverted pair of each kind (or one
retyped pair) through the whole lap.
