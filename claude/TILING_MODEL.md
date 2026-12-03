# Code calculus and the tiling model: proved lemmas, and what is still conjecture

2026-11-21. Companion to `ANALYSIS.md` (sections 11, 12) and `THEOREM_A.md`.
Everything under "Lemma" is proved here. Everything under "Observation" is data. The upper bound for the
diameter is **not** proved in this file.

## 1. Setting

An affine permutation of period `n` is a bijection `t : Z -> Z` with `t(p+n) = t(p)+n`; it has degree zero when
`sum_{p=0}^{n-1} (t(p)-p) = 0`. It projects to the permutation `arr[p] = t(p) mod n`. A move rotates the four
tokens at positions `s..s+3` (and all their translates): `J_s` sends the token at `s` to `s+3` (a jump to the
right over three tokens), `K_s` sends the token at `s+3` to `s` (a jump to the left).

* code `c(p) = #{ q > p : t(q) < t(p) }`, dual code `c*(p) = #{ q < p : t(q) > t(p) }`;
* `l(t) = sum_{p=0}^{n-1} c(p) = sum c*(p)` is the affine length;
* `d(x)` is the least number of moves that sort some lift of `x`; a word of `T` moves sorting a lift of
  length `l` has waste `3T - l` inside that lift.

"Token `A` is larger than token `B`" means `t(A) > t(B)`.

## 2. Code rules

**Lemma 1 (adjacent swap).** Exchange the tokens at `p` and `p+1`, with codes `(u, v)`.

* If `t(p) > t(p+1)` then `u > v`, the new codes are `(v, u-1)` and the length drops by 1.
* If `t(p) < t(p+1)` then `u <= v`, the new codes are `(v+1, u)` and the length grows by 1.

No other code changes.

*Proof.* Tokens to the right of `p+1` that are smaller than `t(p+1)` are smaller than `t(p)` in the first case,
so `u >= v+1`; in the second case every token counted by `u` is counted by `v`. After the exchange the token that
moved right has lost (first case) or kept (second case) the other one among its later smaller tokens, and the
token that moved left has kept (first case) or gained (second case) it. Codes of other positions count the same
sets. `[]`

So the order of two adjacent tokens can be read off their codes: `t(p) > t(p+1)` iff `c(p) > c(p+1)`.

**Lemma 2 (jumps).** Let the codes at `s..s+3` be `(u, x, y, z)`.

1. `J_s` lowers the length by 3 iff `u > x`, `u-1 > y`, `u-2 > z`; the new codes are `(x, y, z, u-3)`.
2. `J_s` lowers the length by exactly 1 iff exactly one of the three passed tokens is larger than the jumper.
   Then the jumper's code drops by 2 and the code of that one larger token grows by 1; the other two are
   unchanged. In codes the three cases are

       u > x, u-1 > y, u-2 <= z :  (x, y, z+1, u-2)
       u > x, u-1 <= y, u-1 > z :  (x, y+1, z, u-2)
       u <= x, u > y,  u-1 > z  :  (x+1, y, z, u-2)

3. `K_s` (codes `(x, y, z, v)`, the token with code `v` jumps left) lowers the length by 3 iff `v < x, y, z`;
   the new codes are `(v, x-1, y-1, z-1)`.
4. `K_s` lowers the length by exactly 1 iff exactly one of the three passed tokens is smaller than the jumper.
   Then the jumper's code grows by 1 and the two larger passed tokens lose 1 each.

*Proof.* Three applications of Lemma 1. `[]`

Moves of types 1 and 3 are called *perfect*. A word is *monotone* if every move is of type 1, 2, 3 or 4. A
monotone word of `T` moves in a lift of length `l` has exactly `(3T - l)/2` moves of type 2 or 4.

**Lemma 3 (sweep, from `THEOREM_A.md`).** If all codes are divisible by 3 and three cyclically consecutive codes
are 0, the lift is sorted by `l/3` perfect moves of type 1.

## 3. Pairing

Call a token *needy* if its code is `2 mod 3`.

**Lemma 4 (pair move).** Let `A` be at position `s`, and suppose exactly one of the tokens at `s+1, s+2, s+3`,
say `C`, is larger than `A`. If `A` and `C` are both needy, then after `J_s` both have codes divisible by 3, no
other code has changed, and the length has dropped by 1.

*Proof.* Lemma 2, item 2: `c(A)` drops by 2, `c(C)` grows by 1. `[]`

**Corollary 5 (any offset).** Let `A` be a needy token, let `C` be the first token to the right of `A` that is
larger than `A`, and suppose `C` is needy. Let `m` be the number of tokens strictly between them (all smaller
than `A`), and write `m = 3k + r`, `r in {0,1,2}`. Suppose the `2-r` tokens just after `C` are smaller than `A`,
and that while `A` advances no other token moves. Then `k` perfect jumps of `A` followed by one move of type 2
make both codes divisible by 3. The total waste is 2.

*Proof.* After `k` perfect jumps `A` is followed by `r` smaller tokens, then `C`, then `2-r` smaller tokens:
exactly one of the next three is larger. Perfect jumps do not change residues mod 3. Apply Lemma 4. `[]`

So two needy tokens that are neighbours among the "large" tokens can always be paired, whatever the number of
small tokens between them is mod 3. The case `r = 2` is the pair gadget of Theorem A. In the grid of crossings
the two moves that realise the extra crossing and undo it cover four cells in two adjacent rows: a 2 x 2 square
(`r = 0`), a skew tetromino (`r = 1`), or two dominoes touching at a corner (`r = 2`).

**Remark 6 (order of pairings).** The hypothesis "the `2-r` tokens just after `C` are smaller than `A`" can
fail because the next large token `C'` follows `C` too closely. If `C'` is itself the first token of another
pair, let that pair move first: once `C'` has jumped, the tokens after `C` are the small tokens that `C'` jumped
over. This is how the exact search resolves the pattern "gap `1 mod 3` followed by gap 2" in swap families
(`gap` sequence `4,2,2,4,2,4` at `n = 18`, `ANALYSIS.md` 12).

**Lemma 7 (three in a row).** Let three adjacent tokens `x, y, z` be followed by two tokens `v1, v2` that are
smaller than all three. Two perfect moves (`v1`, then `v2`, each jumping left over `x, y, z`) lower the three
codes by 2 each. In particular three adjacent needy tokens followed by two smaller tokens become divisible by 3
at no cost.

*Proof.* Lemma 2, item 3, twice; after the first move the three tokens are again adjacent and followed by
`v2`. `[]`

## 4. The tiling model

Fix a typing of the tokens as right-movers and left-movers (a binary lift of a rotation `rho_b`). Its crossings
are the cells of a cylindric `a x b` grid: rows are right-movers, columns left-movers. `x in Adm(a,b)` is the
rotation word with `e` cells deleted.

* A perfect move is three consecutive cells of a row (type 1) or of a column (type 3).
* A pair as in Corollary 5 is four cells in two adjacent rows, as described above.

**Observation 8 (monotone, minimal lift).** For every orbit in the top layers at `n = 16` (deficit `<= 5`),
`n = 17` and `n = 18` (deficit `<= 4`), 340,347 orbits in all, some optimal word is monotone in a minimal lift,
and its number of moves of type 2 or 4 is `W/2`. Same for all antipodes at `n = 12, 14, 15` and exhaustively
near the top at `n = 9, 11`.

**Observation 9 (normal form).** At `n = 12` (deficit `<= 4`, 3,782 orbits) and `n = 16` (deficit `<= 3`,
2,596 orbits) every orbit has an optimal word of the form

    (perfect moves of both kinds) (jumps to the right only, perfect or of type 2)

and also one of the mirror form. At `n = 12`, deficit 5, this holds for 14,613 of 14,625 orbits (with lift
excess at most 1).

**Observation 10 (one cluster).** For `x = rho_b * pi` with `pi` supported on at most 7 adjacent positions
(`n = 15..19`, 6,375 clusters), `W = 2 (L mod 3)` or, when `3 | L`, `W in {0, 6}`.

## 5. What a proof needs, in this language

By Observation 9 it would be enough to show: from the minimal lift of every `x` near the top, perfect moves
lead to a state whose needy tokens can be paired off by Corollary 5 (with one exceptional group of three extra
units when their number is odd), the number of needy tokens being at most `e`. Lemma 7 and item 3 of Lemma 2 are
the tools that lower the number of needy tokens for free; the open part is a rule for applying them that works
for every cluster, and the bookkeeping of how many tokens of each type are available between clusters.

Known special cases: aligned swaps on the half rotation (Theorem A, all gap sizes), single swaps far apart (the
sparse theorem of the notes). Not known: swaps in general position, clusters in which left-movers cross each
other and right-movers cross each other, and dense sequences of clusters.

## 6. Addendum (2026-11-21, later): code words, transport, and what typing really costs

Still no proof of the upper bound. This section records proved lemmas and measurements made after section 5.

### 6.1 Code words

Write the code vector of a minimal lift as a cyclic word: `R<d>` for a right-mover with code `K - d` (`K` = number
of left-movers), `L<s>` for a left-mover with code `s` (`codeword.py`). For `x` at offset `(a, b)`:

    L(x) = a b - sum_R d_i + sum_L s_j,      so   e = sum_R d_i - sum_L s_j .

When `3 | b` the static unit count of the lift is `u = sum_R (d_i mod 3) + sum_L ((-s_j) mod 3)`, hence

    e - u = 3 ( sum_R floor(d_i / 3) - sum_L ceil(s_j / 3) ).

In particular a lift with all `s_j = 0` and all `d_i >= 0` has `u <= e` for free. What is not free is pairing
the units.

**Lemma 8 (Bruhat cover in codes).** Let `p < q`, `t(p) > t(q)`, and let no position strictly between carry a
value strictly between `t(q)` and `t(p)`. Exchanging the two values lowers the length by 1 and changes exactly
two codes: `c(p) -> c(p) - 1 - m`, `c(q) -> c(q) + m`, where `m` is the number of positions to the right of `q`
whose value lies strictly between. (`m = 0` exactly when `q` carries the largest value below `t(p)` among all
later positions; then the step is a single decrement of one code.)

*Proof.* Count later smaller values before and after; positions between `p` and `q` see `t(q)` replaced by
`t(p)`, which changes their count only if their value lies between, which is excluded. `[]`

### 6.2 Transport

**Lemma 9 (transport of a unit across a balanced block).** Let seven adjacent tokens be `A R R L L R L`
(`A` and the three `R` are large and pairwise in increasing order, the three `L` are smaller than all of them).
Three perfect moves of type 3,

    z1 over (A, R1, R2),   z2 over (A, R1, R2),   z3 over (R1, R2, R3),

give `L L A L R1 R2 R3` and lower the codes by `2, 3, 3, 1` for `A, R1, R2, R3`. So if `A` is needy and the
three `R` have codes divisible by 3, afterwards only `R3` is needy.

*Proof.* Lemma 2, item 3, three times; after the first two moves `R1 R2` are followed by `R3` and `z3`. `[]`

The block uses three tokens of each type, so it does not disturb the quota of left-movers.

### 6.3 Measurements

* **Typed rotations** (`typed_rot.cpp`): the rotation `rho_b` in every one of its lifts. For `n = 12..16` the cost
  from a prescribed lift is always `Wmin` or `Wmin + 6`.

  | n | (a, b) | lifts up to rotation | W = Wmin | W = Wmin + 6 |
  |---|---|---|---|---|
  | 12 | (6, 6) | 80 | 63 | 17 |
  | 13 | (7, 6) | 132 | 100 | 32 |
  | 14 | (7, 7) | 246 | 195 | 51 |
  | 15 | (8, 7) | 429 | 404 | 25 |
  | 16 | (8, 8) | 810 | 505 | 305 |

  At `n = 12` the excess occurs exactly for the 17 words with no run of three equal letters.

* **Periodic dense families** (`dense_families.py`, forced lift, no free token), `W` against `E`:

  | pattern of pi | n | E | W | slack E + delta - W |
  |---|---|---|---|---|
  | 1,0 | 12, 14, 16, 18, 20 | 6, 7, 8, 9, 10 | 6, 6, 4, 6, 6 | 3, 3, 6, 6, 6 |
  | 1,0,2 | 12, 15, 18, 21, 24 | 4, 5, 6, 7, 8 | 4, 6, 6, 8, 8 | 3 each |
  | 1,2,0,5,3,4 | 12, 18 | 8, 12 | 8, 12 | 3, 3 |
  | 1,0,2,3 | 12, 16, 20, 24 | 3, 4, 5, 6 | 6, 0, 4, 0 | 0, 6, 3, 9 |

  So dense elements can be tight too. Their optimal words mix both kinds of imperfect moves, and the normal
  form of Observation 9 does not apply to them: at `n = 16` the family `1,0` has `W = 4` although every
  right-mover has code `7 = 1 mod 3`.

* **Normal form** (Observation 9, extended): `n = 16` deficit `<= 4` (26,885 orbits), `n = 17` and `n = 18`
  deficit `<= 3` (4,462 and 4,720 orbits): every orbit has optimal words of both normal forms.

* **Units over perfect-reachable states** (`band_units.cpp`, `n = 12`, deficit `<= 5`): the least raw unit count
  `u*` satisfies `u* = E` or `E - 3` on all 18,407 orbits, and `W = imin(u*)` on all but one orbit of
  deficit `<= 4`. Along Bruhat covers `u*` changes by `+1` (133,198 covers), `-2` (9,640) or `+4` (129).

* **Every lift of a two-swap element** (`typed_all.cpp`; `n = 18`, swaps at `(0,1)` and `(6,7)`, 3,432 lifts):
  2,618 lifts reach `W = 2`, 813 need `W = 8`. By the typing of the four tokens between the swaps:

  | between | optimal lifts | others |
  |---|---|---|
  | LLLL, RRRR | 120 | 0 |
  | LLLR, RLLL, LRRR, RRRL | 210 | 0 |
  | LLRR, RRLL | 252 | 0 |
  | LLRL, LRLL, RLRR, RRLR | 164 | 46 |
  | LRRL, RLLR | 104 | 148 |
  | LRLR, RLRL | 85 | 167 (one undecided) |

  So "all tokens between a pair are left-movers" is far from necessary: every typing of the form `L^i R^j` or
  `R^j L^i` worked with every typing of the rest. One mechanism, read off an optimal word for `LLRR`: `A` passes
  `(L, L, R)` in a move of type 2, then three perfect moves of type 3 over `(R, A, R')`, `(A, R', C)`,
  `(A, R', C)` leave all four codes divisible by 3.

### 6.4 The residue game

For lifts without crossings between tokens of the same type, and far from the end of the sort, the preparation
phase is a rewriting game on cyclic words over `{L, R0, R1, R2}` (index = deficit mod 3):

    R LLL -> LLL R            free, index unchanged
    RRR L -> L RRR            free, every index + 1
    RR LL -> LL RR            cost 2, both indices - 1       (and the two staggered forms of Corollary 5)

and the goal is index `b mod 3` everywhere. The algebra alone would make any two units cost 2 and any three
aligned units cost 0, which contradicts Theorem A. So the content of the conjecture is in which words allow the
second rule, not in the residues.

### 6.5 The tiling group is Z_3 * Z_3 (for lifts without same-type crossings)

Read an arrangement as a cyclic word in two letters, `x` for a left-mover and `y` for a right-mover. For a lift in
which tokens of the same type never cross, the crossings form a skew shape between two monotone lattice paths
(the start arrangement and the target arrangement), and the two perfect moves are

    y xxx -> xxx y          x yyy <- yyy x .

Both sides are equal in `G = <x, y | x^3 = y^3 = 1> = Z_3 * Z_3`. So the image in `G` of the arrangement word is
invariant under perfect moves (this is the Conway-Lagarias tiling group of the two straight trominoes, and
the height function of Kenyon-Kenyon lives in its Cayley graph, a tree of triangles).

Consequences, all elementary:

* **Deadlock.** A positive word with no factor `xxx` or `yyy` is the only positive word of its letter counts
  in its class (a positive word reduces to its normal form only by deleting cubes). So from an arrangement with
  no three equal adjacent letters no perfect move is possible, and none becomes possible later. This is the
  rule found by machine for the rotations at `n = 12`.
* **Pair tiles commute the letters.** The square `yy xx -> xx yy` has boundary `[x^2, y^2]`, which is conjugate
  to `[x, y]` in every group. Adding it to the relations makes `G` abelian. So with pair tiles only the abelian
  invariants survive: these are the four class-matrix conditions of `ANALYSIS.md` 12.6, and the commutator
  subgroup of `G`, free of rank 4, carries the non-abelian part.
* A missing cell contributes `[x, y]^{-1}` up to conjugacy, a domino contributes the same, and `[x, y]` is not
  conjugate to its inverse in `G`. Three cells in a row or a column cancel.

What this does not give: lifts with crossings between tokens of the same type are not planar regions, and the
group criterion is necessary, not sufficient (the sufficiency in Kenyon-Kenyon is for simply connected
regions, ours is a band on a cylinder with a heap order).

### 6.6 The particle picture

For a lift without same-type crossings put the left-movers on a ring as sites and regard each right-mover as a
particle sitting in a gap between sites; `x_i` = number of sites to the left of particle `i`, particles keep
their order, and particle `i` has to advance by `c_i` sites (its code). The moves are

    single hop     x_i += 3                      needs three sites and no particle directly ahead      free
    triple hop     three particles in one gap,   each += 1 (the site after them jumps over them)       free
    pair hop       two neighbouring particles,   each += 2, in any of the three staggers               2

(plus the mirror pair hop made by two neighbouring sites). Single hops keep `x_i mod 3`, so three particles can
share a gap only if their positions agree mod 3. That is the whole content of the class-flow lower bound in
this language: aligned swaps have right-movers whose positions differ by fixed residues, whatever the lift, so
their units cannot be merged in threes.

A crossing between two right-movers that the element requires is free and useful: the faster one hops over the
slower one together with two sites, so it advances by 2 instead of 3. Doing all required same-type crossings
first turns any lift near the top into one without them, with shifted residues. This matches Observation 9
(perfect moves of both kinds first).

**Arc rule, measured** (`arc_rule_test.py`): for random sets of commuting adjacent swaps, type every free
stretch between two swaps as left-movers followed by right-movers, with a random split that meets the quota.

| n | swaps | samples | within the bound | above the bound | undecided |
|---|---|---|---|---|---|
| 18 | 2, 3, 4, 5 | 40 each | 160 | 0 | 0 |
| 18 | 6, 7, 8 | 30 each | 70 | 0 | 20 |
| 17 | 3, 4, 5 | 30 each | 90 | 0 | 0 |
| 20 | 4, 5 | 30 each | 60 | 0 | 0 |
| 16 | 3, 4, 5 | 30 each | 88 | 2 | 0 |

The undecided cases at `n = 18` are lifts with no three equal adjacent letters (deadlocked) or searches that hit
the node limit. The two failures at `n = 16` (`a = b = 8`, neither divisible by 3) show that the split cannot
be arbitrary when the rotation itself needs repair.

## 7. A new case proved by construction: commuting swaps in general position (roomy case)

This extends the even case of Theorem A from swaps aligned to cells to swaps anywhere, as long as the ring is
not jammed. It is a special case only. It does not prove the diameter bound.

### 7.1 Gaps and their residues

Let all left-movers have code 0 and let the right-movers be in increasing order (no same-type crossings). The
*gap* `g(P)` of a right-mover `P` is the number of left-movers between `P` and the next right-mover. The gaps add
up to `b`.

* A hop (`P` jumps over three left-movers) is possible iff `g(P) >= 3`. It moves three units of gap from `P` to
  the right-mover before `P`.
* A pair hop of two consecutive right-movers `A, C` with `g(A) = s <= 2` needs `g(C) >= 2`. It moves two units
  of gap from `C` to the right-mover before `A` and leaves `g(A)` unchanged (see 7.2).

So hops keep every gap mod 3, and the number `m = (b - sum of (gap mod 3)) / 3` of *free triples* changes only
at pair hops. `m >= 1` iff some gap is at least 3 after suitable hops, and then any chosen right-mover can be
given a gap of at least 3 by letting the right-movers ahead of it hop, starting from one whose gap is at
least 3.

**Lemma 10 (pair hop).** Let `A, C` be consecutive right-movers, both needy, with `s <= 2` left-movers between
them and at least two left-movers directly after `C`, none of them the left-mover that `A` or `C` must not cross.
Then

    A  L^s  C  y1 y2      ->      L^s y1.. A ..y2 C

by two moves: `A` jumps over the next three tokens (length -1), then `C` jumps over the next three tokens
(length -3). Afterwards both codes are divisible by 3 and no other code has changed.

*Proof.* The first move is Lemma 4 with the stagger `s`. After it `C` is followed by `2 - s` left-movers, `A`
and `s` further left-movers; `A` is smaller than `C`, so the second move is perfect (Lemma 2, item 1) and
lowers the code of `C` by 3. `[]`

**Lemma 11 (free triples do not shrink).** If the gap in front of `A` is `1 mod 3`, a pair hop of `(A, C)` does
not lower `m`, and it raises `m` by one when `g(C) = 2 mod 3`.

*Proof.* The gap before `A` goes from `1` to `0 mod 3` (the residue sum drops by 1); the gap of `C` goes
`2 -> 0`, `0 -> 1` or `1 -> 2` (the sum changes by `-2, +1, +1`). `[]`

### 7.2 Statement

Let `3 | b`, `x = rho_b * prod_{j=1}^{e} (p_j, p_j + 1)` with disjoint pairs, `e >= 4` even. Let `f_j` be the
number of free tokens between swap `j` and swap `j+1`. Suppose the stretches of one parity class (call them
inner, the others outer) satisfy

1. `sum of inner f_j <= b - e`;
2. the `a - e` free right-movers can be placed at the ends of the outer stretches so that every non-empty
   outer stretch gets at least one;
3. some inner stretch has `f_j >= 2`, or some outer stretch keeps at least two left-movers.

Then `d(x) <= a b / 3`, that is `W <= e` in this lift.

*Proof.* Lift: `p_j` left, `p_j + 1` right (code `b - 1`), inner stretches all left, outer stretches as in 2.
The right-movers are in increasing order and every left-mover has code 0. The gap in front of the first
member `A` of any pair is 1 (the left-mover of its own swap), and the only gaps that are not `1 mod 3` in
front of a pair never occur, because of 2. By 3 either `m >= 1` at the start or some second member has gap
exactly 2; in the second case do that pair hop first, which makes `m = 1` by Lemma 11. From then on `m >= 1`
forever (Lemma 11), so every remaining pair can be given room and hopped (Lemma 10), in the order that goes
backwards around the ring so that only free right-movers hop to make room, each at most twice. All crossings
used are real: a free right-mover crosses every left-mover; `A` and `C` cross every left-mover except the one
of their own swap, which stays behind them because `e >= 4`. After the last pair hop all codes of
right-movers are divisible by 3, all left-movers have code 0 and `m >= 1`, so some right-mover has three
left-movers directly in front of it and the sweep lemma finishes with perfect moves. The number of moves of
type 2 is `e / 2`, so the total is `(a b - e + e) / 3`. `[]`

### 7.3 Machine check

`swap_general.py` builds exactly this word, asserts every length change, and replays the word on the
permutation. `swap_general2.py` adds a search over the two matchings, four placements of the outer
right-movers and the order of the pair hops.

| n | b | random even swap sets | sorted in a b / 3 moves | not handled |
|---|---|---|---|---|
| 12 | 6 | 236 | 146 | 90 |
| 18 | 9 | 252 | 213 | 39 |
| 24 | 12 | 125 | 122 | 3 |
| 30 | 15 | 73 | 73 | 0 |
| 13 | 6 | 187 | 104 | 83 |
| 19 | 9 | 178 | 145 | 33 |

The swap sets that are not handled are dense: few or no free tokens, so the lift is forced and the ring is
jammed (for example the family `1,0`). They need the mirror moves, which this construction does not use.

## 8. Two further facts (2026-11-21, late)

### 8.1 Only one parity class needs a proof

Every generator is an odd permutation, so `d(x) = sign class of x (mod 2)` and the Cayley graph is bipartite.

**Lemma 12.** `diam <= D` holds iff every permutation whose parity differs from the parity of `D` satisfies
`d(x) <= D - 1`.

*Proof.* If `x` has the parity of `D`, any neighbour `y` has the other parity, so `d(x) <= d(y) + 1 <= D`. `[]`

In the language of waste and deficit (`W = 3d - L`, `E = X - L`) the statement that has to be proved is

| `X mod 3` | class that matters | bound to prove there | value of `D - 1` |
|---|---|---|---|
| 0 | `E` even | `W <= E` | `X / 3` |
| 1 | `E` odd | `W <= E - 1` | `(X - 1) / 3` |
| 2 | `E` odd | `W <= E + 1` | `(X + 1) / 3` |

So for `X = 0 mod 3` the claim is: no permutation with the parity of the half rotation is farther from the
identity than the half rotation. The "lone" gadgets (one unit left over, three extra units of waste) are never
needed for the diameter bound.

### 8.2 Commuting swaps: what the construction covers

`swap_general2.py` now lets every pair choose between the full pair hop (Lemma 10, needs two left-movers after
`C`) and the half pair hop (only the move of type 2, needs `2 - s` left-movers after `C`; the sweep lemma absorbs
the return crossing). `swap_both_worlds.py` enumerates all even swap sets up to rotation.

| n | even swap sets up to rotation | sorted in `a b / 3` moves | not handled |
|---|---|---|---|
| 12 | 16 (2, 4 or 6 swaps) | 15 | 1 |
| 18 | 166 (2, 4, 6 or 8 swaps) | 166 | 0 |

The one set not handled is the fully alternating one at `n = 12` (six swaps, no free token). Its optimal word
has 12 moves and uses two pair tiles made by right jumps and one made by left jumps, so no construction that
stays in one direction can reach it.

This is a search over matchings, placements and orders, checked word by word. It is not yet a rule with a
proof for all `n`; the gap bookkeeping of section 7 suggests the rule (process the pairs backwards around the
ring so that each pair receives its room from the pair processed before it).

### 8.3 One direction is almost always enough, even where the lift is forced

`band_mono.exe 12 6` (all orbits of `n = 12` with deficit at most 6, exact search, no node limit hit):

| deficit | orbits | `d = f(L)` | `d = f(L) + 2` | normal form both ways | right only | left only | neither |
|---|---|---|---|---|---|---|---|
| 4 | 3,147 | 3,147 | 0 | 3,147 | 0 | 0 | 0 |
| 5 | 14,625 | 14,557 | 68 | 14,597 | 9 | 7 | 12 |
| 6 | 50,438 | 36,061 | 14,377 | 50,434 | 3 | 0 | 1 |

Deficit 6 is the class that matters at `n = 12` (Lemma 12), and there 14,377 orbits have `W = 6 = E`, the
largest value the bound allows. All but one orbit of that layer have an optimal word of the form "perfect moves,
then jumps in one direction only". The single exception is the fully alternating swap set.

So mixing the two directions is needed very rarely. A proof can aim at the one-direction game (particles,
gaps, pair hops) for a well chosen lift, plus a short explicit list of exceptions.

### 8.4 A covering model for the one-direction game, and where it stops

In a right-jump phase the only move that changes residues is the move of type 2, and its partner is forced:
the jumper `A` passes the first token to its right that is larger than `A`. A token may do this several times
in a row (passing its successor, then the next one), and the same pair may be used twice. So for right-movers
in cyclic order with budgets `delta_i` (their deficits) one needs numbers

    x_i in {0, 1, 2}   times token i passes its successor,
    y_i in {0, 1}      times token i passes its second successor (only if x_i >= 1),

with participations `p_i = x_i + y_i + x_(i-1) + y_(i-2)` equal to `delta_i mod 3`, or to that plus 3 when the
budget allows. Then the waste is `sum p_i <= sum delta_i`.

**Machine fact** (`jump_cover.py`): for every cyclic sequence of budgets in `{1, 2, 3}` of length 3 to 9 with
even sum (1,776 sequences up to rotation) such numbers exist with `p_i = delta_i` for `delta_i = 1, 2` and
`p_i in {0, 3}` for `delta_i = 3`. With odd sum there is of course no exact solution.

This is the combinatorial reason why forced dense lifts such as `1,2,0,5,3,4` still have pure right-jump
optimal words (checked at `n = 18`: 27 moves, six of type 2, no left jump at all).

Limits of the model:

* it is static; it ignores room, the order changes caused by the jumps, and the left-movers;
* it needs a lift in which no two left-movers cross. A random sample at `n = 12` (`sw_fraction.py`) finds
  such a lift, or its mirror, for all 60 sampled elements of deficit 1 but only for 23 of 60 at deficit 6.
  The other elements carry crossings of both kinds in every minimal lift, and their left-movers become
  particles too.
* a free token typed as a right-mover has budget 0 and blocks a pairing across it.

**Dead ends.** The elements `rho * (p, p + k)` with `k >= 2` have `L = X - 1` and no neighbour of larger `L`
under adjacent transpositions, on either side. So chains of weak-order covers do not lead from every element
up to a rotation, and an induction along them needs all such dead ends as base cases.

## 9. An abstract game for the one-direction strategy (2026-11-22)

Setting: a lift in which no two left-movers cross. Left-movers are sites, right-movers are particles in
cyclic order. For a particle keep only its need `nu` (code mod 3) and the residue `gamma` of its gap (sites
after it, mod 3). Let `m` be the number of free triples of sites; hops move a free triple backwards past one
particle, so free triples can be put in front of any particle.

| move | condition | effect | cost |
|---|---|---|---|
| T | three consecutive particles with gaps 0, 0 and a site after the third | needs -1 each; one site moves from behind the third to before the first | 0 |
| H (half pair hop) | `A` with stagger `s` = its gap, successor `C`, `2 - s` sites after `C` | needs +1 on both; `C` now stands before `A` and owes a return; gaps become `(prev + s, 2 - s, gap(C) - 2 + s)` | 2 |
| R (return) | a pair `(C, A)` that owes a return, `x` = gap of `C`, `2 - x` sites after `A` | order restored; gaps `(prev + x, 2 - x, gap(A) - 2 + x)` | 0 |

Goal: all needs 0 and `m >= 1`; then the sweep lemma finishes, and it also performs the returns that are still
owed. A crossing between two right-movers that the element requires is simply a pair that owes a return from
the start. `gap_game2.py` solves this game exactly by Dijkstra.

What the game explains:

* the fully alternating swap set is stuck in it: every gap is 1, a half hop turns `(1, 1, 1)` into `(2, 1, 0)`,
  no three particles ever share a gap, and after all pairs are served every gap is 1 again, so `m = 0` for
  ever. That is why this set needs both directions;
* the roomy swap theorem of section 7 is the special case where `m` never decreases.

What the game does not yet give:

* **finite size.** It assumes that codes are large compared with the number of hops used. On a lift at `n = 18`
  with `e = 8` it claims cost 2 where the exact cost of that lift is 8, because a right-mover with code 7 or 8
  cannot hop three times. So the game is a model for large `n`; a proof built on it has to bound the hops per
  particle, and small `n` have to be checked separately.
* **left-movers that cross.** Then some left-movers are particles on a second level and the model has to be
  extended.

## 10. Two proved facts about the abstract game (2026-11-22)

### 10.1 The static covering lemma, for all lengths

**Lemma 13.** Let `delta_1, ..., delta_a` (`a >= 3`) be a cyclic word over `{1, 2, 3}` with even sum. Then
there are `x_i in {0, 1, 2}` and `y_i in {0, 1}`, with `y_i = 0` whenever `x_i = 0`, such that

    p_i = x_i + y_i + x_(i-1) + y_(i-2)

equals `delta_i` when `delta_i` is 1 or 2, and lies in `{0, 3}` when `delta_i = 3`.

*Proof.* `jump_cover_automaton.py`. A choice of `(x_i, y_i)` is a walk on the ten states `(x_i, y_i, y_(i-1))`;
a cyclic word is good iff some state has a closed walk reading it. The subset construction on sets of pairs
(start state, current state), together with the parity of the sum and `min(length, 3)`, reaches 3,635 subset
states, and every one of them that belongs to an even word of length at least 3 contains a pair with equal
entries. `[]`

Meaning: `x_i` and `y_i` count how often right-mover `i` passes its first and second successor in a move of type
2, and `p_i` is the number of such moves it takes part in. So for a ring of right-movers with deficits at most
3 and even total deficit the needs can always be met with waste exactly `sum p_i <= sum delta_i`, as far as
counting goes.

The lemma is false for larger budgets if one insists on moves of type 2 only: `(1, 1, 4)` has no solution with
total 6. There three units have to be cancelled by perfect moves (Lemma 7) instead. It is also false when a
token without budget stands between two needy ones (`0, 3, 1` and 77 further classes).

### 10.2 Where the free triples end up

Let no two left-movers cross and let all returns be done. Each right-mover then stands at a position congruent
mod 3 to its target, so the gaps between consecutive right-movers are congruent mod 3 to the gaps `g^_k` of the
*target* arrangement, and the number of free triples is

    m = sum_k floor(g^_k / 3).

So a preparation that ends with all returns done leaves a triple of adjacent left-movers iff the target
arrangement has three adjacent left-movers. When it has none, the perfect phase has to start while some
returns are still owed. The tight family `1,2,0,5,3,4` is of this kind (its target gaps are 2, 0, 1), and the
fully alternating set is the case where even that fails.

## 11. What a complete proof would need (status 2026-11-22: none of the hard parts is done)

By Lemma 12 it is enough to treat one parity class. The pieces, in the order in which they would be used:

1. **Reduction to the top band.** The repository's inversion-sensitive bound gives `W <= c n + C` for every
   element, so only deficits `E <= c n + C` matter. (Proved in the older notes; not rechecked here.)
2. **Abstract games and their realization.** Section 9 for lifts without left-left crossings; an extension in
   which left-movers with positive code are particles of a second level; a lemma that turns a solution of
   the game into a word, with an explicit bound on the hops per particle so that it holds from some `n` on.
   Open: the extension, the lemma, and every `n` below that threshold beyond `n = 15`.
3. **Normal form for one cluster.** Perfect local moves that bring an arbitrary cluster to one of finitely
   many standard forms. Data: a single cluster never costs more than 6. Open, and unbounded in the size of
   the cluster.
4. **Ring theorem.** For rings of standard forms and free tokens: a lift, a covering (Lemma 13 is the
   counting part) and a schedule that keeps a free triple available, with total waste at most the deficit.
   Machine evidence: in the abstract game all 389 dense crossing-free rings with five right-movers and even
   deficit are within budget in both directions. Open: a proof for all ring sizes (an automaton argument over
   ring words looks feasible for a fixed schedule).
5. **Exceptions.** Rings that are stuck in both directions (the fully alternating swap set) need words that
   mix the directions. One explicit word at `n = 12`; no general construction.
6. **Other residues.** When neither `a` nor `b` is divisible by 3 the rotation itself needs repair; when the
   offset is off the diagonal the budget changes. Not started.

## 12. Dense rings in the abstract game, and the role of the endgame (2026-11-22)

`jgame.cpp` is the abstract game with exact integer gaps (no free relocation; hops are moves). `tight_gen.py`
lists the *tight* dense rings: `a` particles, `a` sites, deficits `h_i in {1, 2}`, gaps with
`g_i <= h_(i+1) <= g_i + h_i`, even total deficit `e`. Results (value at most `e`):

| a | tight rings | within budget with triple hops | without triple hops |
|---|---|---|---|
| 4 | 18 | 17 | 16 |
| 5 | 48 | 48 | 48 |
| 6 | 171 | 171 | 169 |
| 7 | 592 | 592 | 592 |
| 8 | first 1,162 of 2,208 | not run | 1,161 |

The Python version with free relocation (`gap_game_dense.py`) gives the same picture for all fully forced
rings with deficits up to 3: 389 of 389 for `a = 5` and 2,372 of 2,372 for `a = 6`, in both directions.

The alternating ring (all deficits 1, all gaps 1) is the ring that fails without triple hops for `a = 6, 8,
10, 12`, and for `a = 4` even with them. Yet the alternating swap set at `n = 24` has a word of 48 right jumps,
six of them of type 2 and no left jump (`alt_n24_nf1.txt`). Tracing it (`trace_codes.py`) shows why the game
misses it:

* five of the six pairs are served at the start; after the second return a triple of adjacent left-movers
  exists and stays;
* the sweep then runs while the last two right-movers are still needy; they simply hop along;
* the sixth pair is served at the very end, when both have almost arrived (codes 2 and 5).

So a unit can be paired at the start or at the end of the sort, and the game of section 9 only models the
start. Serving all six pairs at one end leaves every gap equal to 1 and no triple; splitting them five and one
works. A correct abstract model needs both ends, joined by the condition that the sweep in between has a
triple of zero codes to start from. By the symmetry `x -> x^(-1)` the end phase is a start phase read
backwards.

### 12.1 One free triple is enough in every case tried

Adding one triple of free sites to any gap of a tight ring makes it solvable within budget by right jumps alone
(no triple hop): 240 of 240 rings for `a = 5`, 1,026 of 1,026 for `a = 6`, 4,144 of 4,144 for `a = 7`.

### 12.2 Why a free triple can be kept: a cycle-lemma argument (sketch, not a proof)

Process the particles one after the other, backwards around the ring, starting at a seam. When the frontier
has passed particle `k`, its gap has its final residue, which by 10.2 is the residue `g^_k mod 3` of the
target arrangement; the gaps not yet reached still have their original values `g_k`. If all free triples of the
processed part are carried along with the frontier, their number is

    (1/3) * sum over processed k of ( g_k - (g^_k mod 3) ),

up to a bounded correction for the two or three particles at the frontier. The terms are integers with total
`3 m_final = 3 sum floor(g^_k / 3) >= 0`. By the cycle lemma the seam can be chosen so that all partial sums
are at least 1 as soon as the total is positive. So when the target arrangement has enough triples of adjacent
left-movers, a seam exists for which the frontier always has free sites, and every particle hops only as often
as the carried triples pass it.

What is missing for a proof: the bounded correction at the frontier (a finite check of local cases), the case
of total 0 or of partial sums 1 and 2 (no full triple), where part of the work has to be moved to the end of
the sort, and the same statement for lifts with left-left crossings.

## 13. Excess waste, phases, non-minimal lifts and the block insertion lemma (2026-11-22, later)

**Status.** The upper bound is still not proved. This section records one new proved lemma (block insertion,
13.5), an exact description of where the bound is tight (13.1), and a cleaner formulation of the crossing-free
game (13.2 to 13.4).

### 13.1 Excess waste by deficit

`W = 3d - L` is even and congruent to `-L` modulo 3, so `W = Wmin + 6k` with `Wmin = 2 (L mod 3)` and an integer
excess `k >= 0`. From the exact histograms (`excess_hist.py` on `hist2_n11.txt`, `hist2_n12.txt`,
`hist2_n13.txt`; all three have `X = 0 mod 3`):

| n | largest E with excess at most 1 everywhere | first E with excess 2 | first E with excess 3 |
|---|---|---|---|
| 11 | 11 | 12 | 21 |
| 12 | 14 | 15 | 24 |
| 13 | 14 | 15 | 27 |

Fractions with excess 1 at `n = 12`: `E = 3`: 7 percent, `E = 6`: 30, `E = 9`: 62, `E = 12`: 80 (all `Wmin = 0`);
`E = 4`: none, `E = 7`: 432 elements, `E = 10`: 2,420, `E = 13`: 0.3 percent (all `Wmin = 4`); `E = 5`: 0.3 percent,
`E = 8`: 1.5, `E = 11`: 9 (all `Wmin = 2`).

What the conjecture `W <= E + delta` asks, for `X = 0 mod 3` (`delta = 3`), in terms of the excess:

| E | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Wmin | 0 | 4 | 2 | 0 | 4 | 2 | 0 | 4 | 2 | 0 | 4 | 2 | 0 | 4 | 2 | 0 | 4 |
| allowed excess | 0 | 0 | 0 | 1 | 0 | 1 | 1 | 1 | 1 | 2 | 1 | 2 | 2 | 2 | 2 | 3 | 2 |

So the bound is sharp only at `E = 0, 1, 2, 4` (no excess allowed) and it holds with one spare unit of excess from
`E = 9` on, except at `E = 10`. With the parity reduction (Lemma 12) only even `E` matter: no excess for
`E = 0, 2, 4`, one unit for `E = 6, 8, 10`, two units for `E = 12, 14, 16`, and so on.

**Explanation of the excess (heuristic, crossing-free lifts, room ignored).** Let `nu` be the vector of needs of the
right-movers. A left jump over three consecutive right-movers subtracts `(1,1,1)`, a move of type 2 adds `(1,1)` on
two consecutive right-movers and costs 2. The left jumps generate the image of `(1 - z)^2` on `(Z/3)^a`. If 3 does
not divide `a` the only invariant is the sum of the needs, so `L mod 3` moves of type 2 are enough and the excess
is 0. If 3 divides `a` the invariant is the class vector (sums over the three residue classes of the particle
index, modulo `(1,1,1)`); one move of type 2 changes it by a unit vector, so the number of moves of type 2 is
`L mod 3` or `L mod 3 + 3`, the excess is 0 or 1, and with `L = 0 mod 3` only one of three classes needs no
move. This reproduces the table: excess 1 is common for `Wmin = 0`, rare for `Wmin = 2` and `4`. Larger excess
needs an obstruction of room, and at `n = 12` the first examples (`E = 15`) are elements close to the identity
on a line, for example `0,4,3,2,1,5,11,10,9,8,7,6`.

### 13.2 Phases

Fix a lift without same-type crossings and let 3 divide `b`. Give every site its index along the lifted line and
every right-mover `i` its coordinate `u_i` (number of sites to its left). Put

    phi_i = u_i mod 3   (phase),      lambda_i = (u_i + remaining journey) mod 3   (target phase).

`lambda_i` never changes, and the need is `nu_i = lambda_i - phi_i`. The moves read:

| move | condition | effect | cost |
|---|---|---|---|
| hop | three sites directly ahead | none on phases | 0 |
| left jump of a site over `i, i+1, i+2` | the three are adjacent, so their phases are equal | `phi += 1` on the three | 0 |
| pair hop of `i, i+1` (type 2 and its return) | two sites after the pair | `phi -= 1` on the two | 2 |

A perfect sort exists (room permitting) exactly when the vector `lambda` can be reached from the start phases by
the rule "three equal consecutive phases may be raised by one". In the language of 6.5 this is conjugacy in
`Z_3 * Z_3` of the words `y x^(g_1) y x^(g_2) ...` built from the gaps of the start and of the target
arrangement, with the right-movers matched.

### 13.3 Static form of a perfect word

For a lift without same-type crossings the cells `(i, j)` (right-mover `i` passes site `j`) form a region on a
cylinder; row `i` is an interval of sites. A perfect word is a tiling by horizontal bars (hops) and vertical bars
(left jumps). Call `V` the set of vertical bars. In every row the cells not covered by `V` must split into
intervals whose lengths are multiples of 3. Equivalently the `k`-th cell of `V` in row `i` lies at a site whose
index is `u_i + k` modulo 3: a vertical bar can only stand where the three rows are at a bar boundary together.
This is the phase rule of 13.2 without the time order. A set `V` with this property is a certificate once the
bars can be put in an order; on the cylinder that last step can fail when no right-mover has three sites ahead.

### 13.4 Lifts that are not minimal

The family `1,0` (all adjacent pairs swapped) has `W = 4` at `n = 16`, although the abstract game on its minimal
lift gives 8. The optimal word found by `mono_one.exe` uses the lift with left-movers `0 2 3 4 6 8 10 12`, which
is 4 longer than the minimal lift, and is then perfect: 20 moves, nine left jumps and eleven right jumps. Two
swapped pairs are typed with both tokens of the same kind. This creates three adjacent left-movers and three
adjacent right-movers and two same-type crossings. So the true waste is the minimum over all binary lifts `w` of

    (L(w) - L(x)) + 2 * (number of moves of type 2 needed for w),

and the first term is a second kind of defect of cost 2 per retyped pair. The earlier test "directly sweepable
lifts are rare" only looked at one direction.

### 13.5 Lemma 14 (block insertion)

A **block** is a set of three tokens on adjacent positions whose targets are adjacent and in the same order.

**Lemma 14.** Let `v` be a word of `T` moves that sorts `y1` in `S_m`, and let `y` in `S_(m+3)` be `y1` with a
block `F` inserted. The word `v` defines a lift of `y1`, and with it every token `z` of `y1` either has to pass `F`
once, to the right or to the left, or does not have to pass it. Let `c` be the number of tokens that have to pass
`F`. Call a move of `v` **obstructed** if its mover passes a token `C`, the block lies between the mover and `C`
at that moment, and neither the mover nor `C` has to pass the block. If no move of `v` is obstructed, then

    d(y) <= T + c.

A move that lowers the length of the lift by 3 is never obstructed. So if `v` is perfect for its lift `w1`, then
`y` is sorted perfectly along the lift `w` obtained by inserting the block, and `L(w) = L(w1) + 3c`.

*Proof.* Keep the block as three adjacent tokens `F1 F2 F3` in some gap of the current arrangement of `y1`, and
keep for every token of `y1` its need: `+1` if it still has to pass `F` to the right, `-1` to the left, `0`
otherwise. Go through `v` move by move. Let the move act on the tokens `t0 t1 t2 t3` and let `t0` be the mover
(the other direction is the mirror image).

1. `F` is not strictly inside the window. Make the same move.
2. `F` is inside and `t0` has need `+1`. The six tokens after `t0` are `t1, t2, t3` and `F1, F2, F3` in some
   order with the block together. Let `t0` jump over the first three and then over the last three. The result
   is the result of the old move with `F` between the same two neighbours, and the need of `t0` is now 0. Two
   moves replace one, and one needed crossing is done.
3. `F` is inside and `t0` does not have to pass `F`. Let the tokens of the window that stand after `F` jump to the
   left over `F`, one after the other (one move each), then make the old move. This is allowed when each of these
   tokens has need `-1`. If the old crossing of `t0` with such a token `t_j` lowers the length, then `t_j` ends to
   the left of `t0`, and `t0` ends to the left of `F` because it stands to the left of `F` and does not pass it;
   so `t_j` has to pass `F` to the left. Hence the step can only fail at a crossing that raises the length, and
   then it is an obstructed move.

After the last move of `v` the tokens of `y1` are sorted. If some need is not 0, say a token `z` to the left of `F`
has need `+1`, then every token between `z` and `F` ends to the right of `z`, hence to the right of `F`, and has
need `+1` as well. So the neighbour of `F` on that side can jump over `F`. Repeat until all needs are 0. Then every
token is on its final side of every copy of `F`, so `F` is in its final gap and `y` is sorted. Every crossing with
`F` that was made was a needed one, so exactly `c` moves were added. QED

The positions are kept right by one integer `g`, the gap of one fixed copy of `F` in the cover of the small
ring: the position `s` of the small cover corresponds to the position `s + 3 (floor((s - g)/m) + 1)` of the big
cover.

**Check.** `block_insert_sim.py` builds the big word for random elements, random blocks and random geodesics
taken from the exact distance tables, and replays it on the big ring.

| run | samples | built and verified | obstructed | wrong |
|---|---|---|---|---|
| `S_9` to `S_12`, random elements, one geodesic | 1,500 | 1,352 | 148 | 0 |
| `S_9` to `S_12`, rotation times two transpositions, one geodesic | 1,500 | 1,452 | 48 | 0 |
| `S_9` to `S_12`, random elements, best of eight geodesics | 600 | 589 | 11 | 0 |
| `S_9` to `S_12`, rotation times two transpositions, best of eight | 600 | 600 | 0 | 0 |
| `S_8` to `S_11`, rotation times two transpositions, best of eight | 600 | 600 | 0 | 0 |

Every word that was built sorts `y` and has exactly `T + c` moves.

### 13.6 What the lemma gives

1. **Perfectly sortable elements are closed under block insertion** (with the inserted lift).
2. **Runs can be shortened.** A run is a maximal set of adjacent tokens with adjacent targets in order. If `y` has a
   run of length at least 3, remove a block from it and call the result `y1`. An obstruction at a seam inside a run
   needs a move of type 2 that makes two neighbours of that run pass each other and pass back. So if `y1` has a
   word of the wanted length that never does this at one of the seams of the shortened run, the bound for `y`
   follows from the bound for `y1` whenever `c` is not larger than the growth of `D`. Removing one block of
   right-movers and one block of left-movers lowers `n` by 6 and `X` by `3n - 9`, and for full blocks
   `c = n - 3`, which is exactly `D(n) - D(n - 6)`.
3. **Triples that can be gathered are blocks.** In a lift without same-type crossings, three consecutive
   right-movers with equal phases and equal needs can be brought together by their own hops at the start and by
   their own last hops at the end, and are then a block. Removing them takes their holes out of the budget and
   costs nothing. This is the relation `y^3 = 1` of the tiling group, now as a statement about instances.
4. **Reduction of the conjecture.** Every permutation with a run of length at least 3 is reduced to a smaller one,
   up to the question of obstructed moves. What remains are the permutations in which every run has length at most
   2. They have at least `n/2` breakpoints. They are not covered by the linear bound of the repository: the family
   "even positions two steps further, odd positions two steps less" has no cyclic interval at all and `E = n`.

### 13.7 What is still missing

* A proof that a suitable word without obstructed moves always exists for the shortened element. For words whose
  moves of type 2 never exchange two bonded neighbours this is automatic.
* The dense elements (all runs of length at most 2). For them the budget is large (`E` is at least about `n/8`)
  and the true waste is small, but no argument is available. The minimal lift can sit exactly on the budget
  (the alternating ring), and the cheap words use lifts that are not minimal (13.4).
* Lifts with same-type crossings, the residues of `(a, b)` modulo 3 other than `(.,0)`, and all `n` between 16 and
  the range where the linear bound applies.

## 14. Run lengthening and the first two layers for all n (2026-11-22, later)

**Status.** The upper bound is still not proved. This section proves it for every `n >= 16` on the two top layers
(`L = X` and `L = X - 1`), by Lemma 14 and a finite computation, and states the general closure property that the
proof uses.

### 14.1 Definitions

A **bond** is a pair of tokens on adjacent positions whose targets are adjacent and in the same order. A **run** is
a maximal chain of bonded tokens. A block can be inserted at a bond in two ways. Cut the ring somewhere and write
positions and targets as numbers; the block is inserted in **direction R** if its target lies to the right of its
start and in **direction L** otherwise. The two directions at the same bond give two different permutations of
size `n + 3` (they differ by a rotation by 3 of the targets against the positions). Inserting one block in each
direction, at two different bonds of the same run, lengthens that run by 6 and nothing else.

For a word `v` that sorts `z`, a pair (bond, direction) is **clean** if the construction of Lemma 14 meets no
obstructed move. Write `c(bond, direction)` for the number of tokens that have to pass the block.

### 14.2 Proposition 15 (clean seams are inherited)

Let `v` sort `z`, let `(beta, R)` be clean, and let `v1` be the word for `z` plus the block `F` that Lemma 14
builds. Then

1. every bond between two tokens of `F` is clean for `v1` in direction R, with the same value of `c`;
2. every pair (bond, direction) of `z` other than `beta` that was clean for `v` is clean for `v1`; its value of
   `c` grows by 3 if the two blocks have to pass each other and is unchanged otherwise.

The same holds with R and L exchanged.

*Proof.* The moves of `v1` are of three kinds: old moves with `F` outside the window, moves in which one token
jumps over `F`, and pairs of moves in which an old mover jumps over six tokens, three of them `F`.

For 1, let `G` be a block inside `F` with the same direction. Every token outside `F` has the same need for `G` as
for `F`, and the tokens of `F` have need 0. `G` is inside a window only in moves of the second and third kind, and
there the mover is about to pass `F`, hence has to pass `G`. This is case 2 of the proof of Lemma 14, which never
fails.

For 2, let `G` be a block at another bond. Moves of the second kind lower the length by 3, so they are never
obstructed. In a move of the third kind the two pieces contain the old crossings in the old order, and the tokens
of `F`; an obstruction needs a crossing that raises the length, so it needs an old crossing with `G` between the
old mover and the old token. Then the old move was obstructed for `G`. In an old move of the first kind nothing
changed. The tokens of `F` that stand beyond `G` in a window are crossed by a mover that has to pass `F`, and the
argument of Lemma 14 (case 3) shows that they have the need that is required. QED

### 14.3 Closure under run lengthening

Call a word `v` for `z` in `S_m` **good** if it has at most `D(m)` moves and every run of `z` with at least four
tokens has a bond that is clean in direction R and a different bond that is clean in direction L, with
`c(R) + c(L) = m`.

**Corollary 16.** If `z` has a good word and `y` is `z` with one run of at least four tokens lengthened by 6,
then `y` has a good word.

*Proof.* Insert the block of direction R, then the block of direction L. By Lemma 14 and Proposition 15 the word
grows by `c(R) + c(L) + 3 = m + 3 = D(m + 6) - D(m)` moves. The lengthened run has clean bonds inside the two new
blocks, with values `c(R) + 3` and `c(L) + 3`, whose sum is `m + 6`. The other runs keep their clean bonds, and
their values grow by 3 for exactly one of the two directions. QED

The condition `c(R) + c(L) = m` says that every token passes exactly one of the two blocks. It fails only when
some token overtakes the run in its own direction.

### 14.4 Theorem 17 (the layers `L = X` and `L = X - 1`)

**Theorem 17.** For every `n >= 16` and every `x` in `S_n` with `L(x) >= X - 1`, `d(x) <= D(n)`.

*Proof.* The elements with `L = X` are the rotations by `floor(n/2)` and `ceil(n/2)`. The elements with
`L = X - 1` are `rho_K t` with `K` equal to `floor(n/2)` or `ceil(n/2)` and `t` any transposition, and for even `n`
the rotations by `n/2 - 1` and `n/2 + 1` (counts 68 at `n = 12`, 156 at `n = 13`, as in the exact tables).
Conjugation by a rotation and inversion preserve `d`, so it is enough to treat the rotations by `floor(n/2)` and
`n/2 - 1`, and `rho_K (0 j)` with `K = floor(n/2)` and `1 <= j <= n/2`. Such an element has at most two runs with
more than one token, the two arcs between the positions 0 and `j`; a rotation is one cyclic run.

For `16 <= n <= 21` a good word was found for each of these elements (table below). For `n >= 22` the two arcs
have `n - 2 >= 20` tokens together, so one of them has at least 10, and `x` is the element of the same kind in
`S_(n-6)` with that arc shortened by 6, which still has at least four tokens there. Corollary 16 and induction on
`n` in steps of 6 finish the proof. QED

**Base computation.** `inflation_bases.py` searches the word with `mono_one.exe` (trying all rotations of the
labelling) and records the clean pairs; `inflation_e1_verify.py` re-reads the words, replays them, and for every
run with at least four tokens carries out the two insertions, replays the word of length `T + n + 3` on the
permutation of size `n + 6`, checks that this permutation again has deficit 0 or 1, repeats the insertion inside
the two new blocks, and checks that the other runs still have a clean bond in each direction.

| family | sizes | elements | runs with at least four tokens | failures |
|---|---|---|---|---|
| `rho_K (0 j)`, `K = floor(n/2)`, and rotation by `n/2 - 1` | 16 to 21 | 58 | 87 | 0 |
| rotations by `floor(n/2)` and `ceil(n/2)` | 16 to 21 | 9 | 9 | 0 |

In all base words `c(R) = K` and `c(L) = n - K` (for `rho_(n/2) (0 n/2)` both are `n/2`). Word lengths: `D(n) - 1`
for the deficit 1 elements at `n = 16, 20, 21` and for the rotations at `n = 17, 18, 19`, and `D(n)` otherwise.
Files: `inflation_bases_e1_16.txt`, `inflation_bases_e1_17_21.txt`, `inflation_bases_e0_16_21.txt`,
`inflation_e1_verify_16_21.txt`.

For `11 <= n <= 15` the statement is contained in the exhaustive search.

### 14.5 How far this method goes

Corollary 16 reduces the bound for a permutation with a run of at least 10 tokens to a permutation of size
`n - 6`, as long as good words exist below and no token overtakes the run. Applied to the layer `L >= X - E0` it
leaves the elements in which every run has fewer than 10 tokens; they have at most about `4 E0` runs, so their
size is bounded and the layer needs finitely many base words. For `E0 = 1` the bases have size at most 21. For
`E0 = 2` they reach size about 40 to 70, beyond the present search tool (`mono_one.exe` enumerates all binary
lifts and stops at 32 tokens).

It does not reach the permutations with short runs only. A full proof along this line would need the bound, with
good words, for every permutation whose runs all have fewer than 10 tokens. Their deficit is at least about
`n/36`, which is below the range of the linear bound of the repository (`E >= 2.09 n + 37`).

## 15. Dense rings: right jumps only, with a potential (2026-11-22, later)

**Status.** Data and a precise conjecture; no proof. The upper bound is still not proved.

### 15.1 The potential rule

Fix a lift. Put `psi(1) = 2`, `psi(2) = 1`, `psi(0) = 0` and `Psi = sum over tokens of psi(code mod 3)`.
A right jump over three smaller tokens (perfect) lowers one code by 3 and leaves `Psi` alone. A right jump over
two smaller tokens and one larger token `C` (type (a) of `THEOREM_A.md`) lowers the code of the jumper by 2 and
raises the code of `C` by 1. If both codes were not divisible by 3, `Psi` drops by exactly 2.

So a word that uses only perfect right jumps and jumps of type (a) between two such tokens has waste exactly
`Psi` of the start. For a lift without same-type crossings and with `3 | b`,
`Psi = sum_i (h_i mod 3) <= e`. Such a word therefore proves `W <= e` for that element, with no left jump, no
lift that is not minimal and no return bookkeeping (the returns are perfect jumps).

### 15.2 Exhaustive check on tight rings

Tight ring: every right-mover skips one or two left-movers and every left-mover is skipped
(`h_i in {1,2}`, `g_i <= h_(i+1) <= g_i + h_i`). `jonly.exe` searches right-jumps-only words under the potential
rule; `jonly_tight.py` feeds it the rings of `tight_gen.py` as permutations.

| right-movers | n | rings with even `Psi` | word found, all orders tried | pairing jumps as early as possible | perfect jumps first |
|---|---|---|---|---|---|
| 6 | 12 | 96 | 96 | 95 | 87 |
| 9 | 18 | 4,584 (all) | 4,584 | 961 of 961 tried | not run |

The one ring with six right-movers that fails "as early as possible" is the alternating ring. There the last pair
has to wait: `alt_right_only.py` finds `1* 5* 2 11 9 8 6 5 3 0* 1 9` for `n = 12` (stars are the jumps of type
(a)): two pairs at the start, a sweep, the third pair near the end.

For the alternating ring with `b` not divisible by 3 (`n = 16`) the same search needs waste 16, twice the
budget; there the optimal word uses left jumps and a lift that is not minimal (13.4). So the statement below is
for `3 | b` only.

**Conjecture R.** A tight ring with `3 | b` and even `Psi` has a right-jumps-only word obeying the potential
rule. Hence `W <= e` for these elements.

### 15.3 Why the game of section 9 needed left jumps

The game of section 9 asked for all needs to be 0 together with a gap of three left-movers. That is too strict.
A pair of needy right-movers can stay needy during the sweep and be served when both are two cells short of
home; in a tight ring the two then stand within two left-movers of each other, because the target gap
`g_i + h_i - h_(i+1)` is at most 2. The words found by `jonly.exe` serve pairs at the start, in the middle and
at the end.

### 15.4 Shape of a proof (not carried out)

Split the participations of right-mover `i` into `sigma_i` at the start and `eps_i` at the end,
`sigma_i + eps_i = h_i`. After the start phase the gaps are `g_i + 2 sigma_(i+1) - 2 sigma_i`; they must be
non-negative and one of them must be at least 3, so that the sweep lemma can run on the codes relative to the
residual arrangement. The end phase is the start phase of the inverse element. A full participation of every
right-mover at the start is impossible wherever `h_i = 2` is followed by `h_(i+1) = 1`. What is missing is a
proof that a split and an order of the local moves always exist; both phases are local and of bounded depth, so
a proof by a finite automaton over the ring word looks possible.

Three consecutive right-movers that are adjacent in the target arrangement become a block after their own start
moves and can then be removed by Lemma 14. The alternating ring has no such triple.

### 15.5 Limits

Conjecture R covers lifts without same-type crossings in the class `3 | b`. Elements all of whose minimal lifts
have same-type crossings, and the classes with `b` not divisible by 3, need left jumps or longer lifts and are
not covered.

## 16. Sweep with deferred pairs (2026-11-22, last entry before the usage limit)

**Status.** The upper bound is still not proved. This section adds one lemma with a complete argument and a
machine check. It gives the bound for the alternating ring for every `n = 0 mod 12`.

### 16.1 Lemma 18

Setting: a lift in which the left-movers have code 0. A **deferred pair** is a pair of right-movers `(A, C)`,
`A` before `C`, `A < C`, with only left-movers between them, such that no other token has to pass `A` or `C`,
neither has to pass a right-mover, and at most two left-movers lie between `A` and `C` in the sorted order.

**Lemma 18.** Suppose every right-mover has a code divisible by 3, except the members of disjoint deferred pairs,
whose codes are 2 modulo 3, and suppose three consecutive tokens have code 0. Then the lift is sorted by perfect
right jumps and exactly one jump of type (a) per deferred pair. Each such jump obeys the potential rule.

*Proof.* Run the sweep of the sweep lemma: the packet of three zero codes stands at `i+1, i+2, i+3`; the token `X`
at `i` has code `h`. If `h = 0` the packet moves left. If `h >= 3`, `X` is larger than the three and jumps.
Otherwise `h = 2`, `X` is larger than the first two packet tokens and smaller than the third.

`X` is not the first member `A` of a pair: all tokens between `A` and `C` are smaller than `A`, so `C` would stand
before the third packet token, among tokens of code 0.

So `X = C` with code 2. Let `x` be the number of left-movers between `A` and `C` and `y` the number of
left-movers after `C` whose value lies between `A` and `C`. Then `c(C) - c(A) = y - x`, so `x = y + 3m`. The
left-movers are in increasing order, so the ones counted by `y` are the last ones `C` passes, and none of them
stands between `A` and `C` before `C` has code 2. While `m > 0`, `A` jumps over three left-movers right after it
(perfect). Then `c(A) = 2` and the three tokens after `A` are `y` smaller left-movers, `C`, and the first
`2 - y` packet tokens, which are smaller than `A`: a jump of type (a). After it `C` has code 3 and its next
three tokens are the remaining packet tokens and `A`, all smaller: a perfect jump. Now `A`, `C` and everything
between the old place of `A` and the old packet have code 0, so a packet exists further left and the sweep goes
on. QED

### 16.2 Consequences

* **Alternating ring, `n = 0 mod 12`.** Right-movers `P1, P2, ...` at the odd positions. `P1` jumps over
  `P2` and `P3` over `P4` (type (a)), then `P2` jumps back over `P1` (perfect). Now three left-movers are
  adjacent, four right-movers have codes divisible by 3, and the others form deferred pairs with one left-mover
  between them in the sorted order. Lemma 18 gives waste `n/2 = e`, hence `W <= E` for this family.
* Any lift without same-type crossings, `3 | b`, with three adjacent left-movers, in which the needy right-movers
  skip one left-mover each and come in consecutive pairs with target gap at most 2.

### 16.3 Check

`gsl_check.py` runs the algorithm of the proof, checks every jump and the potential rule.

| instance | result |
|---|---|
| alternating ring, `n = 12, 24, 36, 48` | sorted, type (a) jumps 3, 6, 9, 12, waste equal to `e` |
| 300 random rings, `n = 18`, three free left-movers, paired right-movers | 0 failures, waste equal to `e` |

### 16.4 Where this stops

`sweep_depth.exe` shows that every other tight ring with 6 right-movers, and 1,500 tested with 9, reaches a
state to which the plain sweep lemma applies after all pairing jumps and at most about four perfect jumps
(depth 4 to 11). A proof of that start phase for all ring sizes is missing. Lifts with same-type crossings and
the classes with `b` not divisible by 3 are not covered at all.

## 17. Sequential start phases, a game formulation, and cramped stretches (2026-11-23)

**Status.** The upper bound is still not proved. This section is data and a negative result about one proof
plan for Conjecture R. Nothing here is a new theorem.

### 17.1 A lower bound that is not exact

For `3 | n` a move swaps at three consecutive cuts, one in each class modulo 3, so each class of cuts gets exactly
`d` swaps (the argument of Theorem A). With `Phi_k(w)` the number of cuts of class `k` that the right-movers of a
lift `w` have to cross, `d >= LB = min over binary lifts of max(ceil(L(w)/3), Phi_0, Phi_1, Phi_2)`, raised to the
parity of the element. `cutclass_lb.exe` compares this with the exact tables:

| n | elements | `d - LB = 0` | `2` | `4` |
|---|---|---|---|---|
| 9 | all 362,880 | 216,274 | 145,433 | 1,173 |
| 12 | 300,000 random | 189,823 | 109,498 | 679 |

At `n = 12` and `d = 12` only 127 of 571 sampled elements meet the bound. So cut classes explain the aligned
families but not the general excess, and there is no exact formula of this kind.

### 17.2 Start phases can be done one right-mover after the other

Number the right-movers of a tight ring `1, 2, ...` going left from an origin. Call a start phase
`K`-sequential if at any time only the right-movers `lo, .., lo + K - 1` jump and `lo` never decreases.
`seqphase.exe` searches such phases (potential rule, up to a state where the sweep lemma applies) for every
origin; `seqphase_tight.py` feeds it the valid tight rings.

| right-movers | rings | least `K` = 1 | 2 | 3 | 4 | none up to 4 |
|---|---|---|---|---|---|---|
| 6 | 96 | 71 | 19 | 3 | 1 | 2 |
| 9 | 4,584 (all) | 2,198 | 2,375 | 11 | 0 | 0 |
| 12 | 60 sampled | 24 | 35 | 0 | 0 | 1 |

The failures are the alternating ring (both sizes) and `h = 1,2,2,1,2,2`, `g = 2,0,1,2,0,1`.
If no jump may involve a right-mover across the origin ("wall mode", last argument 1) the count for 9 right-movers
becomes 912, 3,593, 69, 5 and 5 failures, and typically four or five of the nine origins work.

### 17.3 Why a one-pass automaton proof does not work as it stands

`ringdfa.cpp` and `ringgame.cpp` turn the sequential discipline into a finite automaton: a configuration is the
list of tokens from the newest right-mover to a wall, tokens out of reach are forgotten, and the ring is read
letter by letter (`(h, g)` per right-mover). Two ways to conclude "every ring word is accepted" were tried.

* Subset construction (`ringdfa.exe 2 2`): 164,498 configurations, but more than 1.3 million subsets after
  3 million deterministic states and no saturation.
* Safety game (`ringgame.exe`): the largest set of positions from which the controller survives every tight
  continuation. It is empty for `(K, JMAX) = (2,2), (2,3), (3,2)`, with or without the packet condition, also
  when words with a rigid triple of adjacent right-movers are excluded.

The reason is not the bookkeeping. `ringword.exe` runs the automaton along periodic words. From an empty start
64 of the 146 cyclically tight words of period at most 4 die. With three free left-movers at the start 16 die
for `K = 2` and 11 for `K = 3`; the ones that are not rigid blocks contain a **cramped stretch**, for example
the pattern `C L B A` (right-movers with `h = 1, 2, 2`, one left-mover per three right-movers). A ring is
balanced only on average, so the adversary can make such a stretch as long as it likes, and a single pass has
no room there.

### 17.4 Cramped stretches are still solvable, with several laps

`cramped_test.py m k` builds rings with `m` periods of `C L B A` and `k` further right-movers (not necessarily
balanced) and asks `jonly.exe` for a right-jumps-only word under the potential rule.

| periods | further right-movers | b | rings | word found |
|---|---|---|---|---|
| 2 | 3 | 6 | 16 | 16 |
| 2 | 3 | 9 | 1 | 1 |
| 3 | 3 | 6 | 14 | 13 |
| 3 | 3 | 9 | 3 | 3 |
| 4 | 3 | 6 | 5 | 1 |
| 4 | 3 | 9 | 9 | 9 |

With `b = 6` the codes are 4 or 5 and a right-mover cannot jump often enough; with `b = 9` every ring has a word.
`cramped_show.py` prints one: for four periods and three roomy right-movers (`n = 24`) it has 45 moves, 13 of
type (a); three pairs are served at the start, then a full lap of perfect jumps, three more pairs, perfect
jumps, and seven pairs in a third round. So a proof has to let the packet circulate several times and serve
pairs in each lap. For rings with three cramped periods and 15 right-movers no 3-sequential start phase was found
(half of the searches hit the state limit).

### 17.5 Facts used above

* In a tight ring the target gap `g_i + h_i - h_(i+1)` is at most `h_i <= 2`. So the sorted arrangement never has
  three adjacent left-movers, a packet exists only while returns are owed, and the number of perfect laps
  available to a schedule is limited only by the codes.
* Three adjacent right-movers with the same `h` skip the same left-movers and stay adjacent: a rigid block in the
  sense of Lemma 14. Going left through adjacent right-movers `h` cannot decrease.
* A pair of adjacent needy right-movers can be served in two ways that differ by a perfect jump of both: both
  advance by 2 (needs two left-movers ahead of the pair), or, while the packet passes, both stay one behind
  (needs one left-mover behind the pair so that three left-movers remain together).
* The statement "right-jumps-only word exists" does not need `a = b` or a minimal lift: for any ring with letters
  `(h, g)`, `3 | b`, such a word gives `d <= (ab - e + Psi)/3 = ab/3 <= X/3`.

### 17.6 What a proof of Conjecture R now needs

A model in which the packet makes a bounded number of laps (two or three in every example) and pairs are served
during each lap, checked for all ring words by a finite automaton, or a direct argument in the co-moving frame
of section 9 with one free triple. Neither is done. The one-pass model is not enough.

## 18. Laps: a strict discipline that works with two or three laps (2026-11-23, later)

**Status.** Data and a plan. No theorem. The upper bound is still not proved.

### 18.1 The strict lap discipline

`seqphase.exe` now takes two more arguments, the number of laps and a strictness flag. In strict mode

* only the `K` right-movers of the current window jump, and the window goes round the ring up to `laps` times;
* the three tokens passed by a jump are left-movers or right-movers of the current window;
* a right-mover leaves the window only when no other right-mover of the window stands ahead of it.

So a lap is a sequence of local operations on at most `K` consecutive right-movers, done from right to left, and
between two laps all right-movers are in their natural order. Results (potential rule, up to a state where the
sweep lemma applies; first 400 valid tight rings with 9 right-movers, `seqphase_tight.py ... K laps 1`):

| window `K` | laps | rings with a schedule | from all 9 origins |
|---|---|---|---|
| 2 | 1 | 0 | |
| 2 | 2 | 209 | 25 |
| 3 | 1 | 271 | 0 |
| 3 | 2 | 391 | 332 |
| 3 | 3 | 399 | 395 |

The ring that still fails with three laps is `h = 1,1,1,1,1,2,1,2,2`, `g = 1,1,1,1,2,1,1,0,1`; it has a long
alternating stretch, the case of Lemma 18. Without strictness (`seq_laps.py`) the rings with four cramped periods
(`n = 24`, `b = 9`) need two laps with `K = 2`: one lap works for 6 of 8 rings from at most 3 of 15 origins, two
laps for 8 of 8 from at least 13 of 15 origins. A window of two right-movers is not enough in strict mode because
it only allows pairs of neighbours, and a covering by pairs of neighbours does not always exist (Lemma 13 needs
second successors).

### 18.2 The frame that moves with the laps

A hop (jump over three left-movers) keeps every need and moves three left-movers one right-mover to the left.
If every right-mover hops once, nothing changes. So between laps only the needs `nu_i` and the gaps `gamma_i`
matter, a lap is a nondeterministic transducer on the cyclic word `(nu_i, gamma_i)`, and three left-movers that
stand together can be regarded as a token that is carried along to the left. Consequences:

* gaps can be kept below 6: a model that forgets three left-movers of a gap is sound, because the real
  right-mover hops once more and hands the triple on (this costs one hop per right-mover and lap);
* in a state with all needs 0 and all right-movers in natural order the gaps are exactly the target gaps, which
  are at most 2 in a tight ring. So the last operation must leave a return owed, and a strict schedule ends with
  a half pair hop that leaves three left-movers together;
* the number of laps is limited only by the codes: `b >= 3 * laps + 6` is enough.

### 18.3 Proof plan (not carried out)

1. Lap transducer `T` for `K = 3` in the moving frame: a configuration is the window (order and needs of at most
   three right-movers, four gaps below 6), a few ten thousand configurations at most.
2. Regular languages `N_0` (tight ring words), `N_1`, `N_2`, `N_3` (all needs 0 up to one pair) of ring words such
   that for every word in `N_j` some lap leads into `N_(j+1)`. Each step is one inclusion check for one copy of
   `T`, by a subset construction that is small because only one lap is involved. The languages `N_j` have to be
   found by experiment (candidates: all needs at most 1; needy right-movers in adjacent pairs with a left-mover
   behind them).
3. A realization lemma: a lap of the model is a sequence of legal jumps when the codes are large enough, with the
   seam of the ring treated by one guessed number (the advance of the last right-mover).
4. Rings with long alternating stretches by Lemma 18 (pairs served at the end), rings with rigid triples of
   right-movers by Lemma 14, small `b` by direct search.

The atomic residue game (`residue_greedy.py`: pairs of neighbours with immediate return, residues of the gaps and
a counter of free triples) is not a substitute for step 1: it has no solution for 79 of the 171 rings with six
right-movers.

## 19. The lap model with carried returns: one lap is almost enough, and its automaton is finite (2026-11-23)

**Status.** Data and a finite automaton. No theorem yet. The upper bound is still not proved.

### 19.1 The model

Moving frame of 18.2, with two changes to the strict discipline of 18.1.

* **Carried returns.** The two rightmost right-movers `X, Y` of a window may leave it together while `Y` (the
  newer one) stands ahead of `X`. The return of `X` over `Y` is left to a later lap or to the sweep. In the ring
  word this is one flag per right-mover.
* **Stored triples.** Three left-movers that stand together can be handed to the left by hops, so they are kept
  as a counter `m` at the front of the lap and may be put into the gap of a right-mover when it enters.

`laps.cpp` (ring level, all outcomes of a lap, breadth-first over laps; fast single-lap test with `maxlaps = 0`),
`lapsL.cpp` (several laps as one pipeline, the seam between two laps is one guessed number 0..5),
`lapsize.cpp` (number of window configurations: 21,933 for tight inputs and 86,265 for general inputs with a
window of three; 1,826 with a window of two).

### 19.2 Results (window of three right-movers, large codes)

| rings | number | one lap from some origin | two laps | needs a deferred pair (Lemma 18) |
|---|---|---|---|---|
| valid tight, 6 right-movers | 96 | 79 | 96 | 1 (alternating ring) |
| valid tight, 9 right-movers | 4,584 | 4,260 | 4,584 | 0 |
| random tight, 12 right-movers | 300 | 292 | not run | |
| random tight, 18 right-movers | 300 | 299 | not run | |
| random tight, 30 right-movers | 300 | 300 | | |
| cramped stretch of 4, 6, 8 periods plus twice as many roomy right-movers | 6 each | 6, 6, 6 | | |
| cramped stretch of 4 periods plus 3 right-movers (not balanced) | 12 | 10 | 12 | |
| cramped stretch of 6 periods plus 3 right-movers (not balanced) | 12 | 0 | 2 | |

With two laps 5,363 of 5,400 pairs (ring, origin) work for the first 600 rings with nine right-movers
(`orig_a9_L2.txt`); the 37 failures have no common seam pattern (`seam_stats.py`).
The strict lap of 18.1 gives 271 of 400 in one lap, exactly as the search on real tokens does, so the model
agrees with the token dynamics where both can be compared.

Unbalanced rings with very few left-movers are the ones that need three or more laps, or pairs served at the
end of the sort (the real words for them, found by `jonly.exe`, serve pairs at the start and when the
right-movers are two cells from home). They are not needed for the diameter bound: with `a != b` the budget
grows by `(a - b)^2 / 4`.

Left jumps of a left-mover over three right-movers of the window (the triple hop of section 9, allowed when one
of the three has need 2 so that the potential does not grow) change little: 4,293 instead of 4,260 rings with nine
right-movers in one lap, and nothing for the cramped rings.

### 19.3 The one-lap automaton is finite and small

`lapdfa.cpp` runs the subset construction for one lap from a fixed origin over all tight block-free words:
50,744 window configurations, **70,267 deterministic states**, largest subset 90, no new state after word
length 25. (The earlier model of 17.3, which kept finished right-movers in the window, did not saturate.)
So for every tight word the question "does one lap from this origin serve all needs and leave a packet" is
answered by a table lookup. With it:

* all cyclic tight block-free words with 9 right-movers, even sum of `h` and `3 | b` (balanced or not):
  10,898 rings, 8,457 certified from some origin;
* no state is safe: from every state some continuation ends in a rejecting state (403 rejecting states), and no
  word of length at most 5 is a universal ending. Acceptance depends on the whole word, so "some origin works"
  is not a local property;
* the game version (`lapgame.cpp`, controller sees one letter ahead) has an empty winning set, as in 17.3.

### 19.4 What is missing for a theorem on tight rings

1. A second lap inside the automaton. The clean way: a general-alphabet one-lap automaton `M'` (needs 0..2, gaps
   0..5, flag), and the composition of the first lap with `M'`. If the first lap is a fixed deterministic rule the
   composition is a product of two deterministic machines and universality is a reachability check.
2. The choice of the origin. With two laps almost every origin works, so one wants a local condition on the seam
   under which two laps always succeed, verified as universality of the composed automaton on words that begin
   and end with the given patterns, and a list of the rings without such a seam.
3. The realization lemma of 18.3 (model lap to real jumps, codes large enough, seams).
4. Alternating stretches by Lemma 18, rigid triples by Lemma 14, unbalanced rings by their extra budget.

### 19.5 Free triples, a conservation law, and where the remaining difficulty sits (2026-11-23, later)

**Free triples.** `lapdfa.exe ... INITM` starts the lap with `INITM` stored triples (the ring plus so many extra
triples of left-movers in the gap at the origin). All cyclic tight block-free words with 9 right-movers, even sum
of `h` and `3 | b`, balanced or not (10,898 rings):

| stored triples at the start | automaton states | rings certified by one lap | least number of good origins |
|---|---|---|---|
| 0 | 70,267 | 8,457 | 0 |
| 1 | 70,136 | 10,891 | 0 (7 rings with `b = 3`) |
| 2 | 67,372 | 10,898 | 4 of 9 |

For the balanced ones (6,814 words) one stored triple is enough for every ring, from at least 4 of 9 origins.
This is the precise form of 12.1 ("one free triple is enough").

**Conservation.** Read the right-movers `1, 2, ..` from the origin, `g_j` = left-movers to the right of `j`.
If the right-movers `2..k` have left the window with need 0, their gaps are at least the target gaps
`g_j + h_j - h_(j-1)`, so

    (left-movers stored or in the window) <= (borrowed at the origin) + h_1 - h_k + 3 * (free triples),

and the amount borrowed at the origin is at most `g_1 <= 2`. A genuine lap (no free triple) therefore never has
more than about three left-movers to work with. It walks a tightrope, which is why one lap fails for 324 of
the 4,584 balanced rings with nine right-movers, and why a second lap is needed: the first lap leaves needs
unserved and a triple standing, the second one works with that triple.

**No local criterion for the origin.** For every seam (first two and last three letters read) some word is
rejected, even with two free triples; the shortest one for the seam `2;2 2;2 | .. | 2;2 2;2 2;2` has eleven
letters in between and is not cramped. So "which origin works" depends on the whole word, and a proof that every
ring has a good origin cannot be a universality check with a fixed seam.

**The family "every gap is 1".** Right-movers and left-movers alternate, the skips `h_i in {1, 2}` are arbitrary.
One genuine lap certifies every such ring with 6, 9 and 12 right-movers except the periodic ones: all 1 (the
alternating ring, Lemma 18), all 2, `(1,2)^k`, `(1,2,2)^2`. Counts: 5 of 8, 29 of 30, 177 of 180.

### 19.6 What is proved and what is not, for tight rings

Proved: nothing new for all sizes. For every single ring the automaton gives a certificate in the model, and
with the realization lemma (not written) a word of the right length.
Open: (i) the realization lemma; (ii) a proof that every tight ring outside an explicit list has a good origin,
for one lap with a triple made by a first lap; (iii) the list itself (periodic rings, alternating stretches).
The obstacle in (ii) is the quantifier over the origins of a cyclic word, not the size of the automaton.

## 20. The lap model, corrected and extended; the realization lemma; complete data up to 12 right-movers (2026-11-22)

**Status.** The upper bound is still not proved. This section corrects earlier statements, fixes the final form
of the one-lap model, proves that an accepted model lap is a real word of `ab/3` moves, and records exhaustive
data. All statements are about lifts without same-type crossings in which every right-mover skips one or two
left-movers (tight rings), with `3 | b`.

### 20.1 Corrections to sections 15 and 19

1. **The ring tables of 15.2 and 19.2 were incomplete.** `gap_game.build` works on a linear word and returns
   `None` when a right-mover would have to pass position 0; `jonly_tight.py` also dropped the rings whose given
   lift is not the minimal one. The class "tight block-free rings with 9 right-movers and 9 left-movers, even
   `Psi`" has **6,814** necklaces, not 4,584. `lapreal.Real` now builds the lift of a ring without a cut
   (right-mover `i` gets the lifted target `position + b - h_i`; a left-mover moves left by the number of
   right-movers that pass it).
2. **Conjecture R is false for rings with fewer left-movers than right-movers.** Exhaustive search over all
   orders of right jumps under the potential rule (`jonly.exe`, mode 0, driven by `jonly_rings.py`):

   | right-movers `a` | left-movers `b` | rings (necklaces) | with a right-jump word |
   |---|---|---|---|
   | 6 | 6 | 156 | 156 |
   | 9 | 3 | 9 | 0 |
   | 9 | 6 | 2,208 | 2,207 |
   | 9 | 9 | 6,814 | 6,814 |
   | 9 | 12 | 1,812 | 1,812 |
   | 9 | 15 | 54 | 54 |

   The exception with `(a, b) = (9, 6)` is `((1;1)(1;1)(2;0))^3`; the same word with six periods (`n = 30`) has no
   right-jump word either. In the ring `((1;1)(2;0)(2;0))^k` (three right-movers, one left-mover, repeated) no
   right jump is legal at all, because no token has two smaller tokens among the next three.
   **Conjecture R is kept only for `b >= a`.** For the diameter this is the relevant range: a ring with
   `b < a` has `3 | a` or not; if `3 | a` the mirror statement (left jumps) applies to it with the roles
   exchanged, and in any case its budget is larger by `(a - b)^2 / 4`.
3. **The statement "no local criterion for the origin" in 19.5 was an artefact.** `lapdfa.cpp` stored every run
   of six left-movers automatically and `lapfam.cpp` dropped a triple silently when the store was full. With a
   strict store (a run that would overfill the store is not allowed, no left-mover is ever stored automatically)
   universal seams exist for the full tight alphabet (20.5).
4. The search of `lapx.py` set the flag "a packet was left behind" also for drops that are recorded in the
   leftover and come back at the end. The replay on real tokens caught it ("no zero packet"); `lapx2.py` sets the
   flag only for the part that stays behind. No certified result depended on it: every reported schedule had been
   replayed.

### 20.2 The model in its final form

A ring is read from an origin `o` going left: letter `k` is `(h; g)`, `h` the need of the `k`-th right-mover and
`g` the number of left-movers between it and the right-mover read before it (which stands on its right). The
right-mover read last is the wall `W`; it stands on the right of the first one.

**Configuration.** A list of tokens (left-movers and right-movers; a right-mover carries its need, its age in
the list and the number of jumps it has made), the number `m <= 2` of stored triples, one flag "a packet was left
behind". In the ring the stored triples stand immediately on the left of the list, the right-movers not yet read
stand on the left of the store in their original arrangement, and everything on the right of the list is never
touched again.

**Moves.**

* `ADD j`: the next right-mover enters at the left end with its gap plus `3j` stored left-movers; it hops over
  the other `m - j` triples. At most three right-movers are in the list.
* `JUMP`: a right-mover jumps over the next three tokens of the list. Perfect: none of them is an older
  right-mover. Type (a): exactly one is an older right-mover `C`, the jumper and `C` both have need > 0; both
  needs drop by 1.
* `STORE`: three left-movers that stand together go to the store; every right-mover on their left hops once.
* `DROP` (general retirement): the rightmost right-mover leaves the list, with the left-movers behind it, as
  soon as its need is 0, **whatever its age**. If an older right-mover stays behind on its left, the return over
  it is a perfect jump and is made by the final sweep.
* `DROP2` (deferred pair): the two rightmost right-movers leave together if both entered with need 1, were never
  in a jump of type (a), and stand in natural order.
* No right-mover makes more than `JMAX = 3` jumps, hops included.

**Accept.** All letters read, every need in the list 0, and a packet: a stored triple, three left-movers together
in the list, or the flag.

**Loan (leftover).** The first `k0` right-movers of the lap may be dropped with a need. The string `X` of
dropped tokens stays at the wall. After the last letter `X` stands immediately on the left of the store, as the
copy of itself one period earlier, and its right-movers are younger than everything in the list. Two versions:

* *liberal* (`lapx2.py`, ring level): the first three drops are recorded, in any order and while later
  right-movers are already in the list; after the last letter the part of `X` from its leftmost needy right-mover
  on, and the stored triples, are put in front of the list and the moves go on.
* *self-finishing* (`lapxdfa3.cpp`, automaton): the first `k0 <= 5` right-movers are treated first; after a needy
  drop the next of them enters only when the list holds no right-mover; when all are dropped the lap goes on with
  the `rho` left-movers and `m` triples they left in front. After the last letter, when the list holds no
  right-mover and `t = 3m + (left-movers in the list)`, the cut part of `X` must be able to finish with these `t`
  left-movers alone. So a leftover is described by two thresholds: the least `t` with which it finishes, and the
  least `t` with which it finishes and leaves a packet.

### 20.3 Lemma 19 (realization)

**Lemma 19.** Let a tight ring have `3 | b` and `b >= 3 JMAX + 2`. If the model accepts the word read from some
origin, the ring is sorted by `ab/3` right jumps: perfect jumps and `Psi / 2` jumps of type (a) that obey the
potential rule. Hence `d <= ab/3`.

*Proof.* Lift the ring to the line. No two right-movers cross and no two left-movers cross in the lift, so the
lifted targets of the right-movers are ordered as their positions, and right-mover `i` has to pass exactly the
next `b - h_i` left-movers on its right.

*Order of tokens.* A right-mover that entered the list later stands further left in the ring, so its lifted
target is smaller: "older" means "larger". A right-mover `x` that has made at most `JMAX - 1` jumps has passed
at most `3 (JMAX - 1)` left-movers, so at least `b - 2 - 3 JMAX + 3 >= 3` of the left-movers it has to pass are
still on its right; they are the nearest ones, because left-movers never pass each other and `x` never moves
left past a left-mover (it moves left only by one place, when a right-mover jumps over it). So every left-mover
among the next three tokens of `x` is smaller than `x`. Therefore a model jump over three tokens none of which
is an older right-mover is a jump over three smaller tokens (perfect), and a model jump over exactly one older
right-mover `C` is a jump over two smaller tokens and one larger one.

*Codes.* The code of a left-mover is 0 throughout: nothing smaller ever stands on its right. The code of
right-mover `i` at the start is `b - h_i`, which is `-h_i` modulo 3. A perfect jump lowers the code of the
jumper by 3; a jump of type (a) lowers the code of the jumper by 2 and raises the code of `C` by 1 (Lemma 2). So
"need" is `-code` modulo 3 throughout, the condition "both needy" is the potential rule, and each jump of type (a)
lowers `Psi` by 2.

*The moves are real.* `ADD`: before the move the new right-mover `R` stands on the left of its `g` gap
left-movers, the `3m` stored left-movers and the list. Hopping over `m - j` triples is `m - j` perfect jumps;
afterwards `3 (m - j)` left-movers stand on its left (the new store) and `g + 3j` on its right. `STORE`: the
right-movers on the left of the triple jump over it one after the other, from right to left; each of them finds
three left-movers right behind it. Afterwards the triple stands at the left end of the list, next to the store.
`DROP` and `DROP2` do nothing to the ring. Jumps inside the list never involve a token outside it, since the
model asks for three tokens of the list behind the jumper. Nothing ever jumps over the wall, because the wall is
not in the list before it is read.

*Leftover.* The tokens dropped during the lap stand between the list and the wall. When the wall has been read,
the tokens on the left of the store are the copy, one period to the left, of everything that stands between the
list of the first step and the wall, in order; its right end is the first drop. They are right-movers of smaller
lifted target than every token of the list, and left-movers. So putting the leftover in front of the list is
again a statement about consecutive tokens of the ring, and the argument above applies to the jumps after it
(the jump counters go on, so the bound on the number of jumps holds for the whole lap).

*End.* At acceptance every right-mover that is not in a deferred pair has need 0, that is, a code divisible by
3; this includes the right-movers dropped earlier, whose codes do not change after the drop except by jumps of
type (a), and those are impossible for a token outside the list. Three left-movers stand together, so three
consecutive codes are 0. A deferred pair `(A, C)` satisfies the hypotheses of Lemma 18: both codes are 2
modulo 3; only left-movers stand between them; no right-mover has to pass `A` or `C` and neither has to pass a
right-mover, because neither was ever in a jump of type (a) and no right-mover can jump perfectly over an older
one; the number of left-movers between them in the sorted order is `g_A + h_A - h_C = g_A <= 2`.
Lemma 18 (or the sweep lemma, if there is no deferred pair) sorts the lift with perfect jumps and one jump of
type (a) per pair.

*Count.* The lift has length `ab - Psi`. Every jump of type (a) lowers the length by 1 and `Psi` by 2, every
other jump lowers the length by 3, and at the end `Psi = 0`. So there are `Psi / 2` jumps of type (a) and
`(ab - Psi - Psi/2) / 3` perfect ones, `ab/3` in all. QED

The proof uses the size of the ring only through `b >= 3 JMAX + 2 = 11`. Every schedule reported in this section
was also replayed on real tokens (`lapreal.Real`, `gsl_check.sweep_with_pairs`), with each jump checked to be
perfect or of type (a) under the potential rule and the total checked to be `ab/3`.

### 20.4 One lap is enough for every balanced ring with 9 and 12 right-movers

All tight block-free necklaces with `a = b`, `3 | b`, even `Psi`; "no origin" = the model accepts the word from
no origin.

| model | automaton states | `a = 9` (6,814 rings): no origin | `a = 12` (372,079 rings): no origin |
|---|---|---|---|
| lap of section 19 (the oldest right-mover retires first) | 47,743 | 558 | 10,969 |
| general retirement | 186,456 | 50 | 366 |
| general retirement, deferred pairs | 197,053 | not run | 355 |
| general retirement, deferred pairs, loan of at most 5 right-movers | 261,123 | 1 | **0** |
| liberal leftover with deferred pairs (ring-level search, replayed) | | 0 of the 50 | 0 of the 366 |

With the loan every ring with 12 right-movers is accepted from at least 3 of its 12 origins (10.6 on average).
The remaining ring with 9 right-movers is a small-size effect (`b = 9 < 11`, where the model is not valid
anyway); all rings with `b <= 9` are covered by the exhaustive search of 20.1.

Checks of the automaton `lapxdfa3.exe` (149,802 configurations, 261,123 states, 24 classes of leftovers, 51 start
states) against the ring-level search `lapx3.py`, which implements the same model and replays every schedule on
real tokens: for 80 random balanced rings with 12, 15 and 18 right-movers the two give exactly the same set of
accepted origins. Larger windows, a larger store, more jumps per right-mover or longer lists change nothing
(`K = 3`, `MCAP = 2 or 3`, `JMAX = 3 or 4`, `LMAX = 16 or 20` give the same failing rings for the plain lap).

### 20.5 Universal seams and the avoiding graph

A **seam** `(sigma | u)` is a pair of words: `u` the first letters read, `sigma` the last ones. It is
**universal** if the automaton accepts every word `u x sigma` of even `Psi` that it can read (every tight
block-free middle `x`, cramped or not). A ring that contains the cyclic factor `sigma u` and has more letters
than `sigma u` is then accepted when it is cut between `sigma` and `u`.

`lapxdfa3.exe 3 2 3 8 3` decides universality exactly, by backward reachability in the automaton, for all
`|u| = 3..8` and `|sigma| = 1..3`: 17,394,209 seams are universal; 55,421 of them contain no shorter universal
seam (file `sx_l5_83.txt`, longest factor 11 letters). Universal fractions: 37 of 513 for `(1 | 3)`, 21,222 of
42,963 for `(1 | 6)`, 547,192 of 822,537 for `(1 | 8)`, 10,873,660 of 15,319,503 for `(3 | 8)`.

`avoid.exe` builds the graph of the tight block-free words of length 10 that contain none of the 55,421 factors
(523,673 words; 381,655 on bi-infinite paths; growth rate 3.239 against 4.376 for all tight block-free words),
with the weight `gap - 1` on every letter, and computes the extreme cycle means exactly (policy iteration of
Howard in integers, with a certificate: potentials `X` such that `w(e) + X(head) <= X(tail)` on all 1,230,731
edges).

* **Largest cycle mean: 0.** No closed walk has positive weight. So every tight block-free ring with more
  left-movers than right-movers and at least 12 right-movers contains a universal seam.
* **Least cycle mean: -3/4.** Cramped rings without a universal seam exist in abundance, as they must (20.1).
* **Closed walks of weight 0** use only edges that are tight for the potentials. That part of the graph has 66
  nodes and 73 edges, and its only cycles are the two periodic words

      (1;1)^infinity        and        ( (1;1) (1;1) (2;0) (1;2) (2;1) )^infinity .

  The other 60 nodes are transitions between the two and lie on no closed walk.

The two periodic families are accepted for every admissible size (`xperiodic.py`: the vector of automaton states
after `P, P^2, ...` is eventually periodic): `(1;1)^k` for all `k = 0 mod 6` (states periodic from `k = 30`,
period 2), and the word of period 5 for all `k = 0 mod 6` from two of its five rotations (periodic from
`k = 6`, period 2). They contain no universal seam only because a seam has to work for every middle.

Independent checks. `seamcheck.exe` enumerates all rings and looks for the 55,421 factors directly:

| `a` | `b` | rings | without a universal seam |
|---|---|---|---|
| 12 | 12 | 372,079 | 1, the ring `(1;1)^12` |
| 12 | 15 | 131,731 | 0 |
| 12 | 18 | 8,969 | 0 |
| 15 | 15 | 22,345,602 | 0 |
| 18 | 18 | 1,426,087,086 | 1, the ring `(1;1)^18` |

This is what the avoiding graph predicts: the word of period 5 needs a multiple of 30 right-movers.

`seam_test3.py` takes random rings (`a = 12, 15, 18, 30`, balanced and not), cuts each at a universal seam of the
list and asks the ring-level search for a lap from exactly that origin: 1,500 rings, 1,500 schedules, each
replayed on real tokens and sorted in `ab/3` moves.

### 20.6 Theorem 20 (tight rings with at least as many left-movers as right-movers)

**Theorem 20.** Let a lift without same-type crossings have `a` right-movers and `b` left-movers, `3 | b`,
`b >= a`, `a + b >= 9`, in which every right-mover skips one or two left-movers, consecutive letters satisfy
`g <= h_prev <= g + h`, and `Psi = sum h_i` is even. Then the
permutation is sorted by `ab/3` right jumps. In particular `d <= ab/3`, and for `a = b = n/2` this is
`d <= X/3`: the waste is at most the deficit, `W <= e`.

*Proof (computer-assisted).*

1. `a >= 12`, `b > a`. The ring word is a closed walk of positive weight in the graph of all tight block-free
   words of length 10. By 20.5 it leaves the avoiding graph, so the ring contains one of the 55,421 universal
   seams, of at most 11 < `a` letters. Cut there: the automaton accepts, and Lemma 19 applies (`b >= 12`).
2. `a = b >= 12`. Either the ring contains a universal seam, or its closed walk has weight 0 and stays in the
   avoiding graph; then it is a power of one of the two periodic words, which are accepted for all sizes.
3. `a <= 11`, `b >= 12`. Finitely many classes `(a, b)`, since `b <= 2a` in a tight ring: all rings of the 14
   classes were run through the automaton (`ring_enum.py`, `xscan.exe`); every one has an accepted origin.

   | `(a, b)` | rings | `(a, b)` | rings | `(a, b)` | rings |
   |---|---|---|---|---|---|
   | (6, 12) | 1 | (9, 15) | 54 | (11, 12) | 81,633 |
   | (7, 12) | 7 | (9, 18) | 1 | (11, 15) | 14,661 |
   | (8, 12) | 159 | (10, 12) | 14,152 | (11, 18) | 420 |
   | (8, 15) | 1 | (10, 15) | 1,140 | (11, 21) | 1 |
   | (9, 12) | 1,812 | (10, 18) | 11 | | |

4. `b <= 9`. Exhaustive search for a right-jump word under the potential rule (`jonly.exe`, all orders): found
   for every ring of the classes (3,6), (4,6), (5,6), (6,6), (5,9), (6,9), (7,9), (8,9), (9,9)
   (1, 5, 32, 156, 1, 24, 233, 1,487 and 6,814 rings). The class (3,3), `n = 6`, is excluded: three of its six
   rings have no such word. QED

**Blocks.** The numbers in 20.4, 20.5 and in the proof above are for block-free words (no three adjacent
right-movers with the same skip), which is how the automaton was first built. The whole computation was repeated
with blocks allowed (`lapxdfa3.exe ... BLOCKS = 1`), and the theorem is stated for that class:

| | block-free | blocks allowed |
|---|---|---|
| automaton states | 261,123 | 306,514 |
| rings with `a = b = 12`, without an accepted origin | 372,079, 0 | 504,457, 0 |
| universal seams, `|u| <= 8`, `|sigma| <= 3` | 17,394,209 | 22,646,988 |
| of these, containing no shorter one | 55,421 | 84,318 |
| avoiding words of length 10 on bi-infinite paths | 381,655 | 908,450 |
| cycle mean of `gap - 1`, least and largest | -3/4 and 0 | -1 and 0 |
| edges in the certificate for the largest mean | 1,230,731 | 3,274,657 |
| cycles of weight 0 | the two periodic words | the same two |
| enumeration (12,12), (12,15), (15,15): rings without a seam | 1, 0, 0 | 1, 0, 0 of 504,457, 142,696, 33,599,620 |
| classes with `a <= 11`, `b >= 12`: rings without an accepted origin | 0 | 0 |
| classes with `b <= 9`: rings without a right-jump word | 0 | 0 (1, 5, 33, 171, 1, 24, 238, 1,621, 8,331 rings) |

What the proof rests on, apart from the text of Lemma 19, Lemma 18 and the sweep lemma: the program
`lapxdfa3.cpp` (model, subset construction, universality by backward reachability), `avoid.cpp` (avoiding graph
and cycle means), `xperiodic.py`, `ring_enum.py` with `xscan.cpp`, and `jonly.cpp`. The cross-checks listed in
20.4 and 20.5 test the first two against independent code and against real tokens. It is a proof by computation
and has not been checked by anyone else.

### 20.7 What Theorem 20 does not give

The upper bound for the diameter is **not** proved. Theorem 20 is the statement `W <= e` for one family of
elements: lifts without same-type crossings, every right-mover skipping one or two left-movers, every left-mover
skipped, `3 | b`, `b >= a`, even deficit. Missing:

1. lifts without same-type crossings that are not tight: right-movers that skip no left-mover or more than two,
   gaps of three and more, blocks (Lemma 14 removes a block but changes the class);
2. the classes with `b` not divisible by 3 (for `n = 0 mod 6` the central class is fine; for `n = 2, 3, 4 mod 6`
   no central class has `3 | a` or `3 | b`, and words that mix both jump directions are needed);
3. all lifts with same-type crossings, which is where most permutations are;
4. permutations outside the central classes, where only the weaker bound for the nearest admissible offset is
   needed, but nothing is proved.

### 20.8 The other residues of `b`: the right-jump lap does not transfer

The model needs only "need = minus the code modulo 3", so for `b = 1` or `2` modulo 3 one can run it with the
need `(h - b) mod 3` in place of `h` (`lapxdfa3.exe ... BMOD`). It fails:

| `b mod 3` | rings tested (`a = b`) | without an accepted origin | universal seams |
|---|---|---|---|
| 0 | 372,079 (`a = 12`) | 0 | 17,394,209 |
| 1 | 1,444,505 (`a = 13`) | 1,136,246 | 0 |
| 2 | 193,474 (`a = 11`) | 186,555 | 0 |

Reason: for `b = 1 mod 3` the right-movers with `h = 1` have a code divisible by 3 from the start, so they may
not take part in a jump of type (a), and nothing makes a packet. The alternating ring with all `h = 1` has all
codes divisible by 3, no three left-movers together, and no legal right jump at all. Within the budget
(`W <= e + delta`, and here `Psi <= e - a`) there is room for other moves: one or two left-movers have to jump
left over triples of right-movers, so that the rest sees a number of left-movers divisible by 3. That mixed
model is not built. The same mixing is what lifts with same-type crossings need.

### 20.9 Lifts without same-type crossings that are not tight: right jumps alone are not enough

`ring_all.py` enumerates every lift without same-type crossings (any skips `h_i >= 0`, any gaps) up to rotation
and runs the exhaustive right-jump search on each.

| `(a, b)` | lifts | tight, even `Psi`: word found | not tight, even `Psi`: word found | not tight, even `Psi`: none | permutations with an even lift | some lift has a word |
|---|---|---|---|---|---|---|
| (6, 6) | 94,910 | 171 of 171 | 22,399 | 25,382 | 38,892 | 18,066 |

So among the permutations of `S_12` that have a lift without same-type crossings in the class (6, 6), more than
half have no right-jump word under the potential rule in any such lift. The simplest ones have a single needy
right-mover, for instance `h = (2, 0, 0, 0, 0, 0)`: it has nobody to pair with. These are the sparse elements;
their needs have to be carried over a distance by left jumps (a left-mover that jumps over three adjacent
right-movers adds 1 to each of the three needs), or paid for with extra pairings where the budget allows it.
Theorem 20 is a statement about the dense end only. A model that mixes both jump directions is the next thing
to build; nothing in this section says how hard that is.

A first mixed model was tried at ring level (`lapx4.py`: the lap of 20.2 plus the move "a left-mover jumps left
over three adjacent right-movers of the list", plus a budget `2 * (jumps of type (a)) <= sum h_i`; every schedule
replayed on real tokens). Random lifts without same-type crossings with `a = b = 12`, `h_i in {0, 1, 2}`, any gaps,
60 rings per row, deferred pairs switched off:

| share of right-movers with `h = 0` | schedule with right jumps only | with left jumps in the window |
|---|---|---|
| 0 | 60 | 60 |
| 0.30 | 30 | 35 |
| 0.60 | 10 | 13 |
| 0.85 | 4 | 16 |

So left jumps inside a window of three right-movers are not the missing piece for sparse elements: three
right-movers are rarely adjacent there, and needs have to travel far. Two further facts from this test:
the deferred pairs of Lemma 18 are **not** sound outside tight rings (the replay failed in the sweep: the pair
can be more than two left-movers apart in the sorted order), and rings with `h_i in {1, 2}` that are not tight
(left-movers skipped by nobody, larger gaps) were all solved by right jumps alone.

### 20.10 Free tokens, the choice of lift, and long chords (observations for the next model, 2026-11-22)

None of this is a theorem. The upper bound is still not proved.

**Swap sets as rings.** `x = rho_b * product of (p, p+1)`, `n = 2a`, `a = b`: in a swapped pair the left token is
a left-mover and the right token a right-mover that skips exactly it (`h = 1`); every other token is free, and
any half of the free tokens may be taken as left-movers (the other half are right-movers with `h = 0`).
`swap_ring.py` checks the lift against the permutation and runs the lap with a loan (right jumps only, every
schedule replayed), with the typing "pair the needy right-movers consecutively, left-movers inside a pair, the
free right-movers as a block between pairs":

| swaps, `a = b = 12` | store of 2 triples | store of 4 triples, 4 jumps |
|---|---|---|
| 2 | 29 of 40 | 40 of 40 |
| 4, 6, 8 | 40 of 40 each | |
| 10 | 39 of 40 | 39 of 40 |

For the one failure with 10 swaps (`RLRLRFLRLRLRLRFLRLRLRLLL`, `F` = free right-mover) the six possible lifts
behave very differently: four have no right-jump word at all (exhaustive search), one has a word that the lap
does not find, and the lift with the two free right-movers next to each other is accepted from 6 origins. So
for elements with free tokens the choice of lift is part of the strategy, and a single free right-mover between
needy ones is the bad case.

**A reduction for long free runs.** If a lift has three adjacent free left-movers and a run of at least four
adjacent free right-movers, removing three of each gives a ring `z` with `(a-3, b-3)`, and by Lemma 14
`d(y) <= d(z) + a + b - 3`, which is exactly `ab/3 - (a-3)(b-3)/3`. A right-jump word of `z` under the potential
rule is never obstructed: every right-mover has to pass the left block, and no pairing jump can straddle a
bond inside a run of free right-movers, because a free right-mover may not take part in a jump of type (a).
The inflated word is again a right-jump word. So rings with long free runs reduce to rings with short ones, and
the alphabet for an automaton over rings with free tokens can be kept finite.

**Long chords are two local letters.** For `x = rho_b * (i j)` the minimal lifts are parametrised by the number
`lambda` of tokens between `i` and `j` that are typed as left-movers (`chord_lift.py`, `n = 24`, chord (3, 10)):
the token at `i` is a left-mover that also has to pass those `lambda` left-movers (right code `lambda`), and the
token at `j` is a right-mover with right code `b - 1 - lambda` that is passed by the other inside tokens. Seen
from the lap, each endpoint is a local letter: a left-mover that is smaller than every right-mover and has a
small right code, and a right-mover with a large skip. The residue of `lambda` modulo 3 decides which endpoint
carries the need: `lambda = 0` the right one, `lambda = 2` the left one, `lambda = 1` both, twice. So a chord can
hand its need to either end, and needs of neighbouring ends of different chords can be paired in a window.
This is the mechanism behind the wide matching theorems of the repository, and it suggests that matchings with
short gaps can be put on the same automaton as the tight rings, with one more token class (a mobile left-mover)
and order bits between the movers of a window. Not built.

### 20.11 Two follow-up experiments at ring level (2026-11-22, later)

Both are searches on single rings with every schedule replayed on real tokens. Neither is a theorem.

**`b = 1 mod 3` with extra pairings.** A right-mover with code `c` has to take part in `p` jumps of type (a)
with `p = -c mod 3`. The least such `p` gives the potential rule. If up to `(a + delta) / 3` right-movers are
allowed three extra participations (`lapx6.py`), the waste `2 * (number of jumps of type (a))` stays within the
budget `e + delta` for `b = 1 mod 3`, because there every right-mover needs one participation less than it
skips. Random tight rings with `a = b = 13`: a schedule for 17 of 100 without extra pairings and for 97 of 100
with them, waste at most `e - 1` in every case. For `b = 2 mod 3` the same search finds schedules for 28 of 30
rings with `a = b = 14`, but with waste up to `e + 11`, far over the budget `e + 2`: right-movers that skip one
left-mover need two participations there. That residue needs both directions or a lift that is not minimal.

**Swap sets with the lift chosen by the lap.** `lapx5.py` reads the ring as a string of swapped pairs and free
tokens and types every free token when it reads it (left-mover or free right-mover; inside a run of free tokens
the typing is monotone; half of the free tokens become right-movers). The lift is checked against the
permutation `rho_b * product of (p, p+1)`. Random swap sets with `a = b = 12`:

| swaps | rings | schedule found |
|---|---|---|
| 10 | 30 | 30 |
| 8 | 30 | 30 |
| 6 | 30 | 30 |
| 4 | 20 | 20 |
| 2 | 20 | 16 |

The four failures with 2 swaps have the two swaps 10 or 12 left-movers apart, more than the gap the search
allows in front of one right-mover; such runs are the business of the reduction in 20.10. So for swap sets of
every density the lap of Theorem 20 with a free choice of the lift looks sufficient, and a theorem
"all commuting adjacent swaps, `3 | b`" is a realistic next step: an automaton over the two-letter alphabet
(pair, free token) with the typing as part of the nondeterminism, the reduction of 20.10 for long free runs,
and the avoiding-graph argument of 20.5.

### 20.12 The lap on exact codes: every residue of `b`, lifts that are not minimal (2026-11-22, later)

None of this is a theorem yet. The upper bound is still not proved.

**The exact-code lap.** `lapc.py` runs the lap on the exact Lehmer codes of a lift instead of on needs. The list
holds the codes of consecutive tokens; a right jump and a left jump are the code rules of Lemma 1 and Lemma 2, so
every model move is a real move for any lift whatever (same-type crossings, any residue of `b`, lifts that are not
minimal). A token leaves the list when its code is divisible by 3; three codes 0 together can be stored. Moves
that lower the length by 1 are counted, and the waste is the excess length of the lift plus twice that count.
Every schedule is replayed on the lifted targets and finished by the sweep.

| instances | result |
|---|---|
| tight rings, `a = b = 12` | lap found for 12 of 12, with and without left jumps |
| tight rings, `a = b = 13` (`b = 1 mod 3`), left jumps | 15 of 15 within the budget, waste at most `e - 7` |
| tight rings, `a = b = 14` (`b = 2 mod 3`), left jumps | 40 of 40 within the budget, waste at most `e - 4` |
| the same without left jumps | 13 of 15 and 10 of 12 |
| tight rings, `a = b = 19` and `20`, restricted moves (below) | 8 of 8 each, waste at most `e - 7` and `e - 10` |
| alternating matching, `n = 16`, one pair typed LL and one RR | waste 10, `d <= 22 = D(16)` |
| alternating matching, `n = 22`, two pairs each way | waste 10, `d <= 40 <= D(22) = 41` |
| alternating matching, `n = 28`, one pair each way | waste 16, `d <= 66 = D(28)` |

So for `b = 1` and `2` modulo 3 the tight rings are not tight at all: with left jumps the waste is far below `e`.
The mechanism for `b = 2 mod 3`, read off the schedules: a left-mover jumps left over (right-mover, left-mover,
right-mover); this lowers the length by 1, lowers both right-mover codes by 1 (now divisible by 3) and leaves the
jumper with code 1; the next left-mover jumps over (right-mover, that token of code 1, right-mover), which is a
perfect jump and makes all three codes divisible by 3. One wasted move serves four right-movers.

The restricted move set that still works at ring level, and that an automaton can afford: right jumps only by
right-movers, pairing jumps only between two right-movers; left jumps only by tokens of code 0, over
(right-mover, anything, right-mover), the middle token being 0 exactly when the length drops by 1; no small code
above 1; at most three right-movers and ten tokens in the list. Right pairing jumps cannot be left out (0 of 8).

**The automaton.** `lapcdfa.cpp` is the exact subset construction for this model over the tight alphabet.
Right-mover codes are kept as `b - off` with `off` exact, small codes exactly; `b - off` beats every small code,
which needs `b >= 18`. Waste is bounded by a credit counter (`+h` per letter read, `-2` per move of length change
-1), so an accepted word has at most `ab/3` moves in every residue class. Without left jumps and for
`b = 0 mod 3` it has 175,474 states and gives the same picture as section 20.4. With left jumps it does not fit
into the memory of the laptop (more than 400,000 states and 4 million configurations when stopped), so it was
moved to a rented machine with 256 GB.

### 20.13 The exact-code automaton: what it gives and where it stopped (2026-11-22, last entry)

No new theorem here. The upper bound is still not proved.

**Ring level, in exactly the model of the automaton** (`lapc2.py`: restricted moves, credit counter, every schedule
replayed on real tokens and finished by the sweep). Random tight rings, any parity of the deficit:

| class | parameters | rings with a lap |
|---|---|---|
| `a = b = 19`, `b = 1 mod 3` | list 10, credit up to 4, left jumps over (right-mover, x, right-mover) | 60 of 60 and 50 of 50 |
| the same | list 8, offsets up to 8, one stored triple | 50 of 50 on one sample, 38 of 40 on another |
| `a = b = 20`, `b = 2 mod 3` | list 10, credit up to 7, the same left jumps | 58 of 60 |
| the same | left jumps over any three larger tokens | 60 of 60, and 50 of 50 with list 8 |
| `a = b = 18`, `b = 0 mod 3`, credit 3 at the start (odd deficits allowed) | all variants tried | 40 of 40 |
| `(a, b) = (17, 20)` and `(16, 19)` | list 10, credit up to 7 | 30 of 30 each |

Without left jumps the same model finds a lap for 35 of 50 rings with `b = 1 mod 3`; without right pairing jumps
for none. Dropping the rightmost token as soon as possible finds none either, so the order of moves cannot be made
greedy in that way.

**The automaton** (`lapcdfa.cpp`).

* A sound reduction: two configurations with the same tokens and the same store are comparable by credit and by
  the packet information, and a configuration with more trailing zeros still in the list dominates the one that
  has dropped them. Keeping only the maximal ones in every set does not change the accepted language. For right
  jumps only and `b = 0 mod 3` this takes the automaton from 175,474 to 29,695 states, with the same scan of all
  1,008,725 rings with 12 right-movers.
* With left jumps the set of configurations is finite and saturates (about one million for the reduced model),
  but the determinised automaton keeps growing: on a rented machine with 256 GB the three runs were stopped at

  | `b mod 3` | states expanded | states found | configurations |
  |---|---|---|---|
  | 1 | 1,417,215 | 3,918,480 | 967,875 |
  | 2 | 598,015 | 2,215,938 | 1,897,384 |
  | 0, credit 3 at the start | 1,294,335 | 4,174,706 | 1,313,064 |

  with the ratio of found to expanded states still near 3. The domination rules above shrink the sets but do not
  merge states.

So for `b = 1, 2 mod 3` (and for odd deficits with `b = 0 mod 3`) the method works ring by ring, with waste far
below the budget, but the proof by subset construction does not go through as it stands. What is needed is a
universality test that does not determinise: antichains of minimal sets, or a simulation preorder on the
configurations. The reduced models also have to be rechecked, since one of them lost 2 rings of 40.

### 20.14 Safe configurations: an online strategy, a small automaton, and what is still missing (2026-11-22)

No new theorem here. The upper bound is still not proved.

**A scan for counterexamples.** `periodic_scan.py` takes `x = rho_(n/2) * (block pattern repeated)` for every
pattern of `S_6` up to reversal and inverse (230 classes) and searches a monotone word of at most `D(n)` moves
(`mono_lift.exe`, minimal lifts and lifts with one retyped pair). At `n = 18` and `n = 24` every pattern has
one: the largest `W - E` is 3 at `n = 18` and 0 at `n = 24`. So the dense periodic families of period 6 do not
break the conjecture.

**Safe configurations.** Take the exact-code lap as a game: before each letter we may do internal moves, then
the letter is added; the adversary chooses the letters and only has to keep them tight. A configuration is
*safe* if we can go on for ever whatever comes. The safe set is the largest set `X` with: every tight letter has
an answer that lands in `X` again. It is computed by removing states round by round (`lapgame.cpp`,
`lapgame2.cpp`); one round is six backward searches over the internal moves.

Two changes to the model were needed before anything was safe:

* DUMP: three zeros with only right-movers on their left may be given up for good. The right-movers on their
  left hop over them and so does every later right-mover when it enters; in the code calculus this is the
  same as counting codes against `b - 3`. Without it a ring with more left-movers than right-movers overflows
  the list.
* the list must hold 9 tokens (8 is not enough when gaps 1 and 2 are mixed).

In a ring the model can be compressed without loss (`lapn_core.h`): a right-mover of the list is kept as (code
mod 3, rank of its target among the right-movers of the list). A large code is larger than every small one,
and two adjacent right-movers form an inversion exactly when the left one has the larger target, so nothing
else is used by the code rules. The caps on offsets disappear; they had hidden a winning strategy in one case.

| `b mod 3` | model | configurations | safe states |
|---|---|---|---|
| 0 | left jumps over (right-mover, x, right-mover), list 9, store 1, credit up to 5, start credit 3 | 5,193,839 | 366,963 |
| 0 | left jumps of a code 0 over any three | 9,933,416 | 2,573,400 |
| 1 | the same two models | 9,634,549 | 0 |
| 2 | the same two models | 10,542,029 | 0 |

So for `b = 0 mod 3` there is an online strategy that never gets stuck and never exceeds the budget, against
every tight sequence of letters, with no condition on the numbers of left-movers and right-movers.

For `b = 1, 2 mod 3` there is none in these models, also with one or two letters of lookahead
(`lapgame5.cpp`). Part of the reason is a cost that depends on the future. For `b = 1 mod 3` a right-mover
with skip 1 needs nothing and one with skip 2 needs one unit. A lone needy right-mover among others that need
nothing can be repaired on the spot with its two neighbours (two moves of type -1 and one left jump over three
right-movers, cost 4), or the unit can be carried along (about 1.5 per right-mover passed). Which is cheaper
depends on how far the next needy right-mover is. With the two letters `(1;1)`, `(2;1)` only, the game is won
for `b = 1` without lookahead and for `b = 2` with three letters of lookahead; with all six letters it is
still lost with two letters of lookahead. Periodic words are a quick test of a model (`lapgame5` with a list of
words): `((1;1)(2;1))^k` has no run at all for `b = 1` when left jumps must pass (right-mover, x, right-mover),
and `(1;1)^k` has none for `b = 2`; both have runs when a code 0 may jump left over any three larger tokens.

**The automaton on safe subsets** (`lapgame4.cpp`, `b = 0 mod 3`, first model of the table, with offsets).
Follow, letter by letter, the set of safe configurations that some run can be in. This is a subset
construction that throws away every configuration that would lose against some continuation. It ends:

    6,144,604 states, largest subset 143                 (the unrestricted construction passed 4 million
                                                          states on 256 GB without ending, section 20.13)

Start: for a prefix `sigma` of at most 5 letters, all runs from the empty list are followed and the safe
configurations kept. End: for a word `u` of at most 3 letters, `R_u` is the set of configurations from which
`u` can be read so that the lap is complete. `(u | sigma)` is a universal seam if no state reachable from the
start state of `sigma` is bad for `u`.

* 4,011 minimal universal seams with `|sigma| <= 5`, 99,078 with `|sigma| <= 8` (longer prefixes follow the
  automaton). `seam_test4.py`: 300 random rings that contain a seam, cut there, ring-level search with replay on
  real tokens (`lapc3.py`, which has DUMP): 300 of 300 have a replayed lap.
* They do not cover: the words of length 10 without a seam still grow at rate 4.14 (all tight words 4.38).
* All tight rings with 12 right-movers and 12 left-movers (`gscan.exe`, 1,008,725 rings, both parities): 47,978
  have no accepted cut in this automaton; 17,828 of them have no cut with a safe start at all. All 40 that I
  tested have a lap in the full model. So the restriction to safe configurations loses real solutions.
* Runs that start at different cuts of the same word merge (`gsync.exe`): after 40 letters all runs are in the
  same subset, they differ only in the sum of `g` modulo 3. So for a long ring the state before the end does
  not depend on where the lap started.
* What a safe start needs is a surplus of left-movers: of the 2,559 tight words of 5 letters, 595 have a safe
  start, none with total gap below 4 and almost all with total gap 7 or more. A ring whose gaps are all 1 has
  no surplus anywhere, so it has no safe start. This is the same wall as before: the first right-movers have
  nothing on their right to work with. In the model of Theorem 20 the loan solved it (the first right-movers
  are left needy and finished at the end); the exact-code model has no loan yet.

**What this gives and what it does not.** The safe set turns the hopeless subset construction into one that
ends, and the merging of runs makes the end of a long lap a local question. Both should carry over to larger
alphabets, because the work is linear in the number of configurations, not in the number of subsets. Missing
for a theorem even on tight rings: the loan in the exact-code model (start and end are coupled), and a model in
which `b = 1, 2 mod 3` has safe states (larger window or lookahead). Missing for the diameter: everything
outside tight rings, as before.

### 20.15 A small explicit strategy for `b = 0 mod 3`, and endings that every state can finish (2026-11-22, later)

No new theorem on the diameter here. The upper bound is still not proved.

**The strategy.** Inside the safe set one answer per state and letter is enough. `lapstrat.cpp` picks answers
that are already in use when it can, and otherwise the one with the fewest right-movers in the list. From the
state after the two letters `(2;2)(2;2)` (nothing done yet, list `R 0 0 R 0 0`) this closes after

    227 states       (model: compressed exact codes, left jumps over (right-mover, x, right-mover),
                      list 9, store 1, credit up to 5, start credit 3)

and with all 237 minimal prefixes of at most 5 letters that have a safe state as starting points
(`lapstrat2.cpp`) after 268 states, which fall into 166 classes with the same behaviour. So for `b = 0 mod 3`
the middle of a lap can be played by a transducer with 166 states: it reads the letters one by one, answers
each with a fixed list of moves, never gets stuck, and never spends more than `3 + (sum of the skips read)`.

**Independent check of the strategy.** `lapcert3.exe` writes the strategy as a table: 249 states and 1,123
answers, each answer as the list of configurations it passes (file `strat_b0.txt`; the count differs from 227
because the configurations were enumerated with more start points). `strat_replay.py` shares no code with the
C++ model. It re-derives every step of every answer with its own copy of the rules, checks that no answer is
missing, and then plays the table on real tokens: 400 random tight rings with 60 to 160 right-movers, 44,302
letters, 124,343 moves. Every jump is legal on the real lift (it lowers the length by 3 or by 1), every token
that the strategy drops has a real code divisible by 3 at that moment, all tokens outside the list have codes
divisible by 3 at the end, and the waste never exceeds the sum of the skips read so far (the 3 units of start
credit are not even used). The lap is not finished in this test; finishing is the next paragraph.

**Endings.** An ending `u` is good if from EVERY state of the strategy the letters of `u` can be read (now with
any moves of the model, not only the strategy) so that the lap is complete. Such endings exist:

| length of `u` | tight words | good endings |
|---|---|---|
| 1, 2 | 6, 27 | 0, 0 |
| 3 | 123 | 6 |
| 4 | 561 | 85 |
| 5 | 2,559 | 782 |

Examples: `(2;0)(2;0)(1;1)`, `(2;1)(2;0)(1;1)`, `(2;0)(2;2)(1;1)(1;0)`.

**What follows.** If a tight ring with `3 | b` contains a good ending `u` followed by a prefix `sigma` with a
safe state, cut it between them: start with `sigma`, play the strategy, finish with `u`. The waste is at most
`e + 3`, whatever the middle is, for any numbers of right-movers and left-movers (the model needs `b` larger
than the largest number of zeros a right-mover passes while it is in the list, about 15). 73,686 such factors
`u sigma` with no shorter one inside are in `ss_b0.txt`. `seam_test5.py`: 400 random rings that contain one
(13 to 26 right-movers, 15 to 30 left-movers), cut there, searched at ring level and replayed on real tokens
with the final sweep: 400 of 400.

**What it does not give.** The factors do not cover all rings: words of length 9 without one still grow at rate
4.29. Two reasons, both structural. A safe start needs a surplus of left-movers, so flat rings have none
(section 20.14). And the strategy does not forget its past: `strat_image.py` follows the set of states the
strategy can be in after a word, whatever the state before; there are 76,829 such sets and none is a single
state, so the end of a lap cannot be decided from the last letters alone. Completing the argument needs the
loan at the start (as in Theorem 20) or a strategy that synchronises.

**Other residues.** For `b = 1, 2 mod 3` no model tried has a safe state: list 9 with three right-movers and up
to three letters of lookahead (the set of winning states of the lookahead game for `b = 1` shrinks for 25
rounds and is then empty), credit up to 7, store 2, small codes up to 2, four right-movers with list 9 (41 and
42 million configurations, on the rented machine). So there the choice of moves depends on the far future,
and a proof has to keep several candidate runs, as the subset construction does.

### 20.16 Where online play stops, and a plan (2026-11-22, last entry)

No new theorem. The upper bound is still not proved.

**Online play works when every right-mover is needy, and fails in every full alphabet tried that mixes needy and not needy ones.** `lapgame6.cpp` plays the safety game on a larger
ring alphabet. For `b = 0 mod 3`:

| letters | safe states |
|---|---|
| `h` in {1, 2}, `g` in {0, 1, 2}, tight (the alphabet of Theorem 20) | 122,321 |
| the same plus `h = 3` (a right-mover that needs nothing but brings credit 3) | 0 |
| `h` up to 3, `g` up to 3, free left-movers allowed | 0 |

and for `b = 1, 2 mod 3` the tight alphabet already contains right-movers that need nothing (skip 1 for
`b = 1`, skip 2 for `b = 2`) and has no safe state. The reason is the same in all cases. A right-mover that needs
nothing still stands between its neighbours, pair moves act on adjacent right-movers only, and the alternating
sum of the needs is invariant under them. So a needy right-mover between two that need nothing must either be
repaired on the spot (cost 4 with the gadget `R0 R1 L2`: two moves of type -1 and one left jump over three
right-movers) or its unit must be carried to the next needy one (about 1.5 per right-mover passed). Which is
right depends on the letters still to come. Where the budget is tight every right-mover is needy and nothing
has to be chosen; where a choice exists there is slack, but the adversary of the game can drain it.

So the classes with a choice need knowledge of the future. Two ways to give it:

1. lookahead: the next `K` letters are part of the state (`lapgame5.cpp`). With the two letters `(1;1)`,
   `(2;1)` this is won for `b = 1` at `K = 0` and for `b = 2` at `K = 3`. With all six letters `K = 3` is not
   enough for `b = 1`; `K = 4` and a list of 11 tokens fail as well (section 20.17).
2. several candidate runs (the subset construction), cut down by a set that is closed and small. The safe set
   was such a set for `b = 0 mod 3`; for the other classes I do not have one yet.

**Plan, in the order I would do it.**

1. Safe sets with lookahead for `b = 1, 2 mod 3` on the tight alphabet; then the same pipeline as for
   `b = 0`: explicit strategy, good endings, factors, replay on real tokens.
2. The loan at the start in the exact-code model (frozen first right-movers, finished at the end), so that flat
   rings get a start. Without it no cover of all rings is possible, in any residue.
3. The alphabet of all crossing-free lifts: skips 0 and 3, free left-movers, and the typing of free tokens as
   our own move. Needy and not needy right-movers are mixed there in every residue, so step 1 is the model
   case.
4. Tokens with small codes and right-movers that enter with a rank above 0: lifts with same-type crossings of
   bounded size. The exact-code calculus needs no change for them; the alphabet grows.
5. Long free runs by Lemma 14, large shortfalls by reduction to step 4. Not started.

Each step is a finite computation of the kind done here, linear in the number of configurations. None of them
is done except the middle of the lap for `b = 0 mod 3`.

### 20.17 The loan in the exact-code model, and the outcome of the larger games (2026-11-22, evening)

No new theorem. The upper bound is still not proved.

**Flat rings need the loan.** `test_flat.py` (ring level, all runs of the model, no loan): `(1;1)^12`,
`(1;1)^18`, `(2;1)^18` have no lap from any origin, with either kind of left jump. The first right-movers have
nothing on their right to work with, and a ring whose gaps are all 1 never builds up a surplus.

**The loan.** Start phase: the first letters (at most 5) are read with larger limits and without drops; then a
suffix of the list is frozen (the leftover: zeros and right-movers, whose targets are larger than those of the
right-movers that stay). The lap goes on with the rest. When all letters are read, the image of the leftover
stands just left of the list: its right-movers hop over the dumped triples, the list becomes
`leftover + stored zeros + list`, and only jumps follow until every code is divisible by 3.

* Real tokens (`lapc4.py`, `test_loan.py`): `(2;1)^12` is sorted in 46 moves with 9 of type -1 and a leftover of
  6 tokens, `(2;1)^18` in 106 moves with 15 of type -1; every jump and the final sweep are checked on the lift.
  Both are within `e + 3`. The search in Python is only usable when a lap exists.
* Model level (`lapcert2.exe` in ring mode: start phase with leftover, then the fixed strategy of section
  20.15, then completion): of the 47,978 rings with 12 right-movers and 12 left-movers that the automaton on
  safe subsets rejected (section 20.14), 47,974 now have a lap, typically from 7 or 8 of the 12 cuts. The four
  without one are `(1;1)^12` and

      1;0 1;1 1;0 2;1 2;1 1;1 1;1 1;0 2;1 2;2 2;2 1;2
      1;0 1;1 1;1 2;0 2;1 1;1 1;1 1;0 2;1 2;2 2;2 1;2
      1;0 2;1 2;2 2;1 1;2 1;1 1;1 1;1 2;0 2;1 1;1 1;1

  This run is a model computation; only the examples of the previous item were replayed on real tokens.
* `(1;1)^12` and `(1;1)^18` have no lap even with all runs of the model after the start phase
  (`lapcert2f.exe`, both kinds of left jump). This is the ring of Lemma 18: it needs the deferred pairs in the
  final sweep, which the exact-code model does not have (its acceptance asks for every code divisible by 3).

**Larger games for the other residues** (rented machine, `lapgame5`, left jumps of a code 0 over any three):

| `b mod 3` | model | configurations | safe states |
|---|---|---|---|
| 1 | list 9, four right-movers | 41,358,887 | 0 |
| 2 | list 9, four right-movers | 42,283,753 | 0 |
| 1 | list 11, three right-movers | 103,314,036 | 0 (33.8 million after 35 rounds, then it drained) |
| 2 | list 11, three right-movers | 95,023,855 | 0 |
| 2 | two letters `(1;1)`, `(2;1)`, credit up to 8, 12, 15 | up to 13,384,402 | 0 |

So a larger window and a larger credit cap do not help. The loss is regret: a wrong early choice costs a
bounded amount, the adversary repeats it, and no bank of credit covers that. Random long periodic words (33
words of period 14 to 22) all have runs for `b = 1, 2`: the model is fine once the word is known. Lookahead 3 collapsed
after 25 rounds. Lookahead 4 (24.6 billion states): for `b = 2` it was down to 83 million after 29 rounds, for
`b = 1` it slowed down near round 24 (14 million removed) and then drained again (87 million removed in round
28, 3.1 billion left); the machine stops itself when the runs end, the last lines are in `g5_b*_look4.out` on
its disk.

**State of the tight rings after today.** For `3 | b`: the middle of the lap is an explicit strategy (checked on
real tokens), the start is the loan (checked on real tokens for examples, and at model level on the 47,978
hard rings with 12 right-movers), the end is a completion by jumps. What is missing for a second proof of
Theorem 20 by this route, and for the rings with fewer left-movers than right-movers which Theorem 20 does not
cover: the deferred pairs for `(1;1)^a`, a replay of the model runs on real tokens, and the cover argument for
all sizes (the strategy does not synchronise, so the product of the leftover options has to be followed).
For `b = 1, 2 mod 3` nothing is proved; the tools apply only after a way is found to keep several candidate
runs without the subset construction growing out of bounds.

### 20.18 Universal prefixes with a loan, checked on the product of the strategy runs (2026-11-22, night)

No new theorem. The upper bound is still not proved.

`lapcert2f.exe` (prefix mode). For a prefix `sigma` take all its start phases with a leftover (section 20.17);
each gives an option (leftover, safe configuration of the rest). After the prefix every option is continued by
the fixed strategy of section 20.15, so the options together form one deterministic machine: a tuple of
strategy states. `sigma` is a universal prefix if in EVERY tuple that some tight continuation of at least 6
letters can reach (with the sum of the gaps at 0 modulo 3), at least one option can be completed with its
leftover. Options are added one at a time from counterexamples, so few are used.

* The first one: `(1;2)(1;1)(2;1)(1;2)` is universal with 7 options (of 247); 194,223 tuples.
* Among the 1,424 prefixes of 5 letters that do not contain it, 52 are universal (list `up3_b0.txt`, 53 words in
  all), with 4 to 9 options and up to 1.6 million tuples each.
* `test_univ.py`: 40 random rings with 10 to 16 right-movers that start with `(1;2)(1;1)(2;1)(1;2)`: for all 40
  the ring-level search with a loan finds a lap from that cut, and the replay on real tokens sorts the ring
  within `e + 3`.

So for `3 | b` there are factors after which the lap can be started, played and closed whatever the rest of the
ring is, with no condition on the numbers of right-movers and left-movers, and the proof object is small: a
strategy table, a handful of start runs, and a finite set of tuples. The statement is a model computation; the
replay on real tokens covers samples, not the whole certificate.

It is not a cover yet. Universal prefixes are rare (a few percent of the words of 5 letters), because the
condition asks for every continuation. The next step for a cover is the same check for seams (a fixed ending
before the cut), and the deferred pairs for the ring `(1;1)^a`.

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
(86,477,568 rings) 14 rings contain no universal seam and all 14 are accepted; at `(19, 18)` (5,649,304,966 rings,
48 minutes) 16 contain no universal seam and all 16 are accepted.

Checks on real tokens (`lapreal.Real` through `lapx3.replay`). `seam_test3n.py`: 240 random rings with `a = b + 1`
or `b + 2` and 25 to 32 right-movers, cut at a universal seam, a lap searched from exactly that origin and
replayed: 240 sorted in `ab/3` moves. `seam_test_neg.py`: 1,000 random rings with 25 to 41 right-movers, 11,861
cuts at universal seams, every cut accepted by the automaton. `replay_rings.py`: the rings without a seam
(15 at `(13, 12)`, 14 at `(16, 15)`, 76 representatives of the families with `K = 2` up to 59 letters) were
replayed from every origin the automaton accepts: 852 origins, 852 schedules of `ab/3` moves, no failure.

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

### 22.5 A sharper form of the data: one lap with bumps costs one move for each token, plus three

In every case computed the worst remainder of width 4 has exactly `b + 3` moves (laps of left jumps, `a = 1 mod 3`)
or `a + 3` moves (laps of right jumps, `b = 1 mod 3`; every right-mover passes its 3 or 2 nearest left-movers, and
this remainder exists for every tight ring):

| laps | `a` | `b` | rings | largest `d` of the remainder |
|---|---|---|---|---|
| left jumps | 7 | 6, 7, 8 | all (1,180 + 1,170 + 856) | 9, 10, 11 = `b + 3` |
| left jumps | 10 | 9, 10, 11 | 150 random each | 12, 13, 14 = `b + 3` |
| right jumps | 6, 7, 8 | 7 | all (232 + 1,180 + 4,666) | 9, 10, 11 = `a + 3` |

**Conjecture T4' (one lap with bumps).** `d*(y_4) <= b + 3` and, for laps of right jumps, `d*(z_4) <= a + 3`.
In waste: `W <= (e - b) + 9`, the first bump of every left-mover is free. With Lemma 22 this gives
`d(x) <= b (a - 1)/3 + 3` for tight rings with `a = 1 mod 3`, which is within the budget as soon as `b >= 7`.
The weaker statement T4 leaves `(b - 5)/3` spare moves, so a strategy that is wasteful by a constant factor on the
bumps is enough, and the closing of the ring may cost a constant. Tools: `thin_h.py` (laps of right jumps).

### 22.6 Stream games for one lap with bumps: no online strategy at the rate that is needed

`thin4.cpp` plays the remainder `z_4` (laps of right jumps removed, `b = 1 mod 3`; codes 3 and 2) as a game. The
ring is read leftwards; a letter puts its right-mover and its gap left-movers at the left end of a window of real
tokens with target ranks. A move takes one token over the next three and must lower the number of inversions by
3 or by 1. A token at the right end above the right-mover read last is finished and leaves (no later token has to
pass it, by tightness). A letter brings `CR` units of credit, a move costs 3. The value of a configuration is the
least credit from which the player survives for ever (value iteration from below).

| adversary | `CR` | window | configurations | result |
|---|---|---|---|---|
| one periodic word (about 30 words tried, among them `(1;1)`, `(2;1)`, `(2;0)`, `(2;1)(1;1)(1;1)`, `(2;2)(1;2)(2;1)`) | 4 | 11 | up to 67,016 safe | the player survives, start value 0 |
| all tight words | 9 | 10 | 2.4 million | the player survives, start value 0 |
| all tight words | 6 | 10 | 2.4 million | the player survives, start value 0 |
| all tight words | 5 | 10 | 2.4 million | no safe configuration |
| all tight words | 4 | 10, 11 | 2.4 and 13.6 million | no safe configuration |
| block-free words, credit `4 + lambda (1 - g)`, `lambda = 0..4` | 4 | 10 | 2.4 million | no safe configuration |

So for a single word the model finds a schedule with 4/3 moves for each right-mover from the empty credit, and
against an adversary an online strategy exists with 2 moves for each right-mover but not with 5/3. Online play
loses between one third and two thirds of a move for each letter; the bound T4 leaves one third. The window
(up to 11 tokens, about four letters of delay) is not the limit at `CR = 6`.

`thin4r.cpp` reads the ring rightwards (new tokens at the right end, right-movers wait for left-movers that are
not read yet). It has no safe configuration at all, even with 3 moves for each letter: the right-mover at the
left end depends on right-movers that are read later, and the adversary extends that chain for ever. The
configurations it reports as safe are dead ends of the block rule. Reading leftwards is the right direction.

Consequence: T4 needs lookahead of more than the window allows, or a method that is not a game: the subset
construction on the thin model, or seams and potentials as in Theorem 21 on a deterministic family of
strategies. The thin model has 2.4 million configurations at window 10, which is too many for a plain subset
construction; the next attempt should compress the window (finished parts, symmetry of the two kinds of pending
pairs) before trying it.

Lookahead does not rescue the game either. With the next 1, 2 or 3 letters committed by the adversary in advance
(`thin4 4 12 10 4 0 - 0 1 LOOK`, values kept for every pair of a configuration and a queue; block rule applied when
a letter is committed) no opening from the start has a finite value at `CR = 4`. The states that the program still
reports as safe at lookahead 2 and 3 are pairs that cannot occur (the queue contradicts the block rule for the
letters already in the window). Every single periodic word is handled, so what the adversary exploits is a choice
that depends on the far future (which needy right-mover pairs with which, through runs of free ones). That is a
regular property of the rest of the word, not a bounded one: the next model should give the player the state of a
small automaton that reads the word backwards (for instance the distance to the next needy letter modulo 2 or 3),
or use a subset construction with domination on this thin model.

Two more controls, same model, window 10, `CR = 4`: a credit cap of 30 or 60 instead of 12 changes nothing, so the
loss is a rate, not a reserve; and seven advice schemes (`ADV` argument: the number of free letters before the next
needy one, capped at 3, modulo 2, modulo 3, each also with the sum of the gaps modulo 3, and the skips of the next
two letters) leave the start unsafe for every advice value. All 26 periodic words tried survive at window 10.

**State at the end of this session.** Proved: Theorem 21 and Lemma 22. Supported by exhaustive data on small sizes
and samples: T4 and T4'. Not found: any proof of T4. The upper bound for the diameter is not proved.

A line of play printed by `thin4` (verbose 2) at window 10 ends with the window overflowing after the player has
waited through four letters, two of them with gap 2. So the window may still be the binding constraint at the rate
4/3, although it is not at the rate 2. Window 11 has 13.6 million configurations and also fails; window 12 exceeds
60 million in the present program (strings as keys, stored edges). A compact version (two machine words for a
configuration, successors recomputed in every sweep) would reach windows 12 and 13 on this machine and should be
tried before the game is given up for an offline method.

That was tried (`thin5.cpp`, checked against `thin4.cpp` at window 10: the same 1,520,603 configurations and the
same values). Block-free words, `CR = 4`: window 11 (7,794,346 configurations) and window 12 (39,916,336
configurations, collapse after 12 sweeps) have no safe configuration either. The window is not the reason. The
online game at 4/3 moves for each letter is lost; T4 needs an offline argument.

### 22.7 The offline form of the stream game: antichains of credit functions (2026-11-22, later)

The diameter bound is still **not** proved. This subsection replaces the online game of 22.6 by the offline
question and records what it gives so far.

**Offline question.** The player knows the whole word. After a prefix `u` the state is the function
`F_u(configuration) = largest credit the player can hold there`. A letter acts on `F` deterministically. `F` is
stored by its generators (stopping configurations whose value does not follow from another one by moves and forced
drops). A new function `G` is not explored when a kept function `F` lies below it, since every word that can be
read from `F` can be read from `G`. If the search ends and no function is empty, every word can be read. The kept
functions are then a certificate that can be checked on its own. Tools: `thin6.cpp` (plain subset construction,
does not close), `thin7.cpp` (antichain, on the table of `thin4.cpp`), `thin9.cpp` (antichain on a compact table,
alphabet mask `THIN9_ALPHA`, start state `THIN9_SK`, `THIN9_HP`; it reproduces `thin7` exactly at window 10).

**Lookahead in the online game was an artefact.** `patch_thin4_reach.py`: the pairs (configuration, queue) that
were reported as safe with lookahead 2 and 3 cannot occur in a play from the start (0 of 3,861,939 and 0 of
16,872,643 at window 9). So the online game is lost at 4/3 for every lookahead that was tried.

**Results of the antichain search at 4 units for each letter, 3 for each move.**

| alphabet | window | credit cap | functions kept | largest depth | result |
|---|---|---|---|---|---|
| all six letters | 10 | 12 | 36,194 | 29 | a word of 10 letters cannot be read |
| all six letters | 11 | 12 | 102,958 | 34 | a word of 11 letters cannot be read |
| all six letters | 10 | 30 | 617,196 | 56 | a word of 37 letters cannot be read |
| without `(2;2)` | 9 | 12 | 9,147 | 24 | a word of 6 letters cannot be read |
| without `(2;2)` | 10 | 12 | 64,863 | 32 | a word of 11 letters cannot be read |
| without `(2;2)` | 11 | 12 | 374,419 | 39 | a word of 16 letters cannot be read |

Every one of these words can be read when it is tested alone with one more unit of window or with the larger cap
(`thin4.exe` in word mode): the 11-letter word needs window 12, the 37-letter word needs window 11, the 16-letter
word needs window 12 or cap 30. So the search closes (the antichain is finite), and what fails is the size of the
window and the cap, not the rate. The run with all six letters at window 12 (39,916,336 configurations) had
462,880 kept functions at depth 16 and no empty function when this was written.

**The sharper form T4' of 22.5 is false.** The ring `((1;1)(1;1)(2;1))^4 (1;1)` with `a = b = 13` has
`d(z_4) = 17 = a + 4` (exact, `thin_h_word.py`). The same family with `a = 10` and `a = 7` has `d(z_4) = 13` and
`9`. The budget of T4 is 10, 14 and 18, so T4 holds on this family with one move to spare. The full rings have `d = 16, 31, 54` for `a = 7, 10, 13` (`W = 8, 6, 10`; budgets 17, 34, 57).

**Rates of periodic words in the stream model** (`thin4.exe` in word mode with the move cost as a parameter,
`THIN4_MC`; window 12 to 14):

| word (reading order) | codes | rate |
|---|---|---|
| `(1;1)` | 3 | 1 |
| `(2;1)`, `(2;2)`, `(2;0)` | 2 | 1 |
| `(1;1)(2;1)(2;1)` | 3 2 2 | 1 |
| `(1;1)(2;1)(2;1)(2;1)` | 3 2 2 2 | above 1, at most 13/12 |
| `(1;1)(2;1)` | 3 2 | above 10/9, at most 7/6 |
| `(1;1)(1;1)(1;1)(2;1)` | 3 3 3 2 | above 7/6, at most 4/3 |
| `(1;1)(1;1)(2;1)` | 3 3 2 | exactly 4/3 (no strategy at 13/10, windows 12 to 14) |

So T4 has no slack in the rate: a right-mover of code 2 that stands alone between right-movers of code 3 costs
one extra move, and with two right-movers of code 3 between them this uses the whole budget. The play that the
model finds for `3 3 2` is: one perfect right jump, and for the pair (code 3, code 2) written `A a B b c`
(`A`, `B` right-movers, the rest left-movers) the three left jumps `b` over `(A, a, B)`, `c` over `(A, a, B)`,
`a` over `(b, c, A)`. Neither `A` nor `B` jumps.

**The letter `(2;2)` cuts a ring.** Let `rho` be a right-mover with letter `(2;2)`, `a b` its two left-movers
and `sigma` the right-mover on its right. Tightness forces `sigma` to have `h = 2`. Let `rho` jump over
`(a, b, sigma)` first. No token has to cross between `b` and `sigma` any more: the right-mover on the left of
`rho` passes at most its own left-movers and `a`, `b`. So the ring has become a line. At the other end of the line
`sigma` has to pass `rho` and its two nearest left-movers, which is one perfect jump. Hence a ring with `j`
letters `(2;2)` splits into `j` independent lines, each from the state "two finished left-movers" to a last letter
with `h = 2` that is read as a letter of code 3 with one more left-mover. If each line with `m` letters costs `M`
moves with `3M <= 4m + 1`, the ring costs at most `4a/3` moves. So for T4 the alphabet can be reduced to five
letters, at the price of these boundary conditions. Rings without `(2;2)` need a seam of another kind. Two
neighbouring right-movers of code 2 with at least two left-movers between and behind them give a cut in the same
way, when the right-mover on their left does not reach beyond the first one.

**What is still missing for T4.** A window and cap at which the antichain search ends without an empty function;
the flag for a usable moment (left-movers in cyclic order and a right-mover with three left-movers on its right);
the boundary conditions of the lines; a seam for rings without a cut. T4 itself covers only tight rings with
`b = 1 mod 3` (mirror: `a = 1 mod 3`). The upper bound for the diameter is not proved.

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

### 22.9 Correction: `tight2.exe` is exact only when 3 divides `n` (2026-11-22, later)

`tight2.exe` prunes with the class-flow bound `PhiStar`. That bound uses the classes of the positions modulo 3 and
is a lower bound only when `3 | n`; the source says so in its first line. For other `n` the search can cut off a
shortest word, so a distance reported by `tight2.exe` is then only an **upper bound** (the word it prints is always
a real word). Seen on two cases: three rotations of one permutation of 11 tokens gave 10, 10 and 8; the tight ring
`11,11,10,21,21,12,11` with `n = 14` was reported with `d = 16`, and has `d = 14`.

`tight3.exe` (`tight3.cpp`, wrapper `exact3.py`) is the same search with the class-flow bound switched off when
`n` is not divisible by 3; only `f(L)` and the parity are used there, which are valid for every `n`.

What this changes in these notes:

* Every statement of the form "within the budget", "`W` at most ..." that came from `tight2.exe` stays true.
* Every statement that needs the reported value to be the exact distance, for `n` not divisible by 3, has to be
  checked again with `tight3.exe`. Checked again and unchanged: the flat rings with `a = 4, 5, 7, 8, 10`
  (`W = 6, 4, 6, 4, 6`), the ring `((1;1)(1;1)(2;1))^k (1;1)` with `a = 7, 10` (`d = 16, 31`), and the thin
  remainders `z_4` of the rings with `a = 7` and `a = 10` in 22.5 and 22.7 (`9, 9, 13, 12, 13`).
  Not yet checked again: the values for 26 tokens (`d(z_4) = 17` and `d = 54` at `a = 13`), the value
  `d(y_5) = 20` for the flat ring with 22 tokens, and the complete tables for `(7,7)`, `(7,8)`, `(8,7)`.
* The token deletion test of `deletion_test.py` (delete three neighbouring right-movers from a ring and compare
  `d(x)` with `d(y) + b`) fails for the flat ring with `a = 7`: the smaller ring is perfect (`d = 8`) and
  `d(x) = 16 = 8 + 7 + 1`. For 12 random tight rings of type (7,7) some triple satisfies it in every ring. So
  removing three tokens at the exact price of the budget is not a general rule.

### 22.10 State when the session stopped (2026-11-22, usage limit)

The diameter bound is **not** proved.

* `thin11.cpp` = `thin10.cpp` plus a flag for a usable moment and closing tests for the hop seam at a letter
  `(2;2)` (start: two left-movers, last need 2, credit 5). With `THIN11_CLOSE=0` it reproduces `thin10`.
  First runs at windows 9 and 10, cap 30: closing tests fail often (17,902 of 37,104 and 52,775 of 254,045 even
  without the flag; first failure: word `(2;0)` then `sigma = (2;1)`), and a word cannot be read. Not analysed:
  the failures may come from the small window, from the start credit 5, or from an error in the closing model.
* Confirmed with `tight3.exe`: `d(z_4) = 17 = a + 4` for the ring with 13 right-movers, so T4' is false.
  All 1,180 tight rings of type (7,7) recomputed: `W` = 0, 2, 4, 6, 8, 10 for 18, 116, 374, 380, 271, 21 rings.
* Running on the rented machine `w4dfa` when the session stopped (`/home/and-l/t10/*.out`): `thin10` at
  (alphabet, window, cap) = (6, 12, 18), (5, 12, 18), (6, 13, 12), (5, 13, 12), (6, 11, 30), (6, 12, 30).
  With cap 30 the functions are much smaller (about 100 to 180 generators against 700 to 2,000). A watchdog
  (`vm_watchdog.sh`) shuts the machine down when no run is left. Results were not read.
* Local rechecks with `tight3.exe` were still running: `r13_full_t3.out`, `flat11_z5_t3.out`, `flat11_z2_t3.out`.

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

### 23.5 The line of the flat context as a letter model, and three ways to bound it (2026-11-23)

Still no proof of the diameter bound.

**The line, letter by letter** (`line_model.py`, checked against the remainder of Lemma 23 on 90 random rings of
types (13,13), (12,16), (15,13) that contain `(1;1)^6`). Let the letters `R_(q-1), ..., R_(q+4)` in position order
be `(1;1)`, `rho* = R_q`, `lambda*` = the left-mover after `R_(q+1)`. The remainder of width 4 is the line

    block of three left-typed tokens | R_(q-1) as (1;0) | the letters R_(q-2), ..., R_(q+5), R_(q+4) as they are |
    late(1;1) | std(0;1) | lam(0;0) | std(1;0)

read from the right, where `std(h;g)` is a right-mover that passes its `4 - h` nearest left-typed tokens with `g`
own left-movers, `late` means that its own left-mover ends on the right of the lowest left-mover present, and
`lam` means that the right-mover ends on the right of the right-mover read before it. It has `a` letters and the
budget is `floor((4a + 4)/3)` moves. Tests on rings: with `rho*` in a stretch `(1;1)^4` or `(1;1)^6` the line was
within the budget for 80 of 80 and 40 of 40 random rings (`retyped_flatctx.py`); over all places of `rho*` and
`lambda*` about 2 percent of the choices are one move over (`retyped_stats.py`).

**(a) Stream search with a bounded window** (`thin12.cpp`, `thin13.cpp`: antichain as in 22.7, closing letters read
at the end, closing test on the generators by a best-first search). A fault was found and fixed: 16 tokens do not
fit into the packed key, so the window during the closing letters is at most 15. The closing tests fail for many
words at windows 9 to 11, and each failure that was checked is an effect of the window: `linewin.cpp` gives the
least number of moves of one line as a function of the window (word `(2;1)(1;2)(1;1)(1;1)`: 14, 12, 12 moves at
windows 9, 10, 11, budget 13; a line with 13 letters: 19, 19, 17 at windows 10, 11, 12, budget 18). The plain
stream search (no closing) fails at (window, cap) = (11, 30) after 46 letters and at (12, 30) after 59 letters;
both words can be read at the next window. The run at (13, 30) had 6.67 million kept functions at depth 50, credit
never below the start value, and was still running.

**(b) Segments between clean points** (`segcost.cpp`, `segauto.cpp`): exact cost of a word read from a sorted
state to a sorted state, and the energy automaton over these segments. With segments of at most 4, 5, 6 letters
some word cannot be read and about 10 percent of the closing tests fail. Reason: clean points are too expensive.
The word `(2;1)(1;2)(1;1)(1;0)(1;1)(1;0)` costs 9 moves once (budget 8) and 14 moves twice (budget 16). Inside
the word almost every move is perfect, and entering and leaving cost about three moves.

**(c) Cut at `(2;2)`** also works inside a line: the right-mover of `(2;2)` hops over its right neighbour first,
and the two parts are independent. But the part on the right then ends with a letter of need 2 at a wall, which
is not always sortable, so this does not reduce the alphabet to five letters without further conditions.

None of the three gives a proof yet. What is solid: Lemma 23, the letter model of the line, and the fact that the
line bound has no room on the family `((1;1)(1;1)(2;1))^k (1;1)`.

### 23.6 Checks and further data (2026-11-23, later)

Still no proof of the diameter bound.

* **Lemma 23 on real tokens** (`lemma23_replay.py`): random tight rings of types (7,7), (8,8), (7,10), a random
  retyped pair with a block, a random number `p` of laps: the word "p laps, then a shortest word of the remainder
  moved by `3p`" sorts the ring with exactly `p a + d(y)` moves in 100 of 100 cases.
* **A flat stretch is not always a good place with one fixed rule.** The ring
  `11,21,12,11,21,21,11,20,11,11,11,11,11` (reading order, `a = b = 13`) has six letters `(1;1)` in a row, and with
  `rho*` the second of them and `lambda*` after the third the line costs 19 against the budget 18 (exact, also at
  windows 11 to 14 in `linewin.exe`). With `lambda*` one left-mover further the line is within the budget, and so
  are 11 of the 13 places of `rho*`. The segment automaton found this word.
* **Second closing sequence.** For `lambda*` after `R_(q+2)` the closing letters are `late(0;1)`, `lam(0;0)`,
  `std(1;0)`, `std(1;1)` (checked against the remainder on 60 rings by `line_model.py ... 2`). `thin14.cpp` tests at
  every node whether the first or the second sequence can be finished. At (window, cap) = (12, 30) after 2,969
  closing tests: the second sequence was needed once, none failed. The run was still going.
* **Thicker remainders have room.** Exact cost of the line of width 7 for the words `((1;1)(1;1)(2;1))^k`,
  `k = 1, 2, 3, 4`: 7, 14, 19, 26 moves, waste 4, 8, 6, 10, against 4, 8, 12, 16 at width 4 and a budget of `7k`.
  For the ring of this family with `a = 10` the retyped route with one lap less (width 7) has margin 1 or 3 at every
  place of `rho*`, against 1 (and once -1) at width 4. But a remainder of width 7 is no longer a line: right-typed
  tokens pass six left-typed tokens, more than the block has.

## 24. Clean states and exact gadgets: a search that closes on a sub-alphabet (2026-11-23)

Still no proof of the diameter bound. This section records a new search method for the thin line, the reason why
the window searches of section 22.7 fail, and a general model of the line of section 23.

### 24.1 Why bounded token windows fail

`wordwin.cpp` plays ONE word in the stream model for a given window. The 60-letter word on which the search with
window 12 and cap 30 became empty costs 83 moves at window 12 and 63 moves at window 13 (budget 80). Its first
three letters `(2;0)(1;2)(1;1)` cannot be finished alone. At window 12 the only way on is to finish them together
with the fourth letter; this puts all later pairs of the period `(2;1)(2;2)(1;2)(2;1)(2;2)(2;1)(2;2)(1;2)(1;1)` in
the wrong phase, at 13 moves for 9 letters instead of 9, and no unit that restores the phase fits in 12 tokens. So
the failures are a matter of representation: in stretches with two left-movers per gap a few rows already fill the
window. With rows as the measure the opposite happens in stretches with several right-movers per gap.

### 24.2 Facts about exact costs of the thin line (clean start, three finished left-movers)

Digits are `3 (h - 1) + g`. Costs by exact search (`segcost.cpp`, `rate_scan.py`).

| Period | Moves for 2, 3, 4 periods | Rate |
|---|---|---|
| `114`, `042`, `132` | 8, 12, 16 | 4/3, exactly on the budget |
| `142` | 8, 14, 16 | 4/3, with 2 moves more at three periods |
| `13`, `14`, `23`, `24` | 12 letters cost 14 | 7/6 |
| all other periods of length at most 3 | | at most 1 |

The six-letter word `421010` costs 9 alone (budget 8), 5 when it stands on the left of `(114)^k`, 9 when it stands
on the right of it. Costs depend on the context by several moves, so no statement about single segments with
clean ends can be sharp.

Optimal solutions often have no clean intermediate state for 7 to 9 moves (`cleanpath.cpp`,
`cleanpath_batch.py`): among 200 random words of length 8 the longest stretch needed was 9 moves.

### 24.3 The search over clean states (`profauto.cpp` to `profauto4.cpp`)

A state is CLEAN when no two tokens of the same type are out of order and no right-mover is beyond its place.
Then the arrangement is determined by the letters of the rows that are not complete (the zone) and by the progress
of each of them. A GADGET is a sequence of at most `GMAX` monotone moves from one clean arrangement to another with
only unclean arrangements in between; gadgets are found by exact breadth-first search inside the zone. The search
of 22.7 is then run over functions `clean state -> largest credit`, with a zone limited by tokens and rows.
A kept function stops a new one when the new one has the same newest letters as far as the kept one uses them and
is at least as good on every state of the kept one. Complete rows on the right are dropped.

The method is sound for upper bounds: every transition is a sequence of real moves.

Checks: on random words of length 4 to 6 the single-word mode equals the exact least number of moves (150 of 150
each), at length 8 in 148 of 150 cases, with zones of 6 rows and gadgets of at most 10 moves.

Results with 4 units for a letter and 3 for a move, cap 30:

| Alphabet | Start credit | Zone | Result |
|---|---|---|---|
| `(1;1)`, `(2;1)` | 30 | 6 rows | closed, 28,273 functions |
| `(1;1)`, `(2;1)` | 4 | 14 or 16 tokens | **closed, 6 functions, depth 5** |
| `(1;0)`, `(1;1)`, `(2;0)`, `(2;1)` | 4 | 14 tokens | a word of 81 letters cannot be read; it costs 106 moves with 14 tokens and 96 with 16 or more (budget 108) |
| all six letters | 4 | 6 rows | a word of 23 letters cannot be read; it costs 29 moves with 6 rows and 25 with 7 |

So for the alphabet of the rings with pattern `RLRL...` (one left-mover in every gap, any needs) every word can be
read from a clean start with credit 4, and the reachable functions form a set of 6. This is the first closed search
in this part of the work. For the full alphabet the zone has to hold about 20 tokens and 10 to 12 rows; these runs
are on the cloud machine.

This is a statement about reading, not yet about rings: a ring needs the start at the block and the closing
letters of its seam, see 24.4.

### 24.4 General model of the line of the retyped route (checked, with a short derivation)

Ring with `b = 1 mod 3`, retyped pair `rho*` (right-mover, now left-typed) and `lambda*` (any of the next five
left-movers on the right of `rho*`, now right-typed), `p = (b - 4)/3` laps, cut after the first three left-typed
tokens that follow a right-typed token. Then, by positions:

* every right-mover moves `4 - h_i` places to the right;
* `lambda*` moves `4 + h'` places to the right, where `h'` is the number of right-movers that skip `lambda*` in
  the ring;
* the left-typed tokens keep their order, except the token in the fourth left-typed place after `rho*`: it ends
  before the `h_rho` left-typed tokens in front of it.

Derivation: Lemma 23 gives `y(q) = x(q) - 3p` on right-typed places, and `3p = b - 4`; a left-mover of the ring
moves `-(a - h')`, which is `4 + h'` modulo `n` after the shift. On left-typed places `y(l_m) = x(l_(m+3p)) - 3p`,
so the token in place `l_m` plays the role of `l_(m-4)`; in the ring the left-typed tokens keep their cyclic
order, except `rho*`, which ends before the `h_rho` left-movers that it skips.

Check (`ring_line.py`): 2,983 lines from 200 random rings of the types (7,7), (8,7), (9,10), (10,10), (6,7), all
places of `rho*`, offsets 0 to 4 of `lambda*`: the model equals the remainder in every case.

Consequences: all special tokens stand at the left end of the line (the closing part: `lambda*`, the right-movers
that skip it, and the fourth left-typed place after `rho*`); the rest are ordinary rows; the line starts at the
block with a right-mover that has no left-mover of its own.

### 24.5 Two things that do not work

* Laps in the neighbouring aligned typing (`aligned_neighbour.py`): type `(m + 1, m - 1)` with one right-mover and
  two left-movers retyped, `(m - 4)/3` laps, remainder to be sorted in `m + 1` moves. The totals are 2 or 4 above
  the needed `(m^2 - 1)/3` for all 70 typings of two rings with `m = 7` and all 60 tried for one with `m = 10`.
* For the diameter the odd sum of needs is the class that matters when `X = 1 mod 3` (Lemma 12), with the bound
  `W <= Psi - 1`. The ring `((1;1)(1;1)(2;1))^2 (1;1)` with `a = 7` has `d = 16 = (49 - 1)/3`: no room at all.

### 24.6 Theorem 24: rings with one left-mover in every gap, `a = 1 mod 3` (2026-11-23)

**Theorem 24 (computer-assisted).** Let a lift without same-type crossings have the pattern `RLRL...` (so
`a = b`), let every right-mover skip one or two left-movers, and let `a = 1 mod 3`. Then
`d <= floor((a^2 + 4)/3)`.

This is the type bound for these rings; for `n = 2a` it is `D(n)`. The family has `2^a` members and contains the
flat ring and the rings `((1;1)(1;1)(2;1))^k (1;1)`, which have the least room of all rings computed so far. It is
the first family with neither `a` nor `b` divisible by 3 for which the bound is proved for all sizes.

*Proof.* Names: right-movers `R_i` with needs `h_i`, the left-mover `l_i` stands after `R_i`.

1. Choose a place `q` and retype `rho* = R_q` (left-typed) and `lambda* = l_(q+1)` or `l_(q+2)` (right-typed). The
   pattern then has `R_(q-1)` followed by the three left-typed tokens `l_(q-1), rho*, l_q`. Lemma 23 with
   `p = (a - 4)/3` gives `d(x) <= a (a - 4)/3 + d(y)`.
2. `y` is a line with the model of 24.4. Reading leftwards from the block it consists of the ordinary rows
   `R_(q-1), R_(q-2), ..., R_(q+5)` (`a - 5` of them, every one with its left-mover) and the closing part: `R_(q+4)`,
   `R_(q+3)`, `R_(q+2)`, `R_(q+1)`, `lambda*` and their left-movers. `seam_lib.py` builds this line; `seam_check.py`
   compares it with the remainder: 1,800 lines (`a = 7, 10, 13`, all `q`, both offsets), all equal.
3. Reading (`profauto5.exe`, letters `(1;1)` and `(2;1)`, 4 units for a letter, 3 for a move, start 4, cap 30,
   zone of at most 16 tokens, gadgets of at most 10 moves, functions tagged by the number of letters modulo 3,
   compared only with kept functions that carry at least five letters): the search closes with 927 functions and
   no word makes a function empty. So after the ordinary rows the player is at least as well off as in one of the
   128 kept functions with tag 2 and at least five letters (contexts of 5 or 7 letters); tag 2 means
   `a - 5 = 2 mod 3`.
4. Closing (`seamtest.exe`): for each of the 64 closing parts (needs of `R_(q+1..q+4)`, offset 1 or 2, need of
   `rho*`) and each of the 128 functions, an exact search looks for a clean state of the function from which the
   line "closing part, rows of the function, three more left-movers" is sorted with `3 M <= credit + 20`
   (20 = five right-typed tokens). For 46 closing parts all 128 functions pass. The windows
   `(h_q; h_(q+1..q+4))` without such a closing part for either offset are `1;1121`, `2;1111`, `2;1122`, `2;2121`.
5. No cyclic word of needs has only these four windows: a window `1;1121` at `q` forces `h_(q+1) = 1`, and the
   window at `q + 1` would then need `h_(q+3) = 1`, but `h_(q+3) = 2`; so all needs would be 2, and `2;2222` is not
   among the four. Hence every ring of the family has a place `q` whose closing part passes for every function.
6. Count: start credit 4, plus 4 for each of the `a` right-typed tokens of the line, minus 3 for each move, is
   never negative; so the line takes at most `floor((4a + 4)/3)` moves, and
   `a (a - 4)/3 + floor((4a + 4)/3) = floor((a^2 + 4)/3)`.

The moves found for the test line are moves of the real line: the three extra left-movers stand for the next
tokens on the right, of which the first two are left-movers that the last rows still pass and the third only has
to be larger than everything in the window. This needs one complete row beyond the letters of the function, which
holds for `a >= 13`.

Small cases: `a = 10` by `alt_ring_check.py` (for all 108 necklaces of needs some seam has an exactly solved line
within the budget), `a = 7` by the exact distances of all tight rings of type (7,7) (22.9), `a = 4` by the exact
diameter for `n = 8`. QED

Independent checks on real rings:

* `alt_ring_check.py`: for all 632 necklaces with `a = 13` some seam has a line within the budget (exact line
  search on the true remainder).
* `alt_ring_verify.py`: 40 random rings with `a = 13`, all 756 lines that the table predicts to be within the
  budget: 751 confirmed by exact search, 5 not decided within 30 seconds, none over the budget.

What is computer-assisted: steps 3 and 4 (searches whose transitions are sequences of real moves) and the equality
of the model line with the remainder in step 2 (checked on samples; the derivation is in 24.4).

Not covered: `a = 2 mod 3` in this family (needs the line of width 5), other patterns. With the letters `(1;0)` or
`(2;2)` added the reading search still closes (7 and 11 functions without tags). With `(1;2)` or `(2;0)` it does
not close for zones up to 20 tokens: there a defect is created that travels along flat rows, and two such defects
cancel over any distance (`(2;1)(1;2)(1;1)^k` twice costs `2k + 6` moves, once `k + 5`).

End-to-end replay on real tokens (`thm24_replay.py`): random rings of the family, a place and offset that the
table calls universal, `(a - 4)/3` laps of right jumps on the ring itself, then the moves of an exactly solved line
(cut `3p` places further, where the tokens stand after the laps). For `a = 13`: 30 of 30 rings are sorted within
57 moves. For `a = 16`: 10 of 12 within 86 moves, the other two lines were not solved within the time limit.

### 24.7 How to repeat the computations of Theorem 24

All files are in this folder. `g++ -O2 -fopenmp` builds the programs.

    # reading: 927 kept functions, written to thm24_functions.txt
    PROF_DUMP=thm24_functions.txt PROF_TAGS=1 PROF_MINDEP=5 PROF_ALPHA=18 PROF_CONN=0 ./profauto5 16 10 4 30 4 400000 0
    # closing: 64 closing parts against the 128 functions with tag 2, written to thm24_closing_table.txt
    ./seamtest thm24_functions.txt thm24_closing_table.txt 200 3000000
    # the line of seam_lib.py against the remainder of Lemma 23
    python seam_check.py 13 30 13
    # small cases and checks on real rings
    python alt_ring_check.py 10
    python alt_ring_check.py 13
    python alt_ring_verify.py 13 thm24_closing_table.txt 40 1 30 4
    python thm24_replay.py 13 thm24_closing_table.txt 30 7 60

Lines of the closing table: needs of `R_(q+1..q+4)`, offset, need of `rho*`, letters of the function (digit 1 is
the letter `(1;1)`, digit 4 is `(2;1)`, newest first), result (credit left when the line is sorted, or -1).

Derivation of the model of 24.4 from Lemma 23, in full. With `3p = b - 4`: a right-mover at `q` has
`y(q) = q + (b - h_q) - 3p = q + 4 - h_q`. `lambda*` at `l` has `y(l) = l - (a - h') - 3p = l + 4 + h' - n`.
For the left-typed places `l_1 < ... < l_b` (cyclic), `y(l_m) = x(l_(m-4)) + 4 - b`, so the token in place `l_m`
ends where the token of place `l_(m-4)` ends in the ring, moved by a fixed amount. In the ring the left-movers
keep their cyclic order, and `rho*`, which passes all left-movers but the `h_rho` on its left, ends just before
those `h_rho`. So the left-typed tokens of `y` keep their order, except that the token in the fourth left-typed
place after `rho*` ends before the `h_rho` left-typed tokens in front of it. The right-typed targets are given,
and the left-typed tokens fill the other places in this order.

### 24.8 The same proof with the general tools, and more checks (2026-11-23)

`seamtest3c.cpp` does step 4 for any alphabet: it lists the seams (number `g` of left-movers before `rho*`, letter
of `rho*`, letters of `R_(q+1..q+K)`, offset 0 to 3), builds the closing part as `seam_lib2.py` does (checked
against the remainder by `seam_check2.py`: 3,397 of 3,397 lines on which the model is defined), ends the test line
with the left-movers that the last row still needs and nothing else, and tests every kept function with at least
one letter. `cover_check.py` then looks for a cyclic tight word without a universal seam.

For the letters `(1;1)`, `(2;1)`: 128 seams, 926 functions, 87 universal seams, no cyclic word without one
(`thm24_seam_table_general.txt`). Because functions of short words are tested as well and no extra token is used,
this version of the proof covers every `a >= 7` with `a = 1 mod 3` directly.

Replay on real tokens for `a = 13`: 298 of 300 random rings sorted within 57 moves, 2 lines not solved in time.

Symmetry. `d` is the same for a ring, its mirror image, its inverse and the mirror image of its inverse. The
inverse of a ring of Theorem 24 is a ring whose word uses the letters `(1;1)`, `(2;1)`, `(1;2)`, `(2;0)`
(`inverse_word.py`), so the theorem also covers those rings. Among random tight rings of type (13,13), however,
only about 1 in 100 has an image whose word avoids `(1;2)` and `(2;0)` (`sym_cover.py`): the generic tight ring
needs these two letters.

## 25. Theorem 25: four of the six letters (2026-11-23)

**Theorem 25 (computer-assisted).** Let a lift without same-type crossings have a word over the letters `(1;0)`,
`(1;1)`, `(2;1)`, `(2;2)` (tight, no three right-movers with equal needs in one gap), with `b = 1 mod 3`. If the
word contains one of the 1,168 universal seams of `thm25_seam_table.txt`, then `d <= floor((ab + 4)/3)`. Every
such ring with `a = b >= 8` contains one.

So for `n = 2 mod 6` the bound `D(n)` holds for all tight rings of the central type whose word avoids the letters
`(1;2)` and `(2;0)`. Theorem 24 is the case of the letters `(1;1)`, `(2;1)`.

*Proof.* As for Theorem 24, with the general tools.

1. Reading (`profauto6.exe`, alphabet mask 51, tags, at least five letters kept, start credit 4, cap 30, zone of
   16 tokens, gadgets of at most 10 moves): closed, 29,448 kept functions, no empty function.
2. Seams (`seamtest3c.exe`, at most 6 rows in the closing part, offsets 0 to 3): 1,693 seams, each tested against
   all kept functions with the tag that it needs (about 9,300 each); 1,168 are universal.
3. Covering (`cover_check.py`, `cover_cycles.py`): among the 6,732 tight words of 8 letters, 2,727 have no
   universal seam at their second letter, and 254 of these lie on closed walks. They form two strongly connected
   parts. In one all rows have need 2 and one or two left-movers, and every closed walk contains `(2;2)`, so
   `b > a`. In the other all rows have at most one left-mover, and every closed walk contains `(1;0)`, so `a > b`.
   (A closed walk over `(1;1)`, `(2;1)` alone would contradict Theorem 24.) Hence a ring with `a = b` has a
   universal seam.
4. Small cases `a = b = 4, 7`: exact distances. QED

Rings of this alphabet without a universal seam exist, for example the word `((1;0)(1;1))^k`: there the retyped
typing has no three left-typed tokens in a row at all. They have `a` far from `b`.

Checks on real rings (`seam_verify.py`): type (10,10), 30 random rings, all 526 lines that the table predicts are
within the budget by exact search; type (12,10), 20 rings, all 292 lines.

Data: `thm25_seam_table.txt` (seam, tag, functions tested, passed, failed, undecided, first failing function).
The kept functions (156 MB) are on the cloud machine and can be recomputed in about a minute:

    PROF_DUMP=dump51.txt PROF_TAGS=1 PROF_MINDEP=5 PROF_ALPHA=51 PROF_CONN=0 ./profauto6 16 10 4 30 4 2000000 0
    ./seamtest3c dump51.txt thm25_seam_table.txt 51 6 60 500000 1
    python cover_check.py thm25_seam_table.txt 51 6

## 26. Sweeps to the right: deferred regions (2026-11-23)

Still no proof of the diameter bound. This section is about the two letters that Theorem 25 leaves out.

### 26.1 What goes wrong with `(1;2)` and `(2;0)`

The unit `(2;1)(1;2)` (a row of need 2, then on its left a row of need 1 with two left-movers) cannot be finished
alone and costs 2 moves more than its rows when it stays alone. Two such units cancel at 1 extra move each over
any distance of flat rows: `(2;1)(1;2)(1;1)^6` costs 11 moves, twice in a row 18. In the optimal solution a stack
of three right-movers is formed at the left unit and rolls to the right through the flat rows (every move is one
left-mover jumping over the three), until it meets the right unit. A search that reads leftwards and keeps only a
bounded zone cannot do this: it would have to hold all rows between the two units. This is why the searches of
section 24.3 fail for these letters at every zone size tried (words of 34, 60, 90 letters at 16, 18, 20 tokens).

A flat row is not always free: inserting `(1;1)` into a word raises the exact cost by 3 instead of 1 in about one
case in ten (`flat_insert.py`); inside a run of at least three flat rows it raised it by exactly 1 in 213 of 213
cases.

### 26.2 The search with deferred regions (`profauto7.cpp`, parallel version `profauto8.cpp`)

The player may defer everything that is not complete. A front state `(x, y, a, b)` names the next two rows to be
read and the steps they must have made; `V(x, y, a, b)` is the credit after everything from `x` rightwards is
complete, with the moves of the front paid in advance. `V` is updated letter by letter (the front must roll
through the row just read without touching anything on its right), new values come from deferring out of ordinary
states with at most 3 rows, and when the letters `y` and `x` are read the player may launch: the two rows become
ordinary rows that only have to make `a` and `b` steps. The moves of the front are made after everything on the
left is complete; they touch only `x`, `y` and tokens on their right, so the whole is a sequence of real moves.
A truncated row stays in the zone until the next row has been checked against it (that row must fit before it).

Single words: `(2;1)(1;2)(1;1)^6` twice costs 18 with a zone of 16 tokens (22 without deferring), which is the
exact value.

Results (4 units for a letter, 3 for a move, start 4, cap 30, zone of 16 tokens, gadgets of at most 10 moves):

| Alphabet | Without deferring | With deferring |
|---|---|---|
| `(1;1)`, `(2;1)` | closed | closed, 55 functions |
| `(1;0)`, `(1;1)`, `(2;1)`, `(2;2)` | closed | closed, 307 functions |
| `(1;1)`, `(1;2)`, `(2;1)` | a word of 34 letters cannot be read | **closed, 1,514 functions** |
| with `(2;0)`, and all six letters | fail | running on the cloud machine |

So the reading statement now holds for the letter `(1;2)` as well. It is not yet a statement about rings: with
the closing tests of section 25 applied to the ordinary states only, just 33 of 479 seams pass for every function,
because many functions have their value in deferred form. The closing part has to be able to launch the front;
this needs two ordinary rows at the end of the closing part and tests for the deferred values (not done).

## 27. The full alphabet: moves that are not monotone, and why the reading game needs a loan (2026-11-23, later)

Still no proof of the diameter bound. This section records what stopped the search on the full alphabet and
what was changed.

### 27.1 Closing tests that launch a front (`seamtest5.cpp`)

For the letters `(1;1)`, `(1;2)`, `(2;1)` the reading search closes with deferring (26.2). With closing tests
that may also launch a deferred front from the closing part (two more rows in every closing part), 576 of 2,593
seams pass for every function (33 of 479 without launching). 225 bad windows still lie on closed walks, with
between 1 and 1.5 left-movers per row, so this alone is not a theorem for these rings.

### 27.2 Best-first order (`profauto9.cpp`)

The functions are now expanded in the order of their best credit, least first, and a waiting function is
dropped when a new function with the same or a shorter context is at most as good. Results are the same where
the search closes (1,245 instead of 1,280 expanded functions for the three letters above), and a word that
cannot be read is found within minutes instead of never: the breadth-first runs on the cloud machine had reached
1.7 million functions without an answer.

### 27.3 Monotone moves are not enough

The first word found for all six letters was

    (2;0)(1;2)(2;1) [ (2;2)(2;2)(2;2)(1;2)(2;1) ]^10 (2;2)(2;2)(1;2)(1;1)

Rows `(2;2)` have two cells in columns that no other row uses. Two neighbouring rows of this kind are done in 2
moves (the first right-mover jumps over its two left-movers and the next right-mover, which then jumps back over
it and its own two left-movers). A single one cannot be done by moves that lower the number of inversions: the
exact monotone solver gives 7 moves for one period in the phase above and 14 for two (rate 1.4, above 4/3),
while the other phase costs 5 and 10. The reason is parity: moving one token over two neighbours is an even
permutation and needs an even number of 4-cycles, and 2 is impossible.

Exact costs with spectators, by full search on short lines (any tokens may be used and are returned):

| Local rearrangement | Moves |
|---|---|
| a token over 3 neighbours | 1 |
| two neighbours of one type over two of the other | 2 |
| a token over 2 neighbours (lone row with 2 cells) | 4 |
| a token over 1 neighbour | 5 |

`mactab.cpp` computes the exact cost of every rearrangement of at most six neighbouring tokens that keeps the
order within each type (498 entries, line of 10 positions). `profauto7.cpp` to `profauto9.cpp` read this table
(`PROF_MACRO`) and add these rearrangements as edges between clean states. They are real sequences of moves; the
spectators are any neighbouring tokens, which exist in a ring. With them every clean state can be completed, and
the phase problem above costs 5 moves per period.

All earlier results stay valid: they are upper bounds by monotone moves. The alphabets that closed before close
again with the table (965 functions for `(1;1)`, `(1;2)`, `(2;1)`).

### 27.4 The reading game is an online game, and this is too strict

With the table, the full alphabet still has words that cannot be read from the start credit 4 (80 letters at a
zone of 16 tokens, 44 letters at 14), and so has the alphabet `(1;1)`, `(2;0)`, `(2;1)` (153 letters). In each
case the total cost of the word is within the budget: the 80-letter word costs 105 moves against 108. The game
fails because the credit must never be negative while the zone is bounded, so moves for rows that leave the zone
have to be paid before the credit for later letters has arrived. The same 153-letter word, read with a start
credit of 40 instead of 4, ends with a credit of 115: with a low credit the player cannot afford the
rearrangements that pay off later, and then loses one unit per period for ever.

So the statement that can hold for the full alphabet is the reading statement with a loan: every word can be
read when the credit may fall to `-B`. This is the same search with start credit `4 + B`. It would give the type
bound up to an additive constant for all tight rings of this class and every seam. For the exact bound the seam
has to be chosen so that the reading ends without debt, which needs an argument over the cyclic word (not done).

Periodic words of period at most 4 (146 necklaces, zone 16, with the table): none loses credit; the periods
with no gain are `(1;1)(1;1)(2;1)`, `(1;0)(2;1)(1;2)`, `(1;1)(2;0)(1;2)` and `(1;1)(2;1)(1;2)`.

### 27.5 Width 5

The engine now also runs for lines of width 5 (states with 3 bits of progress, front values up to 4 steps). For
the letters `(1;1)`, `(2;1)` at a zone of 16 tokens a word of 61 letters cannot be read; flat rows cost exactly
10 moves for 6 rows and need a zone of 18 tokens, which is slow. Not settled.

### 27.6 Fronts in debt, and what closes with them (2026-11-23, later)

The words of 27.4 fail for an artificial reason. A deferred front (26.2) was paid at the moment of deferring.
With a low credit the player could not defer, although the moves of the front are made much later. The engine
now lets a front value be negative (`PROF_VLOAN`, at most 30 below zero). Only ordinary states are real
configurations, and a front can be launched only when its value has become non-negative, so the accounting stays
sound. No loan on ordinary states is used.

With the table of 27.3 and fronts in debt (start credit 4, zone of 16 tokens, best-first):

| Width | Letters | Result |
|---|---|---|
| 4 | `(1;1)`, `(1;2)`, `(2;1)` | closed, 965 functions |
| 4 | `(1;1)`, `(2;0)`, `(2;1)` | **closed, 3,122 functions** (it failed before) |
| 4 | all six | a word of 94 letters cannot be read (73 letters at a zone of 14) |
| 5 | `(1;1)`, `(2;1)` | **closed, 1,899 functions**: the first closure at width 5 |
| 5 | `(1;1)`, `(1;2)`, `(2;1)` | a word of 69 letters cannot be read |
| 5 | all six | a word of 85 letters cannot be read |

### 27.7 Why the full alphabet still fails: pairs of moves that pass a neighbour of the same type

The words found for the full alphabet contain long runs of the period `(1;0)(2;1)(1;2)(2;1)(1;2)`. One period
costs 7 moves, two periods cost 12 (exact, monotone), so the rate is 6/5 per letter, below 4/3. The engine pays
7 for every period at zones of 16, 18 and 20 tokens.

The optimal play uses, besides jumps over three tokens of the other type, moves in which a token jumps over two
tokens of the other type and one of its own type. Such a move does two crossings and exchanges two neighbours of
one type; a second move on the same two neighbours puts them back. So these moves come in pairs (4 crossings in
2 moves), and between the two moves of a pair other moves are made: two periods need five such pairs, nested
like brackets. A clean state has no pair open. The rows between the first and the last open pair therefore all
have to be in the zone at once (20 tokens or more for this period), although every single step is local.

`dirtword.cpp` plays one word with states that may have up to `S` pairs of same-type tokens out of order, every
single monotone move being a step. With `S = 2` and a zone of 16 tokens it reads the period above at 6 moves per
period, and the 94-letter word at 114 moves against a budget of 126. With `S = 0` it is the clean-state play.
It agrees with the exact solver on the words tried.

So the next engine has to keep states with one or two open pairs. This is not built yet. The travelling stack of
section 26 still needs deferring: with `S = 3` the word `(2;1)(1;2)(1;1)^6` twice costs 20 at a zone of 16
tokens, the optimum is 18.

## 28. Width 5: rings with one left-mover in every gap, `a = 2 mod 3` (2026-11-23, evening)

Still no proof of the diameter bound. This section is about the central type `(a, a)` with `a = 2 mod 3`
(`n = 4 mod 6`), for the rings of Theorem 24's family. The theorem for all of them is not finished (28.5).

### 28.1 The line, plain and wide

For `b = 2 mod 3` the retyped route does `p = (b - 5)/3` laps and leaves rows of `5 - h` cells (24.4 with 5 in
place of 4). The block has three left-typed tokens. The right-mover `R_(q-1)` before the block has to pass
`5 - h_(q-1)` tokens, so the cut after the block is clean only when its need is 2 (**plain** seam). When its
need is 1, its fourth cell lies behind the next right-mover and no cut is clean; this is why the flat ring had
no seam in 23.3. In that case let `R_(q-1)` jump over the block once more (one move, three crossings). It then
stands next to `R_(q+1)`, has one cell left and no left-mover of its own, and the line can be cut before it
(**wide** seam): the closing part starts with this row, and the last ordinary row is `R_(q-2)`, which finds its
cells among its own left-mover and the block.

`seam_lib4.py` builds both lines. Checked against the true remainder (`seam_check4.py`): rings with one
left-mover in every gap, type (11,11): 180 of 180 plain and 195 of 195 wide lines equal; type (14,14): 172 of 172
and 123 of 123; all six letters, type (14,14): 143 of 145 plain (2 not defined by the model) and 62 of 62 wide.

### 28.2 Reading

`profauto9` with the table of local rearrangements and fronts in debt, 5 units for a letter, start 4, cap 30,
zone of 16 tokens, letters `(1;1)` and `(2;1)`: closed, 1,899 functions (6,787 with tags and contexts of at
least 5 letters). Flat rows are read at no loss.

### 28.3 The flat ring (proved, computer-assisted)

**Proposition 26.** For `a = 2 mod 3`, `a >= 8`, the flat ring `(1;1)^a`, that is the permutation
`i -> i + a + (-1)^i` of `Z_(2a)`, has `d <= (a^2 + 2)/3 = floor((a^2 + 4)/3)`.

This is the alternating matching of `../ALTERNATING_MATCHING.md`. The earlier notes prove the bound `H(n)` for
it only when `n = 2 mod 6`; this is the case `n = 4 mod 6`.

*Proof.* Lemma 23 with `rho*` any right-mover and `lambda*` the fifth left-mover after it (offset 4), then the
wide line of 28.1. Its closing part has 8 rows; before it `N = a - 10` flat rows are read from the wall. The
functions `F_N` of the flat word were computed for `N <= 48`; they repeat with period 6 from `N = 17` on
(equal states, credits and front values), so by induction for all `N`. The closing test (`seamtest7`, exact
monotone search on the explicit line) passes for every `F_N` with `N = 1 mod 3`, `N <= 46`, which contains a full
period. The credit is `4 + 5a` in total, of which 3 pay the extra jump, so the remainder costs at most
`floor((5a + 4)/3)` moves and `d <= a (a - 5)/3 + (5a + 2)/3`. This needs `N >= 1`, that is `a >= 11`. For `a = 8`
the exact distance is 20 and the bound is 22. QED

Independent check on real tokens (`flat_wide_line.py`): the true line is sorted by 17 moves for `a = 11` (bound
of the line 18) and by 23 moves for `a = 14` (bound 23). The exact distance for `a = 11` is 40, the bound 41.

Remark. The remainder after the laps, before any cut, is a thin flat band with one defect. Its exact distance is
14 and 18 for `a = 8, 11`, which is `(4a + 10)/3`, below the cost of the line. The thin flat band without a
defect, `i -> i + 4 (-1)^i`, costs exactly `n - 2` for `n = 10, ..., 22`, far more. The defect is what makes the
band cheap.

### 28.4 All rings of the family with 8, 11 and 14 right-movers

`alt_ring_check3.py` looks, for every necklace of needs, for a plain or wide seam whose true line is solved
exactly within the budget.

| `a` | Necklaces | With such a seam |
|---|---|---|
| 8 | 36 | 35; the ring with all needs 2 has distance 18 (bound 22) by direct search |
| 11 | 188 | 188 |
| 14 | 1,182 | 1,182 |

### 28.5 All sizes: the covering in two rounds

**Round 0.** Closing tests of the 1,280 plain seams against all 6,658 functions of 28.2 (`seamtest6`, table
`thm27_seam_table.txt`): 1,005 pass for every function. A place whose right-mover before the block has need 1
has no plain seam and counts as bad. Of the 1,024 windows of 10 letters, 530 are bad, and 60 of them lie on
closed walks (`thm27_windows_round0.txt`). So a ring without a good place of round 0 has all its windows among
these 60.

**Round 1.** For such a ring every word that is read from any of its seams has all its factors of 10 letters in
the list of 60. The reading search restricted to this language (`PROF_FACTORS`, contexts of 9 letters, with tags)
closes with 1,137 functions. Its functions are tested against the 169 seams, plain and wide, that occur in the
60 windows (`seamtest7`, `SEAM_FACTORS`, table `thm27_seam_table_round1.txt`): 51 pass for every function. Inside
the list, 22 windows stay bad, and exactly one of them lies on a closed walk: the flat window `(1;1)^10`
(`cover_check4.py`).

So every ring of the family other than the flat ring has a place whose line is sorted within the credit, either
by round 0 or by round 1, and the flat ring is Proposition 26.

### 28.6 Theorem 27 (computer-assisted)

**Theorem 27.** Let `a = 2 mod 3`, `a >= 8`. Every ring with one left-mover in every gap and needs 1 or 2 (word
over the letters `(1;1)` and `(2;1)`) has `d <= floor((a^2 + 4)/3)`.

*Proof.* `a = 8, 11, 14`: 28.4. `a >= 17`: Lemma 23 with the retyped pair and `(a - 5)/3` laps; the line model
of 28.1; the reading search of 28.2; the two rounds of 28.5; Proposition 26 for the flat ring. The closing part
has at most 8 rows and the windows have 10 letters, so `a >= 17` leaves at least 7 rows to be read. The credit
is `4 + 5a` (3 of it for the extra jump of a wide seam), so the remainder costs at most `floor((5a + 4)/3)`
moves. QED

With Theorem 20 (`a = 0 mod 3`) and Theorem 24 (`a = 1 mod 3`) the type bound now holds for every ring of this
family with `a >= 7`.

What the proof rests on, besides the lemmas: the engine `profauto9.cpp` (clean states, exact monotone gadgets,
the table of local rearrangements, deferred fronts that may be in debt), the closing tests `seamtest6/7.cpp`
(exact monotone search on explicit lines), and the covering check. Independent checks: the line model against
true remainders (28.1), all rings with 8, 11 and 14 right-movers by exact search on their true lines (28.4), and
the predicted seams of both rounds on real rings (`thm27_verify.py`).

Result of `thm27_verify.py` for all 1,182 necklaces with 14 right-movers: 1,174 have a good place of round 0, 7
have none and lie in the list of round 0 and have a good place of round 1, and one is the flat ring. One
predicted line for each was given to the exact solver: 1,157 solved within the budget, 24 stopped at the time
limit of 40 seconds, none over the budget.


## 29. Covering by refinement, and the state of the full alphabet (2026-11-23, night)

### 29.1 Refinement rounds

A seam was called universal when its closing test passes for every function of the reading search. Low
functions exist for every context (an expensive beginning followed by letters without gain), so on larger
alphabets few seams are universal and the covering fails. The low functions belong to words that most rings do
not contain. This is used as follows.

Round 0 is the old argument. It leaves a list `W_0` of windows: the bad windows that lie on closed walks. A ring
without a good place of round 0 has all its windows in `W_0`, hence every word read from one of its seams has all
its factors of 10 letters in `W_0`. The reading search for this language (`PROF_FACTORS`) is small and its
functions are higher. A seam at a window of `W_0` that passes for all of them is good for all these rings. The
covering check is repeated inside `W_0` and gives a list `W_1`, and so on. The argument is finished when the
list is empty or contains only words that are treated directly.

Tools: `profauto9` with `PROF_FACTORS`, `seamtest7` with `SEAM_FACTORS`, `cover_check4.py table mask K guard T
allowed out`, `refine_round2.sh`. Theorem 27 needed one round (28.5).

### 29.2 The full alphabet

With one open pair in the states (`PROF_DIRT=1`, 27.7) and a zone of 14 tokens the full alphabet at width 4
still has a word of 91 letters that cannot be read; the run at 16 tokens was too slow to finish (about 300
functions a minute on 12 cores, several hundred thousand functions expected). The engine with open pairs has
about ten times more states for each function. Not settled.

Rings with a right-mover that skips nobody are outside the line method altogether: such a row has as many cells
as it has credit, and the flat line of rows with 4 cells costs 5/3 moves for a row. The rotation is sorted by
laps in both directions (jumps of right-movers over three left-movers and of left-movers over three
right-movers, and one pair of the moves of 27.7). A model for rings that mix both kinds of rows is missing.

### 28.7 A second derivation of Theorem 27

The closing tests of all 2,304 seams, plain and wide, against all 6,658 functions (table
`thm27_seam_table_wide.txt`, 2 hours on 10 cores): 1,479 pass for every function, 125 windows are bad, and the
only one on a closed walk is again the flat window. So one round is enough when the wide seams are in the
table. The two derivations use different sets of functions.

## 30. Theorem 28: the letters `(1;1)`, `(1;2)`, `(2;1)` at width 4 (2026-11-23, night)

**Theorem 28 (computer-assisted).** Let `b = 1 mod 3` and `a >= 12`. Every tight ring of type `(a, b)` whose
word uses only the letters `(1;1)`, `(1;2)` and `(2;1)` has `d <= floor((ab + 4)/3)`.

These rings have `b >= a`, with equality only without the letter `(1;2)` (Theorem 24). This is the first
alphabet with the letter `(1;2)`, whose defects travel against the reading direction (26.1).

*Proof.* Lemma 23 and the line model 24.4. Round 0: the reading search with deferred fronts (26.2, 23,498
functions with tags) and the closing tests with launching (27.1): 576 of 2,593 seams pass for every function;
4,192 of the 8,119 windows are bad and 225 of them lie on closed walks (`thm28_windows_round0.txt`). Round 1
(29.1): the reading search for the words whose windows all lie in this list closes with 1,648 functions; of
the 263 seams that occur in the list 126 pass for all of them (`thm28_seam_table_round1.txt`); 50 windows stay
bad, none on a closed walk. So every ring has a good place. QED

Check on real rings (`thm_verify.py`): random rings of the types (10,13), (11,13), (12,13), (11,16), (13,16),
(14,16), 170 in all: each has a good place of round 0, and the predicted line is solved exactly within the
budget (169, one search hit the time limit). All rings of the types (12,16) and (13,16) whose windows lie in the
list of round 0 (3 and 2 rings): a good place of round 1, lines solved exactly within the budget (4, one time
limit).

## 31. Theorem 25 without the condition `a = b` (2026-11-23, night)

Theorem 25 (section 25) needed `a = b`, because the bad closed walks of its table are rich in left-movers or
rich in right-movers. One refinement round (29.1) removes the first kind.

**Theorem 25b (computer-assisted).** Let `b = 1 mod 3`, `a >= 12` and `8b > 5a`. Every tight ring of type
`(a, b)` whose word uses only the letters `(1;0)`, `(1;1)`, `(2;1)`, `(2;2)` has `d <= floor((ab + 4)/3)`.

*Proof.* Round 0 is the table of Theorem 25 (`thm25_seam_table.txt`): 254 bad windows of 8 letters lie on closed
walks; they extend to 678 windows of 10 letters (`thm25_windows_round0.txt`). Round 1: the reading search for
this language closes with 3,105 functions; of the 128 seams that occur 93 pass for all of them
(`thm25_seam_table_round1.txt`); 167 windows are left on closed walks (`thm25_windows_round1.txt`), and every
closed walk through them has between 0.5 and 0.625 left-movers for each right-mover. A ring with `8b > 5a`
is not such a walk, so it has a good place. QED

The rings that are left have no admissible seam in a window of 10 letters: the closing part needs five
left-movers after `rho*`, which takes more than 8 rows when left-movers are that rare. A second round changes
nothing. They would need longer windows.

Check on real rings (`thm_verify.py`): random rings of the types (13,13), (12,13), (14,13), (16,13), (13,16),
(15,10), 193 in all: each has a good place of round 0, and the predicted line is solved exactly within the
budget (192, one time limit).

### 29.3 Open pairs: what they read, and what they cost (2026-11-23, late)

`profauto7.cpp` (and the generated `profauto9.cpp`) now keep states with open pairs: the key of a state has 128
bits, the pattern in the low half and a code of at most two deviations in the high half (`PROF_DIRT`,
`PROF_GMAX2` for the gadget length between such states, `PROF_GCAP` for the cache, `PROF_MACW` and `PROF_MACMIN`
to limit the table of local rearrangements). With `PROF_DIRT=0` nothing changes.

Words on which the clean-state engine dies, read with one open pair (zone of 16 tokens, start credit 4):

| Word | Clean states | One open pair |
|---|---|---|
| period `(1;0)(2;1)(1;2)(2;1)(1;2)`, four times | 28 moves | 24 moves, the exact value |
| 94 letters, all six letters (27.7) | dies | credit rises to 53 |
| 134 letters over `(1;1)`, `(1;2)`, `(2;0)`, `(2;1)` | dies at letter 134 | credit rises to 72 |
| 91 letters (found at a zone of 14 tokens with one open pair) | | at 16 tokens the credit ends at 32, with two open pairs at 44 |

Cost: a function has about ten times more states. Timers show that nearly all the time goes into the closure of
a function under the gadgets, and inside it into trying the table of local rearrangements on windows of up to 6
tokens. With windows of at most 3 tokens and cost at least 3 (the lone moves of 27.3), gadgets of at most 3
moves and no cache, a step is four times faster; the three letters `(1;1)`, `(1;2)`, `(2;1)` then close with
2,737 functions (1,233 with the full table).

Sub-alphabets in the clean-state engine (width 4, all with the table and fronts in debt): the four letters
`(1;1)`, `(1;2)`, `(2;1)`, `(2;2)` close; the five letters without `(2;0)` do not (a word of 83 letters with the
period above). Every alphabet that contains `(1;0)`, `(1;2)` and `(2;1)` has this period.

Tuning on the words that failed (zone of 16 tokens, start credit 4; the least credit after letter 6 and the
credit at the end):

| Setting (open pairs, gadget length, window and least cost of the table) | 94 letters | 91 | 134 | 107 (a later word over `(1;0)`, `(1;1)`, `(1;2)`, `(2;1)`) |
|---|---|---|---|---|
| 1, 3, 3, 3 | | | 72 at the end | dies at letter 107 |
| 1, 3, 6, 1 | 53 | 32 | 72 | 33, no gain |
| 2, 1, 6, 1 | | 44 | 72 | 51 |
| 2, 2, 3, 3 | 22 and 53 | 24 and 44 | 25 and 72 | 45 |

The last setting reads every word found so far with a growing credit and is the fastest of the settings that
do. Soundness check (`dirt_check.py`): on 290 random tight words of 5 to 9 letters the engine with open pairs
and monotone moves only never finds fewer moves than the exact monotone solver, and finds the same number in
279 cases.

### 29.4 Tools added for large searches (2026-11-23, late)

* Kept functions are stored as sorted lists of states, 11 bytes a state; the working map of a function exists
  only while it is being computed. A kept function of the full alphabet with two open pairs takes about 190 KB
  instead of about 1 MB.
* `seamtest8.cpp` (`SEAM_MEMO=1 mk_seamtest7.py`): the closing line of a state depends on the seam and on the rows
  of the state, not on the function, so its least number of moves is remembered for each seam. Same results as
  `seamtest7` on the tables of Theorem 27, in about half the time there; the gain grows with the number of
  functions. `SEAM_ANYTAG=1` tests the functions of a search without tags (a seam then has to pass for all).
* `PROF_DUMPCLEAN=1` writes only the states without open pairs, which are the ones the closing tests use.

Running when this was written: the full alphabet at width 4 with two open pairs, gadgets of two moves, a zone
of 16 tokens (about 1,000 functions a minute on 24 cores; 16,000 functions had been expanded in an earlier
start without a word that cannot be read).

## 32. Theorem 29: the letters `(1;1)`, `(2;0)`, `(2;1)` at width 4 (2026-11-23, late)

The upper bound for the diameter is still **not** proved.

**Theorem 29 (computer-assisted).** Let `b = 1 mod 3`, `a >= 12` and `3b > 2a`. Every tight ring of type
`(a, b)` whose word uses only the letters `(1;1)`, `(2;0)` and `(2;1)` has `d <= floor((ab + 4)/3)`.

These rings have `b = a - (number of letters (2;0))`, so `b <= a`. This is the first alphabet with the letter
`(2;0)`, the other letter whose defects travel (26.1).

*Proof.* Lemma 23 and the line model 24.4. The reading search with deferred fronts in debt (27.6) closes with
197,520 functions (tags, contexts of at least 5 letters). Closing tests with the memo of lines (29.4): 9,330 of
the 10,944 seams pass for every function (`thm29_seam_table.txt`). Covering check: 21,425 of the 36,559 windows
are bad and 8,715 of them lie on closed walks (`thm29_windows_round0.txt`); every closed walk of bad windows has
between 1/3 and 2/3 left-movers for a right-mover. A ring with `3b > 2a` is not such a walk, so it has a good
place. QED

Check on real rings (`thm_verify.py`): 30 random rings in each of the types (11,10), (12,10), (13,10), (14,13),
(15,13), (16,13): every ring has a good place, 170 predicted lines solved exactly within the budget, 10 searches
hit the time limit, none over.

The rings that are left out (`3b <= 2a`) are far from the central type: their true budget
`floor((X + 4)/3)` is larger than `floor((ab + 4)/3)` by about `(a - b)^2 / 12 >= a^2 / 108` moves. The closing
tester now takes a bonus for this (`SEAM_BONUS`, section 33).

## 33. A bonus for unbalanced types, and the letters `(1;1)`, `(1;2)`, `(2;1)`, `(2;2)` (2026-11-23, late)

For a ring of type `(a, b)` the bound to prove is `d <= floor((X + 4)/3)` with `X = ab + floor((a - b)^2 / 4)`.
So the line may cost `floor((aT + 4 + B)/3)` moves with `B = floor((a - b)^2 / 4)`. `seamtest8` with
`SEAM_BONUS=B` adds `B` to the credit of every closing part; a seam that passes for every function at bonus `B`
is good for every ring with `floor((a - b)^2 / 4) >= B`.

State for the four letters `(1;1)`, `(1;2)`, `(2;1)`, `(2;2)` (mask 54, `b >= a`), width 4:

| round | functions | seams tested | pass for every function | bad windows on closed walks | left-movers for a right-mover on these walks |
|---|---|---|---|---|---|
| 0 | 22,444 to 24,500 for each tag | 8,460 | 2,432 | 3,750 | 1.25 to 2 |
| 1 (words inside the 3,750 windows) | 25,362 | 1,062 | 11 | 3,576 | 1.33 to 2 |

So every ring over these letters with `b = 1 mod 3`, `a >= 12` and `4b < 5a` has a good place and satisfies
`d <= floor((ab+4)/3)` (round 0), and round 1 extends this to `3b < 4a` only. The refinement converges slowly
here. The rings that are left have `b - a >= a/4 >= 3`, hence a bonus of at least 2.

Tables with a bonus (same 8,460 seams, same functions):

| bonus | seams that pass for every function | bad windows | bad windows on closed walks |
|---|---|---|---|
| 0 | 2,432 | 44,688 | 3,750 |
| 2 | 6,032 | 11,748 | 0 |
| 4 | 7,937 | 288 | 0 |

**Theorem 30 (computer-assisted).** Let `b = 1 mod 3` and `a >= 12`. Every tight ring of type `(a, b)` whose
word uses only the letters `(1;1)`, `(1;2)`, `(2;1)`, `(2;2)` has `d <= floor((X + 4)/3) = D(a + b)`, where
`X = floor((a+b)^2/4)`. If `4b < 5a` then even `d <= floor((ab + 4)/3)`.

*Proof.* If `4b < 5a` the ring is not a closed walk of bad windows of the table without bonus, so it has a
good place and `d <= floor((ab+4)/3)`. Otherwise `b - a >= a/4 >= 3`, so `X - ab = floor((b-a)^2/4) >= 2`.
In the table with bonus 2 no bad window lies on a closed walk, so the ring has a place whose closing part
passes with 2 more units of credit: the line costs at most `floor((4a + 4 + 2)/3)` moves and
`d <= floor((ab + 6)/3) <= floor((X + 4)/3)`. QED

This is the first statement here that holds for every type `(a, b)` of an alphabet with unbalanced rings,
and it gives the bound of the diameter itself, not only the bound of the type.
Files: `thm30_seam_table.txt`, `thm30_seam_table_bonus2.txt`, `thm30_windows_round0.txt`.

Check of the bonus table on real rings (`THM_BONUS=2 thm_verify.py`): 24 random rings in each of the types
(12,16), (12,19), (14,19), (15,19): every ring has a good place of the bonus table, 80 predicted lines solved
exactly within `floor((4a + 6)/3)` moves, 16 searches hit the time limit, none over.

## 34. Rings that are not tight: what the line method needs (2026-11-23, late; a plan, nothing proved)

The upper bound for the diameter is still **not** proved.

**Rows that skip nobody.** The statement in 29.2 that such rings are outside the line method was too strong. A
ring word is valid when `h_(k-1) <= g_k + h_k` (no crossing of right-movers); it has no left-mover that everybody
passes when `g_k <= h_(k-1)`. With `h = 0` allowed this forces `g_k = h_(k-1)` on the left of a row that skips
nobody, and three such rows in a row are a block. `mixed_rings.py` (retyped lap route, exact distance of every
remainder): 30 random rings of type (7,7) and 9 of type (10,10) with a share of 0.3 to 0.65 of such rows: every
ring has a retyped pair within the budget, most pairs are within it, the best total is 1 to 3 moves below the
budget. The engine now has nine letters (digits 6, 7, 8 are `(0;0)`, `(0;1)`, `(0;2)`; `_patch_nl9.py`). Rates
of the periodic words up to period 3 over the nine letters, clean states: one word loses credit, the period
`(1;0)(0;1)` with twice as many right-movers as left-movers (its type has a large bonus); nine have no gain
(`132`, `042`, `142`, `114` and the new `273`, `017`, `048`, `348`, `358`). The search over the nine letters is
slow (rows with 4 cells next to rows without a left-mover between them) and was not run.

**Rows that skip more than two.** In the line of width 4 a row that skips `h` has `4 - h` cells and 4 units of
credit: one cell for `h = 3`, none for `h = 4` (such a right-mover is a wall, the line falls into independent
pieces), and for `h >= 5` it has to come back over `h - 4` left-movers. Rigid laps waste `2 (h - 4)` there
against a slack of `h`, so they are within the budget only for `h <= 8`. Slow right-movers come in staircases
(`h_k >= h_(k-1) - g_k`), and on a tight ring the numbers of laps of neighbours cannot differ; where the gaps
are large they can. The natural generalisation of Lemma 23: every right-mover `i` makes `p_i` jumps over three
left-movers, with `p_i` chosen so that `2 <= c_i - 3 p_i <= 4`; the remainder is a line whose rows have 2, 3 or
4 cells and whose gaps are `g_k + 3 (p_(k-1) - p_k)`. A gap of at least 4 separates two independent pieces, and
the slack of the slow rows (`h_i` instead of at most 2) pays the start credit of the new piece. This needs: the
generalised lap lemma, the nine letters, and letters with large gaps that reset the reading.

**Width 3.** For `3 | b` the line of width 3 (rows with 1 or 2 cells, 3 units of credit) is not viable with
clean states: of the 146 periodic words up to period 4, 49 lose credit or cannot be read at all, for example
`(2;1)^a`. Theorems 20 and 21 cover `3 | b` with `b >= a - 2` by the lap model; `3 | b` with `a >= b + 3` needs
the line of width 6 or another idea.

## 35. Credit that depends on the gap, and open pairs with a smaller zone (2026-11-23, night)

The upper bound for the diameter is still **not** proved.

### 35.1 Open pairs: the size of the zone decides whether the search closes

With two open pairs (29.3) the size of the search depends strongly on the zone:

| alphabet | zone | result |
|---|---|---|
| `(1;0)`, `(1;1)`, `(1;2)`, `(2;1)` (mask 23) | 12 | a word of 95 letters cannot be read |
| the same | 14 | **closes**, 13,282 functions without tags (about 10 minutes on 7 cores) |
| the same | 16 | not finished: 32,796 functions kept, 15,254 waiting, growing |
| all six letters | 14 | not finished: 180,471 kept and 63,298 waiting without tags; 226,325 kept and 114,708 waiting with tags; stopped |
| all six letters | 16 | not finished: 183,617 kept and 82,579 waiting; stopped |

Mask 23 is the first alphabet with the letter `(1;2)` and a letter without a left-mover that closes. Keeping
open pairs only while the credit is low (`PROF_DIRTBELOW`) does not help: with the threshold 20 a word of 129
letters cannot be read.

The optimal word of the period `(1;0)(2;1)(1;2)(2;1)(1;2)` (`line_opt_show.py`, two periods, 26 cells, 12
moves): two jumps over three left-movers and five pairs of moves that pass a neighbour of the same type. One
pair of right-movers (the two neighbours without a left-mover between them) stays open while two pairs of
left-movers are opened and closed inside it.

### 35.2 Credit that depends on the gap

Give the letter `(h; g)` the credit `T + (g - 1)` instead of `T`, and start with 3 instead of 4
(`PROF_GW=1`, start credit 3; closing parts: `SEAM_GW=1`). A ring of type `(a, b)` then has the total credit
`3 + T a + (b - a)`, and a line that is sorted within it gives

    d <= floor((ab + 3 + (b - a))/3) <= floor((X + 4)/3),        X = ab + floor((b - a)^2 / 4),

because `k - 1 <= floor(k^2/4)` for every integer `k`. So the scheme is sound for every type, balanced or not.
It moves credit from the letters without a left-mover to the letters with two. The stretches on which the
engine without open pairs loses credit are rich in left-movers, and with this credit it does not lose there:

* `(04242)^10`: with the credit 4 the best credit falls by 1 in every period; with the weighted credit it is
  periodic (30, 28, 30, 31, 27).
* The word of 107 letters that the engine could not read (29.3) is read with the credit at the cap.
* Of the 146 periodic words up to period 4 none loses credit; ten have no gain (`0`, `132`, `042`, `114`,
  `0411`, `0132`, `0042`, `1113`, `1353`, `1335`).

The gap credit alone is not enough. The search without open pairs fails with it: at a zone of 14 tokens on a
word of 102 letters (readable at 16), and at 16 tokens already on the four letters of mask 23, on a word of
124 letters built from the period `(1;0)(2;1)(1;2)(2;1)(1;2)(1;0)(2;1)(1;1)(2;1)(1;2)`. The second half of
this period, `(1;0)(2;1)(1;1)(2;1)(1;2)`, has as many left-movers as right-movers and still loses one unit
for each period without open pairs. Deferred fronts are still needed (without them a word of 70 letters
fails).

### 35.3 Swapped bonds

In the optimal words of the losing periods the pair that stays open for long is always the same kind: two
right-movers without a left-mover between them and with the same need (a bond, 14.1), which pass each other
and pass back; all other pairs are closed again within a few moves. `PROF_BONDONLY=1` (with `PROF_DIRT=1`)
allows exactly this one deviation in a state: one swapped bond of right-movers. Gadgets of 6 moves between
such states (`PROF_GMAX2=6`). The states are few, so the functions stay small.

| word | credit 4, swapped bonds | gap credit, swapped bonds |
|---|---|---|
| `(04242)^8` | gains 2 for each period (6 moves, the optimum) | gains 3 |
| `(04142)^8` | gains 2 for each period | gains 2 |
| the word of 107 letters of 29.3 (period `42142142420`) | loses 1 for each period and dies | gains 2 |
| the words of 102, 124 and 129 letters above | read | read, credit grows |

So neither tool is enough alone, and both together read every word that stopped an earlier search. The
search over all six letters with both (`PROF_GW=1 PROF_BONDONLY=1 PROF_DIRT=1 PROF_GMAX2=6`, zone 16, start
credit 3) is running, with and without tags.

`profauto9x.cpp` (`mk_profauto9x.py`) empties the shared gadget and path caches between two batches when
they hold more than `PROF_TCAP` entries; in `profauto9` they took about 1 MB for every kept function at
zone 16, although a function itself has only about 2,700 states.

### 35.4 What the searches of the night showed (2026-11-24, 01:15 UTC)

All for width 4, all six letters unless said otherwise. "Fails" means that the search found a word that the
engine cannot read; this is a limit of the engine, not a counterexample.

| engine | zone | result |
|---|---|---|
| gap credit, no open pairs | 14 | fails (102 letters) |
| gap credit, no open pairs, mask 23 | 16 | fails (124 letters) |
| gap credit and swapped bonds | 14 | fails (99 letters; mask 23: 107 letters) |
| gap credit and swapped bonds, at most 7 rows in a zone, mask 23 | 16 | fails (145 letters, a stretch rich in right-movers needs up to 10 rows) |
| plain credit and swapped bonds | 16 | loses 1 for each period of `(2;1)(1;2)(1;1)(2;1)(1;2)(1;1)(2;1)(1;2)(2;1)(1;2)(1;0)` |
| gap credit and swapped bonds | 16 | no word found that fails; the search is large (127,536 functions kept and 70,952 waiting after 32 minutes on 28 cores, then stopped by mistake and restarted) |

Swapped bonds of left-movers (`PROF_BONDONLY=3`) change nothing on the words tried.

A different way to organise the search was tried and is available (`PROF_MEET=D`): one function for every
context of `D` letters, the pointwise minimum over all words with this context, iterated to a fixed point. By
induction every word has a function at least as large as the one of its context, so a fixed point without an
empty function proves that every word can be read, with very few functions for the closing tests. For the three
letters of Theorem 28 it closes with 407 functions at `D = 6` (1,226 in the antichain search) and fails at
`D = 4`. For four letters with the gap credit and swapped bonds it fails at `D = 6`; with one function for
every context and every level of the best credit (`PROF_MEETLV=1`) it was still running after 15 rounds. For
five letters without `(1;2)` it was still running after 11 rounds (5,561 contexts). Not a clear gain over the
antichain so far.

The mirror image of a tight ring is rarely tight (185 of 2,000 random rings of type (13,13); `mirror_word.py`),
and nine of ten random tight rings contain both `(1;2)` and a letter without a left-mover. So the theorems for
sub-alphabets cover a small part of the tight rings, and the search over all six letters is needed.

**Width 5.** With the gap credit and start credit 4 the three letters `(1;1)`, `(1;2)`, `(2;1)` still fail
(75 letters): the period `1111 4 2 111 4 4` loses 1 for each period, and the flat stretch needs the full start
credit. Width 5 needs more than the tools of this section.

### 35.5 Which open pairs the plain credit needs (2026-11-24, 02:10 UTC)

Test switches in the engine: `PROF_DEVMASK` (1 swap of two right-movers, 2 swap of two left-movers, 4 and 8
rotations of three) and further bits of `PROF_BONDONLY` (8: the two left-movers stand in one gap; 16: a
right-mover stood between them at the start; 32 and 64: that right-mover skips 2 or 1). All with the credit 4,
zone 16, gadgets of 6 moves, one deviation at a time (`PROF_DIRT=1`). Gain for 20 letters:

| open pairs allowed | `(04242)` | `(04142)` | `(42142142420)` | states of a function |
|---|---|---|---|---|
| none | loses | loses | loses | about 3,800 |
| swapped bond of right-movers | +8 | +8 | loses 2 | about 3,800 |
| any swap of right-movers | | | loses 2 | |
| any swap of left-movers | | | +5 | |
| swapped bond and two left-movers of one gap | +8 | +8 | loses | |
| swapped bond and two left-movers that had a right-mover between them | +8 | +8 | +5 | about 15,000 |
| the same, the right-mover between them skips 1 | | | +5 | about 12,000 |
| the same, the right-mover between them skips 2 | | | loses | about 12,000 |
| one swap of either type, anywhere | +8 | +8 | +5 | about 31,000 |
| two deviations of any kind (29.3) | | | +4 | 10,000 to 30,000 |

So with the plain credit three things are needed: clean states, swapped bonds of right-movers, and one swap of
two left-movers that were separated by a right-mover that skips 1. The last one triples the size of a function.
With the gap credit the swapped bonds alone are enough on every word tried, and the functions keep the size of
the clean engine; but the gap credit takes credit from the stretches that are rich in right-movers, which then
need all 10 rows of the zone.

State of the search for all six letters with the gap credit and swapped bonds (zone 16, 22 cores): 208,573
functions kept and 121,084 waiting after 50 minutes, no word that fails, no sign of closing. The five letters
without `(1;2)` with the plain engine and without tags: 4,942 kept and 884 waiting after 68 minutes.

## 36. A much smaller search: contexts of any depth and removal of kept functions (2026-11-24, 03:10 UTC)

The upper bound for the diameter is still **not** proved.

**What was wasteful.** The searches compared a new function only with kept functions whose context had at least
3 letters (`PROF_MINDEP=3`, 5 for the closing tests). A function whose states have fewer rows is valid for a
shorter context and can stand for many more words. In particular a function whose state "everything complete"
has at least the start credit is at least as good as the start function, and the search can stop there: the
engine treats a new row after a complete state exactly like the first row. `dump_reduce.cpp` showed the waste:
of the 1,161 functions kept for the letters of Theorem 28, 220 are enough.

**Changes.**

* `PROF_MINDEP=0`: a kept function is filed under a context of exactly as many letters as its deepest state has
  rows. Sound: a state with `r` rows depends on the last `r` letters only, a front value carries its two letters
  in its index, and a shorter context allows at least the same next letters.
* Backward subsumption (`_patch_backsub.py`, `PROF_BACKSUB=1`, the default now): a new kept function removes
  every kept function that is at least as good, also when that one has already been expanded, and nothing below
  a removed function is expanded any more. Sound: every removed function `o` has a kept function `k <= o`, and
  each child of `o` is at least as good as the corresponding child of `k`, which is produced when `k` is
  expanded; at the end every function that is not removed has been expanded, and each of its children is at
  least as good as some function that is not removed.
* `dump_reduce.cpp` removes the remaining redundant functions from a dump before the closing tests.
* `seamtest8` accepts functions with an empty context (`_patch_seamd0.py`).

**Effect.**

| search | before | now |
|---|---|---|
| letters `(1;1)`, `(1;2)`, `(2;1)`, plain engine | 1,226 functions | 242 |
| mask 23, two open pairs, zone 14 | 13,282 functions, about 10 minutes | 3,105 functions, 61 seconds |
| five letters without `(1;2)`, plain engine | more than 7,500 kept, not finished after 100 minutes | **closed with 229 functions** in 6 minutes |
| all six letters, two open pairs, zone 14 | more than 180,000 kept, not closing | 43,244 kept (27,503 not removed), 6,285 waiting after 12 minutes, the waiting set is shrinking |

### 36.1 The reading search for all six letters closes (2026-11-24, 03:35 UTC) -- RETRACTED, see 37.1 and 37.2

**Computed fact.** With the credit 4 for a letter, start credit 4, two open pairs in the states, a zone of 14
tokens (`PROF_DIRT=2 PROF_GMAX2=2 PROF_MACW=3 PROF_MACMIN=3 PROF_GCAP=0 PROF_VLOAN=30 PROF_MINDEP=0`, arguments
`14 10 4 30 4`), the search over all tight block-free words of the six letters ends: 74,128 functions kept
(about 50,000 not removed), 255,052 steps, least best credit 8, 40 minutes on 14 cores
(`/home/and-l/p23/K2m0.out` on the cloud machine, binary `profauto9h`). So every word over the full tight
alphabet can be read at width 4. This was the open point of 29.2.

This is not yet a theorem about rings: the closing parts and the covering argument have to be done with these
functions. The kept functions of this search are the weakest ones (many are no better than a fresh start), so
few closing parts pass for all of them (for mask 23: 6,054 of 17,736 seams, and balanced closed walks of bad
windows remain). Stronger functions for the closing tests come from unfolding: `PROF_UNFOLD=D` reads `D` more
letters from every kept function and keeps the minimal results level by level; every word of at least `D`
letters has a function that is at least as good as one of them. Running for `D = 4`.

## 37. Closing with the small search: unfolding and a covering check that looks at the context (2026-11-24, 05:30 UTC)

The upper bound for the diameter is still **not** proved.

The kept functions of the small search (36) are the weakest functions of all words; many are no better than a
fresh start. Seams that pass for all of them are few. Two tools make the closing work again.

**Unfolding** (`PROF_UNFOLD=D`). After the search has closed, `D` more letters are read from every kept
function and the minimal results are kept level by level, every context having at least as many letters as the
level. Every word `w = u c` with `|c| = D` has `f_u >= m` for a kept `m`, hence `f_w >= step(m, c)`. With
`PROF_FACTORS` and `PROF_FACTLOOSE=1` the search and the unfolding run inside the language of a list of
windows (a kept function with a short context may then be followed by every letter that some listed window
allows, which is a larger language and still sound).

**Covering with contexts** (`cover_ctx.py`). The closing tester with `SEAM_FAILLIST` and without stopping at
the first failure lists, for every seam, the contexts of the functions that do not pass. A place `q` of a ring
is good when some seam at `q` passes for every function whose context is a beginning of the letters behind the
seam. The check enumerates the long windows (seam part and context, 21 letters) of the language, marks the bad
ones and removes those that cannot lie on a closed walk. The earlier check (`cover_check4.py`) asked a seam to
pass for every function of the whole language, which one weak function with one special context defeats.

**Tags are dropped.** A search with tags is 13 times larger for mask 23 and did not finish for six letters.
Without tags a seam has to pass for the functions of all three residues (`SEAM_ANYTAG=1`); with the context in
the covering check this is affordable.

**Mask 23** (`(1;0)`, `(1;1)`, `(1;2)`, `(2;1)`; plain credit, two open pairs, zone 14):

| step | result |
|---|---|
| search | 3,105 functions, 1,880 minimal clean ones |
| round 0, seams that pass for every minimal function | 6,054 of 17,736; 5,392 of 48,382 windows are bad and on closed walks |
| round 1 inside these 5,392 windows: search, then 9 letters unfolded | 513 functions, then 19,762 (16,418 after reduction) |
| round 1, old covering check | 18 of 2,329 seams pass for every function (2,262 undecided at 300,000 nodes); 5,104 windows stay bad |
| round 1, covering with contexts | of 2,016,683 long windows 1,274,537 are bad, **13,531 can lie on a closed walk, and each of them has at most 14 left-movers in 21 letters** |

So for mask 23 every ring of the language of round 1 that is not poor in left-movers (more than 2 for 3
right-movers) has a good place. The poor ones have long stretches such as `(1;0)(1;1)(1;0)(1;1)...` where no
seam exists at all (retyping one right-mover does not give three left-typed tokens in a row). This is a result
for one alphabet with open pairs; it still has to be written up as a theorem with its exact conditions (length
of the ring, the check of round 0 with contexts, verification on real rings).

### 37.1 Correction: the first version of the removal rule left an incomplete set (2026-11-24, 06:45 UTC)

The search of section 36 printed "closed" for mask 59, mask 23 and for all six letters, and the dumps of the
functions that were "not removed" were used for closing tests. A direct check of the invariant (`PROF_VERIFY`)
on mask 59 failed: 50 of the 647 children of the 170 functions were not above any of the 170. Cause: a function
that had been expanded before one of its ancestors was removed stayed in the set, while its own children were
never expanded. The argument of 36 needs the set of functions without a removed ancestor; the dump contained
more.

Repair (`_patch_repair.py`, binary `profauto9m`): at the end everything below a removed function is removed,
the invariant is checked on what is left (every child of a function that is left is at least as good as some
function that is left), children that fail are added as new kept functions and the search goes on, until the
check finds nothing. Removed functions are no longer used to prune. The check itself is the proof that every
word can be read; it does not depend on how the set was found. For the letters of Theorem 28: first check 209
functions and 9 failures, second check 220 functions and 0 failures.

Consequences: the numbers of 36 and 36.1 and all closing tests and covering checks of section 37 made with
the dumps of the first version (mask 59, mask 23, all six letters) are **not valid as they stand**. They are
being repeated with the checked search. The statements of sections 24 to 33 (Theorems 24 to 30) used the old
search without removal and are not affected.

### 37.2 Retraction of 36.1, and the state at 08:25 UTC (2026-11-24)

**36.1 is retracted.** The statement "the reading search for all six letters closes" came from the first
version of the removal rule, which is not sound (37.1). The checked search with the same engine (two open
pairs, zone 14, gadgets of 2 moves, macros of cost 3 on windows of at most 3) found a word of 151 letters that
this engine cannot read:

    3214413214244513552144132142445135521441324451355214413244513552144132142420421421413214213551355214513552145135521452445214524552144245521442142145522

Replayed alone, its credit falls from 28 to nothing. It is a limit of that engine: with gadgets of 4 moves and
the full macro table at the same zone its credit grows to the cap, and so does it with a zone of 16, or with
the gap credit. All earlier hard words are also read with gadgets of 4 moves and the full macro table (least
credit 21 or more), at 30 to 120 seconds for a word of 100 letters on 4 cores.

**What is settled about the search itself.**

* The simplest sound version is: contexts of any depth (`PROF_MINDEP=0`), no removal of expanded functions
  (`PROF_BACKSUB=0`), and the check of the invariant at the end. For mask 23 it ends with 3,169 functions and the
  check finds no failure in the first round (3.5 minutes). The removal of expanded functions saves little and
  needed several repair rounds; it is switched off from now on.
* Mask 59 (five letters without `(1;2)`, plain engine): the checked search ends with 378 functions (361 after
  reduction), invariant holds. Its closing tests are being repeated with these functions.
* Mask 23 (two open pairs, zone 14): checked, 2,949 functions (1,921 after reduction), invariant holds. Its
  closing tests are running.
* All six letters: open. The search with gadgets of 4 moves and the full macro table was started at 08:21 UTC.

A practical warning: `thm_verify.py` with `THM_BRUTE` starts `segcost2.exe` for lines of more than 40 tokens;
when the script is stopped from outside, these processes stay and each takes about 10 GB. Five of them kept the
local machine out of memory for three hours.

## 38. Theorem 32: the letters `(1;0)`, `(1;1)`, `(1;2)`, `(2;1)` at width 4 (2026-11-24, 08:45 UTC)

The upper bound for the diameter is still **not** proved.

**Theorem 32 (computer-assisted).** Let `b = 1 mod 3`. Every tight ring of type `(a, b)` whose word uses only
the letters `(1;0)`, `(1;1)`, `(1;2)`, `(2;1)` has `d <= floor((ab + 4)/3)`, provided `a >= 12` and `7b > 5a`,
or `a >= 17` and `8b > 5a`.

This is the first alphabet that contains `(1;2)` together with a letter without a left-mover; the engine
without open pairs cannot read it (27.7).

*Proof.* Lemma 23 and the line model 24.4, with the engine that has two open pairs in its states (29.3; zone
14, gadgets of 2 moves, `PROF_DIRT=2 PROF_GMAX2=2 PROF_MACW=3 PROF_MACMIN=3`).

1. Reading. The search with contexts of any depth ends with 2,949 functions, and the check of the invariant
   finds no failure: every child of one of these functions is at least as good as one of them, and the start
   function is among them. So every word `u` has a function `f_u` that is at least as good as one of the 2,949
   whose context is a beginning of `u` (newest letter first). Only their states without open pairs are used
   further; 1,921 functions are left after removing redundant ones (`thm32_functions.txt`).
2. Closing. For each of the 17,736 seams the closing test is run against all 1,921 functions (three residues of
   `b` together), and the contexts of the functions that do not pass are listed
   (`thm32_failing_contexts.txt`; a test that hits the limit of 100,000 nodes or 40 states counts as not
   passed). 5,793 seams pass for every function.
3. Covering. A place of a ring is good when some seam there passes for every function whose context is a
   beginning of the letters behind the seam (letters beyond the window count as matching). Among the 387,809
   tight words of 12 letters 130,476 are bad, and 601 of them can lie on a closed walk; every closed walk of
   these has at most 5 left-movers for 7 right-movers. With 17 letters: 2,747 windows, at most 5 for 8
   (`thm32_bad_windows_12.txt`, `thm32_bad_windows_17.txt`, `cover_ctx.py`, `max_mean_g.py`).

A ring with more left-movers than that is not such a closed walk, so it has a good place; there the line is
sorted within its credit `4a + 4`, and Lemma 23 gives the bound. QED

The rings that are left out are poor in left-movers: long stretches like `(1;0)(1;1)(1;0)(1;1)...`, where
retyping one right-mover never gives three left-typed tokens in a row, so that no seam exists. They need laps
of left jumps (the mirror image), which is not built.

The same computation was first made with the unchecked search (37.1); the numbers of step 3 came out the same.
Exact solving of the predicted lines on real rings was not possible at these sizes (more than 40 tokens).

### 38.1 More checked searches (2026-11-24, 09:25 UTC)

All with contexts of any depth, no removal of expanded functions, and the check of the invariant at the end
without a failure in the first round.

| letters | engine | functions |
|---|---|---|
| `(1;1)`, `(1;2)`, `(2;0)`, `(2;1)` (mask 30) | two open pairs, zone 14, gadgets of 2 moves, small macro table | 14,487 (6,500 after reduction) |
| `(1;1)`, `(1;2)`, `(2;0)`, `(2;1)`, `(2;2)` (mask 62) | two open pairs, zone 14, gadgets of 4 moves, full macro table | 5,759 |
| five letters without `(1;2)` (mask 59) | no open pairs, zone 16 | 378 (with removal and repair) |
| `(1;0)`, `(1;1)`, `(1;2)`, `(2;1)` (mask 23) | two open pairs, zone 14, gadgets of 2 moves | 3,169 (2,949 with removal and repair) |

So every proper sub-alphabet that was tried is read. The search for all six letters with gadgets of 4 moves is
close to its end (20,411 kept and 917 waiting at 09:24 UTC); its check of the invariant follows.

### 38.2 All six letters: the checked reading search closes (2026-11-24, 19:35 UTC)

**Computed fact, with the invariant checked.** Engine: credit 4 for a letter, start 4, two open pairs, zone 14,
gadgets of 4 moves, full macro table (`PROF_DIRT=2 PROF_GMAX2=4 PROF_GCAP=0 PROF_VLOAN=30 PROF_MINDEP=0
PROF_BACKSUB=0`, arguments `14 10 4 30 4`, binary `profauto9p`). The search over all tight block-free words of
the six letters ends with 21,145 kept functions. The check at the end: 20,004 functions, 82,884 children, none
empty, none that is not above one of the 20,004, start function among them
(`/home/and-l/p26/K2x.out` on the cloud machine). So every word over the full tight alphabet can be read at
width 4. This replaces the retracted 36.1.

Round 0 of the closing (10,550 functions after reduction, seams that pass for every function, all three
residues together):

| retyped right-mover | seams | pass for every function |
|---|---|---|
| `(1;1)` | 120,918 | 82,937 |
| `(1;2)` | 65,439 | 37,522 |
| `(2;0)` | 196,617 | 110,028 |
| `(2;1)` | 275,124 | 134,633 |
| `(2;2)` | 82,017 | 33,219 |

584,589 windows of 10 letters are bad and lie on closed walks, with 0.25 to 2 left-movers for a right-mover.
So round 0 alone gives nothing for all six letters; the covering check with contexts on the 48,554 seams inside
these windows is running (about 8 more hours).

## 39. Theorem 31: five letters, all but `(1;2)`, at width 4 (2026-11-24, 22:15 UTC)

The upper bound for the diameter is still **not** proved.

**Theorem 31 (computer-assisted).** Let `b = 1 mod 3`, `a >= 12` and `4b > 3a`. Every tight ring of type
`(a, b)` whose word does not use the letter `(1;2)` has `d <= floor((ab + 4)/3)`.

It contains Theorems 24, 25, 25b and 29 except for their rings with `4b <= 3a`.

*Proof.* As for Theorem 32 (section 38), with the engine without open pairs (zone 16). All on the cloud
machine `w4dfb`, folder `/home/and-l/p30`, script `vm_run_all.sh`.

1. Reading: the search ends, and the check of the invariant finds no failure: 492 functions, 1,866 children,
   none empty, none that is not above one of the 492. 364 functions after reduction.
2. Round 0: 200,077 of the 251,329 seams pass for every function. 111,961 windows of 10 letters are bad and on
   closed walks, with 0.25 to 1.0714 left-movers for a right-mover.
3. Covering with contexts inside these windows (972 seams, all functions tested, failing contexts listed): of
   913,806 words of 12 letters 910,774 are bad and 843,285 can lie on a closed walk; every closed walk of them
   has at most 0.75 left-movers for a right-mover.

A ring with `4b > 3a` is not such a walk, so it has a good place, and Lemma 23 gives the bound. QED

Check on real rings, made with the table of the unchecked search (37.1), whose round 0 is weaker: 80 random
rings of the types (12,13), (13,13), (14,13), (13,10), (12,10) all have a good place of round 0; 76 predicted
lines solved exactly within the budget, 4 time limits, none over.

### 39.1 Mask 30 after round 0: not enough (2026-11-25, 03:10 UTC)

Letters `(1;1)`, `(1;2)`, `(2;0)`, `(2;1)`, checked search (14,487 functions, 6,500 after reduction), on the
cloud machine. Round 0: 43,127 of 108,690 seams pass for every function; 62,150 bad windows on closed walks, 0.33
to 1.5 left-movers for a right-mover. Covering with contexts on the 12,144 seams inside them: 9,901 seams have
more than 20 failing contexts, and the bad words on closed walks are 185,422 of 12 letters, 950,009 of 14,
11.5 million of 17, always with 0.33 to 1.375 left-movers for a right-mover. So with the weakest functions
nothing is gained for this alphabet. Round 1 (search and 9 letters unfolded inside the 62,150 windows, as for
mask 23 in section 37) is running; log `/home/and-l/p30/a30_r1.log`. The same has to be expected for all six
letters.

### 39.2 Theorem 33: letters `(1;1)`, `(1;2)`, `(2;0)`, `(2;1)` (2026-11-25, 11:50 UTC)

The upper bound for the diameter is still **not** proved.

**Theorem 33 (computer-assisted).** Let `b = 1 mod 3`. Every tight ring of type `(a, b)` over the letters
`(1;1)`, `(1;2)`, `(2;0)`, `(2;1)` has `d <= floor((ab + 4)/3)` if `a >= 12` and `b > a`, or if `a >= 17` and
`3b > 2a`.

*Proof.* As for Theorem 32, on the cloud machine `w4dfb` (`/home/and-l/a30_r1.sh`, folder `/home/and-l/p30`).
Round 0 leaves 62,150 bad windows of 10 letters on closed walks (39.1). Round 1: the search inside these
windows ends and its check finds no failure (2,803 functions, 8,002 children, none empty, none that is not above
a function that is left); 9 more letters are read from them (286,855 functions, 195,665 after reduction). Of
the 12,144 seams inside the windows 2,385 pass for every function; for the others all failing contexts are
listed. Covering with contexts:

| length of the words | in the language | bad | bad on a closed walk | left-movers for a right-mover on closed walks |
|---|---|---|---|---|
| 12 | 349,096 | 276,883 | 81,032 | 0.3333 to 1.0000 |
| 14 | 450,725 | 449,920 | 436,200 | 0.3333 to 1.0000 |
| 17 | 5,000,983 | 4,999,825 | 4,694,848 | 0.3333 to 0.6585 |

A ring with `b > a` (length at least 12) or with `3b > 2a` (length at least 17) is not such a closed walk, so it
has a good place, and Lemma 23 gives the bound. QED

Not done: the mirror side (rings poor in left-movers), as for Theorems 31 and 32.

## 40. Theorem 34: all six letters, rings rich in left-movers (2026-11-26, 09:00 UTC)

The upper bound for the diameter is still **not** proved.

**Theorem 34 (computer-assisted).** Let `b = 1 mod 3`, `a >= 12` and `b > a`. Every tight ring of type `(a, b)`
has `d <= floor((ab + 4)/3)`.

No restriction on the letters: a tight ring uses only the six letters `(1;0)` ... `(2;2)`.

*Proof.* As for Theorems 32 and 33; cloud machines `w4dfb` and `w4dfc`, folder `/home/and-l/p30`.

1. Reading, strong engine (open pairs, `PROF_DIRT=2 PROF_GMAX2=4`, full macro table, zone 14): the search ends
   and its check finds no failure (20,004 functions, 82,884 children, none empty, none that is not above a
   function that is left). 10,550 functions after reduction.
2. Round 0: 398,339 of 740,115 seams pass for every function. 584,589 windows of 10 letters are bad and on
   closed walks (0.25 to 2.0 left-movers for a right-mover).
3. Round 1 inside these windows: search with check, no failure (5,788 functions, 18,045 children); 4 more
   letters read (114,731 functions, 72,582 after reduction). 48,554 seams inside the windows, tested in five
   groups by the last letter: 139 of 3,305, 939 of 17,099, 237 of 5,063, 590 of 9,550, 767 of 13,537 pass for
   every function; for the others all failing contexts are listed.
4. Covering with contexts: of 4,937,120 words of 12 letters 4,113,860 are bad, 1,670,453 on closed walks; of
   14,577,880 words of 14 letters 14,531,704 are bad, 13,419,343 on closed walks. In both cases every closed
   walk of bad words has at most 1.0000 left-movers for a right-mover.

A ring with `b > a` and at least 12 letters is not such a walk, so it has a good place, and Lemma 23 gives the
bound. QED

It contains Theorems 24 to 33 for `b > a` (not their parts with `b <= a`). Open for `b = 1 mod 3`: tight rings
with `b <= a` (bad closed walks exist there at every balance from 0.25 to 1; more letters in round 1 may lower
the 1.0, as 9 letters did for Theorem 33), and the bound `D(n)` itself needs the bonus for `b >= a + 4` only,
which is free here since `X >= ab`.

### 40.1 Length 17 (2026-11-26, 16:25 UTC)

Covering with contexts for words of 17 letters, all six letters, round 1: 309,400,588 words in the language,
309,272,409 bad, 292,735,165 on closed walks (103,692,354 states); every closed walk of them has between 0.25 and
**0.75** left-movers for a right-mover. So Theorem 34 also holds for `a >= 17` and `4b > 3a`:

**Theorem 34'.** Let `b = 1 mod 3`. Every tight ring of type `(a, b)` with `a >= 12`, `b > a`, or with `a >= 17`,
`4b > 3a`, has `d <= floor((ab + 4)/3)`.

## Same-type crossings: model, engine, audits (2026-11-26 and 2026-11-27)

**Status: nothing in this section proves the upper bound.**

### Model

In the line after the laps a row `k` with letter `(h_k; g_k)` has `T - h_k` cells. The old language demanded `h_(k-1) <= g_k + h_k`. Drop this rule. Row `k` then ends beyond row `k-1` exactly when the rule fails, and it has to pass that right-mover as well. This costs one more inversion and brings no extra credit. The final order of the right-movers is the order of the keys `64 (G + c) + 1 + k`, where `G` counts the left-movers read so far and `c` the cells of the row. In the six-letter alphabet the only new pair is `(1;0)` read after `(2;*)`. A row `(1;0)` can overtake several rows `(2;0)`. The word `((2;0)(1;0))^k` has `k(k+1)/2` same-type crossings.

### Engine `profauto10.cpp` (made by `mk_profauto10.py` from `profauto9x.cpp`)

| switch | effect |
|---|---|
| `PROF_CROSS=1` | crossing words are in the language. Rows are ordered by key. An uncrossed pair is an open pair. A complete row leaves the zone only when no remaining or future row ends beyond it. A complete row that left the zone and is overtaken by a new letter is put back |
| `PROF_CROSS=2` | the same machinery with the old language. Regression only |
| `PROF_FRONTSAFE=1` | a deferred front may not touch a token on the left of its first row |
| `PROF_BLOCKS=1` | the triple (three equal skips, zero gaps) is admitted |

Regression: with `PROF_CROSS=2` the dumps for masks 22 and 54 are byte-identical to the old engine. Single-word mode against exact line costs (`cross_check.py`, `segcost2.exe`): 76 of 77 words equal, none below, one unfinished. An earlier version was below the exact cost on the word `1301301` (8 against 9). The cause was a complete row that had left the zone and was overtaken for free. The put-back rule fixed it.

### Negative result

With flat credit `T = 4` per letter and start 4 the reading search with crossings fails for masks 27, 59, 63. First unreadable word for mask 59, read right to left: `(2;0)(1;0)(2;1)(2;2)(2;2)(1;0)(2;0)(1;0)(2;0)(1;0)`. Exact cost 15 moves for 10 letters, 31 inversions of which 7 are same-type, credit 44. So `W = 14 > e - u + 4 = 13`. A gap credit of the opposite sign does not rescue it. Crossing letters need a credit that counts the crossings, or the type bonus `X - ab`.

### Audits of the old theorems

The block rule and the front rule were both untested assumptions of Theorems 31, 33, 34. Reading runs with `PROF_BLOCKS=1 PROF_FRONTSAFE=1`:

| alphabet | functions | children | result |
|---|---|---|---|
| mask 59 | 523 | 2,093 | closed |
| mask 30 | 1,449 | 4,868 | closed |
| mask 63 | 23,029 | 100,371 | closed |

With the front switch alone mask 30 gives 1,449 functions against 1,440 without it. So the published mask 30 run did use front moves that touch tokens on the left. The closing and covering steps for the corrected grammar are in `corr/` and were started on 2026-11-27.

## 41. The riding block: lifting any child word past a moving packet (2026-11-29, 19:00 UTC)

Direction changed on the user's request: lemmas for all sizes, no case sweeps. Codex's frame is the induction from
m to m + 6 sites, whose whole budget is B(m+6) - B(m) = m + 3.

### 41.1 Lemma R (riding block), proved

Setting. A circle of n = m + 3a sites. A block H of 3a tokens occupies consecutive sites. The other m tokens,
read cyclically, are the child. A child letter is a rotation of four cyclically consecutive child tokens:
positive, the first (the pivot) goes behind the other three; negative, the last goes in front.

Statement. Every child word W lifts to a parent word of length |W| + a N, where N is the number of letters of W
whose window has the block strictly inside at the moment they are played. The lift keeps the block on consecutive
sites in its order, acts on the child tokens exactly as W, and at each of the N letters the pivot passes the block
and the block moves one site against the pivot. At the other letters the block does not move.

Proof. Let the window be v0 v1 v2 v3 with the block between v_k and v_(k+1), k = 0, 1, 2, and the letter positive.
The parent holds v0 .. v_k H v_(k+1) .. v3 on 4 + 3a consecutive sites. Let v0 jump a + 1 times over the three
tokens to its right. It ends behind v3 and the 3 + 3a tokens it passed keep their order and each step back one
site. So the parent holds v1 .. v_k H v_(k+1) .. v3 v0: the child letter is done, H is intact and one site to the
left. A negative letter is the mirror image. If the block is not strictly inside the window, the four child
tokens are on consecutive parent sites and the same move is used. QED.

Replay: `corr/riding_block.py 20000 14 1`: 609,426 random child letters, 236,650 passing the block, 0 failures.

Compare Codex's (28): a stationary triple costs 2 per straddling letter and stays put. A riding triple costs 1 and
is carried one site. So a packet that still has to travel d sites gets its travel free from d letters of the child
word, if the child word can be chosen so that the right pivots pass it.

### 41.2 Corollary (exact condition)

Let the parent x have labels l, l+1, .., l+3a-1 in order on sites p, .., p+3a-1. Let W be a child word.
The lift sorts the parent if and only if (i) W brings the child tokens to increasing cyclic order with the block's
gap between l-1 and l+3a, and (ii) nu(W) = l - p modulo n, where nu = (negative minus positive) letters passing the
block. The parent length is |W| + a N(W), and N(W) >= |nu(W)|, with equality when all passes go one way.

### 41.3 The rule "never break a straight block" is not universal (computed, small sizes)

`corr/riding_block_radius.py m a`: shortest block-preserving word (child letters, passes, single tokens passing the
block) for every parent with a straight block, against B_n.

| n | block | parents | block-preserving radius | B_n | parents above B_n |
|---|---|---|---|---|---|
| 11 | 3 | 443,520 | 12 | 11 | 258 |
| 12 | 3 | 4,354,560 | 14 | 13 | 91 |
| 11 | 6 | 1,320 | 14 | 11 | 256 |
| 12 | 6 | 8,640 | 17 | 13 | 1,243 |
| 13 | 6 | 65,520 | 18 | 15 | 8,614 |
| 14 | 6 | 564,480 | 21 | 17 | 53,176 |
| 15 | 6 | 5,443,200 | 22 | 20 | 110,740 |

Worst parents have the block half a turn from home and a child made of reversed runs, e.g. n = 12, block of 3 at
site 6, child line 0 1 2 3 4 8 7 6 5. So an induction step may not commit to keeping a straight six (or even a
straight triple) intact: for the six-block the failures grow with n. For triples the failing share falls
(258 of 443,520, then 91 of 4,354,560) and the excess is one move; whether it disappears for larger n is not known.

### 41.4 Lemma W (waves): formation coupled to live moves, at no waste (2026-11-29, 21:00 UTC)

Setting: three marked right-movers r1, r2, r3 and three marked left-movers l1, l2, l3 of the paired half-turn,
the tokens of three neighbouring original position pairs, standing as l1 r1 l2 r2 l3 r3 on consecutive sites.
In the minimum lift r1 crosses l2, l3; r2 crosses l3 and l1; r3 crosses l1, l2; every marked token crosses every
live token of the other type.

(a) Opening wave. If three live left-movers x y z follow on the right, the turns "r3 over x y z", "r2 over l3 x y",
"r1 over l2 l3 x" give l1 l2 l3 x r1 y r2 z r3. Nine exchanges, all distinct and all needed.
(b) Travelling wave. From x r1 y r2 z r3 followed by live left-movers u v w, the turns "r3 over u v w",
"r2 over z u v", "r1 over y z u" give x y z u r1 v r2 w r3. Nine needed exchanges; two live tokens stay enclosed.
(c) Closing wave. From x r1 y r2 z r3 followed by w l1 l2 (the marked left-movers arriving from the other side),
the turns "r3 over w l1 l2", "r2 over z w l1", "r1 over y z w" give x y z w r1 l1 r2 l2 r3, the final alternation.
(d) The mirror statements hold for the marked left-movers and batches of three live right-movers.
(e) While l1 l2 l3 is a block, a single live right-mover passes it in one turn (Lemma R); the mirror for r1 r2 r3.

Proof: each line is a direct check of three rotations of four neighbouring sites. QED.

So a marked token is crossed at one turn per three exchanges whenever the child word supplies, next to the place,
either a batch of three neighbouring live tokens of the other type or a single one while the marked triple is a
block. This is how the exact lifts found at 14 sites work (10 extra turns: opening wave 3, three mirror jumps 3,
one block pass 1, closing wave 3). It needs the batches at the right times, which is why the exact lift depends
on the child word; with two more turns Codex's (1063) removes the dependence at clean phases.
