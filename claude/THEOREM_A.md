# Two exact families at the top of the wrapped 4-cycle graph

Date: 2026-11-21. Directory `research/wrapped4/claude_2026_11_20/`. Companion to `ANALYSIS.md`.

Both results are rigorous for every size in the stated range. Neither proves the diameter upper bound.
They pin down what a proof must reproduce.

Conventions. Positions `Z_n`, `arr[p]` is the home of the token at position `p`, `rho_b` is `arr[p] = p + b`.
A move rotates four cyclically consecutive positions by one step. Cut `q` separates positions `q` and `q+1`.
`D(n) = floor((floor(n^2/4)+4)/3)`.

## Theorem A (swap family, n = 6M)

Let `n = 6M`, `M >= 2`, `b = 3M`. Call the position triples `(3j, 3j+1, 3j+2)`, `j in Z_{2M}`, cells. For a set
`C` of cells put

    sigma_C = prod_{j in C} (3j, 3j+1),        x_C : arr[p] = sigma_C(p) + b  (mod n).

Then

    d(x_C) = 3M^2 + (|C| mod 2).

Here `D(n) = 3M^2 + 1` and `L(x_C) = 9M^2 - |C|`. So all `2^(2M-1)` elements with `|C|` odd lie at distance
exactly `D(n)`, with deficit `X - L` anywhere from 1 to `2M - 1 = n/3 - 1`, and the waste is

    W(x_C) = 3 d - L = |C| + 3 (|C| mod 2).

In the language of the notes: `q = |C|` defects, `delta = 3`, and `W = q + delta` exactly for odd `q`. The
pairing budget "one unit of waste per defect plus 3" is attained for every odd number of defects up to `n/3`.

### Lower bound

Let a word of `m` moves sort `x_C`. Its lift is a bijection `w` of `Z` with `w(p+n) = w(p) + n`,
`w(p) = arr[p] (mod n)` and `sum_{p<n} (w(p) - p) = 0`. A move at positions `(s, .., s+3)` is the product of the
adjacent swaps at cuts `s, s+1, s+2`, one in each residue class mod 3 because `3 | n`. Hence every class of cuts
receives exactly `m` swaps. A token with displacement `d > 0` crosses every cut between its start and its end
to the right at least once, and each swap carries one token to the right. So for each class `k`

    m >= Phi_k(w) := sum over tokens with d_p > 0 of #{ cut copies of class k in [p, p + d_p) }.

If some `d_p >= n`, then some `d_q < 0`; replacing `(d_p, d_q)` by `(d_p - n, d_q + n)` does not raise the count
at any cut. Likewise for `d_p <= -n`. So it suffices to bound `Phi_k` for binary lifts: `d_p in {e_p, e_p - n}`
with `e_p = (arr[p] - p) mod n`, and exactly `K = sum e_p / n` tokens going left.

For `x_C`: `e = 3M` except `e = 3M + 1` at the first position of a swapped cell and `e = 3M - 1` at its second
position. `K = 3M`, so a binary lift has exactly `3M` right-movers. Count cuts of class 1:

* `e = 3M` covers `M` cuts of each class;
* `e = 3M + 1` starting at a position `= 0 (mod 3)` covers classes `0,1,2,...,0`: `M` cuts of class 1;
* `e = 3M - 1` starting at a position `= 1 (mod 3)` covers classes `1,2,0,...,1,2`: `M` cuts of class 1.

Every right-mover contributes exactly `M`, so `Phi_1 = 3M^2` for every binary lift and `m >= 3M^2`.
Parity: a move is an odd permutation, `sign(rho_b) = (-1)^b = (-1)^M`, so `m = M + |C| (mod 2)`, and
`3M^2 = M (mod 2)`. Hence `m >= 3M^2 + (|C| mod 2)`.

### Upper bound: the tools

Fix a binary lift by choosing which `b` positions hold L tokens (`w(p) = sigma_C(p) + b - n`); the others hold
R tokens (`w(p) = sigma_C(p) + b`). The code of a token is the number of later smaller tokens. The length
`l(w)` is the sum of the codes over one period.

A right jump at `s` moves the token at `s` over the next three. A left jump moves the token at `s+3` over the
previous three. Both are moves.

* (J) If the token at `s` is larger than the next three, the right jump lowers `l` by 3, lowers the code of the
  jumper by 3 and changes no other code.
* (K) If the token at `s+3` is smaller than the previous three, the left jump lowers `l` by 3 and lowers the
  code of each passed token by 1.
* (a) If the token at `s` is larger than exactly two of the next three, the right jump lowers `l` by 1, lowers
  the code of the jumper by 2 and raises the code of the passed larger token by 1.

**Sweep lemma.** If all codes of a degree-zero lift are divisible by 3 and three cyclically consecutive
positions `i+1, i+2, i+3` carry code 0, the lift is sorted by exactly `l/3` moves.

*Proof.* Let `h` be the code at position `i`. If `h = 0`, positions `i, i+1, i+2` are a zero packet. If `h > 0`
then `h >= 3`. A token of code 0 is smaller than everything after it. If the token at `i` were smaller than the
one at `i+1` it would have code 0; if smaller than the one at `i+2`, code at most 1; if smaller than the one at
`i+3`, code at most 2. So it is larger than all three and (J) applies: its code becomes `h - 3` and the zero
packet now sits at `i, i+1, i+2`. Either way the packet moves one step left and divisibility is kept. A full
turn without a jump means all codes are 0, so the lift is an increasing shift of degree zero, the identity.
Each jump lowers `l` by 3. QED

Codes in the lifts below (direct comparison of the integers `w(p)`):

* a normal R token has code `b` (all L tokens of one period follow it and are smaller);
* a normal L token, and the first token `Z_j` of a swapped cell taken as L, have code 0;
* the second token `A_j` of a swapped cell taken as R (with `Z_j` as L) has code `b - 1`: it is not inverted
  with the next copy of `Z_j`.

### Upper bound: the gadgets

**Pair gadget.** Swapped cells `j1` and `j2 = j1 + s` with no swapped cell strictly between. Types: `Z_j1`,
`Z_j2` are L, `A_j1`, `A_j2` are R, every token at positions `3 j1 + 2, .., 3 j2 - 1` is L. The token `A_j1`
makes `s` right jumps. The first `s - 1` pass three L tokens and are perfect (J). The last one passes an L
token, `Z_j2` and `A_j2`; `A_j2` is larger, so it is a jump of type (a). Afterwards

    code(A_j1) = b - 1 - 3(s-1) - 2 = b - 3s,      code(A_j2) = b,

and positions `3 j1, 3 j1 + 1, 3 j1 + 2` carry three tokens of code 0. Cost: `s` moves, length drop `3s - 2`.
Number of L tokens used: `3s`.

**Lone gadget.** A swapped cell `l` whose predecessor cell `l - 1` is not swapped. Types: all three tokens of
cell `l` are L (this lift has length `L(x) + 2`: `Z_l` and `A_l` are inverted), the tokens at `3l - 2, 3l - 1`
are R. Values: `A_l = 3l - b`, `Z_l = 3l + 1 - b`, the two R tokens `3l - 2 + b`, `3l - 1 + b`.

1. Left jump of `A_l` over the positions `3l - 2, 3l - 1, 3l`. `A_l` is the smallest of the four, so this is
   (K). The two R tokens now have code `b - 1`, and `Z_l` has code 0.
2. Right jump of the R token now at `3l - 1` over the other R token, `Z_l`, and the L token of position
   `3l + 2`. Exactly one of them is larger, so this is (a): the codes become `b - 3` and `b`.

Cost: 2 moves, length drop 4. L tokens used: 3. All codes in the gadget are divisible by 3 afterwards.

Why two moves are needed and why they look like this: with all other codes divisible by 3, a single token of
code `= 2 (mod 3)` cannot be repaired by one or two wasteful jumps acting on residues directly. The first move
is perfect only in the longer lift; in the minimal lift it lowers the length by 1. It converts the defect into
two adjacent tokens of residue 2, which the second move pairs off.

### Upper bound: assembly

Let `r = |C|`, cells `c_0 < .. < c_{r-1}` in cyclic order, gaps `g_i = c_{i+1} - c_i >= 1`, `sum g_i = 2M`.

*Even r.* Pair the cells consecutively. The two alternating pairings have span sums adding to `2M`; take the
one with `sum s <= M`. It forces `3 sum s <= b` L tokens. Give the remaining L types to free tokens (for
`r = 0`, to `b` consecutive positions). Apply the pair gadgets, then the sweep. Moves:

    sum s + (9M^2 - r - sum (3s - 2)) / 3 = 3M^2.

*Odd r.* Choose a lone cell `c_i` with `g_{i-1} >= 2` and pair the others consecutively after it,
`(c_{i+1}, c_{i+2}), .., (c_{i+r-2}, c_{i+r-1})`, with span sum `a_i = g_{i+1} + g_{i+3} + .. + g_{i+r-2}`.
The gadgets occupy disjoint position ranges. The L quota needs `3 + 3 a_i <= 3M`.

**Selection lemma.** For odd `r < 2M` there is an `i` with `g_{i-1} >= 2` and `a_i <= M - 1`.

*Proof.* `a_i + a_{i+1} = 2M - g_i`, because the two sums together contain every gap except `g_i` once. Some
gap is at least 2; take `i_0` with `g_{i_0 - 1} >= 2`. If `a_{i_0} <= M - 1` we are done. Otherwise look at
`a_{i_0+1}, a_{i_0+3}, .., a_{i_0+r} = a_{i_0}`. The first term is at most `M - g_{i_0} <= M - 1` and the last is
at least `M`. Take the first `t >= 1` with `a_{i_0+2t+1} >= M > a_{i_0+2t-1}` and put `k = i_0 + 2t`. Then
`a_{k+1} - a_{k-1} = g_{k-1} - g_k > 0`, so `g_{k-1} >= 2`, and `a_k = 2M - g_k - a_{k+1} <= M - 1`. QED

Give the remaining `3(M - 1 - a_i)` L types to the free positions following cell `c_i`. If `r = 1` this puts
three L tokens at `3 c_i + 3, 3 c_i + 4, 3 c_i + 5` (here `M >= 2` is used); otherwise a pair gadget leaves a
zero packet. The lift has length `9M^2 - r + 2`. Apply the lone gadget, the pair gadgets, then the sweep:

    2 + sum s + (9M^2 - r + 2 - 4 - sum (3s - 2)) / 3 = 3M^2 + 1.

This proves Theorem A.

### Machine checks

* `swap_family.py` builds the word for every `C`, asserts every length change (`-3` or `-1` as claimed), that
  all codes are divisible by 3 before the sweep, and replays the word on the permutation with literal moves.
  Counts of sets checked are in `ANALYSIS.md`, section 5.
* The exact `n = 12` table gives `d = 12 + (|C| mod 2)` for all 16 sets.
* The exact search gives 28, 27, 28, 27, 28, 27 at `n = 18` and 49, 48, .. at `n = 24` for `C = {0, .., r-1}`.

## Theorem B (class-rotated rotations, 3 | n): a lower bound that breaks the per-offset formula

Let `n = 3m`, `b = 2 (mod 3)`, `a = n - b`, and let `gamma` shift the positions `= 1 (mod 3)` by one cell
(`p -> p + 3`) and fix the others. Put `y_b : arr[p] = gamma(p) + b (mod n)`. Then

    d(y_b) >= (a - 1)(b + 1) / 3.

*Proof.* `e_p = b` off class 1 and `b + 3` on class 1, so `K = b + 1` and every binary lift has `a - 1`
right-movers. Write `b = 3u + 2`. A right-mover starting in class 0 covers classes `0,1,2,..,0,1`; in class 2
it covers `2,0,1,..,2,0`; in class 1 with `e = 3(u+1) + 2` it covers `1,2,0,..,1,2`. In all three cases it
covers exactly `u + 1` cuts of class 0. Hence `Phi_0 = (a - 1)(u + 1)` for every binary lift. QED

Consequences.

* When `m <= b + 1`, `y_b` lies in `Adm(a, b)` (its admissible interval is `[b, b+3]` or `[b, b]`). For
  `a >= b + 6` the bound exceeds `floor((ab + 4)/3)`. So **the per-offset radius formula is false for every such
  grid**, for example `(13,5)` at `n = 18`, `(16,8)` at `n = 24`, `(19,11)` at `n = 30`. At `a = b + 5` the bound
  equals the formula and parity can add one: this is exactly what happens for 90 elements of the `(10,5)` grid
  at `n = 15` (distance 19 against 18).
* The diameter conjecture is not affected: `(a-1)(b+1)/3 <= floor(n^2/4)/3`, with equality only for
  `b + 1 = n/2`, where the bound is `D(n) - 1`.
* Exact values found by search are listed in `ANALYSIS.md`, section 5.

Reading for the proof programme: a statement of the form "every element of `Adm(a,b)` is within
`floor((ab+4)/3)`" can only be true near the diagonal, about `|a - b| <= 4`. An induction that lowers `b` with `a`
fixed leaves that window. What survives in all exhaustive data is the bound at the admissible offset closest
to `n/2` (see `ANALYSIS.md`, section 3).

## Proposition C (two colourings at doubly aligned offsets)

Let `3 | a` and `3 | b`, `n = a + b`. Let `P` be a set of `q <= min(a,b)` pairwise non-adjacent cuts with
`q = 0 (mod 3)`, listed cyclically as `p_0 < .. < p_{q-1}` with gaps `g_t >= 2`, and
`x_P = rho_b * prod_{p in P} (p, p+1)`.
Then `L(x_P) = ab - q`, and:

**If `d(x_P) = L/3`, there are integers `0 <= u_t <= g_t - 2` with `sum u_t = b - q` such that each residue
class mod 3 contains exactly `q/3` of the numbers `p_t`, and exactly `q/3` of the numbers `p_t + j_t`, where
`j_0 = 0` and `j_{t+1} = j_t + 1 + u_t`.** If no such choice exists, `d(x_P) >= L/3 + 2`.

*Proof.* A word of length `L/3` lowers the length of its lift by 3 at every move, so the lift has length `L`.
For any lift, the length is at least the total rightward displacement. A lift with a lap, or a binary lift in
which some first token `Z_t` (`e = b+1`) goes right or some second token `A_t` (`e = b-1`) goes left, has
rightward displacement larger than `ab - q`. So the lift is binary with every `Z_t` left, every `A_t` right, and
`b - q` of the free tokens left; let `u_t` be the number of those in gap `t`.

In such a lift every right-mover R is inverted with every left-mover L of the following period, except `A_t`
with the next copy of `Z_t`. That is `ab - q` pairs, hence all inversions. No two R tokens and no two L tokens
are inverted, and a move that removes three inversions creates none, so this stays true. Therefore a move is
either one R token passing three L tokens that are consecutive in the order of the L tokens, or one L token
passing three consecutive R tokens. Number the R tokens cyclically by `i in Z_a` and the L tokens by `j in Z_b`.
Because `3 | a` and `3 | b`, both `i + j` and `i - j` are well defined mod 3 on pairs, and every move removes
one pair of each value of `i + j` and one pair of each value of `i - j`. The full set of `ab` pairs is
balanced for both. Hence the `q` missing pairs must be balanced for both.

The missing pair of defect `t` is `(A_t, Z_t)`. If `i_t` right-movers and `j_t` left-movers precede `Z_t`, then
`i_t + j_t = p_t`, so the first colour is the class of `p_t` and the second is the class of
`i_t - j_t = p_t - 2 j_t = p_t + j_t (mod 3)`. Between consecutive defects there are `Z_t` and `u_t` free
left-movers, so `j_{t+1} = j_t + 1 + u_t`. QED

Remarks.

* The first condition is class flow for words without waste. The second is new. A gap `g_t = 2` forces
  `u_t = 0`, so `p_{t+1} + j_{t+1} = p_t + j_t + 3`: **two swaps at gap 2 always share their second colour.**
  For `q = 3` this alone rules out a word of length `L/3`.
* The condition is necessary, not sufficient. It decides every three-swap pattern in the `6 x 6`, `9 x 6` and
  `9 x 9` grids (7, 12 and 19 patterns) and the six-swap pattern in `6 x 6` (`second_colouring.py` against the
  exact distances from `gap_patterns.py`). For six swaps in `9 x 9` all 50 patterns have `d = L/3 + 2`; the
  condition blocks 48 of them, and `(2,3,2,3,2,6)` and `(2,3,2,3,5,3)` pass both colourings and still have no
  word of length `L/3`. So a third obstruction exists.
* "Doubly aligned" in the notes is exactly `3 | a` and `3 | b`. The second colouring is the extra obstruction
  that lives there.
* The argument uses that the word is perfect. For `L = 1, 2 (mod 3)` an optimal word has one or two imperfect
  moves or follows a lift two units longer, and I have not worked out the corresponding conditions. Three
  five-swap patterns at `n = 18` with unexplained excess are waiting for that (`ANALYSIS.md`, section 5).
