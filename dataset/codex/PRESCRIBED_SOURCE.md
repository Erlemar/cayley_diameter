# Prescribed source residues and explicit charged sorting words

The source construction here is exact, including background positions used
by the prefix. This supplies the missing source-to-tail linkage for three
local charged subcases. Arbitrary nonlocal charge routing remains open.

Use the notation of `RESIDUE_CAPACITY.md`: `p=rho_b sigma`, `n=a+b`,
`3|b`, ordinal support `tau`, gaps `g`, ordinary L quota `v=b-A`,
marked constants `h_i=e_i+v[tau(i)<i]`, and minimum length `L=ab-q`.

## Exact source assignment with prescribed residues and count bounds

Prescribe any marked residue vector `r_i` in `{0,1,2}`. Since
`c_i=h_i+Z_tau(i)-Z_i`, its cycle equations are

\[
z_{\tau(i)}-z_i=r_i-h_i\pmod3.
\]

They are consistent exactly when

\[
\sum_{i\in C}r_i=-\rho_C\pmod3
\quad\hbox{for every cycle }C.
\tag{1}
\]

As before, fix `z_0=0` and enumerate one free phase on every other cycle.
Let `lambda_i` be the resulting least gap residues. Now prescribe actual
count intervals `l_i<=ell_i<=u_i`, with `0<=l_i<=u_i<=g_i`. The first
permitted count and triple capacity are

\[
\lambda'_i=l_i+(\lambda_i-l_i)\bmod3,\qquad
C'_i=\left\lfloor\frac{u_i-\lambda'_i}{3}\right\rfloor.
\]

**Source theorem.** A source with these marked residues and intervals
exists if and only if some cycle phase satisfies

\[
\lambda'_i\le u_i\quad\hbox{for all }i,\qquad
0\le\frac{v-\sum_i\lambda'_i}{3}\le\sum_i C'_i.
\tag{2}
\]

Proof: every permitted count is `lambda'_i+3k_i`, with
`0<=k_i<=C'_i`; the remaining total is an integer that can be distributed
among these intervals exactly when (2) holds. Necessity follows by reducing
any actual source counts modulo three. Its cumulative residues solve (1),
so they occur in the phase search.

Disjoint sets of background positions can be reserved without another hidden
constraint. If gap `i` contains `s_i` required L cells and `t_i` required
R cells, put `l_i=s_i` and `u_i=g_i-t_i`. Once the count fits, include the
required L cells, exclude the required R cells, and fill the unused quota
among the remaining cells. Moving L cells within a gap leaves every marked
code unchanged. All R backgrounds have code `b`, and all L backgrounds
have code zero. The ordinary source has degree zero, displacement range
at most `n`, and minimum length `ab-q`.

`prescribed_source.py` implements this criterion without an ordinal atlas.
`source_for_residues` returns the actual affine labels and codes.

## One cycle with charge congruent to one

Suppose exactly one cycle has `rho_C=1 mod3`, and every other cycle has
charge zero modulo three. Choose any point `i` of the bad cycle, and let
its physical cell be `t`. Require the gaps immediately before and after
it to have at least two backgrounds. Prescribe residue two at `i` and
zero at every other marked point. Reserve L at `t-1,t+1,t+2` and R at
`t-2`, with all cells interpreted cyclically.

These reservations amount to a left-gap interval `[1,g_left-1]`, a
right-gap interval `[2,g_right]`, and unrestricted other gaps. Require
the exact source test (2); the gap lengths alone do not imply it.

The actual five-cell outgoing code window is

\[
(b,0,C,0,0),\qquad C\ge2,\quad C=2\pmod3.
\]

More generally let its head be any `A>=3` divisible by three. Three left
jumps, at starts `t-2,t-1,t-2`, give the exact code updates

\[
(A,0,C,0,0)
\longmapsto(1,A-1,0,C-1,0)
\longmapsto(1,1,A-2,0,C-2)
\longmapsto(0,0,0,A-3,C-2).
\tag{3}
\]

Their length drops are `-1,-1,-3`, so the prefix wastes exactly four
crossings. Every other outgoing code is unchanged. The output contains
a zero packet, and every code is divisible by three. Thus the perfect
finisher gives

\[
\boxed{d_4(p)=g(L)=\frac{L+4}{3}\le D(n).}
\tag{4}
\]

Here `q=1 mod3`, so `L=2 mod3` and this is precisely the crossing/parity
lower bound. The budget is uniform: write `q=3k+1`, `k>=0`; the word has
`ab/3-k+1` moves, at most `floor(X/3)+1<=D(n)`.

The local word is Claude's odd-charge correction. The full code update,
arbitrary-height proof, pinned source, and finisher linkage are established
here. The carrier need not be a pure R-type token: the proof uses its
actual outgoing code and works with within-class inversions.

## A pair of residue-two carriers across a background gap

This applies either to two cycles with charge one modulo three, or to one
cycle with charge two modulo three, with all remaining cycles compatible.
Choose two neighboring points in the ordinal support. They must lie in the two
different bad cycles in the first case, and in the same bad cycle in the
second. Prescribe residue two at both and zero elsewhere.

Let their intervening gap have `d>=0` backgrounds. Reserve all of them
as L, an L background just before the first carrier, and two L backgrounds
just after the second. The preceding gap must have at least one background
and the following gap at least two. Require (2) with the intervening
count fixed at `d` and lower counts one and two in the outer gaps. No R
bank is needed. The first carrier's actual code `U` is at least `d`: all
L backgrounds in its following gap contribute to its outgoing code.

The source window has codes `(0,U,0^d,V,0,0)`, with `U,V>=2`, both two
modulo three. Perfectly advance `U` through `floor(d/3)` zero triples;
its remaining code is still positive and two modulo three. For a remaining
gap of zero, two right jumps give

\[
(0,U,V,0,0)\longmapsto(0,0,0,U-2,V-2).
\tag{5}
\]

If `U<=V`, the length drops are `-1,-3`; if `U>V`, they are `-3,-1`.
Divisibility makes the strict difference in the second case at least
three. For a remaining gap of one, two right jumps at successive starts
give `(0,0,0,U-2,0,V-2)`. For a gap of two, a right jump at `U` either
normalizes both carriers immediately or is perfect and leaves an adjacent
pair for the two-jump rule. Full inequalities and updates are in
`zero_corridor_review/ZERO_CORRIDOR.md`. No carrier ordering hypothesis
is needed. Total waste is two and the prefix creates its own packet.
Since `q=2 mod3`,

\[
\boxed{d_4(p)=g(L)=\frac{L+2}{3}\le D(n).}
\tag{6}
\]

The same argument gives the upper budget `ab/3-k` when `q=3k+2`.

## One cycle with charge congruent to two

Suppose exactly one cycle has charge two modulo three and all others are
compatible. Put residue one at a selected marked carrier and zero
elsewhere. Reserve two R backgrounds immediately before the carrier and
four L backgrounds immediately after it. Require (2) with left upper
count `g_left-2` and right lower count four.

The seven-cell code pattern is `(b,b,C,0,0,0,0)`, with `C=1 mod3`.
A perfect left jump moves the first following zero across the three
positive codes. If `C>1`, the new `C-1` is a positive multiple of three;
move it perfectly right over the next zero triple. The remaining first
five codes are `(0,b-1,b-1,0,0)`. Apply (5).

The resulting packet and all codes are divisible by three. Total waste
is two, so (6) again gives the exact distance and global allowance. The
general code-only gadget also works with only two following zeros when
`C=1`; the background-reservation constructor here uses the seven-cell
condition. Full local updates and independent affine tests are in
`charge_gadget_review/GADGETS.md`.

## An infinite central cycle/transposition family

For each integer `k>=1`, let a forward ordinal cycle have size `3k+1`
and put a transposition after it in circular order. There are `m=3k+3`
marked points. Set

\[
n=12k+6,\qquad a=b=6k+3,
\]

and make every gap two except the final gap, which is `3k-1`.
The charges are `(3k,1)` and `q=3k+1`.

Choose L counts one in the gap before the first transposition point,
two in that point's following gap, and `3k-1` in the final gap; all
other counts vanish. They sum to `v=3k+2`. All ascending points of the
forward cycle have code zero, its last point has code `3k+3`, and the
two transposition points have codes `2,6k`. Every other code is either
zero or `b`. The first transposition point supplies (3).

Consequently

\[
\boxed{d_4(p_k)=12k^2+11k+4=D(12k+6)-k.}
\tag{7}
\]

This covers unbounded cycle size with one bad-charge cycle; the `k=1`
case is a cycle-four/transposition input on eighteen cells.

## An infinite central forward-cycle family of charge two

For `k>=0`, take a forward cycle on `m=3k+3` marked points, and set

\[
n=12(k+1),\qquad a=b=6(k+1).
\]

Use gaps `(4,2,3,...,3)`. Put four L backgrounds in gap zero, three in
each of gaps `2,...,k+1`, and none elsewhere. Their total is `v=3k+4`.
The marked codes are exactly these gap counts. The first is four; every
other marked code is divisible by three. The final gap supplies two R
heads, so the seven-cell gadget applies across the cut.

Here `q=3k+2`, and the exact distance is

\[
\boxed{d_4(p_k)=12(k+1)^2-k=D(12(k+1))-(k+1).}
\tag{8}
\]

## Validation and remaining quantifiers

`verify_prescribed_source.py` enumerates physical winding assignments to
check all possible marked residue targets in bounded source domains. It
then constructs and independently replays the full charged words on
literal periodic labels, including every nonperfect prefix comparison,
the tail's perfect moves, the affine identity endpoint, and the physical
lower/global upper budgets. Its report is
`prescribed_source_verification.json`.

The gadget review independently checked 2,138 genuine affine sources,
including wrapped starts and unrelated positive codes. That check alone
does not establish physical optimality; the ordinary minimum source in
the construction above supplies that missing hypothesis. The arbitrary-gap
extension separately passed 1,164 affine source checks and 14,413 full-word
moves, including gaps through sixty and wrapped windows. Its application
to actual ordinary minimum sources is checked by the parent verifier.

The all-size statements are conditional on (1), (2), and the stated local
geometry. No universal feasibility is inferred from a successful finite
sample. More than two bad cycles, carriers separated by other marked points
without a suitable single-cycle gadget, and sources failing the exact count test still need
additional constructions. The full diameter upper bound remains open.
