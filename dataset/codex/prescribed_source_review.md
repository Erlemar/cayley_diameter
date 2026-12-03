# Independent review of prescribed sources and charged words

Reviewed by the capacity_proof_audit subagent, 2026-11-20.

**Verdict:** the prescribed-residue boxed source theorem and all three
written source-to-prefix-to-tail constructions are sound. Both explicit
central infinite families have the stated exact distances. I found no
counterexample or implementation defect in their actual callers.

Audited source: `prescribed_source.py`, SHA-256
`9b14c063159833fca6547c18f021de524e06e11830031171f9902230d73a6aab`.
The preceding audit covers its ordinary minimum-lift and code dependencies.

## Prescribed-source quantifiers and placement

The equations are `z_tau(i)-z_i=r_i-h_i mod3`. They are consistent exactly
when each cycle's prescribed residue sum is `-rho_C mod3`. Fixing the
phase of the cycle containing point zero is necessary because the actual
cumulative L count there is zero, and loses no possible assignment.

For a fixed phase, `lambda'_i=l_i+((lambda_i-l_i) mod3)` is precisely the
least count at least `l_i` in the required residue class. Every permitted
count is `lambda'_i+3k_i`, with `0<=k_i<=C'_i`. Their bounded integer sums
fill the whole interval `0..sum C'_i`. This proves both directions of the
source theorem and the validity of the greedy allocation.

`prescribed_counts` intentionally supplies one count allocation per feasible
phase, not every allocation. That is enough here: each charged gadget works
for every possible positive carrier height in its advertised residue class.
No untested carrier-height or carrier-order condition filters out another
allocation from the same feasible phase.

`pinned_sources` correctly rejects intersecting L/R reservations and marked
cells, counts the reservations in their actual physical gaps, includes each
required L cell, excludes every required R cell, and fills exactly the
remaining count. Cyclic reservations are reduced modulo the period. The
source materialization then checks degree zero, the bounded displacement
range, the actual marked residues, and exact affine length `ab-q`.

The proof paragraph about reserving cells should explicitly say that the L
and R reservation sets are **disjoint and contain only backgrounds**. These
hypotheses are already enforced in the implementation and guaranteed by the
three gadgets' geometry. Without them, interval counts alone could pass
while one cell was simultaneously required to be L and R.

The permutation and carrier cell both use the symbol `p` in the proof. Using
`t` for the carrier cell would avoid ambiguity in subsequent `d_4(p)` formulas.
These are precision improvements; they do not change the audited callers.

## One charge-one cycle

The prescribed residue two on the selected cycle has the correct cycle sum;
all remaining prescribed residues vanish. The adjacent gap hypotheses make
the five reserved cells distinct background/carrier positions. The actual
head code is `b>=3`, the carrier code is positive and two modulo three, and
the remaining three local codes vanish.

For arbitrary `A>=3,C>=2`, the three left jumps have code states

\[
(A,0,C,0,0),\quad
(1,A-1,0,C-1,0),\quad
(1,1,A-2,0,C-2),\quad
(0,0,0,A-3,C-2).
\]

All comparison signs follow from these inequalities; no pure R-type carrier
or upper bound on `C` is needed. Their length changes are `-1,-1,-3`.
Hence the prefix has waste four and creates the required leading packet.
Other codes were divisible by three and are untouched.

With `q=3k+1`, the minimum length has `L=2 mod3`. The complete count is
`(L+4)/3=g(L)=ab/3-k+1`, including the required move parity. Since
`ab<=X` and `D(n)>=floor(X/3)+1`, the global allowance follows.

## Two residue-two carriers

Two charge-one cycles each receive residue two, or one charge-two cycle
receives two such residues. Both choices have the correct cycle sums.
The pinned gap geometry supplies exactly `(0,U,V,0,0)` with `U,V>=2`.

If `U<=V`, the first right jump gives
`(0,V+1,0,0,U-2)` with change `-1`; the next is perfect and gives
`(0,0,0,U-2,V-2)` with change `-3`.

If `U>V`, the common residue makes `U>=V+3`. The first jump gives
`(0,V,0,0,U-3)` with change `-3`; the next has one non-inverted pass,
and gives the same final state with change `-1`.

Thus no ordering hypothesis is hidden. The packet is created, all codes
become divisible by three, and total waste is two. Here `q=3k+2`, so
`L=1 mod3` and `(L+2)/3=g(L)=ab/3-k<=D(n)`.

## One charge-two cycle

The one prescribed residue-one carrier has the correct cycle sum. Two
reserved R heads and four reserved L followers give
`(b,b,C,0,0,0,0)`, with `C>=1,C=1 mod3`.

The first left jump is perfect and gives
`(0,b-1,b-1,C-1,0,0,0)`.

- If `C=1`, the adjacent-pair gadget applies immediately to the first
  five entries. Its output is `(0,0,0,b-3,b-3,0,0)`.
- If `C>=4`, the positive multiple `C-1` jumps perfectly over the next
  zero triple. The adjacent-pair gadget then gives
  `(0,0,0,b-3,b-3,0,C-4)`.

The local code windows are distinct under the reserved geometry. Both
branches create a packet and spend waste two; the complete count is the
same exact `g(L)=(L+2)/3` and fits the global budget.

For all three constructions, the source is minimum before the prefix.
The post-prefix lift need not separately be proved physically minimum:
the explicit full word and the initial physical lower bound already give
the claimed equality. `finish_prefix` checks the endpoint, waste, parity
lower count, packet, and global allowance on the actual source.

## Explicit central families

For the forward cycle plus transposition, the two cycle blocks are
noncrossing. Their charges are `(3k,1)`, `A=3k+1,D=2`, and `v=3k+2`.
The displayed L counts `1,2,3k-1` fit the indicated three gaps and sum
to this quota. They give marked codes zero on all forward ascending points,
`3k+3` on the last forward point, and `2,6k` on the transposition points.
The selected carrier therefore satisfies the charge-one gadget exactly.
With `a=b=6k+3` and `q=3k+1`,

\[
(ab-q+4)/3=12k^2+11k+4=D(12k+6)-k.
\]

The proof works for every integer `k>=1`, without relying on the tested
finite range or a protected-prefix atlas.

For the forward charge-two family, `m=3k+3`, `q=3k+2`, and
`v=3k+4`. The displayed counts are four in gap zero and three in each
of `k` other selected gaps; they total `v`. A forward cycle's marked codes
equal these gap counts. Hence the first carrier has code four, all others
are divisible by three, and the untouched final gap supplies two R heads.
The charge-two gadget applies across the cut. For every `k>=0`,

\[
(ab-q+2)/3=12(k+1)^2-k=D(12(k+1))-(k+1).
\]

The gap totals and both class sizes give precisely the advertised periods
in both families.

## Validation scope and remaining work

The completed parent report records 64 literal source models, 21,024
prescribed-residue comparisons, 437 successful sources, and 227 full charged
words with 18,356 moves. Of these, 62 prefixes cross the cyclic cut. The
source hash matches the audited version. I inspected that report and the
independent verifier; I did not duplicate its broad suite.

The conclusions remain conditional on actual source feasibility and the
specified geometry. They cover neither arbitrary numbers of separated bad
cycles nor every source that fails the boxed test. The full diameter upper
bound remains open.

The independently derived `separated_pair_prefix` is a possible additional
extension: `(0,U,0,V,0,0)` maps to `(0,0,0,U-2,0,V-2)` with waste two, in both
carrier code orders. Reserving the middle background as L would extend the
gap-zero pair geometry to gap one. This is separate from the three currently
written and audited source callers.
