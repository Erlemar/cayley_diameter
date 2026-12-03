# Global source-interface audit

The affordable aligned selector and the new ordinary-source constructions
cannot yet be composed into an arbitrary-input upper proof. There are two
separate issues:

1. The selector's nonordinary branch changes marked winding bits and can
   give different background codes and fixed promoted marked residues.
2. Even in the ordinary branch, the selector's deterministic tie choice can
   have fixed-lift distance greater than `D(n)`. A sorting proof must select
   the source and word jointly.

These are source-interface results. The full diameter upper bound remains
unproved.

## What the aligned selector actually establishes

For a physical permutation `p`, the existing theorem chooses `3|b`,
`|n-2b|<=3`, sets `sigma_i=(p_i-b) mod n`, and selects the `b` largest
linear displacements `delta_i=sigma_i-i`. With selection bits `B_i`, it
forms

\[
w_i=\sigma_i+b-nB_i,\qquad \sum_iB_i=b.
\]

The resulting lift has degree zero, projects to `p`, has every individual
displacement strictly between `-n` and `n`, and has affine length
`E<=X=floor(n^2/4)`. Thus `g(E)<=D(n)`.

This is a binary-length budget theorem. It does not imply that the
displacement **range** is at most `n`, that the lift is physically minimum,
or that its fixed-lift sorting distance is at most `D(n)`. The selected
offset `b` is not necessarily the actual maximum displacement or maximum
outgoing code.

No change to the existing footrule or maximum-cut proofs is required for
this audit; the distinction concerns the next sorting step.

## A complete three-branch classification of the selector

Let `A` and `D` count ascending and descending nonfixed points of `sigma`;
let `N_bg=n-A-D` count its fixed backgrounds, and set `a=n-b`.
Ascending displacements are positive, background displacements are zero,
and descending displacements are negative. Ranking them proves:

**Ordinary branch:** if `A<=b` and `D<=a`, the selector chooses every
ascending mark, no descending mark, and exactly `b-A` backgrounds. Its
marked bits are the ordinary bits `[sigma_i>i]`; the ordinary minimum-lift
and length formulas apply. Background selection among zero-displacement
ties remains free.

**High branch:** if `A>b`, all `b` selected points are ascending marks.
Exactly `A-b` ascending marks remain unshifted. No descending mark or
background is shifted; every background is R, and its L quota is zero.

**Low branch:** if `D>a`, the selector chooses every ascending mark and
every background, then shifts exactly `D-a` descending marks. There are
no unshifted ascending marks; every background is L.

The high and low cases cannot coexist because `A+D<=a+b`. These three
cases are exhaustive. The universal promoted branch is consequently
one-sided, rather than an arbitrary mixed promotion model.

In the ordinary branch, the selector's tie choices are exactly choices
among fixed background cells. In a promoted branch, background colors
are forced and tie choices occur among marked points. Changing those
marked bits changes their pair codes and impurity intervals.

## Why ordinary alignment fails throughout a near-rotation regime

**Proposition.** Suppose `p=rho_s eta`, where `eta` changes `m_0` cells and

\[
0<s<n,\qquad m_0<\min(s,n-s).
\]

Then no offset `b!=s`, `0<b<n`, has feasible ordinary marked/background
quotas for `sigma_b=(p-b) mod n`. The conclusion holds after any cyclic
change of the cut.

If `b<s`, the undeformed baseline is rotation `rho_(s-b)`, with
`A_0=n-s+b` ascending entries. Changing at most `m_0` entries gives
`A_b>=n-s+b-m_0>b`, violating the ordinary condition `A_b<=b`.

If `b>s`, the baseline rotation is `rho_(n+s-b)`, with
`D_0=n+s-b` descending entries. Hence
`D_b>=n+s-b-m_0>n-b`, violating `D_b<=n-b`.

A cyclic relabeling leaves the baseline rotation counts and the number
of modified entries unchanged, proving the cut-independent statement.

Thus if `3` does not divide `s`, no aligned ordinary source exists for
this entire regime. Inversion or reflection replaces `s` by `n-s`;
when neither is divisible by three, these symmetries cannot repair
the ordinary alignment issue. This includes the central `n=22,s=11`
case and its small-support defects.

The existing stability theorem makes this relevant to the unresolved high
band. If `Delta=X-L(p)` and `Delta_s=X-s(n-s)`, it supplies a decomposition
with `m_0<=2c(eta)<=2(Delta-Delta_s)`. Whenever
`2(Delta-Delta_s)<min(s,n-s)` and `3` does not divide `s`, that decomposition
lies in the excluded ordinary-alignment regime. Fixed small-deficit layers
at sufficiently large periods therefore genuinely require the promoted
interface when their nearby rotation offset is unaligned.

## Exact codes for arbitrary marked bits

Let `sigma` permute nonfixed marked points `x_0=0<...<x_(m-1)` by ordinal
derangement `tau`, and fix the backgrounds. Choose arbitrary binary marked
bits `beta_i`. Put

\[
S=\sum_i\beta_i,\quad v=b-S,
\quad \#R=a-m+S,\quad\#L=v.
\]

Both background quotas must be nonnegative. Assign marked labels
`x_tau(i)+b-n beta_i`, R background labels `j+b`, and L labels `j-a`.

Let `e_i` be the outgoing marked-pair code computed from the chosen bits:
use the period-`m` degree-zero lift

\[
\tau(i)+S-m\beta_i.
\]

This is generally **different** from the ordinary marked-only code formed
with the ascent count and ordinary bits. Let `Z_i` count L backgrounds
before `x_i`, and let `H_i^+` count all backgrounds strictly between
`x_i` and `x_tau(i)` for an ascending mark.

The marked outgoing code is exactly

\[
c(x_i)=
\begin{cases}
e_i+Z_{\tau(i)}-Z_i+v(1-\alpha_i),
 &\beta_i=\alpha_i,\quad\alpha_i=[\tau(i)>i],\\
e_i+v+H_i^+,
 &\alpha_i=1,\ \beta_i=0,\\
e_i,
 &\alpha_i=0,\ \beta_i=1.
\end{cases}
\tag{1}
\]

For a background position `j`, define the interval counts

\[
F(j)=\#\{i:\tau(i)>i,\ \beta_i=0,\ x_i<j<x_{\tau(i)}\},
\]
\[
G(j)=\#\{i:\tau(i)<i,\ \beta_i=1,\ x_{\tau(i)}<j<x_i\}.
\]

Then

\[
\boxed{c_R(j)=b+F(j),\qquad c_L(j)=G(j).}
\tag{2}
\]

These counts are constant within each physical background gap.

### Proof and relation to existing growth formulas

For an ordinary ascending mark, outgoing background inversions are exactly
the L backgrounds in its forward interval. For an ordinary descending
mark, they are the L backgrounds outside its backward interval. An
unshifted ascending mark crosses every L background once, and every
background inside its forward interval once more. A shifted descending
mark has no outgoing background inversion. Adding the marked-pair code
proves (1).

Equation (2) is also a code corollary of the already-proved impurity counts
in `PROMOTED_GROWTH.md`. For gap `t`, write `I_i=[i<=t]` and
`J_i=[tau(i)<=t]`. An R background's incoming inversion count is

\[
\kappa_R(t)=\sum_i\max(0,I_i-\beta_i-J_i),
\]

and an L background's outgoing count is

\[
\kappa_L(t)=\sum_i\max(0,\beta_i-1+J_i-I_i).
\]

For binary bits these reduce to `F` and `G`. Net inversion degree equals
displacement, so `c_R=b+kappa_R`, while `c_L=kappa_L` directly. The same
background code corollary holds for integer marked weights under feasible
degree-zero quotas; the marked three-case formula (1) is for binary bits.

This exposes existing growth bookkeeping as a source-code interface; it
does not replace or duplicate the proved insertion-cost theorem.

### Consequences for source assignment

Promoted marked residues in (1) do not depend on `Z`. The remaining
ordinary rows still contain potential differences, but the old
cycle-charge/teleportation system no longer describes all marked rows.
The pair codes `e_i` have also changed.

Background R is residue-compatible only where `b+F(j)=0 mod3`; L is
compatible only where `G(j)=0 mod3`. If neither condition holds in a
nonempty gap, no coloring of its backgrounds can make all source codes
divisible by three for those fixed marked bits.

For the actual promoted selector branches, background colors are forced:
`Z` is zero in the high branch and counts every background in the low
branch. The ordinary phase allocator has no corresponding free background
quota. Marked-bit tie changes or an actual sorting prefix are needed.

For reference, the selected high source has
`E=sum e_i+b N_bg+2 sum_background F`; the selected low source has
`E=sum e_i+a N_bg+2 sum_background G`. These follow by summing (1)-(2),
using equality of ascending and descending interval coverage at each
background cut. They agree with the existing impurity growth costs.

## Concrete diagnostics

| Input | Selected b | Branch | Source E | Physical minimum L | D | 3D-E |
|---|---:|---|---:|---:|---:|---:|
| n=22 rotation rho_11 | 12 | Low | 121 | 121 | 41 | 2 |
| n=22 rho_11 with cycle (0 1 2 3) and swap (4 5) | 12 | Low | 117 | 117 | 41 | 6 |
| n=12 rho_8 with swap (10 11) | 6 | High | 33 | 31 | 13 | 6 |

For the n=22 rotation, `sigma=(21,0,1,...,20)` has `A=1,D=21`, so
the ordinary L quota would be eleven with no backgrounds available.
The selector instead shifts points `{0,11,12,...,21}`. Its actual lift is

\[
(11,12,\ldots,21,0,1,\ldots,10),
\]

with displacement endpoints `+11,-11`. The codes are eleven entries of
eleven followed by eleven zeros. The frame offset is divisible by three,
but those eleven outgoing codes are all residue two. The budget permits
only two wasted crossings. The existing rotation theorem supplies an exact
41-move construction; a local correction cost per charged entry cannot
be assumed to fit its source budget.

For the nonrotation n=22 example, the true defect support is six, less
than eleven, so the proposition excludes every aligned ordinary source.
The selected source has four all-L backgrounds, seven promoted descending
marks, and `A=1,D=17`. This source-interface issue therefore persists in
the deficit-four cycle-four/transposition regime, beyond pure rotations.

The n=12 example shows that a default aligned source can be nonminimum
even though each individual displacement is short and `E<=X`. The source
has displacement range thirteen; its minimum physical lift has range at
most twelve and length thirty-one.

## An existing counterexample to default-source viability

`CANONICAL_BINARY_FAILURE.md` already proves the following n=12 example:

\[
p=(7,6,8,11,10,9,1,0,2,5,4,3),
\]
\[
w=(-5,6,8,-1,10,9,1,12,2,5,4,15).
\]

The current `aligned_binary_lift.py` returns exactly this source: it has
`b=6`, uses decreasing-index ties, and is in the ordinary branch.
Its source length is thirty-two and physically minimum, with
`g(E)=12<=D(12)=13`. Nevertheless its fixed-lift distance is at least
fourteen. Another minimum lift of the same length has a checked twelve-move
word for the physical permutation.

The existing complete Python routing DAG has 53,129 states and 108,673
transitions; an independent native search also exhausts it. This audit
does not rerun those already completed checks. It separately confirms
that the present selector returns their exact counterexample source.

The canonical source budget is seven, but any word sorting this lift has
waste at least `3*14-32=10`. A universal normalizer for every default
selector output is therefore impossible. Length minimization and physical
minimum length do not resolve the source-choice quantifier.

## What transfers to promoted or nonminimum sources

The code-only gadgets remain valid on **actual** affine labels. Their local
updates, packet creation, and affine identity endpoint do not require an
ordinary source or physical minimum length.

If an affordable source of length `E<=X` already satisfies their global
code hypotheses:

- a zero packet, or its perfect one-jump creation, gives `E/3` moves;
- the paired residue-two or single residue-one gadget gives `(E+2)/3`;
- the single residue-two three-left-jump correction gives `(E+4)/3`.

These counts are `g(E)` in their respective source residue classes, and
therefore at most `D(n)`. They establish a physical **upper** word. Equality
with physical distance requires an additional minimum-source or independent
physical lower-bound argument.

For any normalization prefix `P`, let its actual source length be `E` and
its actual post-prefix affine length be `E'`. Its waste is

\[
W(P)=3|P|+E'-E.
\]

If it produces divisible codes and a packet, the complete word has

\[
N=|P|+E'/3=(E+W(P))/3.
\]

Thus the exact remaining budget is

\[
\boxed{W(P)\le3D(n)-E.}
\tag{3}
\]

Use the actual promoted source length. The expression `ab-q(tau)` is valid
only under the ordinary quota hypotheses. For the pure n=22 diagnostic
those hypotheses fail, and that inapplicable expression gives ninety-nine
rather than the actual length 121.

## The precise remaining source-to-word obligation

To close this particular code-finisher strategy, each remaining physical
input needs a **jointly chosen** affordable affine source and a realizable
normalization prefix satisfying (3), with all final codes divisible by
three and a surviving packet. A source theorem alone, a residue vector
alone, or a local word on unrelated code data does not establish this.

The joint choice must handle promoted marked bits, their background
impurities, their restricted source freedom, and the exact actual-length
budget. The canonical counterexample requires source alternatives even
in the ordinary branch. Existing specialized promoted bucket constructions
already do joint source/word budgeting correctly; they do not cover every
selector output or physical input.

This strategy is sufficient, and stronger than the original diameter
statement. The diameter proof may instead use different lifts or a sorting
method without this one-direction packet finisher.

## Independent checks and artifacts

`check_promoted_codes.py` checks (1)-(2) using literal periodic inversions,
independently of their predicted code formulas. It covers 15,164 feasible
binary-bit models through support five, all four marked types, and uneven
and empty gaps. It also checks the selector classification on eighty
targeted inputs and saves the explicit diagnostics.

- `promoted_code_verification.json`: the completed formula report;
- `promoted_source_diagnostics.json`: rotations, nonminimum source, and
  the relevant nonrotation deficit-four example;
- `canonical_selector_diagnostic.json`: current selector equality with
  the existing fixed-lift obstruction;
- `promoted_code_examples.json`: literal examples, including a fixed-bit
  gap whose possible R and L codes are both nonzero modulo three.

No parent or Claude source was changed. The full diameter upper bound
remains open.
