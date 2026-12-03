# General induction budget and the remaining structural obligation

The full arbitrary-input upper proof remains the objective. The following
are general conditional results and tested obstructions to proposed raw
reductions; they do not replace that objective with a weaker bound.

## Exact six-vertex allowance

Write `X_n=floor(n^2/4)` and `D_n=ceil((X_n+2)/3)`. Since

\[
X_n-X_{n-6}=3(n-3),
\]

the ceiling gives exactly `D_n-D_(n-6)=n-3`.

A six-step induction using the existing bases `9,11,12,13,14` leaves the
residue-four base sixteen. The actual ten-cell diameter is ten, whereas
`D(10)=9`; a plain recurrence from that base propagates an extra move.
A proof must cover sixteen separately, avoid the exceptional ten-cell
children, or use a saving such as a suitable `u>=1` growth variant.

## A general source-to-contraction budget identity

Let a chosen parent affine source have length `E_p`. A prefix `Q`, with
`k` moves and waste `W_Q`, prepares two sequentially contractible rigid
three-cell packets; let the prepared length be `E'`. Contracting them
gives a child source of length `E_c` on `n-6` cells. Suppose a child word
of `N_c` moves sorts that **actual** child source, and that both insertion
steps are safe, so it lifts with unchanged waste.

The resulting parent word has

\[
N=k+N_c+(E'-E_c)/3,
\qquad W_Q=3k+E'-E_p.
\]

Hence its exact budget condition is

\[
\boxed{W_Q+E_p-E_c+3(N_c-D_c)\le3(n-3).}
\tag{1}
\]

This applies to arbitrary chosen affine sources. A physical diameter
induction hypothesis alone does not supply a binary child lift, the
matching child windings, or a child word safe at the required packet cuts.
Those are extra existence obligations.

For the parity-refined caps, put
`chi_p=(D_p-E_p) mod2`, `chi_c=(D_c-E_c) mod2`,
`A_p=D_p-chi_p`, `A_c=D_c-chi_c`, and actual child slack
`s_c=A_c-N_c`. Then (1) becomes

\[
W_Q+E_p-E_c\le3(n-3+\chi_c-\chi_p+s_c).
\tag{2}
\]

If parent and child have balanced ordinary physical models
`(a,b)->(a-3,b-3)`, put `T=q_p-q_c` and let their selected source
excesses above physical minimum be `epsilon_p,epsilon_c`. Then

\[
E_p-E_c=3(n-3)-T+\epsilon_p-\epsilon_c,
\]

so the exact preparation condition is

\[
\boxed{W_Q+\epsilon_p-\epsilon_c
\le T+3(\chi_c-\chi_p)+3s_c.}
\tag{3}
\]

For ordinary minimum sources and a saturated child cap, an even `T`
permits `W_Q<=T`; an odd `T` permits `W_Q<=T-3` or `T+3`, according to
the two parity flags. If either ordinary quota formula is unavailable,
use the actual-length condition (2), not an inapplicable `ab-q` value.

## What ordinal deletion provides

Every legal marked-vertex or whole-two-cycle deletion reduces `c` by one
and reduces `q` by `1+2K`, with `K>=0`. Telescoping any complete legal
deletion sequence proves

\[
\sum K=(q-c)/2.
\]

Thus a zero-folding diagram `q=c` has `K=0` at every step, irrespective
of deletion order. The noncrossing/separable classification supplies its
ordinal ears. It does not supply four-cycle words for their insertion,
physical target packets, source inventories, or the required child-word
cut safety. The number `1+2K` is a deficit/crossing change, not a generator
word length.

There is also a direct pitfall in “erase ears first, then insert pure
background packets.” If the prefix maps the parent to a pure balanced
background inflation of the child source, the suffix costs exactly
`N_c+n-3`, and total length is `k+N_c+n-3`. Its extra prefix is paid only
by actual child slack (and the parity adjustment), not by an unused ear
credit: the initial ear erasure already raises affine length by that
credit. A proof needs a genuine word functor, different packetization,
or jointly chosen child slack.

## New general word-compatible growth rule

`CYCLE_PACKET_GROWTH.md` proves five six-cell operations on an arbitrary
binary source and supplied word with an ordinary, pure, word-safe anchor.
Their exact word increments are `n_child+3-u`, `u=0..4`, and all preserve
affine waste. The new variants save one to four moves against the diameter
increment. The source/word anchor is inherited for another operation.

For ordinary children, their `(support,c,q)` increments are

- `u=1`: `(3,3,3)`;
- `u=2`: `(6,6,6)`;
- `u=3`: `(6,5,9)`;
- `u=4`: `(6,6,12)`.

They are universal conditional word-construction rules, not an assertion
that every diagram contains an inverse of one of their shapes.

## Zero-folding diagrams without any raw rigid packet

For each `r>=4`, let a single marked cycle have cyclic word

\[
(0,2,1,4,3,\ldots,2r,2r-1).
\]

Its rooted tail is a direct sum of two-point reversals, so it is separable;
`q=c=2r`. Put its `2r+1` marked points on the even cells of a cycle of
size `n=4r+2`; fix every odd cell, and use rotation `s=2r+1`.
The ordinary quotas are `A=r,D=r+1`, with `r+1` L and `r` R backgrounds.
Its physical cyclic-adjacent-swap length is

\[
(2r+1)^2-2r,
\]

so its deficit is `2r`, in the linear near-maximum band.

**Obstruction.** No adjacent physical target pair increases by one modulo
`n`. If the first cell is marked and the next is fixed, such an increase
would force the marked point to be fixed; the reversed fixed/marked case
gives the same contradiction. Consequently no lift of this permutation
has a rigid triple of consecutive target labels. The property is invariant
under cyclic relabeling, reflection, and permutation inversion.

Every new growth image has its second inserted rigid packet. This family
therefore cannot invert any `u=0..4` operation raw, even with joint winding
choices. It also has no six consecutive vertices mapping to immediate
successors or predecessors at any reference rotation offset: a fixed odd
cell forces that offset, and a marked even cell then contradicts it.
Thus the older monotone marked-chain growth rule is also unavailable raw.

The family is an obstruction to the structural premise, not a diameter
counterexample. A credit-sensitive prefix or a different general ear
insertion may still sort or reduce it. The constructor checked seventeen
parameters through `n=82`, including complete zero-folding deletion traces;
the all-size obstruction follows from the argument above.

## A raw balanced contraction can reach a forbidden small base

At sixteen cells take

\[
p=(1,9,10,11,0,14,15,13,12,8,7,3,4,5,6,2).
\]

Around offset eight its marked pattern has `q=c=5`, nine marked points,
and background gaps three and four. Its minimum length is fifty-nine.
The only physical rigid-triple starts are `1,11,12`.

The thirty-five ordinary winding choices were checked. The three sources
with both initial pure packet types have four initial balanced contractions;
every physical child is

\[
(1,0,8,9,7,6,5,4,3,2)
\]

on ten cells. An independent complete radius-four ball in the **wrapped**
ten-cell graph has 50,803 states. Its intersection with the child's
translate is empty, excluding every word of length at most eight.
The child is even, so nine moves are also excluded. Hence its distance
is at least ten, above `D(10)=9`.

This obstruction extends beyond the thirty-five ordinary lifts for an
initial balanced pair: any source sortable within twenty-two moves has
affine length at most sixty-six. A rigid triple at the physical target
runs has displacement `8+16k`; values of absolute size at least twenty-four
would give affine length at least seventy-two by net inversion degree.
Thus an affordable balanced pair has displacements `+8,-8`. The four
location/orientation choices are exactly the checked representatives.
The physical contraction is independent of retained winding copies,
because period-sixteen winding changes become period-thirteen and then
period-ten changes under contraction. All these initial balanced pairs
therefore reach the same forbidden child.

The parent itself has an independently replayed twenty-one-move word,
attaining its crossing/parity lower bound. Its word lift has length
fifty-nine and waste four, with different background winding choices and
no initial rigid triple. The example demonstrates a failure of the raw
good-child induction premise while the parent satisfies the desired bound.
It does not rule out prefixes, marked packets, unbalanced reductions, or
other word functors. See `raw_base16_counterexample.json` and
`raw_base16_parent_search.json`.

## Safety cannot be omitted

The existing `safe_insert_checks.json` contains a concrete child
`(2,3,0,1,4,5)` with two left jumps at zero. Inserting its rigid target
triple produces `(5,6,0,1,2,3,4,7,8)`. The unrestricted procedure uses
two extra moves beyond the waste-preserving prediction. Its ascending
comparison spans the packet target cut. A supplied child path therefore
cannot simply be copied through arbitrary vertex contractions.

Code-zero packets from the residue work need not consist of consecutive
target labels. They can drive the code finisher, but do not directly
instantiate a rigid-target packet contraction used by this induction.

## Precise remaining theorem

To complete a general six-deletion argument, every remaining input must
admit a jointly chosen source, a budgeted prefix or word functor, a valid
six-vertex contraction, and a matching child source and word such that
both insertion cuts are safe and (2) holds. In ordinary cases (3) is the
exact charge/parity accounting. A global source/word choice must also
handle the previously identified canonical-lift and promoted-source issues.

For the zero-folding class, the missing primitive is a word-compatible
reduction of a bounded group of **arbitrary separable ears**, across the
actual small gaps and source inventories. The new growth variants only
cover their explicitly generated patterns; the zigzag obstruction shows
that an ear decomposition alone is not an inverse-growth proof.

No universally budgeted packetizing prefix covering that dense class has
been established here. The full arbitrary-input objective remains intact.

## Literature lead checked

The online refutation titled “CayleyPy-4 Conjecture 11: consecutive
four-cycle diameter” concerns nonwrapping windows `(0123),(1234),(2345)`
and inverses at `n=6`, and a different formula `n(n-1)/6-1=4`.
Its reversal witness `(5,4,3,2,1,0)` is independently excluded from its
four-move ball of 426 states. Our graph wraps every window and our domain
is `n=9` or `n>=11`; this source does not refute our target.
The exact source, formula, generators, witness, and pinned Lean proof link
are preserved in `literature_lead_scope.json` and `nonwrapping_n6_ball4.json`.
No published general theorem matching our graph and bound was identified
in this bounded literature check.
