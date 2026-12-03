# A waste-two pair gadget across an arbitrary zero corridor

This is a uniform local affine-code theorem. It supplies a real prefix and
finisher word; it does not establish the full wrapped-four-cycle diameter
upper bound.

## The source condition

Let `w` be a degree-zero affine permutation of period `n`. Its outgoing
inversion codes are nonnegative integers, periodic in the cells. Assume
two distinguished entries lie in the cyclic window

\[
(0,\ U,\ \underbrace{0,\ldots,0}_{d},\ V,\ 0,\ 0),
\tag{1}
\]

where

\[
d\ge0,\quad n\ge d+5,\quad U,V\ge2,\quad U=V=2\pmod3,
\quad U\ge d.
\tag{2}
\]

All other code entries are divisible by three. The leading zero is just
before the cell `p` of `U`; the other carrier is at `p+d+1`. The period
bound ensures all cells advertised in (1) are distinct, including when
the window crosses cell zero.

**Theorem.** There is an explicit right-jump prefix with waste exactly
two, after which every code is divisible by three and a zero packet of
three consecutive cells is present. The perfect finisher therefore sorts
this fixed lift in exactly

\[
\boxed{J(w)=g(\ell(w))=\frac{\ell(w)+2}{3}.}
\tag{3}
\]

If `w` is minimum for its physical projection, (3) is also the exact
physical wrapped-four-cycle distance.

## Advance through complete zero triples

A perfect right jump of a head code `a` across three zero codes changes

\[
(a,0,0,0)\longmapsto(0,0,0,a-3)
\]

and reduces affine length by three. Apply `T=floor(d/3)` such jumps,
always at the current head. This advances the carrier by `3T` cells and
leaves a corridor of length `r=d mod3`. Its new code is
`a=U-3T`, and the other carrier still has code `b=V`.

At every advance, the remaining corridor has at least three cells and
the current head is at least its remaining length. Since that head is
two modulo three, it is at least five and the jump is perfect. At the
end `a>=r` and `a=2 mod3`, so `a>=2`. A zero lies immediately before its
new position: the old leading zero when `T=0`, or a zero just passed
when `T>0`. The two following zeros after `V` remain untouched.

Thus it remains to solve three fixed terminal patterns. The code rule
for an adjacent decreasing swap is `(x,y)->(y,x-1)`; for an increasing
swap it is `(x,y)->(y+1,x)`. The following updates are full integer
updates, not merely residue bookkeeping.

## No remaining zero between the carriers

For `(0,a,b,0,0)`, two right jumps at the first carrier give

\[
(0,a,b,0,0)\longmapsto(0,0,0,a-2,b-2).
\tag{4}
\]

If `a<=b`, their length drops are `-1,-3`; if `a>b`, the difference
is a positive multiple of three and their drops are `-3,-1`. This is
the existing adjacent pair lemma. It needs no ordering hypothesis.
The terminal cost is two moves with total drop four, hence waste two.

## One remaining zero

For `(0,a,0,b,0,0)`, make a right jump at the first carrier and another
right jump at the next cell.

When `a<=b`, the intermediate vector is

\[
(0,0,b+1,0,a-2,0),
\]

with length drop one. The second jump is perfect and gives

\[
(0,0,0,a-2,0,b-2).
\tag{5}
\]

When `a>b`, divisibility gives `a>=b+3`. The first jump is perfect
and produces `(0,0,b,0,a-3,0)`; the second has length drop one and
again gives (5). The terminal cost and waste are again two and two.

## Two remaining zeros

For `(0,a,0,0,b,0,0)`, first jump right at `a`.

If `a<=b`, this crosses two inverted zero entries and then one
non-inverted carrier. It has length drop one and produces

\[
(0,0,0,b+1,a-2,0,0).
\tag{6}
\]

Both positive outputs are divisible by three and the first three
entries form a zero packet. The terminal cost is one move, with
waste two.

If `a>b`, then `a>=b+3`. The first jump is perfect and produces

\[
(0,0,0,b,a-3,0,0).
\]

The entries `b` and `a-3` are now adjacent positive residue-two
carriers. Use (4), with its leading zero at the third cell, to give

\[
(0,0,0,0,0,b-2,a-5).
\tag{7}
\]

All entries are nonnegative, because `a>=b+3>=5`. The terminal
cost is three moves, with total drop seven and waste two.

## Endpoint and exact budget

The initial `T` moves are all perfect. Each terminal pattern has waste
two and creates a packet. Every code outside the displayed pattern is
unchanged; all output codes are divisible by three. The zero-packet
lemma applies to this actual affine lift and sorts the rest perfectly.

If the prefix has `M` moves, its remaining length is
`ell-3M+2`. The whole word therefore has

\[
M+\frac{\ell-3M+2}{3}=\frac{\ell+2}{3}
\]

moves. The source length is one modulo three, because its two carrier
codes are two modulo three and all others vanish modulo three. Thus
`(ell+2)/3` has the required affine/physical move parity and is exactly
the crossing/parity lower bound `g(ell)`. This proves (3).

Degree zero is preserved by the affine window actions. Zero code at the
end means zero affine length, and degree zero fixes the endpoint to the
affine identity. No change of the prescribed source windings is hidden
in the construction.

The upper bound `U>=d` is a stated hypothesis of this construction.
Rejecting a source that violates it does not prove that source has no
other affordable sorting word.

## Ordinary-source corollary for cycle charges

Take an ordinary minimum binary lift around an offset `b0` divisible
by three. Choose two consecutive marked points in ordinal circular
order. The physical background gap between them can have any length
`d`. Reserve every cell of that gap as L, one L cell just before the
first point, and two L cells just after the second. Require the outer
gaps to contain these reserved cells and require the exact boxed
source-count test from `PRESCRIBED_SOURCE.md`.

Prescribe residue two at both carriers and zero at every other marked
point. Their corresponding cycle sums must agree with these targets:
this includes two different cycles of charge one modulo three, or
one cycle of charge two modulo three, with all other cycles compatible.

The reserved backgrounds have code zero. Every R background has code
`b0`, divisible by three. All `d` L backgrounds in the first carrier's
immediate following gap contribute an outgoing inversion of that
carrier, so `U>=d`. The corollary therefore satisfies every actual
source hypothesis of (1)-(2), including the useful inequality that
makes the corridor advances perfect.

For this minimum source `L=ab0-q`, the theorem gives

\[
\boxed{d_4(p)=g(L)=\frac{ab_0-q+2}{3}.}
\]

Here `q=2 mod3` and `q>=2`, so writing `q=3k+2` shows the word has
`ab0/3-k` moves and fits the conjectured global allowance. This
extends the physically adjacent-carrier construction to arbitrary
background distances, without a finite corridor atlas.

The source feasibility and L supply remain explicit requirements.
This does not route charges through arbitrary intervening marked
points or prove the full diameter upper bound.

## Implementation and independent checks

API:

```python
from zero_corridor_review.zero_corridor import zero_corridor_pair_prefix
prefix = zero_corridor_pair_prefix(code, first_carrier, gap)
```

`first_carrier` is the cell of `U`, not the leading zero. The result is
a list of `(start,+1)` right jumps. `certificate(w,first_carrier,gap)`
also checks the actual affine prefix and returns its complete finisher
word, with a flag that physical equality needs minimum source length.

`verify_zero_corridor.py` constructs genuine degree-zero affine sources
from their codes using the existing inverse adjacent-word decoder. It
independently counts outgoing inversions in the infinite periodic
window and replays every prefix and tail move on literal lifted labels.
It checks all prefix drops, the normalized full code, the packet,
the affine identity endpoint, and the exact word length.

Completed validation:

- 1,164 actual affine sources;
- 6,064 prefix moves and 14,413 complete-word moves;
- all four terminal branches: adjacent, gap one, ordered gap two,
  and reversed gap two;
- corridor lengths `0..17,24,37,60`, with period up to 68;
- 582 sources whose prefix crosses cell zero;
- unrelated positive compatible codes outside the corridor;
- 398 sources meeting the minimum displacement-range condition;
- five invalid-source fixtures rejected by the public input checks.

Report: `zero_corridor_verification.json`. Frozen source words:
`zero_corridor_examples.json`. The finite checks support the uniform
proof above and do not replace its all-size argument.
