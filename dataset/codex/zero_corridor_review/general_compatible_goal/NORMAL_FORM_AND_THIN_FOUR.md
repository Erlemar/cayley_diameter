# A complete incoming-four compatible theorem

**Theorem.** Let `w` be a degree-zero affine permutation of period
`n>=6`, with minimum displacement range at most `n`, and all outgoing
codes divisible by three. If its maximum incoming code is at most
four, it has a fixed-lift four-cycle word with waste at most six:

\[
J(w)\le\ell(w)/3+2.
\]

The initial maximum outgoing code is unrestricted. This is a full
quantifier on an incoming-capacity region, not a bounded-code
conjecture. The incoming-unbounded compatible theorem remains open.

## Right normalization bounds the remaining height

For a compatible code, a right jump is perfect exactly when its
head is strictly larger than all three following codes. Repeatedly
make such jumps. They preserve compatibility and minimum range,
and never increase any token's incoming inversion count. They
reduce length by three, so this process terminates.

An existing zero packet gives the perfect complete sorter. Otherwise
let `M>0` be the largest code in the right-normal form, let `p` count
the maximum-code vertices, and let `m=n-p`. Each maximum vertex must
have another maximum vertex within the next three cells; otherwise
it has a perfect right jump. Thus

\[
p\ge n/3,\qquad m\le2p.
\]

Maximum-code vertices have incoming zero. Their `pM` outgoing
inversions all enter the remaining `m` vertices. If `a` bounds all
incoming counts, then

\[
pM\le am\le2ap,\qquad M\le2a.
\tag{1}
\]

This normal-form lemma holds at every height. Here `a<=4`, so the
remaining positive maximum is three or six.

## The height-six normal form has no lower positive code

Suppose `M=6`. Delete all maximum-code vertices by the proved
maximum-deletion construction. Let `alpha` increasingly enumerate
the remaining cells, and let `u` be the degree-zero quotient.
Its code is the unchanged surviving code, hence only zero or three.
There are at most two `U` vertices between any two successive
deleted maximum vertices.

For a quotient zero at ordinal `j`, put `s=t_j(u)`. Its original
incoming count is exactly

\[
t_{\alpha(j)}(w)
=s+\#\{R\text{ vertices strictly between }
\alpha(j-6-s)\text{ and }\alpha(j)\}.
\tag{2}
\]

Indeed `u(j)=j-s`, and `w(alpha(j))-6=alpha(u(j)-6)`.
Comparisons among `U` vertices give `s`; a deleted maximum vertex
has shifted target equal to its own cell, giving the interval count.
All periodic copies in (2) are counted.

An interval with endpoints at `U` ordinals differing by `q` contains
`q+1` consecutive `U` vertices. With at most two `U` vertices between
successive `R` vertices, its open interior contains at least

\[
\left\lceil\frac{q+1}{2}\right\rceil-1
=\left\lceil\frac{q-1}{2}\right\rceil
\]

maximum vertices. If `s>=2`, (2) is at least
`2+ceil(7/2)=6`, contradicting the incoming-four bound. Therefore
every quotient zero has incoming at most one.

If a positive quotient vertex had incoming at least one, any
outgoing inversion from it, followed down to a zero, would give
that zero incoming at least two. Thus all positive quotient vertices
have incoming zero, and all inversion edges enter zeros with
incoming exactly one.

Such a positive vertex's at least three outgoing zeros are consecutive
quotient cells. To see this, take its last outgoing zero. An intervening
positive vertex is either inverted by the original head, which would
give a later zero incoming two, or is above that head and itself
inverts the last zero, again giving incoming two. Both are impossible.
So each nontrivial quotient component is a star followed by at least
three consecutive zero cells.

For a zero with `s=1`, (2) requires at most three maximum vertices
inside a seven-step quotient interval. The lower bound above is
three. Equality packs its eight `U` vertices into four runs of
exactly two consecutive `U` cells, separated by three `R` vertices.
In particular its final zero is the second `U` of its physical pair,
so the next `U` is separated from it by an `R`.

The very next quotient zero cannot also attain equality: that would
make it the second `U` in a pair adjacent to the preceding zero.
At least one of two consecutive star zeros therefore has original
incoming at least five. This contradicts the assumed bound four.
The quotient is identity, and every surviving code is zero.

Consequently the height-six normal form is binary `{0,6}`.

## Its ordered-pair seed must occur

For binary code `{0,M}`, maximum vertices have incoming zero and
all outgoing inversions enter the ordered zero tokens. Each positive
token inverts exactly the first `M` zeros to its right. If `h_j` is
the number of positives between zero `j` and zero `j+1`, the incoming
code at zero `j` is the sum of the preceding `M` gap counts.

For `M=6`, maximum incoming four gives
`p/z<=4/6=2/3`, where `z` counts zeros. Packet-free code has no two
adjacent zero gap counts, since those would be three consecutive
zero cells.

Suppose no zero gap count follows a gap of exactly one positive.
Every zero gap then follows a gap with at least two positives.
Pair each such zero with its preceding gap. These pairs are disjoint;
each contributes at least two, and every unpaired gap contributes
at least one. Hence `sum h_j>=z`, contradicting `p/z<=2/3`.

Thus a gap pattern `1,0` occurs. In physical cells it is the motif
`(0,6,0,0,6)`. The ordered residue-one pair compiler gives a complete
word of waste six at arbitrary height.

## The height-three normal form

At `M=3`, every positive code is three. Its zero incoming counts are
three-gap sums `h_{j-3}+h_{j-2}+h_{j-1}<=4`.
Packet-free code has no adjacent zero gap counts.

A gap count of at least four would force the next two gap counts
to be zero, so is impossible. A gap count of three has its two
neighboring counts summing to at most one. At least one neighbor
is zero. Therefore every positive run of length three is adjacent
to a double zero and has the perfect word from
`PERFECT_RUN_CLIPPING.md`.

If no run has length three, every positive run has length one or
two. The following complete all-height binary grammar supplies a
waste-six word. It also applies outside this incoming-four region.

## Complete binary closure when positive runs have length at most two

Let a source have binary code `{0,M}`, `M>0` divisible by three,
period at least six, and every positive run of length at most two.
Zero runs of length three give the perfect sorter. Otherwise every
zero run also has length one or two.

If an isolated positive is followed by two zeros, the motif
`(0,M,0,0,M)` has the ordered pair word. If both positive run lengths
occur and that motif is absent, an isolated positive is followed
through a single zero by a two-positive run; the motif
`(0,M,0,M,M,0)` has the protected residue-one core word.

If all positive runs have length two and a double zero occurs, the
motif `(M,0,0,M,M,0)` has the relaxed residue-two core word.
If all positive runs have length two and all zero runs length one,
the source is a cyclic translate of `(0,M,M)^z`; its inverse
`(2M,0,0)^z` has the ordered-pair word.

The sole remaining arrangement is alternating `(0,M)^r`.
Write `L_i,R_i` for offsets from an initial zero anchor `a`.
The waste-four seed `L_1 L_0` gives the cyclic normal form

`(1,0,0,M-2,M-1,M,0,M,0,...,M)`.

Perfect left jumps at offsets `3,5,...,n-5` transport the pair.
At its end the six-cell window is
`(M-2,M-1,M,1,0,0)`.
For `M>=6`, three further perfect left jumps at offsets
`n-3,n-2,n-1` give

`(1,0,0,M-5,M-4,M-3)`

and restore the same cyclic normal form at height `M-3` with anchor
`a-3`. Each height reduction uses `r` perfect moves.
At height three, the final window is `(1,2,3,1,0,0)`.
The closing word `R_{n-2} L_{n-3} R_{n-1}` has drops
`-1,-3,-3` and waste two, and gives identity.

Thus the alternating word has exactly `rM/3+2` moves, with waste
six paid once. This loop is valid at arbitrary heights and periods
`n=2r>=6`; minimum range is needed only when interpreting a physical
minimum distance.

These cases exhaust every cyclic binary layout with positive runs
at most two. Combining them with (1)--(2) proves the incoming-four
theorem. It does not cover incoming-unbounded sources or arbitrary
long binary positive runs.

## APIs and verification

`binary_run_two_sorter.py` exports `alternating_word(w,anchor)` and
`binary_run_two_word(w)`. `thin_incoming_sorter.py` exports
`thin_incoming_word(w)` for the exact theorem hypotheses.
The latter constructs a perfect right prefix, then one explicit
terminal compiler. Both return full literal affine words.

`verify_thin_incoming_sorter.py` checks independent periodic target
rotations and inversion counts, including cyclic translations,
all branches, arbitrary initial heights, and wrapped windows.
The run-two grammar and incoming-four theorem have distinct reported
domains. No finite enumeration is used to assert the open incoming-
unbounded theorem.

The completed audit replays 576 run-two sources and 1,077 minimum
incoming-four sources, with 15,586 literal four-cycle moves and
4,626 wrapped moves. The incoming-four sources include initial
maximum code 90, and every terminal branch is exercised. Reports:
`thin_incoming_sorter_verification.json` and
`thin_incoming_sorter_examples.json`.

The maximum-deletion and equality-packing proof was independently
hand-reviewed in
`../../general_induction_goal/strict_source_goal/THIN_INCOMING_REVIEW.md`.
An additional independent finite guard checks 3,033 mixed cyclic
right-normal forms of periods six through eleven and confirms their
minimum incoming is five. That guard is
`thin_normal_form_exclusion_verification.json`; its first tight
witness is nonminimum, while its repeated period-twelve version is
a minimum source.
