# An exact alternating maximum-deletion interface

**Theorem.** Let `w` be a minimum degree-zero compatible affine lift
of period `n=2r>=6`, with maximum outgoing code `M>0`. Suppose its
maximum-code cells and nonmaximum cells alternate around the circle.
Delete all maximum-code cells by `maximum_deletion.py`, obtaining
the degree-zero quotient `u` of period `r`. If `u` has maximum incoming
at most one, `w` admits a fixed-lift word of waste at most six.

The quotient period, number of positive star heads, and their arbitrary
positive multiple-three heights are unrestricted. This is a controlled
maximum-insertion theorem in the balanced region; arbitrary placement
of maximum cells and higher incoming quotient capacity remain open.

## Exact quotient and minimum range

Maximum-code cells have displacement `M` and incoming zero. With an
alternating cut, enumerate the nonmaximum cells by `alpha(j)=2j+1`.
The exact maximum-deletion identity is

\[
w(\alpha(j))-M=\alpha(u(j)-M).
\]

Thus their displacements and incoming counts satisfy

\[
d_{\alpha(j)}(w)=2d_j(u)-M,\qquad
t_{\alpha(j)}(w)=M-c_j(u)+2t_j(u).
\tag{1}
\]

The quotient code is precisely the surviving parent code, so all its
entries are divisible by three and strictly below `M`.

When `u` is nonidentity with incoming at most one, each positive
vertex has incoming zero. Every outgoing edge enters a zero with
incoming exactly one. An intervening positive head between that
vertex and its last outgoing zero would either be inverted by it
or invert its last zero, contradicting this capacity. Consequently
the quotient consists of disjoint stars, each positive code `P=3k`
followed by `P` consecutive zeros. Different heads have at least
three zeros between them, and the preceding quotient cell of each
head is zero.

Equation (1) shows that a quotient star zero has parent incoming
`M+2` and displacement `-M-2`. A quotient zero of incoming zero has
parent incoming `M` and displacement `-M`. Positive quotient heads
have parent displacement `2P-M`, between these extrema. Therefore
the parent's range is exactly `2M+2`, and its minimum assumption
forces `r>=M+1`. Nonidentity also forces `M>=6`, since its compatible
positive code `P` is strictly below `M`.

## One star supplies the seven-cell source motif

Choose any quotient star head, at parent nonmaximum cell `c`, of
code `0<P<M`. Its preceding and next two quotient cells are zeros.
The maximum cells inserted between them give the literal parent
window at `c-2`:

`(0,M,P,M,0,M,0)`.

The seven-cell source theorem creates the packet and four-core with
waste two, then closes the core with waste four. Every other parent
code, including all the other quotient star heads, remains compatible
and is consumed by the same global packet sorter. The waste is six
once, independent of the number of stars or their heights. No closed
quotient sorting word is lifted through the inserted maxima.

## Identity child

If the quotient is identity, every nonmaximum code is zero and the
source is alternating `(M,0)^r`. Equation (1) gives range `2M`;
minimum range forces `r>=M`. The already proved all-height
alternating loop gives a fixed-lift word of waste six.

At `r=M`, the physical permutation is the half rotation. This
particular alternating lift's word has `M^2/3+2` moves, one above
the global `D(2M)=M^2/3+1`. The previously proved rotation theorem
uses another minimum lift and attains the physical bound. The
interface reports this identity-child rotation explicitly; it does
not treat its fixed-lift word as a diameter witness.

At `r>M`, the returned word does fit `D(2r)`, since
`r^2-rM=r(r-M)>=4`, leaving at least six units of waste allowance.

## Physical budget for a nonidentity child

Let `E=ell(u)` and let `s` count its positive star heads. The child
stars give `E+s<=r`, hence `E<=r-1`, and all its heights are below
`M`. The parent has length `rM+E`.

At the minimum period parameter `r=M+1`, divisibility and strict
maximum force `E<=M-3`: `E=M` would require one head of forbidden
height `M`, while two or more heads give `E<=M-1`. Thus
`r^2-ell(w)>=4`. For `r>=M+2`,

`r^2-ell(w)>=r(r-M-1)+1>=r+1`.

The global allowance `3D(2r)-r^2>=2` therefore pays the entire
waste six. The word fits the desired physical upper bound for every
nonidentity child in this interface.

## Implementation and audit

`alternating_maximum_stars.py::alternating_maximum_word(w,anchor=None)`
checks the minimum parent, actual alternating maximum positions,
the exact ordinal quotient and its incoming capacity. It returns
the full literal parent word, the quotient, and the identity-child
physical-budget flag. `four_carrier_core.py::four_motif_word` supplies
the actual source prefix and core word.

`verify_four_core_alternating_stars.py` independently reconstructs
full affine sources, counts inversions, replays all wrapped moves,
checks quotient codes, and separately exercises nonidentity stars
and identity-child rotations. The proof has no finite-period or
bounded-height restriction.

The completed audit contains 522 words and 30,074 literal moves,
including 4,002 wrapped moves. Its quotient insertions have up to
six stars at maximum heights through 60. Ten balanced identity-child
cases separately exercise the alternate-lift rotation flag. Report:
`four_core_alternating_stars_verification.json`.

The universal compatible waste-six theorem and arbitrary maximum
row insertion remain open outside these exact hypotheses.
