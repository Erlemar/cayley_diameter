# A dense compatible family beyond the initial-packet condition

This is a further exact-distance family, not a proof of the full wrapped
four-cycle diameter upper bound.

## One perfect jump can create a packet

Let a degree-zero affine lift have all outgoing codes divisible by three.
Suppose six consecutive cells, from `j-2` through `j+3`, have codes

\[
(0,0,A,0,B,C),\qquad A>0,\quad A>\max(B,C).
\]

Since the codes are multiples of three, `A>=B+3` and `A>=C+3`.
The right jump starting at `j` is therefore perfect. It replaces
`(A,0,B,C)` by `(0,B,C,A-3)` and creates a zero packet at `j-2,j-1,j`.
All codes remain divisible by three. The existing zero-packet finisher
now sorts the lift in exactly `ell/3` moves including this first jump.
If the starting lift is minimum for its projection, this is also its
exact physical distance.

The initial-packet criterion is consequently a sufficient exact test
for its stated source condition, not a necessary test for perfect sorting.

## Scaled dense family

Put

\[
c=(0,0,6,0,3,3,0,3,3,0,3,3,0,3,3).
\]

For every integer `r>=1`, decode the code `r c` as a degree-zero affine
lift `u_r` of period fifteen. Define the same infinite periodic map at
the larger period `n=15r`:

\[
w_r(i)=u_r(i\bmod15)+15\lfloor i/15\rfloor
\quad(0\le i<15r).
\tag{1}
\]

The outgoing code is `r c` repeated `r` times. Therefore its affine
length is `30r^2`. There is no initial zero packet: within each fifteen
cells the zero runs have length at most two, and the boundary is followed
by two zeros after a positive code.

**Theorem.** The physical permutation projected from (1) has exact
wrapped-four-cycle distance

\[
\boxed{d_4(p_r)=10r^2\qquad(n=15r).}
\tag{2}
\]

### Existence of the decoded affine source

The adjacent zero-bank rule is `(a,0)->(0,a-1)` for `a>0`. A backward
sweep around the circle reduces every positive entry by one. Repeat until
all codes vanish, then invert the recorded adjacent word from the affine
identity. Reverse updates are valid because `(0,a-1)` is an increasing
adjacent pair and reverses to `(a,0)`. This constructs a degree-zero affine
lift with the prescribed code. The same sorting word proves uniqueness.

This construction is on period fifteen. The base lift need not be a
minimum physical lift at period fifteen when `r>1`; minimality is proved
only after its extension to period `15r`.

### Uniform displacement bound

Initially there are six zero-code tokens, eight tokens of code `3r`, and
one token of code `6r`. In each full adjacent zero-bank sweep, every
positive token crosses exactly one zero token. Positive-token cyclic order
and zero-token cyclic order are both preserved. Successive crossings of
one positive token therefore meet successive zero tokens in their cyclic
order.

For the first `3r` sweeps all nine initially positive tokens remain
positive until their final crossing in this phase. Each initially zero
token receives at most

\[
9\left\lceil\frac{3r}{6}\right\rceil
=9\lceil r/2\rceil
\]

incoming crossings. The eight lower-code tokens now have outgoing code
zero, and only the high token remains positive, with code `3r`.

During the next `3r` sweeps, that one token crosses the fourteen zero
tokens in cyclic order. Any of those receives at most `ceil(3r/14)`
additional incoming crossings. The high token has no incoming crossings
and has displacement `6r`. An original lower-code token has displacement
at least `3r-ceil(3r/14)>=0`. Each original zero token has displacement
at least `-9ceil(r/2)-ceil(3r/14)`. Thus

\[
\operatorname{range}(w_r(i)-i)
\le 6r+9\lceil r/2\rceil+\lceil3r/14\rceil.
\tag{3}
\]

The period extension does not change these displacements. For `r>=2`,

\[
6r+9\lceil r/2\rceil+\lceil3r/14\rceil
\le\frac{75r}{7}+\frac{11}{2}<15r.
\]

For `r=1`, the explicit source is

\[
(-6,-3,8,0,6,7,3,10,11,4,13,14,5,16,17),
\]

whose displacement range is thirteen. Hence the range is at most
`n=15r` in every case. The bounded-lift minimum theorem used in
ORDER_DEFICIT.md now makes `30r^2` the physical cyclic-adjacent-swap length.

### Perfect word and endpoint

At cell two, the code `6r` precedes `(0,3r,3r)`, and the two preceding
codes vanish. One perfect right jump creates a zero packet. The finisher
uses another `10r^2-1` perfect jumps. This gives the upper word in (2),
while three crossings per four-cell move gives the matching lower bound.

For a compact construction, first sort the period-fifteen source `u_r`
using `10r` perfect moves. Apply each seed move at all `r` translates by
fifteen, one wave at a time. Four-cell windows in a wave are disjoint;
their affine position action is exactly the periodic seed action. The
expanded source ends at the affine identity in `10r^2` moves. This avoids
running the finisher separately on the larger period.

## Why this is outside the initial-packet criterion

The maximum displacement is `b=6r`. Bound (3) is strict below `15r`, so
there is no token with displacement `b-n=-9r`. The ordinary lift around
offset `6r` therefore has no L backgrounds; all its background tokens
have the maximum displacement. Its background L quota is zero, leaving
no alternative winding assignment in this ordinary source model.

All marked codes are divisible by three, so all cycle charges are
compatible. But the sole ordinary lift has no initial zero packet.
The initial-packet criterion consequently rejects it; the one-jump
packet-creation lemma sorts it perfectly. This is an infinite dense
extension of that sufficient construction.

## Independent checks

`verify_dense_packet_release.py` reconstructs the base sources and
independently counts literal inversions in the periodic window. It checks
degree zero, the residue permutation, the expanded code, and the
displacement bounds. It then replays every translated wave move using
literal periodic target values, checks that the head crosses three
smaller targets, and verifies the affine identity endpoint.

At `r=1..6`, displacement ranges are `13,22,34,43,56,65`; the certified
word lengths are `10,40,90,160,250,360`. These finite checks support the
all-size proof above; they do not replace it. See
`dense_packet_release_verification.json`.
