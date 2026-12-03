# A general six-cell growth rule with an exact saving

This is a conditional rule on an arbitrary binary affine source and its
actual sorting word. It does not assert that every physical permutation
has a reduction of this shape.

Let `n=a+b>=6`, `0<b<n`, `sigma in S_n`, and

\[
w_i=\sigma_i+b-nB_i,\qquad B_i\in\{0,1\},\quad\sum_iB_i=b.
\]

Let `P` sort this degree-zero affine lift using the wrapped consecutive
four-cycles in both directions. Choose a nonfixed anchor `x` with its
ordinary bit `B_x=[sigma(x)>x]`, and put

\[
q=x+1\quad\hbox{if ascending},\qquad
q=x\quad\hbox{if descending}.
\]

For `I_i=[i<q]`, `J_i=[sigma_i<q]`, require

\[
\kappa_R=\sum_i\max(0,I_i-B_i-J_i)=0,
\quad
\kappa_L=\sum_i\max(0,B_i-1+J_i-I_i)=0.
\tag{1}
\]

Require also that every actual ascending comparison `lo<hi` in `P`
avoids the periodic target cut `q+b`:

\[
\left\lfloor\frac{hi-q-b}{n}\right\rfloor
=\left\lfloor\frac{lo-q-b}{n}\right\rfloor.
\tag{2}
\]

This is the established insertion-safety condition: no copy of the cut
lies in `(lo,hi]`. It is checked on the labels before each move, including
wrapped windows. It is a condition on a supplied source and word, not a
consequence of a physical diameter bound.

## Statement

**Theorem.** For every `u in {0,1,2,3,4}`, there is a parent source on
`n+6` cells, with parameters `(a+3,b+3)`, and a sorting word `P_u` such that

\[
\boxed{|P_u|-|P|=n+3-u,\qquad
\ell(w_u)-\ell(w)=3(n+3-u).}
\tag{3}
\]

Absolute affine waste is unchanged. The retained anchor again has its
ordinary bit, a pure cut, and a target cut safe for the new word. Hence
these operations can be iterated with arbitrary choices of `u`.

The ordinary source property is preserved for `u>=1`. In that case an
ordinary child and parent are physically minimum, and the following are
the exact changes to support size, transposition cycle distance `c`, and
ordinal deficit `q`:

| u | Added moves | Added support | Added c | Added ordinal q |
|---:|---:|---:|---:|---:|
| 0 | n+3 | 6 | 6 | 6 |
| 1 | n+2 | 3 | 3 | 3 |
| 2 | n+1 | 6 | 6 | 6 |
| 3 | n | 6 | 5 | 9 |
| 4 | n-1 | 6 | 6 | 12 |

The `u=0` row is the existing six-marked-vertex operation; its parent has
three promoted bits even when the child is ordinary. Its ordinal `q`
change must not be substituted for the selected source's affine length.
For every row the algebraic source deficit `ab-ell(w)` increases by `3u`.

## Construction for an ascending anchor

Use the standard three-cell packet insertion maps and the existing
waste-preserving insertion procedure.

First insert an L packet at domain cut `x` and target cut

\[
t=q-a=x+1-a.
\]

It has displacement `1-a`, zero outgoing code, and inversion degree
`a-1`. The ordinary anchor contributes no outgoing crossing to the packet;
all other outgoing crossings are exactly the pure-cut count `kappa_L`.
Thus its affine-length increment is `3(a-1)` and its word increment is
`a-1`. Condition (2) supplies the required first insertion safety.

In the intermediate period `n+3`, insert an R packet at domain cut `x+u`
and target cut

\[
t+n+3=q+b+3.
\]

This is a periodic copy of the first packet's left target boundary. Safe
insertion of the first packet created no ascending comparison involving
or spanning its target labels, so the second target cut is safe.

The second packet has displacement `b+4-u` and no incoming inversion.
For `u<=4`, the only old source additionally preceding its domain cut is
the retained ordinary anchor; that anchor's label is below the new packet's
targets. The three first-packet labels are also below them. All other
possible old incoming crossings are counted by `kappa_R=0` at the original
cut. Future periodic copies are beyond the domain cut and previous copies
are below the target threshold. This proves the zero incoming count.

The second affine-length and word increments are therefore `3(b+4-u)`
and `b+4-u`. Adding the two increments proves (3). Each insertion preserves
waste by the already-established safety theorem.

## Descending anchors

Reflection `r(i)=n-1-i` sends

\[
\widetilde w_i=n-1-w_{n-1-i},\quad
\widetilde\sigma_i=n-1-\sigma_{n-1-i},\quad
\widetilde B_i=1-B_{n-1-i},\quad\widetilde b=a.
\]

It preserves degree zero and binary bits. A move `(i,d)` maps to
`((n-4-i) mod n,-d)`. A descending ordinary anchor becomes ascending;
the two pure-cut counts are exchanged, and target-cut safety is preserved.
Apply the ascending construction and reflect back.

Equivalently the descending construction first inserts an R packet at
domain `x+1`, target `x+b`, then inserts an L packet at domain `x+4-u`,
target `x-a`. The first degree is `b-1`; the second is `a+4-u`.
The second target is the right boundary of a periodic copy of the first
packet. Their degrees again sum to `n+3-u`.

## Source structure and repetition

For an ascending anchor, the old domain coordinates are stretched at `x`
and old ordinal targets at `q=x+1`. For `u<=3`, the retained old anchor
is at `x+6`; at `u=4` it is at `x+3`.

At `u=1` the new R packet consists of three fixed background points and
the anchor cycle gains three vertices. At `u=2` all six fresh points join
the anchor cycle. At `u=3` three join the anchor cycle and three form a new
three-cycle. At `u=4` all six join the anchor cycle in an interleaved order.
These give the support and `c` changes in the table.

For `u>=1`, every fresh marked bit is ordinary and every fresh fixed
background has its advertised type. Old marked ascent/descent types and
bits are preserved. Consequently ordinary child quotas imply ordinary
parent quotas. Comparing the exact ordinary minimum lengths with
`(a+3)(b+3)-ab=3(n+3)` gives `Delta q=3u`. This source-structure calculation
is independent of the particular child's bit assignment and word.
At `u=0`, six consecutive marked cycle vertices have zero-cost ordinal
deletions `K=0`, giving `Delta q=Delta c=6`.

At the next retained-anchor cut, old `I,J` indicators are the original
ones. For `u<=3` all fresh points have `I=J`. For `u=4`, fresh L points
have `(I,J,B)=(1,0,1)` and fresh R points have `(0,1,0)`. Every fresh term
in both pure-cut sums vanishes. Thus (1) persists.

For ascending `u<=3`, the next target cut is the right boundary of a
periodic copy of the first L packet; at `u=4` it is its left boundary.
For descending `u<=3` it is the first R packet's left boundary; at `u=4`
its right boundary. All these boundaries are safe. This proves the word
and anchor hypotheses for another iteration.

## Exact upper-budget admissibility

The diameter formula has `D(n+6)-D(n)=n+3`. Therefore the supplied word
and its parent obey

\[
\boxed{|P_u|\le D(n+6)\ \Longleftrightarrow\ |P|\le D(n)+u.}
\tag{4}
\]

The source/word hypotheses (1)-(2) are checked by `admissible()` in the
constructor. This predicate decides the stated construction hypotheses;
it is not a necessary criterion for every conceivable growth method.

For `k` iterations with choices `u_j`,

\[
|P_k|=|P_0|+3k^2+kn_0-\sum_{j=0}^{k-1}u_j,
\]

so its margin under `D(n_0+6k)` improves by `sum u_j`. This can absorb a
finite excess in a seed word when the corresponding source/word cuts are
available. It does not resolve missing universal base or reduction gates.

For the parity-refined caps, put `chi_i=(D_i-E_i) mod2` and
`A_i=D_i-chi_i`. Then `chi_parent=chi_child` for even `u`, and is its
complement for odd `u`. The saving measured against these attainable caps is
`u+chi_child-chi_parent`: `u` for even `u`, and `u-1` or `u+1` for odd `u`.

## Independent validation

`cycle_packet_growth.py` constructs both orientations using actual affine
labels. It checks both insertion safety conditions, exact degrees, binary
source bits, cycle/support/deficit changes, waste, endpoint, and the next
eligible anchor.

`verify_cycle_packet_growth.py` checks the initial cut predicate directly
against the existing insertion-safety test, then independently counts
periodic inversions and replays every parent word literally. No later
construction failure is swallowed as a rejected initial hypothesis.

The completed report has 9,305 parent words and 137,780 moves, 4,540
ascending and 4,765 descending cases, 990 nonordinary children, and 1,810
nonperfect words. It includes two successive iterations and periods through
22. Every `u` has 1,861 checked words. These finite checks support the
all-size proof above; they do not establish universal reduction coverage.

Report: `cycle_packet_growth_verification.json`. Constructor SHA-256:
`b3ddf331ee0bff12c21dc60d4242705976767bab1d8d7953cf010334642d58fc`.
