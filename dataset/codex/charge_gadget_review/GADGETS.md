# Local waste-two charge gadgets with a finisher packet

These are conditional all-size statements about actual degree-zero affine
lifts. They do not establish arbitrary source feasibility or the full
diameter bound. They make the source-to-prefix-to-tail interface explicit.

Notation: `c_i` is the outgoing affine inversion code. A right jump at
`j` moves the head of cells `j..j+3` to the end; a left jump moves their
last entry to the front. Indices are cyclic. A local window uses distinct
cells, so the five-cell statements require `n>=5`, and the seven-cell
statement requires `n>=7`.

## Exact adjacent code update

For an adjacent pair of outgoing codes `(a,b)`, the labels are inverted
exactly when `a>b`. The swap updates the pair to

\[
(b,a-1)\quad(a>b),\qquad (b+1,a)\quad(a\le b).
\tag{1}
\]

Thus its affine length change is respectively `-1` or `+1`. A right jump
applies (1) at three successive starts; a left jump applies it in reverse
order. These formulas are exact for periodic affine labels, including
windows crossing cell zero. Other code entries remain unchanged.

## Two residue-two carriers, without an ordering condition

**Lemma P.** Suppose five consecutive codes are

\[
(0,U,V,0,0),\qquad U,V\ge2.
\]

Two right jumps, both at the second cell of this window, give

\[
\boxed{(0,U,V,0,0)\longmapsto(0,0,0,U-2,V-2).}
\tag{2}
\]

The two jumps have total length change `-4` and waste two.

Proof by the full inequalities:

- If `U<=V`, the first jump has one non-inverted pass and two inverted
  passes. Its output is `(0,V+1,0,0,U-2)` and its length change is `-1`.
  The next head `V+1` crosses the two zeros and `U-2` perfectly: after the
  two zero passes, `V-1>U-2` follows from `V>=U`. Its length change is `-3`.
- If `U>V`, the first jump is perfect. Because `U>=V+1>=3`, its output
  `(0,V,0,0,U-3)` is nonnegative. The next head crosses two zeros, reaching
  code `V-2`, and then passes `U-3` non-inverted, since
  `V-2<=U-3`. Its output is again (2), with length change `-1`.

Both cases give the same output. No order restriction remains.

**Corollary.** If `U=V=2 (mod3)` and every other code is divisible by
three, all final codes are divisible by three and the first three cells
are a zero packet. The perfect finisher sorts the remaining lift. For
source affine length `L`, the complete word uses

\[
2+(L-4)/3=(L+2)/3=g(L)
\]

moves and has waste two. Here `L=1 (mod3)`, so this count is exactly the
crossing/parity lower bound.

The required zero supply is one code-zero cell before the adjacent
carriers and two immediately after them. These zero entries may be
marked tokens or background tokens.

There is also a six-cell variant with one intervening zero:

\[
(0,U,0,V,0,0)\longmapsto(0,0,0,U-2,0,V-2).
\]

It uses right jumps at the second and third cells, has waste two, and
requires no ordering condition on positive `U,V=2 (mod3)`. Its complete
inequality proof and a low-supply application are in `LOW_SUPPLY_FORWARD.md`.

## One residue-one carrier of code exactly one

**Lemma U.** Suppose the window is

\[
(A,B,1,0,0),\qquad A,B\ge3,quad 3\mid A,B.
\]

Apply a left jump at the first cell. It is perfect because its zero-code
jumper crosses three positive codes; its output is

\[
(0,A-1,B-1,0,0).
\]

Lemma P applies to `U=A-1,V=B-1`. Two right jumps at the second cell
therefore give

\[
\boxed{(A,B,1,0,0)\longmapsto(0,0,0,A-3,B-3).}
\tag{3}
\]

The prefix has three moves, length drop seven, and waste two. Its leading
zero packet and divisible final codes give a complete `g(L)=(L+2)/3`
word whenever every other source code is divisible by three.

Only two following zero-code cells are needed in this case.

## An arbitrary positive residue-one carrier

**Lemma G.** Suppose seven consecutive codes are

\[
(A,B,C,0,0,0,0),
\qquad A,B\ge3,\quad 3\mid A,B,
\quad C\ge1,\quad C=1\pmod3.
\]

The same first perfect left jump gives
`(0,A-1,B-1,C-1,0,0,0)`.

If `C=1`, use Lemma U and leave the last two zeros untouched.
If `C>=4`, the code `C-1` is a positive multiple of three. A perfect
right jump at the fourth cell sends it across the next three zeros:

\[
(0,A-1,B-1,C-1,0,0,0)
\longmapsto(0,A-1,B-1,0,0,0,C-4).
\]

Lemma P now applies at the first five cells. Two right jumps at the
second cell give

\[
\boxed{(A,B,C,0,0,0,0)
\longmapsto(0,0,0,A-3,B-3,0,C-4).}
\tag{4}
\]

For `C>=4` the prefix uses four moves, drops length by ten, and wastes
two crossings. For `C=1` it uses three moves and drops length by seven.
In both cases it creates the leading zero packet. When all other codes
are divisible by three, the complete word has `(L+2)/3=g(L)` moves.

Four following zero-code cells suffice uniformly. This is a sufficient
local condition, not a claim that four are necessary.

## Equality, affordability, and composition

The results above attain `g(ell(w))` for the specified lift. If `ell(w)`
is the minimum cyclic adjacent-swap length of its physical projection
`p`, then

\[
d_4(p)=g(\ell(w)).
\]

For an affordable nonminimum lift they provide only an upper word for
`p`; physical equality must not be inferred. In particular, if the
source has `ell(w)<=floor(n^2/4)`, the prior maximum-of-`g` lemma implies
the requested diameter allowance for this input.

The local formulas also hold with arbitrary codes outside their windows.
Consequently, valid gadgets on pairwise disjoint cell windows can be
composed: they do not change one another's input codes, every normalized
window creates a packet, and those packets are untouched by other
windows. If all charged entries are assigned to `r` such windows and all
remaining entries are divisible by three, the total prefix has waste
`2r`, and the final packet finisher gives a word of `(L+2r)/3` moves.
An actual set of disjoint feasible source windows and the global budget
`2r<=3D-L` are required hypotheses. This is not universal coverage.

## Independent validation

`gadgets.py` implements the explicit local words and a full certificate
for a single gadget whose other source codes are already divisible by
three. It checks the exact prefix code output, waste, affine endpoint,
and full crossing/parity count. A broader multi-gadget composition should
use the listed local words and check the full residual code vector.

`verify_gadgets.py` reconstructs actual degree-zero affine lifts from
proposed codes using the preceding session's source constructor. It
independently counts inversions against periodic labels, rather than
relying on the code-update formula to verify a prefix. It replays every
full word literally, checks that all tail jumps are perfect, and checks
the affine identity endpoint.

Completed checks:

- 588 pair sources at periods `5,6,7,9,12,18`, in both code orders;
- 490 sources of the one-intervening-zero pair variant at periods
  `6,7,9,12,18`;
- 300 code-one sources at the same periods;
- 1,250 general residue-one sources at periods `7,8,9,12,18`;
- starts at cell zero and across the cyclic cut;
- arbitrary additional positive multiples-of-three codes outside the window;
- 8,056 prefix moves and 44,953 full-word moves, every full word with waste two.

The report is `gadget_verification.json`; examples are in
`gadget_examples.json`. The all-size statements follow from (1)-(4),
not from extending these finite test domains by assumption.

## A weaker two-zero condition is not enough for arbitrary affine lifts

It is unsafe to drop `C=1` from Lemma U while keeping only two following
zero codes and claiming a universal `g(L)` word. At eleven cells, the
valid outgoing code

\[
(3,3,4,0,0,3,3,3,3,3,3)
\]

has source lift

\[
(3,4,6,-15,-6,8,9,10,11,12,13)
\]

and affine length 28. A complete literal search exhausts all words with
at most `g(28)=10` moves, visiting 103 states, without a solution.
There is no node cap. The analogous completed checks at periods
`5,7,8,10` also fail at their fixed-lift lower counts.

These sources are not claimed to be minimum lifts; their displacement
ranges are `2n`. The obstruction is to the weaker arbitrary-lift gadget
claim, not to the physical diameter bound. Its exact sources and complete
search reports are `two_zero_obstruction.json`, generated by
`check_two_zero_obstruction.py`.

For the full upper proof, source feasibility, packet availability,
nonadjacent charge transport, and the budget for all remaining inputs
remain open obligations.
