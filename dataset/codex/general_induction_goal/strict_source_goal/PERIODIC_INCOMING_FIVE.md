# A compatible nine-cell core and a five-move eight-cell stream

Let `w` be an actual degree-zero affine permutation of period `n>=9`.
All generators rotate four consecutive cyclic cells by one step, in
either direction. Let every outgoing code be divisible by three.
Suppose nine consecutive cells have code

\[
(0,3,3,3,0,3,0,3,0).
\tag{1}
\]

**General motif theorem.** There is an explicit full fixed-lift
word with waste six:

\[
3N-\ell(w)=6.
\tag{2}
\]

Outside the motif, compatible code heights are arbitrary. The source
need not be minimum. This is a conditional general code theorem, not
the full compatible-source claim or the full diameter upper bound.

## Bootstrap and its protected core

Use offsets from the motif start. Applying

\[
L_1,R_5,L_2
\]

to (1) gives

\[
(0,0,0,1,1,1,4,0,1).
\tag{3}
\]

The length changes are `-3,-1,-3`, so the seed waste is two.
The first left jump changes its three threes to twos. The right
jump maps `(3,0,3,0)` to `(0,4,0,1)`, and the second left jump
changes the three twos to ones. These identities follow directly
from the adjacent code updates
`(a,b)->(b,a-1)` at a descent and `(a,b)->(b+1,a)` otherwise.

Designate the first three zeros as the packet, and protect the
six-cell consecutive core

\[
K=(1,1,1,4,0,1)
\]

at offsets three through eight. All codes outside the core are
still divisible by three.

Move the packet backwards through its complementary arc. A zero
predecessor just changes its designated start. A positive compatible
predecessor `h` uses the perfect bank jump

\[
(h,0,0,0)\xrightarrow{R}(0,0,0,h-3),\qquad h\ge3.
\]

No move touches the protected core. Its first encountered cell is
its last cell, since all six cells are protected even though one
has code zero. The packet now occupies the three cells immediately
after the core. One traversal is enough to reach this position;
outside heads above three may remain positive, which is harmless.

## Closing the core

For the six-cell core followed by its first two bank zeros, the
relative-offset word

\[
L_2,R_4,R_2,L_0
\]

has the code sequence

\[
\begin{aligned}
(1,1,1,4,0,1,0,0)
&\longmapsto(1,1,3,1,3,0,0,0)\\
&\longmapsto(1,1,3,1,0,0,0,0)\\
&\longmapsto(1,1,1,0,0,0,0,0)\\
&\longmapsto(0,0,0,0,0,0,0,0).
\end{aligned}
\]

Its changes are `+1,-3,-3,-3`: it drops the core's eight
inversions in four moves, giving waste four. The third packet
zero is untouched. This closes the only incompatible core and
leaves an actual zero packet. The established compatible perfect
right sorter finishes every remaining outside head. The total
waste is exactly `2+4=6`, proving (2).

The core and packet occupy nine distinct cells, so the argument
also works across a period cut and at period nine. It does not
require an additional local reservoir after each outside head.

## Perfect streaming macro

Suppose an eight-cell tile has the seven code entries

\[
(3,3,3,0,3,0,3)
\]

at offsets one through seven, and a zero packet at offsets eight
through ten. Its offset-zero entry is untouched and may be a
bootstrap carrier. The word

\[
\boxed{R_7,R_5,R_3,R_2,R_1}
\tag{4}
\]

consists of five perfect jumps. Each code-three head crosses the
three zeros now immediately after it and vanishes. The intermediate
zero entries merely shift the bank designation. All ten entries
at offsets one through ten end at zero. If offset zero was zero,
the packet has moved to the tile's start.

This is an exact local macro with a three-zero boundary state,
not a numerical inference from repeated cases. Its displayed
eleven cells are distinct in the standalone API (`n>=11`).

## The requested all-k periodic source

For every integer `k>=2`, put `n=8k` and

\[
w(i)=\begin{cases}
i-5,&i=0,4,6\pmod8,\\
i+3,&\text{otherwise}.
\end{cases}
\]

The displacement sum over each period-eight block is zero. The
periodic target residues are distinct, and its outgoing code is

\[
P^k,\qquad P=(0,3,3,3,0,3,0,3).
\]

Thus `ell(w)=15k`. Its displacement width is eight, strictly
less than `n`, so it is a minimum source.

Use the seed at block zero, then (4) on blocks `k-1,k-2,...,1`,
then close the protected core. The last streamed block's leading
unit at offset eight belongs to the core and is left untouched;
its other seven cells are cleared. The packet stops immediately
after that unit. The complete word is

\[
L_1,R_5,L_2;\quad
\prod_{j=k-1}^{1}
(R_{8j+7},R_{8j+5},R_{8j+3},R_{8j+2},R_{8j+1});\quad
L_5,R_7,R_5,L_3.
\]

Its count is

\[
\boxed{N=3+5(k-1)+4=5k+2,\qquad W=6.}
\]

The bootstrap and closure are each paid once. The result establishes
the stronger fixed-lift waste-six bound for all these periodic
sources, in addition to their physical diameter allowance. It does
not assert that this word is optimal.

## Implementation and independent evidence

`periodic_incoming_five.py` exports:

- `incoming_five_motif_word(w,start=0)` for the general motif;
- `perfect_eight_tile(w,start=0)` for (4);
- `incoming_five_periodic_word(k)` for all `k>=2`.

At `k=2`, the original unpruned solver and the exact-symmetry solver
both found a twelve-move word, in 351 and 347 states respectively,
with no cap. The explicit stream above also has twelve moves.

`verify_periodic_incoming_five.py` independently rotates literal
periodic target labels and enumerates outgoing inversions. It checks
119 sources/macros, 5,849 moves and 483 wrapped moves, through
period240: periodic `k=2..30`, rotated sources, arbitrary compatible
outside heights, and leading tile carriers zero, one and four.
The report binds the source hashes in
`periodic_incoming_five_verification.json`.

This new motif resolves the incoming-five run-three shape with
zero-gap pattern `(3,1,1)`. A full incoming-five theorem additionally
needs the separate run-four shape; the sibling's different
five-cell-core construction handles that branch. The incoming-
unbounded compatible theorem and full arbitrary-input diameter
proof remain separate goals.
