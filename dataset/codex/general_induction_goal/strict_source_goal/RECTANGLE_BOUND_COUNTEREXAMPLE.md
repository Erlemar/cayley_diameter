# Strict minimum width does not imply waste at most q+4

At `n=9`, the degree-zero minimum lift

\[
w=(-7,1,3,4,5,6,7,8,9)
\]

has displacement interval `[-7,1]`, of width eight strictly below
its period. Its outgoing code is `(0,0,1,1,1,1,1,1,1)`.
Maximum-row deletion removes seven code-one cells; its two-cell
quotient is the identity. Thus

\[
M=1,\quad r=1,\quad q=1,\quad E=7,\quad
E+q=M(n-M)=8.
\]

The proposed `W<=q+4=5` permits at most four jumps by length;
permutation parity permits at most three. A complete affine ball
of radius three excludes this lift. The original native solver
with all perfect-obstruction pruning disabled independently
exhausts this cap in three search states.

The five-move word

\[
L_6,R_3,R_2,R_3,R_2
\]

sorts the actual lift, so its exact fixed-lift distance is five
and its optimum waste is eight. Four and two have the wrong
parity; the radius-three ball excludes every shorter odd word.

Its physical permutation `(2,1,3,4,5,6,7,8,0)` has the three-move
word `L_7,L_4,L_1`, with word lift

\[
(2,-8,3,4,5,6,7,8,9),\qquad \ell=9.
\]

This proves physical distance three, matching the parity-refined
minimum-length lower bound. The diameter target `D(9)=8` holds,
and the actual fixed-source parity allowance is seven, also
larger than five. The example refutes only the stronger
rectangle-area fixed-source bound. Its length is below its
period and is already in the known low-length region.

`verify_rectangle_counterexample.py` independently constructs the
entire affine radius-three ball without pruning, checks both
literal words and their projections, and saves its size, layers
and hash in `rectangle_counterexample_verification.json`.

The full objective is unchanged. For the remaining strict sources
the relevant allowance is

\[
3N-E\le3\bigl(D(n)-((D(n)-E)\bmod2)\bigr)-E,
\]

with high-length inputs `E>=n` and, after the existing finite
bases, `n>=15`. A general compiler or an alternative source and
word must meet this actual allowance. The n22/n24 capped searches
are unresolved and provide no counterexample.
