# Independent review of the shared-packet protected cores

Reviewed `full_goal/binary_front/PROTECTED_CORE.md` and
`protected_core.py` on 2026-11-20. The constructor hash reviewed is
`8158abaedfb57de96939c8a782c76e709fbb1b2f819458b234e1957d0750be4d`.

**Verdict: the stated conditional affine theorem and its scheduling
argument are correct.** No assumption about minimum affine length is
needed. The source must be an actual degree-zero affine permutation,
not merely an arbitrary nonnegative vector proposed as its code.

## Local operations

For neighboring outgoing codes, the descent test and updates are

\[
a>b:(a,b)\mapsto(b,a-1),\qquad
a\le b:(a,b)\mapsto(b+1,a).
\]

The three passes of a right jump occur left to right; those of a left
jump occur right to left. The updates are valid across the period cut.
Applying them gives the following identities, with all cells outside
the displayed window unchanged:

\[
(h,0,0,0)\xrightarrow{R_0}(0,0,0,h-3),\qquad h\ge3,
\]

\[
(B,C,R,0,0,0)\xrightarrow{L_0,L_1,L_2}
(0,0,0,B-3,C-3,R-3),\qquad B,C,R\ge3.
\]

Both operations consist entirely of inverted passes. In the second,
each of the three original positive codes is decremented once by
each zero jumper. Positivity through the relevant passes is ensured
by the lower bound three.

For positive multiples of three `B,C`, the terminal words are

\[
(B,C,1,0,0)\xrightarrow{L_0,R_1,R_1}
(0,0,0,B-3,C-3),
\]

\[
(B,C,2,0,0,0)\xrightarrow{R_0,L_1,L_0,R_1}
(0,0,0,B-3,C-3,0).
\]

Their length drops are respectively seven in three jumps and eight
in four jumps. The wastes are therefore two and four. For the first
word the last two changes are `-1,-3` in either order. For the second,
the middle changes are `-1,-3`, and the first and last changes are
`-1,-3` in either order. If `B>C`, their difference is at least three;
this is precisely what makes the other order case valid. There is
no extra hypothesis about the relative sizes of `B,C`.

## Global schedule and termination

The maintained objects are disjoint consecutive three-cell cores
and a zero-code packet of length three disjoint from all of them.
Each active core has

\[
(B,C,R),\quad r=R\bmod3\in\{1,2\},\quad
3\mid B,C,\quad B,C\ge R+3-r.
\]

All cells outside active cores have code divisible by three.

When moving the packet backwards, its new predecessor is either an
unprotected cell or the last cell of an active core. It cannot first
encounter a core's first or second cell: the core is contiguous and
the present packet is disjoint from it. Across a zero predecessor,
only the designated packet start changes. Across a positive
compatible predecessor, the four-cell bank jump touches that
predecessor and the three packet cells, all unprotected. It leaves
a new zero packet one cell to the left.

At a core, the packet is exactly its three following cells. A
nonterminal transfer shifts the core three cells into the old
packet and decreases all three core codes by three. The occupied
destination was disjoint from every other core. The old core cells
become the new packet. The dominance difference and residue are
unchanged, and `B,C` remain positive while this core remains active.
A terminal closure releases compatible cells and the same new
packet. Hence no other core is touched, including when the gaps
between cores have length zero.

The potential

\[
\#\{\text{active cores}\}+\sum_{\text{active}}(R-r)/3
\]

decreases by one at each core event. A backwards scan reaches a
core in at most one period. The schedule therefore terminates.
After all cores are closed, the compatible-code perfect right
sorter uses the surviving packet. Since the final actual affine
length is zero and its degree is zero, its endpoint is the affine
identity. No rigid packet of consecutive target labels is used or
required; this theorem is not a contraction argument.

## Exact budget and the optimality distinction

Let `E` be the actual initial affine length and `S=sum r_j`. Only
the terminal operations have nonzero waste, so the complete word
has

\[
N=(E+2S)/3.
\]

The source code implies `E=S mod3`, which also makes the word
length integral and gives its required permutation parity. If
`g(E)` is the least integer at least `E/3` with parity `E`, then

\[
N=g(E)+2\lfloor S/3\rfloor.
\]

Thus a single core gives the exact fixed-lift lower bound `g(E)`.
Multiple cores need not be optimal. For a physical diameter upper
bound the exact condition is `E+2S<=3D(n)`. A minimum-source
assumption is needed only when using its affine length as the
physical lower bound, not for construction of this upper word.

The compatible six-cell motif is also correct:

\[
(0,A,0,B,C,0)\xrightarrow{R_1,L_2}
(0,0,0,B,C,A-2),
\]

where `A,B,C` are positive multiples of three and `A<=B,C`.
Its changes are `+1,-3`, hence waste four. It produces a residue-one
core satisfying the exact dominance condition and a shared packet.
The complete word has waste six and length `E/3+2`. This is a
conditional motif corollary, not coverage of every compatible source.

## Validation used

I inspected the finished independent report rather than repeating
its suite. Its matching constructor hash certifies 742 literal words,
30,568 moves and 4,670 wrapped moves, including arbitrarily many
cores in long periods and both terminal orders. The all-size theorem
rests on the identities, invariants and terminating potential above.
No parent or Claude files were edited.
