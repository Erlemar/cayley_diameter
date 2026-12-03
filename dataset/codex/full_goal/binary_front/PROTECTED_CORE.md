# One zero packet can sort arbitrarily many protected charged cores

This is a general affine sorting theorem with explicit source hypotheses.
It is not an all-input diameter proof. Generators are rotations by one
step of four consecutive **cyclic** cells, in either direction.

Let `w` be a degree-zero affine permutation of period `n>=6`, and let
`c` be its outgoing inversion code. Suppose disjoint consecutive
three-cell cores have code values

\[
(B_j,C_j,R_j),\quad r_j=R_j\bmod3\in\{1,2\},\qquad
3\mid B_j,C_j,\quad B_j,C_j\ge R_j+3-r_j.
\tag{1}
\]

Every code outside the cores is divisible by three. There is a packet
of three consecutive zero codes outside every core. Then there is an
explicit word sorting this **actual lift** with

\[
3N-\ell(w)=2\sum_j r_j.
\tag{2}
\]

No minimum-lift assumption is needed. If `w` is used for a physical
diameter upper bound, its actual length and the waste in (2) must fit
`3D(n)`. The result does not assert optimality of this word.

The adjacent code rule is `(a,b)->(b,a-1)` for a descent `a>b`, and
`(a,b)->(b+1,a)` otherwise. A right rotation consists of the three
passes in increasing order, a left rotation of those passes in reverse
order. These rules hold for affine windows crossing a period cut.

Write `R(i)` for a right jump starting at cell `i`, and `L(i)` for a
left jump. The following identities follow directly from that rule.

\[
(h,0,0,0)\xrightarrow{R(0)}(0,0,0,h-3),\qquad h\ge3.
\tag{3}
\]

The jump is perfect. It preserves every code except its head's,
which decreases by three. Thus a zero packet moves backwards across
any positive compatible head; across a zero predecessor it simply
changes its designated start without a move.

For `B,C,R>=3`, three perfect left jumps give

\[
(B,C,R,0,0,0)
\xrightarrow{L(0),L(1),L(2)}
(0,0,0,B-3,C-3,R-3).
\tag{4}
\]

Each zero jumper passes three positive codes. After each pass those
codes decrease by one; they remain positive for all three jumps.
The core moves forward three cells into the received packet. The
packet now occupies the old core's cells. This costs three moves,
decreases affine length by nine, and preserves (1).

Two terminal identities are valid for all positive `B,C` divisible
by three, irrespective of their order:

\[
\begin{aligned}
(B,C,1,0,0)&\xrightarrow{L(0),R(1),R(1)}
(0,0,0,B-3,C-3),\\
(B,C,2,0,0,0)&\xrightarrow{R(0),L(1),L(0),R(1)}
(0,0,0,B-3,C-3,0).
\end{aligned}
\tag{5}
\]

The first row decreases length by seven in three moves, giving waste
two. Its last two jumps have changes `-1,-3`, in one of the two
orders. The second row decreases length by eight in four moves,
giving waste four. Its middle jumps have changes `-1,-3`; its first
and last have changes `-1,-3`, again in either order. Both rows leave
a zero packet and make every code in their support divisible by three.

Start with the designated packet and move its start backwards by (3)
until its predecessor is the last cell of a protected core. It cannot
reach the other cells of a core first: the cores are consecutive and
all three of their codes are positive. No sweep move touches a core.
The packet is now the three cells immediately after that core.

If `R_j>r_j`, apply (4), update that core's position, and continue the
backwards sweep. If `R_j=r_j`, apply the appropriate row of (5) and
remove that core from the protected list. A shifted core enters three
zero cells that belong to no other core. Thus the cores remain disjoint
even when their intervening gaps initially have length zero. All other
cores retain their values and conditions (1).

Every nonterminal core operation decreases
`sum_j (R_j-r_j)/3` by one. Every terminal operation removes a core.
Between operations the packet reaches a core in at most one period.
The schedule therefore terminates. When the list is empty, all codes
are compatible and the packet still exists; the established perfect
right-code sorter completes the word. Only (5) has nonzero waste, so
their costs sum to (2).

A single-core proof must allow several packet laps. One lap need not
consume a compatible head of code six or more. The protected-core
transfer (4) is what allows those additional laps without paying
another bootstrap cost.

For an ordinary minimum source at an offset `b` divisible by three,
two R background cells immediately before a marked residue carrier
have code `B=C=b`. Every marked code is at most `b`, by the exact code
capacity theorem. A marked code of residue one is at most `b-2`, and
one of residue two at most `b-1`. Condition (1) follows automatically.
Thus such sinks need two R cells before them and one **shared** zero
packet, rather than separately reserved L cells after each sink.
An actual feasible source and disjoint cores are still required.

There is also a compatible-source corollary. If all codes are divisible
by three and six consecutive cells have

\[
(0,A,0,B,C,0),\qquad A,B,C>0,\quad A\le B,C,
\]

then

\[
(0,A,0,B,C,0)\xrightarrow{R(1),L(2)}
(0,0,0,B,C,A-2).
\tag{6}
\]

The changes are `+1,-3`, so this seed has waste four. The resulting
single core has residue one and `B,C>=A=(A-2)+2`. Apply (2) with its
new zero packet to obtain a complete word of total waste six:
`N=ell(w)/3+2`. This covers arbitrary heights and periods satisfying
the motif, not every compatible source.

`protected_core.py` constructs the words and checks their actual
lifted length changes. `verify_protected_core.py` independently
enumerates outgoing inversions from literal targets, replays every
lifted move, and checks the final affine identity, winding degree,
packet condition and exact waste. Its report and examples are kept
in `protected_core_verification.json` and
`protected_core_examples.json`. Finite checks guard these formulas;
the all-size statements follow from (3)-(6) and the scheduling argument.
