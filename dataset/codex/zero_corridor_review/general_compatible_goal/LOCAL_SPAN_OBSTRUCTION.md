# Three zeros cannot always be repaired inside their span

This rules out an overly local gathering step, not the global compatible
waste-six bound.

For every positive multiple `M` of three with `M>=6`, let `n=2M` and
take the degree-zero affine lift

\[
w(i)=\begin{cases}i-M,&i\text{ even},\\i+M,&i\text{ odd}.
\end{cases}
\]

Its code is `(0,M)` repeated `M` times. A positive token crosses the
`M` following zero tokens in the infinite periodic window, while a
zero token has no outgoing inversion. The displacement range is
exactly `n`, so this is a minimum lift of its projection. In particular
every outgoing code is divisible by three.

Examine the six cells `0,...,5`, whose code pattern is

\[
(0,M,0,M,0,M).
\]

Call the zero-code tokens `Z_0,Z_1,Z_2`, in increasing target order,
and the positive-code tokens `R_0,R_1,R_2`, in increasing target order.
All three Z targets are smaller than every R target. The initial local
order is `Z_0,R_0,Z_1,R_1,Z_2,R_2`.

**Obstruction.** No sequence of four-cell moves confined to these six
cells can leave all global outgoing codes divisible by three and create
a zero packet wholly inside these six cells. This holds at any waste,
not merely waste six.

## Fixed external outgoing contributions

A move confined to a finite interval only permutes the interval's
target labels. For a tracked token, its inversions with targets strictly
to the right of the interval are unchanged. Its outgoing code is
therefore its fixed external contribution plus its finite inversions
with later labels inside the interval. Every outside token's code is
unchanged because the interval's label multiset is unchanged.

The three R external contributions are

\[
M-2,\quad M-1,\quad M,
\]

since initially they have two, one, and zero outgoing inversions inside
the interval. All are positive. The Z external contributions vanish.
Thus only the three Z tokens can have code zero in any local state.

A zero packet wholly inside the interval must consist of all three Z
tokens. The smallest R target, `R_0`, is either before or after that
packet. It has no inversion with another R token, because no other R
target is smaller. Its local outgoing code is consequently either
three or zero, according to the packet's side. Its full code is

\[
M-2+3=M+1\quad\text{or}\quad M-2.
\]

Both are one modulo three. This contradicts the required code
divisibility and proves the obstruction.

The packet condition here is explicitly internal. A larger repair can
use an unchanged zero just outside the interval or move an additional
zero into its workspace. The obstruction does not exclude such a repair.

## A fully checked twelve-cell example

At `M=6`, the lift is

\[
(-6,7,-4,9,-2,11,0,13,2,15,4,17).
\]

Its range is twelve and its length is 36. The compatible-bound
investigation already has a checked fourteen-move global word, which
attains waste six. Thus the six-cell local obstruction coexists with a
successful global word.

`verify_local_span_obstruction.py` checks all 720 local permutations
at `M=6,9,12`, using full literal periodic codes. It verifies the fixed
external contributions and rejects every internal packet/divisibility
goal. This finite check guards the all-M argument above; it is not a
negative claim about the physical diameter.

## Consequence for a general gathering argument

The guaranteed three zero-code tokens cannot automatically be gathered
by a certificate acting only between their first and last cells.
A general reduction must supply additional boundary cells or zeros,
permit a packet across the workspace boundary, or use moves outside
that initial span. A bounded-span certificate should state that buffer
explicitly before a universal reduction invokes it.
