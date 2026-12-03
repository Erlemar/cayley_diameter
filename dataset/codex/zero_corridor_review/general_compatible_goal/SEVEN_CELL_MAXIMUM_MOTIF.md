# A seven-cell compatible motif with waste six

Let `w` be any degree-zero affine source of period `n>=7`, with all
outgoing codes divisible by three. Suppose seven consecutive cells
have code

\[
(0,M,P,M,0,M,0),\qquad 0<P<M,\quad 3\mid M,P.
\]

Then it has a complete fixed-lift word of waste six. The other codes
may have arbitrary nonnegative compatible heights. No minimum-range
or global-maximum assumption is required for this local source theorem.

## The source prefix creates an actual zero packet

Relative to the first displayed cell, use `L_1 L_3 R_2`.
The exact code updates are

\[
\begin{aligned}
(0,M,P,M,0,M,0)&\xrightarrow{L_1}
(0,0,M-1,P-1,M-1,M,0),\\
&\xrightarrow{L_3}
(0,0,M-1,0,P-2,M-2,M-1),\\
&\xrightarrow{R_2}
(0,0,0,P-2,M-1,M-3,M-1).
\end{aligned}
\]

The first two jumps are perfect: their three preceding codes are
positive and their last code is zero. In the final right jump,
the first two adjacent comparisons are inverted, since `M>P`, and
the third is ascending. Its change is minus one. The changes are
therefore `-3,-3,-1`, and the prefix has waste two.

The zero packet is at the first three cells. The last four cells
form the charged core

`(X,H+2,H,H+2)`, where `X=P-2=1 mod3` and `H=M-3=0 mod3`.

Here `X>=1`, `H>=3` and `H>=X+2` follow exactly from `P<M`.
Every outside code remains compatible.

## Four-core theorem

For any degree-zero source with a protected four-cell core

`(X,H+2,H,H+2)`, `X>=1=1 mod3`, `H>=X+2`, `H=0 mod3`,

all outside codes compatible, and a disjoint shared zero3,
the complete source word has waste four.

Sweep the packet backwards through the compatible complement until
it reaches the right of the core. While `X>=4`, four perfect right
jumps at offsets `3,2,1,0` give

`(X,H+2,H,H+2,0,0,0)->(0,0,0,X-3,H-1,H-3,H-1)`.

Every core head is at least three, and each crosses the current
packet. The shifted core has parameters `X-3,H-3`, preserving
`H>=X+2`, and the packet is restored at the old start. Repeated
sweeps and shifts reach `X=1`.

At that point use `R_2 L_0 L_3 L_2`. The full seven-cell updates are

\[
\begin{aligned}
(1,H+2,H,H+2,0,0,0)
&\xrightarrow{R_2}(1,H+2,H+3,0,0,H-2,0),\\
&\xrightarrow{L_0}(0,0,H+1,H+2,0,H-2,0),\\
&\xrightarrow{L_3}(0,0,H+1,1,H+1,0,H-3),\\
&\xrightarrow{L_2}(0,0,0,H,0,H,H-3).
\end{aligned}
\]

Their changes are `-1,-3,-1,-3`, giving waste four. These identities
hold for every `H>=3` divisible by three, including `H=3`, when the
last output vanishes. All codes are now compatible, and the first
three cells give a zero packet. The perfect finisher completes the
word with no added waste.

The four-core source length is two modulo three, and its word has
exactly `g(ell)=(ell+4)/3` moves. Combining it with the source prefix
gives total waste six and `(ell(original)+6)/3` moves.

## APIs

`four_carrier_core.py` exports `four_core_word(w,core,packet)` and
`four_motif_word(w,start=0)`. Both validate actual outgoing codes and
replay/check the complete affine endpoint. All cyclic windows consist
of distinct cells, with `n>=7` enough for the core and its packet.

The resulting general maximum-insertion interface, including minimum
conditions and the identity child, is `ALTERNATING_MAXIMUM_STARS.md`.
These lemmas do not yet gather a permitted core for every compatible
source.

The completed independent audit replays 522 words, including 360
variable four-cores, 96 motifs, 36 maximum-insertion sources and 30
identity children. It checks 30,074 literal moves and 4,002 wrapped
moves. Report: `four_core_alternating_stars_verification.json`.
