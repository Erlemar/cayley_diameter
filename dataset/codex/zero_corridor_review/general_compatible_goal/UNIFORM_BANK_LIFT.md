# A uniform perfect lift of finite charged-bank certificates

Let `b=(b_0,...,b_{k-1})` be a fixed nonnegative bank template.
Suppose a four-cycle terminal word, supported on these `k` cells
and a following zero packet, gives compatible code and a zero packet,
with total waste `W`. In a degree-zero affine source, put

`c_i=b_i+3t` when `b_i>0`, and `c_i=0` when `b_i=0`,

on a protected consecutive `k`-cell core, with `t>=0`. Every outside
code is divisible by three, and there is an actual disjoint shared
zero packet. Require `n>=k+3` distinct cells.

Then the same terminal waste `W` suffices at every height. No new
bootstrap is charged for each height reduction.

## The perfect lowering identity

Sweep the packet backwards through the compatible complement until
it reaches the right of the core. While `t>0`, every positive core
entry is at least four. Visit the core cells backwards. A zero
entry shifts the packet designation left without a move. A positive
entry makes the perfect right jump `(C,0,0,0)->(0,0,0,C-3)`.

This passes the packet through the entire core and gives

\[
(b_i+3t\text{ on positive cells},0\text{ on zero cells},0,0,0)
\longmapsto
(0,0,0,b_i+3(t-1)\text{ on positive cells},0\text{ on zero cells}).
\]

The entire template shifts three cells forward, every positive code
decreases by three, and the restored packet is at the old core start.
Repeating the complementary sweep and lowering reaches the fixed
template. Only perfect moves occur before its terminal word.
Once the terminal word leaves compatible code and a packet, the
perfect finisher sorts the whole affine lift. Thus the total waste
is exactly the finite terminal certificate's waste.

This theorem raises every positive template entry by the same `3t`.
A bank with some positive entries held constant needs a separate
proof; arbitrary child sorting words or arbitrary maximum insertion
are not inferred from it.

## Three checked terminal templates

All starts below are relative to the protected core. Zero3 follows
the displayed template.

| Template | Terminal word | Changes | Output waste |
| --- | --- | --- | --- |
| `P311=(1,1,1,4,0,1)` | `L_2 R_4 R_2 L_0` | `+1,-3,-3,-3` | 4 |
| `P401=(1,1,1,4,1)` | `L_1 R_4 R_1 L_0` | `+1,-3,-3,-3` | 4 |
| `B14=(1,2,0,2,3,4,2)` | `L_4 L_1 L_0 R_5 L_4` | `-3,-1,-3,-1,-3` | 4 |

The first two outputs are zero on the core and affected packet
cells. `B14` outputs `(0,0,0,0,0,0,3,0,0,0)` on its ten cells;
the remaining compatible three is finished perfectly. Each source
length is two modulo three, so the complete word has exactly the
fixed-lift parity lower bound `g(ell)=(ell+4)/3`.

`lifted_bank_core.py::bank_core_word(w,core,packet,kind)` implements
the actual periodic target word, for `kind=p311,p401,bank14`.
The terminal code certificates are checked by exact three-adjacent
updates, and every whole word is replayed on its affine source.

## The incoming-five motifs lift to all local heights

For any positive `M=0 mod3`, with arbitrary compatible outside code,

`(0,M,M,M,0,M,0,M,0)`

uses `L_1 R_5 L_2`, with changes `-3,-1,-3`, to produce a zero packet
and core `(M-2,M-2,M-2,M+1,0,M-2)`. This is `P311` raised by `M-3`
on every positive cell, and it costs waste four after the waste-two
seed. The source word therefore has waste six at all heights.

Likewise

`(0,M,M,M,M,0,0,M)`

uses `R_4 L_1 L_2`, with changes `-1,-3,-3`, to produce the packet
and core `(M-2,M-2,M-2,M+1,M-2)`. This is the uniformly raised
five-cell `P401` core. It also has total waste six, with eight
source cells sufficient.

The APIs are `uniform_p311_word(w,start)` and
`uniform_p401_word(w,start)`. These are all-height compatible motif
theorems with arbitrary outside bulk, not only binary periodic words.
They extend the proved motif vocabulary for the remaining general
gathering problem.

The independent audit, shared with the dense single-star compiler,
replays 180 complete words and 8,393 literal moves, including 1,244
wrapped moves. Its separate domains contain 30 sources for each
bank, 30 for each all-height motif and 30 dense insertion sources.
Report: `lifted_bank_dense_star_verification.json`.

The universal incoming-unbounded compatible source theorem remains
open because a permitted bank and zero packet have not yet been
constructed within waste six for every source.
