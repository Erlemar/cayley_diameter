# Two exact charged-core compilers

These are fixed-lift word theorems. They do not prove that every minimum
compatible source reaches a permitted core within waste six. A physical
diameter application must also check the chosen source length budget.

Let `R_i` be the right four-cell jump beginning at offset `i`, and `L_i`
its inverse. Codes and offsets below are literal periodic outgoing
inversion codes. All displayed cells are distinct in the period. Each
jump is evaluated by the exact three-adjacent-pass code rule.

A shared packet of three consecutive zeros moves backwards through any
compatible complementary arc: a zero predecessor shifts the marked
packet one cell without a move; a positive predecessor `T=0 mod3` makes
the perfect right jump `(T,0,0,0)->(0,0,0,T-3)`. Thus the packet can
reach the right of a protected core without changing its entries or
introducing waste. After a core shift, the old core location is the
restored zero packet. Repeating this sweep is essential at arbitrary
heights.

## Residue-two core with one dominating header

Use period `n>=6`, a consecutive protected core `(B,H,R)`, and a disjoint
zero packet outside it. Require

`B>=R+1`, `B>0`, `B=0 mod3`, `H>=0`, `H=0 mod3`, `R>=2`, `R=2 mod3`.

Every other outgoing code is divisible by three. There is no lower
bound on `H` relative to `R`; in particular `H=0` is permitted.
Once the packet is immediately after the core, the local rules are:

| Condition | Word | Output from `(B,H,R,0,0,0)` | Waste |
| --- | --- | --- | --- |
| `R>2`, `H>0` | `L_0 L_1 L_2` | `(0,0,0,B-3,H-3,R-3)` | 0 |
| `R>2`, `H=0` | `R_2 R_0` | `(0,0,0,B-3,0,R-3)` | 0 |
| `R=2`, `H>0` | `R_0 L_1 L_0 R_1` | `(0,0,0,B-3,H-3,0)` | 4 |
| `R=2`, `H=0` | `L_0 L_1 L_0` | `(0,0,0,B-3,0,0)` | 4 |

All shift moves have length drop three. The terminal words have total
waste four; the order-dependent drops in the positive-middle terminal
always have the same total. Each shift preserves `B>=R+1`, reduces `R`
by three, and moves the core three cells forward. It also preserves the
nonnegative compatible middle; when `H` becomes zero the second shift
rule applies. Therefore finitely many sweeps and shifts reach `R=2`.
The closure leaves compatible code and a zero packet. The perfect
finisher then sorts the entire affine lift. Total waste is four.

An all-compatible source motif

`(A,0,0,B,C,0)`, positive `A,B,C=0 mod3`, `B>=max(A,C)`,

uses the prefix `R_0 L_2`, with drops `-1,-3` and waste two, to give

`(0,0,0,B,A-3,C-1)`.

The resulting residue-two core satisfies `B>=C=(C-1)+1`, including
the zero-middle case `A=3`. Combining the prefix and compiler gives
a complete source word of waste six, of length `ell(source)/3+2`.

Implementation: `r2_core_extension.py` exports
`r2_core_operation(code,start)`, `r2_core_word(w,core,packet)`, and
`r2_motif_word(w,start)`. The first operation is suitable for an
extended multi-core schedule. The independent verifier checks 984
complete words and 20,848 literal moves, including 5,688 wrapped moves.

## Ordered residue-one pair

Use period `n>=5`, a consecutive protected pair `(U,V)`, and a disjoint
zero packet outside it. Require

`U>=V+3`, `V>=1`, `U=V=1 mod3`.

Every other code is divisible by three. At the right-hand packet:

| Condition | Word | Output from `(U,V,0,0,0)` | Drops | Waste |
| --- | --- | --- | --- | --- |
| `V>=4` | `R_1 R_0` | `(0,0,0,U-3,V-3)` | `-3,-3` | 0 |
| `V=1` | `R_1 R_0 L_1` | `(0,0,0,0,U-4)` | `+1,-3,-3` | 4 |

In the shift case the pair moves three cells forward, retains its
ordering and residues, and restores the packet at the old pair
position. Repeated protected sweeps reduce `V` to one. The terminal
word leaves compatible code and a packet, so the perfect finisher
gives total waste four.

The all-compatible source motif

`(0,A,0,0,B)`, positive `A,B=0 mod3`, `A<=B`,

uses `R_1` with drop `-1` and waste two, giving

`(0,0,0,B+1,A-2)`.

Its new pair obeys `B+1 >= (A-2)+3`. Thus the motif also has a complete
word of waste six, of length `ell(source)/3+2`.

Implementation: `r1_pair_core.py` exports
`r1_pair_operation(code,start)`, `r1_pair_word(w,core,packet)`, and
`r1_pair_motif_word(w,start)`. The independent verifier reconstructs
actual affine sources, checks literal inversion counts, and replays
both directions across cyclic boundaries. Its report is
`r1_pair_core_verification.json`: 647 complete words and 22,516 literal
moves, including 4,412 wrapped moves. It covers 432 pair sources,
180 compatible seeds, and 35 inverse constant-330 sources.

For the constant code `(0,M,M)^z`, `M>0` divisible by three, the unique
degree-zero source has displacements `-2M,M,M` in the three classes.
Its affine inverse has code `(2M,0,0)^z`, so the ordered-pair motif
sorts that inverse with waste six. Reversing the word and inverting
each direction sorts the original source with the same length. This
is an all-height fixed-lift corollary for that arrangement; it is not
a proof for arbitrary binary words.

The general compatible-source gathering and shared-bootstrap
obligation remains open.

## First-position residue-two core with ordered headers

For a protected core `(R,U,V)` and a disjoint shared zero3, require

`R>=2`, `R=2 mod3`, positive `U,V=0 mod3`, `U>=V+3`, `V>=R+1`.

All outside codes are compatible and `n>=6`. With the packet on its
right, while `R>2` the three perfect left jumps `L_0 L_1 L_2` give

`(R,U,V,0,0,0)->(0,0,0,R-3,U-3,V-3)`.

The core shifts three cells and preserves its inequalities. At `R=2`,
the two perfect left jumps `L_0 L_1` instead give

`(2,U,V,0,0,0)->(0,0,0,U-2,V-2,0)`.

The emitted pair is ordered residue one, and the zero packet is
restored at the old core start. The ordered-pair compiler closes
with waste four. Thus this first-r2 core also has a complete word
of waste four, without assuming its headers were on the other side
of the charged carrier.

The compatible motif `(0,A,0,B,C,0)` with `0<B<A<=C` and all heights
divisible by three uses `R_1 L_2`, with drops `-1,-3` and waste two,
to give `(0,0,0,B-1,C,A-3)`. This is the first-r2 core above:
`C>=A=(A-3)+3` and `A-3>=B=(B-1)+1`.
It therefore has total waste six. Together with the parent's
original `A<=B,C` motif, this covers that six-cell shape whenever
`A<=C`, with no order restriction between `A` and `B`.

`r2_first_core.py` exports `r2_first_operation(code,start)`,
`r2_first_word(w,core,packet)`, and
`ordered_intermediate_motif_word(w,start)`.
This extends charged-state coverage; it does not close the general
compatible-source quantifier.

The first-r2 independent audit replays 810 complete words (450 cores
and 360 motifs), with 28,578 literal moves and 5,819 wrapped moves.
Its report is `r2_first_core_verification.json`.
