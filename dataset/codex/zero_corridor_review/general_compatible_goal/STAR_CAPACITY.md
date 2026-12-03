# An all-height normalized compatible sorter in the quotient-star strip

**Theorem.** Let `w` be a minimum degree-zero compatible affine lift
of period `n>=6`, with positive maximum outgoing code `M`, and no
perfect right jump. If

\[
a=\max incoming(w)\le\left\lfloor\frac{M+4}{2}\right\rfloor,
\]

then it has a fixed-lift word of waste at most six. The maximum height,
period, number of lower-code cells and their arbitrary positive
multiple-three heights are unrestricted. This does not cover the
entire incoming-unbounded compatible quantifier.

For `M=3`, the theorem follows from the already reviewed incoming-four
sorter. Assume `M>=6` below. Write `H` for maximum-code cells, `L`
for any other positive-code cell, and `Z` for a zero.

## Maximum deletion gives stars of arbitrary heights

Right normality gives at most two `U=L/Z` cells between consecutive
`H` cells. The normalized maximum-deletion inequality gives

\[
a(u)\le\left\lfloor\frac{2a-M+1}{3}\right\rfloor\le1.
\]

Thus every lower-code positive is a star head of height `3k>=3`,
followed by exactly `3k` incoming-one quotient zeros. These star
components are disjoint. In particular different `L` cells have at
least three `Z` between them in `U` order, and the three `U` cells
immediately preceding any `L` are zeros. No physical `L` is isolated:
`Z,L,Z` would be three consecutive `U` cells, violating right normality.

Let `p` count `H`, `t` count `L`, and `z` count `Z`. The quotient
stars imply `z>=3t`. All original incoming counts on `U` are at most
`a`, while every `L` has code at least three. Therefore

\[
Mp+3t\le a(z+t),\qquad
\frac pz\le\frac{4a-3}{3M}<1.
\tag{1}
\]

Here `a>=M/2>=3` follows from right-normal capacity. The strict
inequality holds for all compatible `M>=6` under the theorem's bound.

## Endpoint packing bounds positive runs

For a quotient zero at ordinal `j`, its incoming is `s=0/1`, and its
original incoming is `s` plus the number of `H` cells in
`(alpha(j-M-s),alpha(j))`. This interval has `M+s+1` `U` vertices,
including its endpoints. A full `U` run contains at most two vertices.
If it ends just after an `H`, its final `U` portion has one vertex.
If it ends directly after an `L`, its final portion is the pair `(L,Z)`.

Each cluster of `r` adjacent `H` cells contributes `r-1` extra `H`
cells beyond its one cluster. A positive run contains at most one
`L`; write such a run as `H^x L H^y`. Its first following zero is a
star tail, so `s=1`.

When `M=2r` is even, `a<=r+2`. If `y>0`, at least `r+1` `H` clusters
are needed to accommodate `2r+2` `U` vertices and the singleton final
portion. At most `r+1` `H` cells are permitted. Thus `x,y<=1`. The
only long run is `HLH`; its interior `L` portion also has length one,
so equality makes every other `U` portion a full pair, giving a
double zero immediately before `HLH`. If `y=0`, at least `r` clusters
are needed and `x<=2`; the sole long case `HHL` similarly forces full
pairs and a preceding double zero.

For an all-`H` run of length `q>=3`, a following star tail (`s=1`)
would require at least `r+q` `H` cells plus its one incoming quotient
edge, too many. Its following zero therefore has `s=0`. At least
`r` clusters are needed; the full incoming is at least `r+q-1`, so
`q<=3`. Equality at `q=3` packs `U` lengths `2,...,2,1`, with a double
zero before `HHH`. A preceding pair `(L,Z)` would instead make the
following zero a star tail, contradicting `s=0`.

Thus even `M` has positive runs of length at most three, with every
length-three run preceded by a double zero.

When `M=2r+1` is odd (`M>=9`), `a<=r+2`. The corresponding first-tail
interval has `2r+3` `U` vertices and at most `r+1` `H` cells. Runs
`HHL` require an extra `H` beyond the necessary `r+1` clusters;
`HLH` would have both a singleton final portion and singleton interior
`L` portion, leaving capacity `2r+2<2r+3`. Neither can occur. For a
pure-`H` run, endpoint packing bounds its length by two. Hence odd
`M` has no positive run of length three.

These counts use the full periodic integer interval, so they remain
valid across cyclic cuts and with repeated residue classes.

## A direct waste-six seed must occur globally

The short positive blocks are `S=H`, `X=HH`, `Y=HL`, `T=LH`.
For even `M` the possible long blocks are also
`A=HHH`, `B=HHL`, `C=HLH`, each with a double zero before it.
Let `N_X,N_A,N_B,N_C` count these indicated blocks, and let `k`
count double-zero runs.

Counting one baseline `H` and one baseline zero per positive block
gives

\[
z-p=k-(N_X+2N_A+N_B+N_C).
\]

Thus (1) says `k>N_X+2N_A+N_B+N_C`.

The following literal motifs have the already proved complete words
of waste six, regardless of the arbitrary lower-code height `L<M`:

| Transition | Motif | Word compiler |
| --- | --- | --- |
| `S` through double zero | `(0,M,0,0,M)` | ordered r1 pair |
| `S` through single zero to `X` | `(0,M,0,M,M,0)` | parent's last-r1 core |
| `S` through single zero to `T` | `(0,M,0,L,M,0)` | first-r2 core |
| Any `H` tail through double zero to `X/Y` | `(M,0,0,M,Q,0)`, `0<Q<=M` | relaxed last-r2 core |

Normality forces the first motif's next positive to be `H` rather
than `L`, since a double zero followed by `L<M` would allow a perfect
right jump of `S=H`.

Suppose no displayed seed occurs. Normality forbids any `L` tail
followed by double zero, `T` preceded by double zero, and `Y` through
single zero to `T`. A double zero can therefore lead only to `S`
or to a long `A/B/C` block.

Charge each double zero leading to a long block to that block's one
distinct slot. A double zero leading to `S` follows a chain of `S/Y`
blocks. That chain cannot exit to `T` (a seed or normality violation),
nor to a long block (which requires a preceding double zero, while
`S/Y` cannot be followed by one). It must reach a distinct `X` before
another double zero can occur. Different double zeros cannot share
this first `X`, since the cyclic block sequence has a unique predecessor.

Consequently

\[
k\le N_X+N_A+N_B+N_C\le N_X+2N_A+N_B+N_C,
\]

contradicting (1). At least one displayed seed occurs. Applying its
single global compiler pays waste six once, at arbitrary heights.
No independent bootstrap is charged per quotient star or maximum layer.

## Implementation and scope

`star_capacity_sorter.py` exports `star_capacity_word(w)`, with the
exact minimum, compatibility, normal-form and incoming hypotheses
checked. It selects a concrete literal motif and returns its complete
affine word. `verify_star_capacity_sorter.py` reconstructs and replays
actual minimum sources with arbitrary lower star heights and both
cyclic parities. The mathematical density argument supplies full
coverage in the stated strip; finite checks only guard its implementation.

The general compatible W6 problem remains open when the right-normal
source has incoming above `floor((M+4)/2)`, including the balanced
capacity region relevant to unrestricted layer insertion. This theorem
does not imply the full diameter upper bound by itself.

The capacity agent independently hand-reviewed both parity cluster
bounds and the long-block slot assignment. The literal audit replays
294 minimum words, 139,682 moves and 3,012 wrapped moves, with maximum
codes through 120 and arbitrary lower star heights. Report:
`star_capacity_sorter_verification.json`.
