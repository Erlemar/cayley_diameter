# Arbitrary sparse defects with minimum background gap eight

This strengthens Claude's refereed minimum-gap-ten theorem. It covers
any number and shape of defect cycles. Dense configurations and arbitrary
promoted sources are still outside its statement, so the full diameter
upper bound remains open.

Let `sigma` be a permutation fixing all but `m>=2` cells of the `n`-cycle.
Let `tau` be its ordinal derangement on those cells, let `k` be the number
of its nontrivial cycles, and let every background gap satisfy `g_i>=8`.
Write `n=a+b`, `3|b`, and assume

\[
b\ge3m+2k-2,\qquad a\ge3m+k-2.
\tag{1}
\]

Then for `p=rho_b sigma` there is an explicit word with

\[
d_4(p)\le\frac{ab-q+W}{3}\le
D(n)=\left\lceil\frac{\lfloor n^2/4\rfloor+2}{3}\right\rceil,
\qquad W\le q+3.
\tag{2}
\]

Here `q` is the ordinary ordinal deficit, so `L(p)=ab-q`.
In particular (1) follows automatically from `g_i>=8` and
`|n-2b|<=3`. The word uses only wrapped four-cell rotations by one
step, with both directions allowed.

The construction uses the weighted forest routing theorem in
Claude's `agents/E_routing_lemma/ROUTING_LEMMA.md`, and the exact
residue/phase construction and perfect block in
`agents/D_routing/ROUTING.md` sections 1,2,4. Their existing
minimum-gap-ten composition was independently refereed in
`agents/F_referee_A/REFEREE_REPORT.md`. The changes below replace
the sinks and establish new source feasibility at gap eight.

Let `A` and `m-A` be the ordinal ascent and descent counts. Each cycle
has an ascent and a descent, so

\[
k\le A,m-A\le m-k.
\tag{3}
\]

The source needs `v=b-A` L backgrounds and `a-(m-A)` R backgrounds.
The ordinary lift gives marked cell `i` label
`sigma(i)+b-n[sigma(i)>i]`, R backgrounds label `i+b`, and L
backgrounds label `i+b-n`. With the stated counts it has degree zero,
displacement range at most `n`, and actual length `ab-q`.

Give each cycle weight zero, one or two according to its cycle charge
modulo three. The forest theorem supplies disjoint bichromatic blocks
of consecutive marked points, with no cycle or parallel edge in the
cycle graph, and at most one component of weight exactly one. Let
`beta` be the number of blocks. A forest has at most `k-1` blocks.
In each component whose residue demand is nonzero choose one unused
marked point as a sink; let `sigma_0` be the number of sinks. Such
points exist because a component with `t` cycles has at least `2t`
marked points but uses only `2(t-1)` endpoints.

The phase lemma assigns residues `(s,-s)` to the endpoints of each
block, one demand residue to each sink, and zero to the other marked
points. It chooses cumulative L residues `z` so that the ordinary
source realizes them and, at each block start `x`, its flow gap has
L-count residue `lambda_x=s`. The forest condition makes those phase
equations consistent; no trial or alternate-plan search is used.

For a block `(x,y)` let its flow gap be
`R^c L^l`, where `l=s mod3`, and set

\[
H=(2-c)\bmod3\in\{0,1,2\},\qquad a_0=(-s)\bmod3.
\]

If `H>0`, the gap before `x` ends in `R^H LL`; otherwise it needs no
end piece. The gap after `y` starts with `L^a_0`. The established
perfect block makes `H` R hops across `LLx`, then sends every flow L
left across `x` and the R run, and every one of the `a_0` following L
tokens left across `y` and that run. Each journey has
`(c+H+1)/3` jumps. It clears the two endpoint residues at zero waste.

Replace each old local sink by **two R backgrounds immediately before
its marked point**. Reserve no L cells after a sink. These three cells
will become a protected core after the perfect blocks. All other gaps
are inert: they contain the preceding block's start L piece, the next
block's or sink's end piece, and a free middle.

An inert gap needs at most two cells at its beginning, at most four
at its end, and at most two extra L cells to attain its prescribed
count residue. Thus eight background cells suffice. The start and
end pieces have disjoint cells. The perfect blocks act inside their
pieces, their two marked endpoints and their flow gap; other blocks
and sink headers are untouched.

The background target comparisons used by a block are inverted.
The marked-versus-background comparisons are exactly the middle-token
lemma. All involved original background positions lie between
`X-H-2` and `Y+a_0`, a span of at most `g_x+7` cells. A block joins
two different cycles, so `m>=4` and
`n>=g_x+4+8(m-1)>=g_x+28`. The difference of any involved background
positions is strictly less than `n`; hence an R target exceeds an L
target as required. This verifies the cyclic as well as the
nonwrapping block moves at the new gap threshold.

It remains to meet the **exact** background quota. Let `F` be the sum
of the least feasible per-gap L counts before reserving a packet.
The flow and following L portions of a block have total `s+a_0`,
which is zero or three. Its preceding hop end contributes at most
two more L cells. Every inert gap adds at most two L cells to attain
its count residue. There are `m-beta` inert gaps, so

\[
F\le5\beta+2(m-\beta)=3\beta+2m.
\tag{4}
\]

Reserve three additional L cells in one flow gap if a block exists,
or in an inert middle if no block exists. This fits locally: a flow
gap has at least eight cells and its least count is at most two;
without blocks an inert gap has no start piece and at most the sink's
two R end cells. The quota difference satisfies

\[
v-F\ge b-(m-k)-(3\beta+2m)
\ge3(k-\beta)-2\ge1.
\tag{5}
\]

Both `v` and `F` have residue `sum lambda_i`, so their difference is
divisible by three. Equation (5) therefore gives `v-F>=3`, enough
for the reserved packet despite the two-unit relaxation in (1).

For the opposite quota, let `U` be the sum of greatest feasible
per-gap L counts. In a flow gap its least R count is
`c_0=(g_x-s) mod3`. The preceding hop end uses `H=2-c_0` R cells,
so their combined R requirement is exactly two per block. Each
sink header requires two R cells. Each inert gap may require at
most two further R cells for the L-count congruence. Hence

\[
\sum g_i-U\le2\beta+2\sigma_0+2(m-\beta)
=2m+2\sigma_0\le2m+2k.
\tag{6}
\]

By (1) and (3), the difference between the available and required R
quotas is `U-v=(a-(m-A))-(sum g_i-U)>=-2`. This difference is divisible
by three because `U` and `v` have the same residue, so `U-v>=0`.
It is the quota difference that is divisible by three; `a` need not be.
Every permitted gap count
increases in steps of three, and their sum has the residue of `v`.
Equations (5)-(6) therefore supply counts summing to **exactly** `v`.
Fill each gap's free cells accordingly. This proves source existence,
rather than assuming a favourable random phase or quota.

After the perfect blocks, all codes except the sinks are divisible by
three. The packet survives: the reserved flow L triple ends in the
L run immediately before its block start; with no blocks the reserved
middle L triple is untouched. It is disjoint from every sink core.

Each core has code `(b,b,R)`, where `R` has its demand residue
`r in {1,2}`. The source's maximum code is at most `b`; the blocks
do not touch the core. Thus `R<=b-2` for residue one and `R<=b-1`
for residue two. These are exactly the dominance hypotheses of
`PROTECTED_CORE.md`. Its shared-packet sorter applies simultaneously
to all sinks, with waste

\[
W=2\sum_{\text{sinks}} r.
\tag{7}
\]

For a forest component of total weight `t=k_1+2k_2`, its demand is
`-t mod3`, and its cost is `2(-t mod3)`. This cost is at most `t`
except when `t=1`, where it is `t+3`. The forest has at most one such
component. The nonnegative cycle charges sum to `q` and dominate
their weights, so (7) gives `W<=q+3`.

Finally `ab` is divisible by three and `X=floor(n^2/4)>=ab`.
Since `3D>=X+2`, the multiple of three `3D-ab` is at least three.
Therefore `ab-q+W<=ab+3<=3D`, proving (2).

For the near-central corollary, `n>=9m` and
`a,b>=ceil((n-3)/2)`. This is at least `4m` for `m>=3`, and the
integer ceiling also gives `4m=8` when `m=2`. Since `k<=m/2`, both
inequalities (1) follow.

`sparse_eight.py` constructs the source and full word. Its only
external algorithmic dependencies are the proved forest/phase
helpers and perfect code finisher. The independent verifier
`verify_sparse_eight.py` reconstructs the physical permutation,
enumerates its source inversions and ordinal deficit, replays every
lifted four-cell move, checks the exact source quota and range, and
checks (2). The report distinguishes this general sparse theorem
from the still-open full diameter goal.

The complete broad check has 14,152 words, 4,775,702 literal moves and
325,830 wrapped moves, through period 438. It tests the conservative
quota domain; its exact constructor is retained in
`snapshots/sparse_eight_conservative.py`. The live constructor admits
the two-unit refinements in (1), with 96 additionally checked boundary
words and 70,278 moves. The independent all-size mathematical review
is `../../general_induction_goal/SPARSE_EIGHT_REVIEW.md`.

The forest, phase and perfect-finisher helper functions are bundled
verbatim, with source/function hashes in `frozen_routing_manifest.json`.
The live implementation no longer depends on mutable Claude files.
