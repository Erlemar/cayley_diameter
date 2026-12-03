# Independent review of gap-eight source routing

Reviewed `full_goal/binary_front/SPARSE_EIGHT.md`, `sparse_eight.py`,
the weighted forest theorem and implementation in Claude's
`agents/E_routing_lemma`, and the phase/block statements and
implementation in `agents/D_routing`. I also read
`agents/F_referee_A/REFEREE_REPORT.md`. The parent constructor hash
reviewed on 2026-11-20 is
`d2bc0cea04c780e92653b011def23624d50b2084ba8730ec644a9318cf10e781`.

**Verdict: the stated general sparse theorem is correct.** The proof
handles arbitrary ordinal derangements, any number of their cycles,
every cyclic cut, and the single explicit forest plan produced at
that cut. It does not rely on trying other plans, sinks or phases.
The two proposed integer refinements are also correct and give the
stronger sufficient supply conditions

\[
\boxed{b\ge3m+2k-2,\qquad a\ge3m+k-2,\qquad 3\mid b.}
\tag{R}
\]

The reviewed parent constructor still enforces the conservative
bounds without the two subtractions. I did not edit parent or
Claude files. Dense gaps and arbitrary promoted marked bits remain
outside this theorem.

## Forest and phase interfaces

Let `k` be the number of nontrivial ordinal cycles. Each has at
least two points. The helper's checker enforces disjoint block
endpoints, bichromatic blocks, and a forest of the cycle
multigraph, including the prohibition of parallel edges. Thus
`beta<=k-1`, where `beta` is the number of blocks. A component
with `t` cycles has at least `2t` marked points and uses `2(t-1)`
endpoints, so it has an unused point available for its sink.
There is at most one sink per component; in particular `sigma<=k`.

The weighted path induction applies with nonnegative cycle
weights in `{0,1,2}` and gives at most one component of total
weight exactly one, at every requested cut. Its algorithm takes
only original consecutive pairs; a deletion in its proof does
not introduce an edge later used by the lifted plan.

Leaf elimination assigns block residues `(s,-s)`, a nonzero
component demand to its sink, and zero to other points. The
cycle code equations are consistent because these residues have
the prescribed cycle sums. On each cycle they fix cumulative
L residues `z` up to one phase. Each block then imposes one phase
difference equation. The forest condition makes these solvable,
with the phase containing point zero anchored by `z_0=0`.
The wrap equation uses `z_m=z_0+v` and is included by the helper.

Consequently the gap residues `lambda_i` satisfy

\[
\sum_i\lambda_i\equiv v\pmod3,
\qquad \lambda_x=s_x\quad\text{at every flow start }x.
\]

These are exactly the inputs required by the new source assignment.

## Spatial placement and literal perfect blocks

Block endpoint disjointness implies that a gap immediately before
a block start is inert. A flow gap is `R^c L^l`, with
`l=s mod3`. Its preceding inert gap needs `R^H LL` at its end
only when `H>0`, with

\[
H=(2-c)\bmod3\in\{0,1,2\}.
\]

The gap after its endpoint starts with `L^a_0`, where
`a_0=(-s) mod3`. A sink instead needs `RR` immediately before
its point, and nothing immediately after it. An inert gap's
beginning piece has length at most two and its end piece length
at most four. At gap eight its free middle has length at least
two, enough to attain every prescribed L-count residue.

The perfect block first makes `H` right hops, then processes
all flow L tokens from left to right, then the following
`a_0` L tokens from left to right. Each L token makes
`(c+H+1)/3` left jumps. This is a positive integer, including
`c=0`, because `c+H+1` is a positive multiple of three.

All marked/background comparisons follow the middle-token
inequality inside the relevant marked target arc. All involved
original background positions are in
`[X-H-2,Y+a_0]`. Their separation is at most `g_x+7`, whereas
`m>=4` for a bichromatic block and
`n>=g_x+4+8(m-1)>g_x+7`. Therefore all R/L passes are also
inverted, including across a cyclic cut.

The complete support of a block is its flow gap, its two marked
endpoints, the reserved end of its preceding gap and the reserved
beginning of its following gap. Neighboring blocks can share an
inert gap but touch disjoint ends of it. Sink headers occupy an
inert gap's end and are disjoint from any preceding block's
beginning piece. Thus every block can be executed in the helper's
order without touching another block's reserved tokens or a core.

The outgoing-code changes are `-l` at the start, `-a_0` at the
end, `-(l+a_0)` at each run R, and an additional `-3` at a hopped
R. L codes stay zero. The endpoint and all background residues
are consequently cleared at zero waste.

## Exact source quotas

Write `G=sum g_i`, `F=sum lower_i`, and `U=sum upper_i`, all
before reserving the shared packet. The constructor's endpoints
are the actual least and greatest counts obeying the fixed
pieces and the prescribed residue. Their differences are
nonnegative multiples of three.

For a flow gap the least L count is `s`. Its following beginning
piece has `a_0` L cells, and `s+a_0` is zero or three. Hop ends
use at most two L cells per block. Every inert gap adds at most
two L cells for its count residue. Hence

\[
F\le3\beta+2\beta+2(m-\beta)=3\beta+2m.
\tag{1}
\]

This accounts for overlapping requirements in an inert gap by
adding their counts; their cells are disjoint by the spatial
argument. There is no sink-dependent L requirement.

In a flow gap the least R count is
`c_0=(g_x-s) mod3`. Its preceding hop end needs
`H=2-c_0` R cells. These sum to exactly two, including `H=0`.
Sink headers need two R cells each. Every inert gap needs at
most two further R cells for the congruence. Thus

\[
G-U\le2\beta+2\sigma+2(m-\beta)=2m+2\sigma.
\tag{2}
\]

Each ordinal cycle has an ascent and a descent, so its total
ascent/descent counts `A,D` obey `A,D<=m-k`. The prescribed
quotas are `v=b-A` L backgrounds and `G-v=a-D` R backgrounds.

Under (R), (1) and `beta<=k-1` give

\[
v-F\ge b-(m-k)-(3\beta+2m)
\ge1.
\]

Both `F` and `v` have residue `sum lambda_i`, so `v-F` is a
multiple of three. It follows that `v-F>=3`, supplying the
shared packet. For the other side, (2) and `sigma<=k` give

\[
U-v=(a-D)-(G-U)
\ge a-(m-k)-(2m+2\sigma)\ge-2.
\]

Again `U-v` is a multiple of three, hence `U-v>=0`. This
proves the R supply. The quantity divisible by three here is
the quota difference `U-v`; `a` need not be divisible by three.

The extra packet fits in a flow gap: `g>=8`, `s<=2` give
`upper-lower>=6`. If there are no blocks, no beginning piece
exists and an inert gap has only an optional `RR` end. It has
at least six free cells, so it also admits increasing its least
L count by three. Increasing the chosen lower endpoint by three
does not change `U` or any residue. All intervals then contain
every count between their endpoints in steps of three. The
greedy filling is therefore exact whenever `F+3<=v<=U`.

The materialized assignment has degree zero and every ordinary
source displacement lies in `[-a,b]`. Its actual affine length
is `ab-q`; the already proved minimum-lift characterization
also makes it a physical minimum source.

## A direct bound on the marked code

For completeness, the source's code cap can be proved without
an additional L-before-sink condition. Put `f(i)=w(i)-b`.
In an ordinary source, `f` is an affine permutation and

\[
i-n\le f(i)\le i,
\qquad \sum_{i=0}^{n-1}(i-f(i))=nb.
\]

For every integer cut `t`, exactly `b` strands satisfy
`j>t>=f(j)`. This count is constant as the cut advances by one:
the strand ending at `t+1` enters exactly when the strand
starting at `t+1` leaves, unless both are the same fixed strand,
when neither does. Summing crossing counts over one period
gives total `nb`, proving the asserted count.

Every outgoing inversion of cell `i` is among these `b` strands
at the cut `i`, because `f(j)<f(i)<=i`. For a marked nonfixed
cell `f(i)<i`, the preimage of `i` is strictly to its right and
is one crossing strand excluded from this inversion set.
Thus a marked code is in fact at most `b-1`. R backgrounds
have exactly code `b` and L backgrounds code zero.

The two reserved R backgrounds before a sink are untouched by
blocks. The sink's code `R` is also untouched. Since `3|b`,
`R=1 mod3` forces `R<=b-2`, and `R=2 mod3` forces
`R<=b-1`. Therefore `(b,b,R)` satisfies the protected-core
dominance condition in both cases. No separate L-before-sink
reservation is necessary for the residue-one case.

The reserved flow L run stays consecutive after its block and
has zero codes; the reserved inert middle stays untouched when
there are no blocks. The packet avoids all sink cores.
The shared-packet theorem can now close every sink.

## Waste and the physical upper bound

For a forest component of total cycle weight `t`, the sink
residue is `-t mod3` and its cost is `2(-t mod3)`. This is at
most `t` except at `t=1`, where it equals `t+3`. The forest
has at most one such exception. Cycle charges are nonnegative,
sum to `q`, and dominate their residues as integer weights.
Consequently `W<=q+3` for every chosen cut.

The word has `3N=ab-q+W<=ab+3`. Both `ab` and `3D(n)`
are divisible by three. As `ab<=floor(n^2/4)` and
`3D(n)>=floor(n^2/4)+2`, their difference is at least three.
It follows that `N<=D(n)`. This argument works for every
interior offset divisible by three meeting the supply conditions;
near-central alignment is not otherwise used.

For `|n-2b|<=3` and every gap at least eight,
`n>=9m` and `a,b>=ceil((9m-3)/2)>=4m`; the final inequality
holds at `m=2` by the integer ceiling and for every `m>=3`
directly. Since `k<=m/2`, even the conservative supply
inequalities follow. The stronger (R) is therefore automatic too.

## Validation used

The completed parent report has the matching constructor and
core hashes, 14,152 independently replayed words, 4,775,702
moves and 325,830 wrapped moves. I inspected its coverage and
literal verifier rather than repeating that broad suite.
The new integer refinements are justified by the congruence
proof above. `check_sparse_refined_supply.py` makes separate
targeted probes at newly admitted L and R supply endpoints,
using a private in-memory copy with only the domain guard changed.
The original parent code is preserved; the probe's literal
results are in `sparse_refined_supply_checks.json`.

Those probes passed: 96 words (44 new L endpoints and 52 new R
endpoints), 70,278 moves and 1,782 wrapped moves. They include
25 residue-one sink cases with no separately reserved four-L
start piece. They supplement the integer proof and do not assert
coverage of the full arbitrary-input goal.
