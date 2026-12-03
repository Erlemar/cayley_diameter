# Independent review of the incoming-four compatible theorem

Reviewed `zero_corridor_review/general_compatible_goal/`
`NORMAL_FORM_AND_THIN_FOUR.md`, `thin_incoming_sorter.py`,
`binary_run_two_sorter.py` and the support-run clipping proof.
The new structural exclusion and finishing case split are sound.
The theorem is a full quantifier on minimum compatible affine
sources with maximum incoming code at most four and period at
least six. It does not assert the incoming-unbounded theorem.

Hashes reviewed:

- `thin_incoming_sorter.py`:
  `59274e265688c18267181691909f40b257ec3b0af4121b2a8e15d47d662e7c2a`;
- `binary_run_two_sorter.py`:
  `5224bed4a889fe330696709f5f4445b6b077b02cc309172ddaeca649f097fb40`.

## Normalization and quotient packing

For compatible codes, the gap of at least three between different
code values makes the strict-head test exactly the perfect-right
test. Such a move subtracts three only from its head code, preserves
compatibility/minimum range, and does not increase any incoming
count. In its terminal right-normal form, each maximum vertex has
another maximum within the next three cells. Thus successive
maximum vertices have at most two nonmaximum vertices between
them, `p>=n/3`, and `m<=2p`.

Maximum vertices have incoming zero. Their `pM` outgoing edges
enter the other `m` vertices, of incoming capacity at most `a`.
Therefore `pM<=am<=2ap`, giving `M<=2a`. For `a<=4`, a positive
compatible maximum is consequently three or six.

At `M=6`, maximum deletion leaves code zero or three. For a child
zero at ordinal `j` of incoming count `s`, its child label is
`u(j)=j-s`. Net inversion degree and ordinal reindexing give

\[
\begin{aligned}
t_{\alpha(j)}(w)
&=\alpha(j)-\alpha(j-6-s)-6\\
&=s+\#R\text{ in }(\alpha(j-6-s),\alpha(j)).
\end{aligned}
\]

This is exact, with all periodic copies included. An interval
spanning `6+s` ordinal steps contains `7+s` U vertices. Since
every full U run has length at most two, its open interval has
at least `ceil((5+s)/2)` R vertices. Thus `s>=2` forces original
incoming at least six, contradicting the bound four.

If a positive child vertex had incoming at least one, follow an
outgoing inversion until reaching a zero. Such a path is finite:
its domains increase while its lifted targets decrease, whereas
periodicity gives a fixed lower displacement bound. Transitivity
makes the final zero inverted by both the positive vertex and an
incoming predecessor, giving incoming at least two. Consequently
positive vertices have incoming zero and every nontrivial edge
ends at an incoming-one zero.

Equivalently the child has all displacements at least minus one.
Degree-zero flux now gives at most one forward strand at every
cut, since a backward strand can only start at the next cell.
A positive head of height three therefore forces the following
three cells to be incoming-one zeros: its component is a
contiguous star.

For each of these zeros, original incoming at most four requires
exactly three R vertices in its seven-step U interval. Its eight
U vertices must form four complete pairs separated by those
three isolated R vertices. The last U is the second member of
a physical pair, so the next U is separated from it by an R.
The next ordinal zero cannot itself end another such equality
packing: ending a full pair would require its preceding U to
be physically adjacent. Thus two consecutive star zeros cannot
both have original incoming at most four. The child is identity,
and the height-six right-normal form is binary.

This equality argument remains valid when the interval crosses a
period or includes repeated residue classes: its endpoints and
interior copies are distinct integer positions, and full U runs
are bounded in the entire periodic sequence. No small-period
exception or extra strict-width assumption is missing.

## Finishing cases

For binary height six, incoming capacity bounds the positive/zero
ratio by `2/3`. Packet absence excludes two consecutive empty
positive-gap counts. If no gap one preceded a gap zero, pairing
each zero gap with its preceding gap at least two would give
average at least one, a contradiction. Hence the ordered-pair
motif `(0,6,0,0,6)` occurs.

At height three, the three-gap incoming sums are at most four.
A run at least four forces consecutive empty gaps and a packet.
A run three has a zero neighboring gap; its double-zero support
satisfies the proved perfect-run clipping condition. Otherwise
all positive runs have size one or two.

The run-two grammar's remaining cyclic cases are exhaustive:
isolated positive followed by double zero; mixed run sizes with
single-zero transition one to two; double zero with all runs two;
or uniform patterns `(0,M,M)^z` and `(0,M)^r`. The inverse of the
first uniform pattern has code `(2M,0,0)^z` because `3|M`, so its
ordered-pair seed applies. The alternating loop's three-left
height reduction and three-move terminal identity follow from
the adjacent code rule, for every `n=2r>=6`. Its seed costs waste
four and its sole closing step costs waste two. No fresh bootstrap
is charged for each height loop.

The API case split matches this proof. The final full-word replay
checks the actual affine endpoint even where a helper endpoint
is assigned symbolically in the outer constructor. I inspected
the completed independent report instead of repeating its suite:
1,077 minimum incoming-four sources and 576 run-two sources,
15,586 literal moves, 4,626 wrapped moves, including unrestricted
initial maxima up to 90 and every terminal branch.

## A useful all-height structural corollary

The quotient estimate extends beyond incoming four. In a minimum
compatible right-normal source of incoming maximum `a` and
outgoing maximum `M`, a child zero of incoming `s` satisfies

\[
t_{\alpha(j)}(w)\ge
s+\left\lceil\frac{M+s-1}{2}\right\rceil.
\]

Therefore

\[
M+3s-1\le2a.
\]

A positive child vertex of incoming `t` has a descendant zero
of incoming at least `t+1`, by the same inversion-path argument.
The entire maximum-deletion child consequently has

\[
\boxed{a_{\rm child}\le
\left\lfloor\frac{2a-M+1}{3}\right\rfloor.}
\]

For a nonidentity normalized source `M>=3`, this strictly reduces
incoming height. It is a general geometric contraction, not a
sorting-word lift. The interaction/phase compiler remains needed
when reinserting the maximum row.

At incoming five it already makes the height-nine normal form
binary. Height six permits only quotient stars of height three.
If there are `t` such heads and `z` child zeros, then `z>=3t` and
`6p+3t<=5(z+t)` imply `p/z<=17/18<1`. A full incoming-five
finishing theorem would still require a proved seed/closure
argument for this nonbinary height-six case; none is asserted here.

### A proved long-run reduction at incoming five and height six

In that height-six right-normal form, write `H` for a maximum code
six and `L` for a lower positive code three. Its child consists of
stars of height three, so distinct `L` vertices have at least three
zero U vertices between them. A maximal positive run consequently
contains at most one `L`.

If a run contains `L`, write it `H^x L H^y`, and let `j` be the
following zero. This is the first child star tail, so its child
incoming is one. Its eight-U interval has at most four R vertices.
When `y>0`, its last U run is a singleton, so at least five U runs
and four R clusters are necessary. The displayed run contributes
extra R vertices `(x-1)_++(y-1)_+`, forcing `x,y<=1`. The only
length-three possibility is `HLH`; equality requires its preceding
U pair to consist of two zeros. When `y=0`, the interval ends in
the U pair `(L,zero)`, and at least three R clusters are needed.
It follows that `x<=2`. The length-three case `HHL` again forces
four full U pairs and a double zero immediately before the run.

For a run `H^t`, `t>=3`, a following child zero of incoming one
would require at least four R clusters plus the run's `t-1`
extra R vertices. Its original incoming would be at least `t+4`,
too large. Thus the following child zero has incoming zero. Its
seven-U interval requires at least three R clusters, giving
original incoming at least `t+2`. Hence `t=3`. Equality packs the
U runs as `2,2,2,1`, with a preceding full pair of zeros. A positive
U in that pair would make the following zero a star tail, contrary
to its incoming zero.

Therefore **every maximal positive run of length at least three
is exactly three and has a double zero immediately before it**.
The perfect support-run clipping theorem applies. Its height-three
remainder has zeros where the old `L` vertices stood. Any remaining
positive run of length three must be an old `HHH`, and retains its
preceding double zero; it can be clipped perfectly too. If no such
run remains, the complete run-two grammar applies. Thus the long-run
branch of the nonbinary height-six/incoming-five normal form is
settled by these existing compilers.

This does not settle the original height-three/incoming-five branch.
For example `(0,3,3,3,0,3,0,3)^k` has incoming maximum five and no
double zero, including strict minimum sources at `k>=2`. It is an
explicit remaining input for a separate incoming-five finishing
argument, not a counterexample to the waste-six or diameter targets.

Subsequent continuation resolved this input by the general nine-cell
motif in `PERIODIC_INCOMING_FIVE.md`. Its seed and protected core
provide waste six, arbitrary compatible outside heights, and a
five-move perfect eight-cell stream. All periodic `k>=2` have
explicit `5k+2` words. The other incoming-five run-four orientation
requires the sibling's distinct five-cell h4 core; it is not implied
by a one-to-zero gap transition.
