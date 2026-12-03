# Every normalized M6/incoming5 compatible source has waste at most six

Let `w` be a minimum degree-zero affine lift with code in `{0,3,6}`,
maximum code six, maximum incoming code at most five, and no perfect
right jump. Then it admits a fixed-lift word of waste at most six.
The cyclic layout, number of lower-code vertices and period are
unrestricted. This theorem does not settle all incoming-five sources,
whose normalized height-three branch has further layouts.

Write `H` for code six, `L` for code three, and `Z` for zero.
Maximum-code vertices are `H`; they have incoming zero. Right normality
gives at most two surviving `U` vertices between successive `H` cells.
Here `U` includes both `L` and `Z`.

Maximum deletion gives a compatible quotient `u` with incoming at
most `floor((10-6+1)/3)=1`. Its nontrivial components are disjoint
stars: each `L` is followed by three consecutive quotient `Z` cells.
Thus different `L` cells are separated by at least three `Z` in `U`
order. An isolated physical `L` is impossible, since `(Z,L,Z)` would
be three consecutive `U` cells between `H` cells.

## Every long positive run is length three with a double zero before it

For a quotient zero at ordinal `j`, of incoming `s in {0,1}`, the
full incoming count is

`s + #H in (alpha(j-6-s),alpha(j))`.

Count the `H` clusters in this open interval. Every intervening run
of `U` cells has length at most two. A cluster of `r` adjacent `H`
cells contributes `r-1` additional `H` cells beyond its one cluster.
All counts include periodic copies.

A maximal positive run contains at most one `L`. If it has one,
write it `H^a L H^b`; its first following zero is a quotient star
zero, so `s=1` and the interval has eight `U` vertices including
its endpoints.

If `b>0`, the interval ends at a singleton `U` after the last `H`.
It needs at least four `H` clusters. The two run clusters contribute
extras `(a-1)_+ +(b-1)_+`, while full incoming permits at most four
`H` cells. Hence `a,b<=1`. The only long run is `HLH`; equality
forces all the other `U` runs to be full pairs. In particular the
pair immediately before the first `H` is two quotient zeros (the
three cells preceding the current star head in `U` order are zeros).
So a double zero precedes `HLH`.

If `b=0`, the interval ends with the pair `(L,Z)`. It requires at
least three `H` clusters, so `a<=2`. A long run can only be `HHL`.
Equality again packs four full `U` pairs, giving a double zero
immediately before the positive run.

For an all-`H` positive run of length `r>=3`, if its first following
zero had `s=1`, the singleton endpoint would require at least four
clusters, plus `r-1` extra `H` cells, exceeding incoming five.
Therefore this zero has `s=0`. Its interval has seven `U` vertices
and a singleton final endpoint, requiring at least three clusters.
So it contains at least `r+2` `H` cells, and `r=3` is the only long
possibility. Equality packs `U` lengths `2,2,2,1`. The pair before
`HHH` contains two zeros: if it were `(L,Z)`, the following zero of
the run would be a star zero with `s=1`, contradicting `s=0`.

This proves the support criterion for every long run. Its height-three
factor is perfectly sortable by `PERFECT_RUN_CLIPPING.md`. Apply that
zero-cost factor to `w`. All original `L` codes vanish, and every
`H` becomes code three. Remaining positive runs have length at most
three; any run of length three was an original `HHH` and retains
its preceding double zero. Therefore the remainder either has a
perfect run factor or belongs to the complete binary run-two grammar.
Its waste is at most six, as is the original source word.

The long-run packing argument was independently derived and reviewed
by the capacity agent. It uses only the source hypotheses and literal
quotient comparisons.

## Input-complete density grammar when all positive runs have length <=2

Suppose no long run occurs. The positive blocks are

`S=H`, `X=HH`, `Y=HL`, `T=LH`.

Let `p` count `H`, `t` count `L`, and `z` count `Z`. The disjoint
quotient stars give `z>=3t`. All incoming counts on `U` are at most
five, hence

\[
6p+3t\le5(z+t),\qquad
6p\le5z+2t\le17z/3,
\]

so `p/z<=17/18<1`.

Let `h` count `X` blocks and `k` count double-zero runs. If there
are `s` singleton `S` blocks, then

`p=s+2h+t`, `z=s+h+t+k`, so `k>h`.

The following concrete seeds sort with total waste six:

| Block transition | Actual motif | Compiler |
| --- | --- | --- |
| `S` through double zero | `(0,6,0,0,6)` | ordered r1 pair |
| `S` through single zero to `X` | `(0,6,0,6,6,0)` | parent's last-r1 core |
| `S` through single zero to `T` | `(0,6,0,3,6,0)` | new first-r2 core |
| `X/T` through double zero to `X/Y` | `(6,0,0,6,C,0)`, `C=3/6` | relaxed last-r2 core |

If the first transition's next positive were `L`, its preceding
`S=H` would have a perfect right jump, so the displayed next six is
forced by normality. The other entries meet their proved order and
residue hypotheses directly.

Assume none of these seeds occurs. Right normality also forbids
`Y` followed by double zero, `T` preceded by double zero, and
`Y` through single zero to `T`: each would separate successive `H`
cells by at least three `U` cells.

Every double-zero run must therefore follow `X/T` and lead to `S`.
Following `S/Y` blocks afterwards, the first block outside `{S,Y}`
must be `X`; transitions to `T` are either a displayed seed or the
normality violation just listed. Each double zero consequently
reaches a distinct `X` block before another double zero can occur.
This gives `k<=h`, contradicting `k>h`.

At least one displayed seed occurs, proving complete closure of
every no-long-run source in the stated domain. The selector in
`normalized_m6_incoming_five.py` uses exactly these literal motifs.

## Scope and remaining obligations

`normalized_m6_word(w)` returns a full fixed-lift word. Its audit
reconstructs actual sources from their full codes, verifies the
minimum and normal-form hypotheses, and independently replays every
wrapped move. The quotient-star and cyclic-density proofs establish
all-input coverage; the finite audit only guards the implementation.

The completed literal audit replays 380 minimum sources, 7,406 moves,
and 905 wrapped moves. It includes six instances of the new first-r2
seed and 34 complete long-run clipping cases. The capacity agent
independently hand-reviewed both the long-run packing and the cyclic
block-count proof, including the distinct-first-`X` assignment.
Reports are `normalized_m6_incoming_five_verification.json` and
`normalized_m6_incoming_five_examples.json`. The independent proof
review is in
`../../general_induction_goal/strict_source_goal/THIN_INCOMING_REVIEW.md`.

This handles the normalized mixed height-six branch at incoming five.
Normalized height nine at incoming five is binary, by the same
capacity recursion, and has an ordered-pair seed because `p/z<=5/9`.
The normalized height-three branch is still open in full: for example
zero-gap counts `(3,1,1)` have incoming five and a three-positive run
without an adjacent double zero. No full incoming-five or universal
compatible theorem is claimed here.
