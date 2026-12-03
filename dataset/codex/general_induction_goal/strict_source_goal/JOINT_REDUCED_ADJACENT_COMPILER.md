# Every reduced adjacent child word has an all-inverted parent expansion

This is a general word-interface lemma for maximum-row deletion.
It removes the extra inflation cost by letting the maximum headers
move during the child action. It is a `K=2` lemma; grouping its
passes into affordable `K=4` moves is still required.

Use the maximum-row setup of `MAXIMUM_ROW_COMPILER_INTERFACE.md`.
The original maximum vertices are called headers, and the remaining
vertices are called markers. Every header has outgoing code `M`,
displacement `M` and incoming code zero. The actual child source is
`u`, with length `E_c`.

**Theorem.** For any reduced adjacent-swap word sorting the actual
child `u`, there is a parent adjacent-swap word consisting entirely
of inversions, with the same action on the markers' periodic ordinal
order. Throughout this word every header retains incoming code zero
and the headers keep their internal order. At its endpoint every
marker has outgoing code zero. If it passes headers a total of `L`
times, its length is `E_c+L`, and the remaining parent length is
`pM-L`.

## Expansion of one child inversion

Let consecutive markers currently lie at physical positions `x<y`,
using periodic copies when necessary. Their targets are `A>B`.
Between them are headers only. An intervening header with target
`H` must satisfy `H>A`: otherwise the left marker would have an
inversion entering that header, contradicting its incoming code
zero. Consequently `H>A>B` for every intervening header.

Move the lower marker `B` left, one adjacent swap at a time, across
all intervening headers and then across `A`. Every pass is inverted.
The higher marker ends immediately after `B`; the intervening headers
move one cell to the right and stay in their original order. This
performs exactly the requested child adjacent swap in marked ordinal
order.

A passed header loses one outgoing inversion and moves one cell
right. Both its outgoing code and its displacement decrease by one,
so its incoming code remains zero. The final marked/marked swap does
not touch a header. This proves the invariant needed for every
following child inversion. The expansion works across the period cut
by using the actual lifted targets and periodic marker enumeration.

Every inverted adjacent swap keeps the two updated displacements
inside their old displacement interval, so the strict minimum range
is preserved too.

## Endpoint and exact accounting

The target ordering of markers is an increasing periodic transform
of their child target ordering. Every child swap is reduced; thus
exactly `E_c` marker/marker inversions are removed, and the final
marked targets are increasing in periodic marked order. No inversion
between markers remains.

No marker can have an outgoing inversion to a header, since header
incoming code is always zero. Hence every marker has outgoing code
zero at the endpoint. All remaining inversions run from a header to
a marker. If header `j` was passed `l_j` times, its outgoing code is
`M-l_j`, so the final length is

\[
\sum_j(M-l_j)=pM-L,
\qquad L=\sum_jl_j.
\]

The prefix has `E_c` marked passes and `L` header passes. Its length
drop is exactly `E_c+L`, without any new crossing. This is a joint
reduced parent path, rather than an independent sort of the ordinarily
inflated child factor.

## Relation to four-cell words

The expansion of a child **left** perfect four-cell move is one
lower marker passing three higher markers and all headers in its
three gaps. It lifts by perfect left four-cell moves whenever the
total number of those headers is divisible by three.

A child **right** perfect move can also lift perfectly when each
of its three header gaps is divisible by three: first move the
three lower markers left through their header runs, in groups of
three headers, gathering them immediately after the higher marker;
then use one right four-cell move. All these comparisons are
inverted. This is consistent with the already proved perfect
rigid-triple insertion rule. It does not authorize arbitrary
nonperfect child words or arbitrary gap residues.

In general the expanded lower-marker runs have arbitrary residues
modulo three. Replacing their residual one or two passes independently
by generic local words can spend the diameter budget. Nor can the
remaining ordered two-class source be assigned a perfect sorter
without checking its row/column and event-order constraints.

The precise remaining obligation is to packetize these inverted
lower-marker runs together with the unfinished header crossings,
using a shared phase/bank and the actual parent parity budget

\[
W\le3\bigl(D(n)-((D(n)-E)\bmod2)\bigr)-E.
\]

For `r=1` the child is already identity and this lemma leaves the
binary header problem unchanged; that essential case still needs
the general bank or another source/word choice. No all-input upper
bound follows from this adjacent compiler alone.

`joint_adjacent_compiler.py` implements the expansion with actual
periodic targets. It tracks header identities, outgoing/incoming
codes, the moving marker enumeration and the child label relation.
The targeted verification checks 43 strict sources, 905 child swaps,
1,052 parent swaps and 65 cyclic child swaps, with exactly 147
additional inverted header passes. The checked data are in
`joint_adjacent_compiler_checks.json`.
