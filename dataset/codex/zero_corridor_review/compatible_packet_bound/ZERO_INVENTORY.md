# Zero inventory forced by a minimum compatible affine source

These structural lemmas do not prove the compatible waste-six sorter.
They isolate the zero supply that a subsequent gathering construction
can use.

Let `w` be a nonidentity degree-zero affine permutation of period `n`.
Write `c_i` for outgoing inversion code and `t_i` for incoming inversion
code. Both are periodic. Let

\[
M=\max_i c_i,\qquad \mu=\min_{c_i>0}c_i,
\qquad z=\#\{i:c_i=0\},\quad p=n-z.
\]

A zero code exists: a least target in a period has no smaller target to
its right, including later periods. The established exact capacity
theorem `FLOW_BOUNDS.md` gives `max_i(w(i)-i)=M`, and its net-degree
identity gives `w(i)-i=c_i-t_i`.

## A general incoming bound on zero-code vertices

**Lemma.** For every such lift,

\[
\boxed{\operatorname{range}(w(i)-i)
\ge M+\left\lceil\frac{\mu p}{z}\right\rceil.}
\tag{1}
\]

If `i<j` and `w(i)>w(j)`, every outgoing inversion from `j` is also
an outgoing inversion from `i`; the inversion with `j` is additional.
Consequently `c_i>=c_j+1`.

Start from any positive-code vertex. If it has a positive-code outgoing
neighbor, move to that neighbor. Its code strictly decreases, so this
process terminates at a positive-code vertex whose outgoing neighbors
all have code zero. That vertex has at least `mu` outgoing inversions.
Every one of its zero-code neighbors is also inverted against the
original vertex, by transitivity of target comparisons and increasing
cell indices along the path.

Thus each of the `p` positive-code vertices in a period has at least
`mu` outgoing inversions entering zero-code vertices. This counts
periodic copies with multiplicity. Reindexing their endpoints into one
period gives

\[
\sum_{c_i=0}t_i\ge\mu p.
\]

Some zero-code vertex has `t_i>=ceil(mu*p/z)`, and its displacement is
`-t_i`. Since the maximum displacement is `M`, inequality (1) follows.
This proof does not depend on a particular adjacent-swap sorting path.

For a source with displacement range at most `n`, (1) implies

\[
z\ge
\left\lceil\frac{\mu n}{n+\mu-M}\right\rceil
\ge\mu.
\tag{2}
\]

The denominator is positive under the minimum-range hypothesis. In
particular, if every outgoing code is divisible by three, `mu>=3` and

\[
\boxed{z\ge3.}
\tag{3}
\]

This guarantees three zero-code tokens somewhere in the source. It
does not guarantee their adjacency or a waste-six way to gather them.

## A complete constant-level minimum criterion

Suppose the only code values are zero and a fixed positive integer
`M`, with both values present. Then

\[
\boxed{\operatorname{range}(w(i)-i)\le n
\quad\Longleftrightarrow\quad z\ge M.}
\tag{4}
\]

All positive vertices have maximum code `M`, hence displacement `M`
and incoming code zero. Zero-code vertices have no outgoing inversions.
Every inversion is therefore from a positive vertex to a zero vertex.

The zero targets are strictly increasing in their infinite cyclic
order. For any positive vertex, its `M` outgoing zero inversions form
a consecutive interval in that order. If `z>=M`, this interval cannot
contain two copies of the same zero vertex. Each zero vertex therefore
receives at most one inversion from each of the `p` positive vertices
in a period: `t_i<=p`. The range is at most

\[
M+p=M+n-z\le n.
\]

Conversely the incoming average on zero vertices is exactly `Mp/z`.
If `z<M`, their displacement range is at least
`M+Mp/z=Mn/z>n`. This proves (4).

For positive levels divisible by three, (4) supplies a precise minimum
test for arbitrary circular arrangements of the two code values. It
does not prove their proposed fixed-lift excess-two bound. For instance,
alternating zeros and positive levels can have no perfect first move.
