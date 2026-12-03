# A general maximum-code source reduction

This reduces every nonidentity minimum compatible affine source to a
smaller strictly minimum compatible source. It does not yet lift a
sorting word with the required waste budget.

Let `w` be a degree-zero affine permutation of period `n`, with
displacement range at most `n`. Let `c_i` be its outgoing code and
`M=max c_i>0`. Put `R={i:c_i=M}` in each period, and let `U` be its
complement, of size `m` per period.

**Theorem.** There is a degree-zero affine permutation `u` of period
`m` whose code is exactly the surviving entries `c_i`, `i in U`, in
circular order. Its displacement range is at most `m-1`, and

\[
\ell(w)-\ell(u)=|R|M.
\]

If the original code is divisible by three, the quotient remains so
and its maximum code drops by at least three.

## Remove fixed points after a common translation

The exact code-capacity theorem gives `M=max(w(i)-i)` and says that
`c_i=M` exactly when `w(i)-i=M`. Set `F(i)=w(i)-M`. Then `F(i)<=i`,
and the vertices of `R` are precisely its fixed points.

Since `F` is a bijection and fixes every `R` vertex, it maps `U` onto
`U`. Enumerate `U` increasingly by `alpha`, with
`alpha(j+m)=alpha(j)+n`, and define

\[
f(j)=\alpha^{-1}(F(\alpha(j))).
\]

The source range implies `i-n<=F(i)`, and `F(i)<i` on `U`. Thus

\[
j-m\le f(j)\le j-1.
\tag{1}
\]

## The quotient degree is minus M

Every arc of `F` points weakly left. The number of arcs crossing a
half-integer cut is constant, because shifting a cut adds one source
and removes one target. Its period average is

\[
\frac1n\sum_i(i-F(i))=M.
\]

The removed fixed points have zero-length arcs. Compressing their
complement preserves the cut-crossing count `M`. Consequently

\[
\sum_{j=0}^{m-1}(f(j)-j)=-Mm.
\]

Set `u(j)=f(j)+M`. This is degree zero. Inequality (1) places every
displacement `u(j)-j` in `[M-m,M-1]`, an interval of width `m-1`.
It is therefore strictly minimum at its own period. It also follows
that `M<=m`; if `M=m`, the quotient is the identity.

## Exact surviving codes

A maximum-code vertex has displacement `M`, hence incoming code zero
by the net-degree identity. No inversion enters an `R` vertex. Every
outgoing inversion of a `U` vertex therefore ends at another `U`
vertex.

Subtracting the common target value `M` does not change comparisons.
Increasing reindexing by `alpha` preserves the order of both source
and target vertices. Adding `M` to all quotient targets again leaves
comparisons unchanged. The quotient outgoing inversion counts are
therefore exactly the old `c_i` on `U`, including periodic copies.

The deleted entries all equal `M`, giving the length formula. Removing
all maxima lowers the maximum; for codes divisible by three, the
drop is at least three. Zero-code vertices are never removed.

This proof actually establishes the structural reduction for every
minimum affine source, without the divisibility assumption. That
assumption is used for compatibility and the three-crossing budget.

## What this does and does not give the sorter

Repeated deletion gives a finite compatible hierarchy with strictly
decreasing maxima and periods, terminating at the identity. Every
layer has length contribution `|R|M`, divisible by three.

It does not follow that each layer can be inserted using only
`|R|M/3` perfect moves. When the quotient is the identity, a source
such as `(0,6)^6` still needs fourteen fixed-lift moves rather than
twelve. Its minimum lift has no perfect first move.

A sufficient, still unproved, bank-lifting statement would be

\[
J(w)\le\frac{|R|M}{3}+
\max\{J(u),\;\ell(u)/3+2\}.
\tag{2}
\]

Induction through this source reduction would then prove the desired
compatible waste-six bound. In particular, a construction must share
one bootstrap allowance through the hierarchy; summing an extra two
moves independently at every layer is too weak.

No arbitrary sorting-word lift is assumed in (2). Quotient neighbors
can be separated by maximum-code vertices, and non-inverted quotient
passes can introduce new crossings with those vertices. The precise
remaining obligation is a budget-preserving bank lift or another
global front mechanism.

## Implementation checks

`maximum_deletion.py` constructs the actual quotient targets by
periodic ordinal conjugation. `verify_maximum_deletion.py` checks
literal outgoing inversion counts, source/quotient degree, strict
quotient range, and the inverse relation
`alpha(u(j)-M)=w(alpha(j))-M` through every layer. Its finite samples
guard the all-size proof; they do not establish (2).
