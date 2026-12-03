# An exact obstruction to separating the maximum row from the child word

The maximum-row source reduction is valid. A natural two-factor
implementation introduces an exact, gap-dependent crossing cost that
the source deficit does not record. This calculation identifies the
required interaction in a joint compiler; it is not a diameter
counterexample.

## Source reduction and the strict refinement

Let `w` be a nonidentity degree-zero affine permutation of period
`n`, with displacement width strictly less than `n`. Write
`M=max code=max displacement`, remove its `p` maximum-code
vertices, and let `m=n-p`. With `alpha` the increasing periodic
enumeration of the remaining vertices, the proved maximum-row
quotient is

\[
f=\alpha^{-1}(w-M)\alpha,\qquad u=f+M.
\]

The strict width excludes `w(i)-M=i-n`, so

\[
j-m+1\le f(j)\le j-1,
\qquad 1-r\le u(j)-j\le M-1,\qquad r=m-M\ge1.
\]

The quotient is degree zero, has width at most `m-2`, and has
incoming code at most `r-1`. Its outgoing code is exactly the
surviving code. The ordinary representation has `A=M,D=r,v=0`,
therefore

\[
E=pM+E_c,
\qquad q=Mr-E_c\ge c(\tau)\ge M,
\qquad E+q=M(n-M).
\tag{1}
\]

The final inequality uses at least one descent in every ordinal
cycle, so there are at most `r` cycles and `c=m-#cycles>=M`.
These are source statements; no child sorting word is lifted by
the source reduction itself.

## Exact inflation formula

For the child `u`, let

\[
K_i=\#\{j\le i:u(j)>i\}
    =\#\{j>i:u(j)\le i\},
\]

where periodic copies are included. Equality is the degree-zero
flux identity. Since every negative child displacement is at
least `1-r`,

\[
0\le K_i\le r-1.
\]

Let `g_i` be the number of removed maximum vertices in the gap
between `alpha(i)` and `alpha(i+1)`, so `sum g_i=p`. Define the
ordinary inflation `U` of the child by

\[
U(\alpha(j))=\alpha(u(j)),\qquad U(x)=x
\quad\text{at every removed vertex }x.
\]

Then `U` is a degree-zero affine permutation of period `n`, and

\[
\boxed{\ell(U)=E_c+2I,\qquad I=\sum_i g_iK_i.}
\tag{2}
\]

Proof: increasing periodic reindexing preserves every inversion
whose two endpoints are remaining vertices, giving `E_c`. A
removed vertex in gap `i` is fixed by `U`. It has exactly `K_i`
incoming inversions from child strands crossing that cut forward
and exactly `K_i` outgoing inversions from child strands crossing
it backwards. Summing over removed vertices gives `2I`. No
inversion has two removed endpoints, since they are fixed and
ordered. This counts periodic inversions as well as nonwrapping
ones.

Thus the child length is not the length of its lifted action.
Equation (2) holds for any actual child source in this construction,
independently of the sorting word chosen for it.

## The binary factor and the cancellation obligation

Define `B` by

\[
B(\alpha(j))=\alpha(j-M)+M,\qquad B(x)=x+M
\quad\text{at every removed vertex }x.
\]

Its outgoing codes are zero on remaining vertices and `M` on
removed vertices; it has length `pM`. The exact factorization is

\[
\boxed{w=B\circ U.}
\tag{3}
\]

Indeed, on a remaining vertex, its right side is
`alpha(u(j)-M)+M=w(alpha(j))`, and it agrees at a removed vertex
too. Both factors have degree zero.

Separately sorting the actual factor `U`, then the actual binary
factor `B`, gives an exact parent waste

\[
W_{\rm parent}=W_U+W_B+2I.
\tag{4}
\]

Every factor waste is nonnegative. Consequently even two perfect
factor words require at least `2I` parent waste. The cancellation
deficit

\[
\ell(B)+\ell(U)-\ell(w)=2I
\]

must be used while compiling the word; it cannot be discarded
by treating the quotient and binary layer as independent sorts.
The general estimate `I<=p(r-1)` is not bounded by `q` uniformly
over background-gap placement.

## A high-length actual-budget obstruction

Take `n=20,M=9,m=11,r=2,p=9`, with child

\[
u=(3,0,1,2,10,4,5,6,7,8,9).
\]

Its two contiguous stars have heights three and six, so `E_c=9`
and `q=9`. Put all nine removed vertices in the gap after child
vertex zero. That cut has `K_0=1`, hence `I=9`. The parent is

\[
w=(3,10,11,12,13,14,15,16,17,18,
   0,1,2,19,4,5,6,7,8,9).
\]

It has strict displacement interval `[-10,9]`, length `E=90>=n`,
and actual parity allowance `D(20)=34`. Yet (2)-(3) give

\[
\ell(U)=27,\quad\ell(B)=81,
\quad J(U)+J(B)\ge9+27=36>34.
\]

Thus this particular factor-separated compiler cannot meet the
actual diameter allowance, even under the optimistic assumption
that each factor sorts perfectly.

The parent itself sorts perfectly in thirty moves: all its codes
are divisible by three and its cells 10,11,12 form a zero-code
packet. This is a compiler obstruction, not a fixed-source or
physical-distance obstruction. The full parent word and both
actual factors are saved in `maximum_row_interface_example.json`.

## Thin-child structure, and its limit

When `r=1`, the strict child displacements are nonnegative and
sum to zero, so `u=id`. The ordinal derangement is the forward
full cycle. This is the binary maximum-row case.

When `r=2`, child displacements are at least minus one. At an
integer cut, at most one strand can cross backwards: it must
start at the next cell and move left by one. Degree zero implies
at most one forward crossing too. A positive head of displacement
`h` crosses the next `h` cuts forward, forcing the next `h` cells
to have displacement minus one. Its component is therefore the
contiguous star

\[
(i+h,i,i+1,\ldots,i+h-1).
\]

Stars have disjoint supports; all other cells are fixed. Their
outgoing head codes equal their heights and all tail codes are
zero. Compatible stars have heights divisible by three and
sort independently by perfect right jumps in the actual child.
For these children `K_i` is precisely the indicator that the
cut lies inside a star. Formula (2) still charges two crossings
for every removed vertex inserted into a star, so this easy
child theorem does not by itself compile a parent word.

`maximum_row_interface.py` checks the exact factors, codes,
degrees, fluxes and formula (2) on 23 targeted models, including
the explicit obstruction. The all-size proof is the flux and
inversion-count argument above.
