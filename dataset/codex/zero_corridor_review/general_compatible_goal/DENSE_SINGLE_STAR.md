# A dense balanced maximum-row compiler above one child star

**Theorem.** Let `M>=6` be divisible by three, `n=2r`, `r>=M+1`.
The unique degree-zero affine source with code

`(M,M-3,M,0,M,0,...,M,0)`

has a complete fixed-lift word of waste six, of length

\[
J\le\frac{M(r+1)-3}{3}+2
=\frac{M(r+1)}3+1.
\]

Any cyclic anchor is permitted. Its incoming maximum is `M+2`,
beyond the incoming-five and quotient-star capacity strip for large
`M`. This is a genuine balanced dense insertion compiler, but only
for the stated one-star scaffold. It does not lift arbitrary child
words or settle arbitrary compatible sources.

## Literal source and minimum range

The `r` maximum-code cells have displacement `M` and incoming zero.
Delete them after subtracting target translation `M`. The quotient
has period `r` and code `(M-3,0,...,0)`: one star followed by `M-3`
incoming-one zeros. Its remaining zeros have incoming zero.

Every pair of consecutive quotient cells has one deleted maximum
cell between them. The lower positive head has original incoming
three, hence displacement `M-6`. A quotient star zero has original
incoming `M+2`, hence displacement `-M-2`; an untouched quotient
zero has incoming `M`, hence displacement `-M`.

Thus the original degree-zero displacement range is exactly
`2M+2<=2r`. It is a minimum lift, and its length is
`rM+(M-3)=M(r+1)-3`.

## A perfect front exposes a finite bank layout

Use offset zero at the first displayed maximum cell. Make

`L_0 L_2 ... L_{n-4} R_1 L_{n-3} R_0 L_3 L_5 ... L_{n-7}`.

These are exactly `n-2` perfect moves. The local identity
`(X,Y,C,0)->(0,X-1,Y-1,C-1)` for positive `X,Y,C` gives the left
front transport. The two right jumps have their charged head larger
than both the crossed anchor and the zero entries by the required
amounts; `M>=6` supplies all inequalities.

Put `j=n-5`. The resulting eight-cell cyclic window at `j` is

\[
K_M=(M-5,M-4,0,M-4,M-3,0,M-5,0).
\]

The complementary cells `3,...,n-6` have code zero on odd cells and
`M-6` on even cells. This is a full literal-code identity, not a
residue-only normal form.

For `M=6`, `K_M=(1,2,0,2,3,0,1,0)` and the complement is zero.
The local terminal word

`L_4 R_3 R_4 L_1 L_0`

has changes `-1,-1,-3,-1,-3`, waste six, and gives affine identity.
Together with the perfect front it has the claimed length.

## At larger height, a waste-two seed produces the uniform B14 bank

Assume `M>=9`. The cells immediately after the displayed window
have code `0,M-6`. Make `R_{j+6}` across
`(M-5,0,0,M-6)`. It has change minus one and waste two; it creates
three zeros at `j+5,j+6,j+7`.

Then make four perfect right jumps at
`j+4,j+3,j+1,j`. They pass this packet backwards through the
compatible head and charged positive heads. The restored packet is
at `j,j+1,j+2`, and the seven-cell core beginning at `j+3` is

\[
(R,R+1,0,R+1,R+2,R+3,R+1),\qquad R=M-8=1\pmod3.
\]

Every outside code is compatible. This is exactly `B14` raised by
`R-1=M-9` on its positive entries. The uniform-bank theorem lowers
its height with perfect packet sweeps and pays its terminal waste
four once. Thus seed waste two plus bank waste four gives total
waste six, regardless of `M`, `r` or cyclic wrapping.

The explicit compiler is `dense_single_star.py::dense_single_star_word(w,anchor)`.
It checks the complete source pattern, degree, minimum range,
intermediate full codes, every literal length change and affine endpoint.

## Physical upper budget and scope

For this family `X=r^2` and

`X-ell = r^2-M(r+1)+3 >=4`,

with the minimum at `r=M+1`. Since `3D(n)-X>=2`, the complete
word fits the requested diameter allowance. Its fixed-lift waste
six does not imply optimality for every source or every physical
permutation in the family.

The independent audit checks 30 dense insertion words at heights
`M=6,9,12,18,30`, each at three periods and two cyclic anchors.
Those checks are part of `lifted_bank_dense_star_verification.json`.
The all-height theorem follows from the exact front identities and
the uniformly lifted finite bank certificate.

The remaining general maximum-insertion problem has arbitrary
lower-source codes and arbitrary placement of the maximum cells.
This theorem supplies one controlled compiler in the balanced
region, rather than assuming an arbitrary closed child word lifts.
