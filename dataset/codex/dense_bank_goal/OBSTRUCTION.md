# The frozen I/A/B/C bank language is not universal

There is a genuine rejected cyclic word for the frozen four-bank
catalogue. It has 124 triple types, corresponding to 372 physical cells.
An exact all-cut tiling check and the existing parser both reject it.
The argument below rules out every bank-state choice, cyclic cut,
partition, anchor choice and frozen kernel alternative for this word.

This is an obstruction to the proposed bank-language premise. It is not
a counterexample to the physical K=4 diameter bound.

## Frozen data and ledger

The table is `bank_tile_tables.txt`, with SHA256

`48d09c252fd3e3ce90d587809db8f1273c77153e66ed9bf953d56008b1d89559`.

Its catalogue hash is

`212740c90ae811b34ced9f92e6036a4d762ef0ea9996e8369e43b71c830289aa`.

The five-cell banks, at global height h=3s, are

\[
\begin{aligned}
Z_0&=(0,0,0,0,0),\\
Z_1&=(0,h-1,0,0,0),\\
Z_2&=(0,0,h-1,0,0),\\
Z_3&=(1,0,h-2,0,0).
\end{aligned}
\]

Their inventories are `r_0=0`, `r_1=r_2=r_3=1`, and their potentials
are `v_0=0`, `v_1=v_2=v_3=-1`. The source quota for a block of N cells is

\[
R=N/2+r(Z_{own})-r(Z_{following}).
\tag{1}
\]

The checker independently reconstructs the table from all 2,334 catalogue
rows, checks every source quota (1), and checks their exact actual costs:

\[
C+W=v(Z_{own})-v(Z_{following})+3e,
\tag{2}
\]

with e=0 for normal and e=1 for special kernels. All 1,806 normal and
528 special source rows are tight in (2).

A normal edge on a word q satisfies

\[
\operatorname{parity}(q)=
[Z_{own}\ne Z_0]\mathbin{\mathrm{xor}}[Z_{following}\ne Z_0].
\tag{3}
\]

A special edge has the extra xor one. Every one of the 2,227 table-mode
edges passes this rule. Normal anchor edges are a subset of normal edges.

Consequently normal identity-free four-triple blocks preserve the
zero/nonzero bank parity. Their nonzero part is a Boolean relation on
the three charged phases Z1,Z2,Z3.

## A charged relation with zero product

The charged matrices of ABCC, CBCC and AABA, with rows own and columns
following in the order Z1,Z2,Z3, are

\[
M_{ABCC}=\begin{pmatrix}1&1&0\\0&0&0\\0&0&0\end{pmatrix},\quad
M_{CBCC}=\begin{pmatrix}0&1&0\\0&0&0\\1&0&0\end{pmatrix},\quad
M_{AABA}=\begin{pmatrix}1&1&1\\0&0&0\\0&0&1\end{pmatrix}.
\]

Their Boolean product is zero:

\[
M_{ABCC}M_{CBCC}=
\begin{pmatrix}0&1&0\\0&0&0\\0&0&0\end{pmatrix},\qquad
\boxed{M_{ABCC}M_{CBCC}M_{AABA}=0.}
\tag{4}
\]

Thus the twelve-triple word

\[
w=ABCC\;CBCC\;AABA
\]

cannot carry any charged phase when it is covered by those three
four-triple pieces. The frozen table has no identity-free normal
two-triple or six-triple piece, so a charged corridor without identities
can use only four-triple pieces.

Collapsing Z1,Z2,Z3 into one parity state loses this obstruction: each
individual matrix in (4) is nonzero, so such a quotient would assign a
self-loop to each word although their actual product is zero. Shared
inventory and potential do not make the code phases interchangeable.

## Put the obstruction in every four-block alignment

Define the identity-free corridor

\[
Q=A^5\;w\;A\;w\;A\;w\;A\;w\;A^5.
\tag{5}
\]

It has 61 letters. Its copies of w start at positions 5,18,31,44, whose
residues modulo four are 1,2,3,0. Therefore every four-block alignment
contains an aligned zero product (4).

This remains true after trimming at most five letters from either end.
All four copies of w remain entirely inside the corridor. For any
four-block alignment, one of their starts is a block boundary, and its
twelve-letter factor is a product of three consecutive frozen matrices.
A zero factor annihilates the whole charged transfer. The independent
checker also verifies all ten trim classes whose remaining length is
divisible by four.

## The rejected cyclic word

Take

\[
\boxed{X=I\;Q\;I\;Q.}
\tag{6}
\]

It has 124 triple types, with identities at positions zero and 62.
Its swap count is 122, hence even. There are no six-triple table pieces
in this word: the frozen six words either require several nearby I's or
begin IBCCCC/ICCCCC, whereas each I in (6) has at least five following A's.

Suppose a normal closed tiling existed. Each I would belong to its own
two- or four-triple piece, since the identities are far apart. Such a
piece has exactly one I, hence an odd number of transpositions and
toggles bank parity by (3). Every remaining piece has four odd letters
and preserves bank parity.

There are exactly two toggles. One of the two corridors between the
identity pieces must therefore carry a charged bank. Its endpoint
pieces can remove at most three letters at each end; allowing five
only strengthens the margin. The remaining identity-free corridor is
covered solely by four-triple pieces. By (5), its charged relation is
zero, a contradiction.

Thus there is no normal closed bank sequence at all. In particular no
normal anchor can close it. One special edge would reverse the total
bank parity, contradicting the even swap parity of X; the parser's
required event is normal.

This conclusion concerns the full union of all frozen roles. Choosing
different stored binary weights or a different word for the same bank
edge cannot restore a path absent from their union.

## Physical source, winding, and budget

The word (6) defines a valid physical permutation p=rho_186 sigma_X at
n=372, s=62. Every sigma_X factor acts inside its aligned triple.
All catalogue minimum heights are at most twelve and all supports are
at most twenty-three cells, so the rejection is not a small-height or
aliasing artifact.

If a bank sequence existed, (1) would telescope to exactly h=186 source
R tokens and give a degree-zero binary lift. Equation (2) would give

\[
3M=h^2+3\sum e.
\]

The bucket lower bound is 3s^2=11,532. Here rho_186 and sigma_X are both
even, so the physical start is even and M must be even. The requested
diameter allowance is D(372)=11,533; a permitted word must consequently
have at most 11,532 moves. Tight bank costs would require sum e=0.
The normal closed sequence required for that budget has just been ruled
out. Multiple special kernels would cost at least six and exceed the
allowance; a single one has the wrong parity.

For review, `cyclic_rejected_word.json` also contains an independent
ordinary minimum lift of p. Give each ascending transposition endpoint
an L winding, every descending endpoint an R winding, and select sixty-four
of the fixed cells as additional L tokens. This makes 186 L and 186 R
tokens. The actual labels are `sigma_X(i)+186-372[L_i]`, have displacement
range 372 and sum degree zero, and their affine length is

\[
186^2-122=34,474.
\]

The explicit physical permutation, lift and L-cell list are frozen in
the witness JSON. The rejected grammar does not cover all possible
physical sorting words or all possible lifts of this permutation.
The K=4 diameter bound remains unproved rather than disproved.

## Infinite and bounded-extension obstructions

For the original table, replace Q by `Q A^(4t)` for any t>=0. The factor
starts and their four residues remain intact, and the margins only grow.
The same proof gives rejected words of 124+8t triples, at physical
periods 372+24t.

There is a stronger restriction on repairs confined to identities.
Keep the same four banks, the same normal parity/cost rules, and the
same identity-free four-triple matrices. Permit any additional
identity-containing pieces, but suppose their lengths are bounded by
an even B. Define

\[
Q_B=A^{B-1}\;w\;A\;w\;A\;w\;A\;w\;A^{B-1},
\qquad X_B=I\;Q_B\;I\;Q_B.
\]

The identities are 2B+50 triples apart, so each identity piece still
contains exactly one I and toggles bank parity. It can trim at most B-1
letters from either corridor end. All four aligned copies of w remain.
Provided identity-free pieces are still exactly the unchanged four-triple
ones, a charged corridor is again impossible. Hence no bounded collection
of identity-local normal repairs can make this architecture universal.
In particular adding arbitrary I-containing pieces of at most six
triples cannot repair (6).

A replacement must change the identity-free charged transfer relations,
allow identity-free pieces with new sizes or new matrices, or change the
bank states/protocol. The proof leaves those changes available.

## Independent confirmation

`verify_cyclic_obstruction.py` imports no parser or invariant producer.
It reconstructs the frozen relation table from the catalogue, verifies
all source quotas and exact costs, checks the parity rule, computes (4)
with explicit Boolean loops, and checks the endpoint-trim products.

Its direct cyclic DP considers every one of 124 cuts and all four initial
banks, allowing every normal table piece. It finds no closed path.
Its separate all-cut anchor DP finds neither a normal nor a special
anchor cover. It also constructs and verifies the physical lift above.

`check_frozen_bank_word.cpp` invokes the existing uncompressed parser and
its existing brute cyclic consistency check. It reports

`accepted=false`, `existing_parser_brute_consistency=true`, with parity zero.

Reports:

- `cyclic_obstruction_verification.json`;
- `native_cyclic_word_verification.json`;
- `cyclic_rejected_word.json` and `cyclic_rejected_word.txt`.

The SHA256 of the 124 letters, excluding the text file's final newline, is
`1095b2f8780ae31d31d6d81b3d726ac11402802f5cccd5f49987bb1a3035120f`.

A universality invariant for this exact table cannot exist. The previous
forward/backward caps were incomplete computations; the obstruction
supplies the missing negative conclusion for the frozen language.
The full physical upper-proof goal requires a replacement dense-family
argument and the remaining arbitrary-permutation cases.
