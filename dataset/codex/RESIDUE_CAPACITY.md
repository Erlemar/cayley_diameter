# Exact gap capacity for the compatible-cycle sorter

This strengthens the sufficient construction in
[CYCLE_RESIDUE_UPPER.md](../theory/diameter/exact_upper_codex/CYCLE_RESIDUE_UPPER.md).
It removes its uniform spacing and class-size assumptions. It is an exact
test for a specified initial code/packet condition, not a proof of the full
diameter conjecture.

## Setting and exact criterion

Let `p = rho_b sigma` on `n=a+b` cells, with `n>=5` and `3 | b`.
The `m>=2` nonfixed points of `sigma`, in circular order starting at cell
zero, have ordinal derangement `tau` and nonnegative background gaps `g_i`.
Thus `n=m+sum g_i`. Put `A=#{i:tau(i)>i}`, `D=m-A`, and `v=b-A`.
An ordinary binary lift is possible exactly when `0<=v<=sum g_i`:
there are `v` L backgrounds and `a-D` R backgrounds.

Let `e_i` be the outgoing code of the marked-only degree-zero lift
`tau(i)+A-m[tau(i)>i]`. Put

\[
q=AD-\sum_i e_i,\qquad h_i=e_i+v[\tau(i)<i].
\]

For any background assignment, if `Z_i` counts L backgrounds before
point `i`, the marked outgoing code is

\[
c_i=h_i+Z_{\tau(i)}-Z_i.
\tag{1}
\]

R backgrounds have code `b`, and L backgrounds have code zero. The cycle
charge identity gives `sum_{i in C} h_i = b D_C-rho_C`. Hence the equations

\[
z_{\tau(i)}-z_i=-h_i\pmod3
\tag{2}
\]

are consistent exactly when every cycle charge is zero modulo three.
Choose a base solution on each cycle and allow its independent phase
in `Z/3Z`; fix the phase on the cycle containing point zero so `z_0=0`.
This enumerates every possible residue solution, with no loss from the cut.

For each such solution set

\[
\lambda_i=(z_{i+1}-z_i)\bmod3\quad(i<m-1),\qquad
\lambda_{m-1}=(v-z_{m-1})\bmod3,
\]
\[
t=\sum_i\lambda_i,\quad
K=(v-t)/3,\quad
C_i=\left\lfloor\frac{g_i-\lambda_i}{3}\right\rfloor.
\tag{3}
\]

Here all least residues are in `{0,1,2}`, and `v-t` is divisible by three.

**Theorem.** There is an ordinary minimum lift with every outgoing code
divisible by three and an initial zero-code packet of three consecutive
cells if and only if some phase choice satisfies

\[
\lambda_i\le g_i\quad\hbox{for all }i,
\qquad 0\le K\le\sum_i C_i,
\tag{4}
\]

and the following packet test:

- If `K>=1`, no additional condition is needed.
- If `K=0`, use the forced counts `ell_i=lambda_i` and the actual
  cumulative counts in (1). Some cyclic three-cell window must contain
  only zero-code marked points, and must require at most `ell_i`
  background cells from every gap `i` that it meets.

For the more restrictive packet consisting entirely of L backgrounds
inside one gap, the exact criterion is simply (4) with `K>=1`.

Whenever the theorem's condition holds,

\[
\boxed{d_4(p)=\frac{ab-q}{3}.}
\tag{5}
\]

It fits `D(n)=ceil((floor(n^2/4)+2)/3)` at every required size.

## Proof of feasibility and the packet test

Every count satisfying the residues has the form
`ell_i=lambda_i+3k_i`, with `0<=k_i<=C_i` and `sum k_i=K`.
Every integer between zero and `sum C_i` can be distributed among these
integer intervals: fill them greedily. This proves necessity and sufficiency
of (4) for counts, independently of how the L tokens are placed in gaps.

If `K>=1`, one count is at least three. Place its L tokens consecutively;
this supplies three zero-code background cells.

If `K=0`, the counts are forced. A three-cell window can have zero code
only if its marked points have code zero and each gap can supply all of its
background cells as L. These conditions are also sufficient: designate
those required cells as L, then fill each gap's remaining L quota anywhere
outside the window. The unused quota fits because `ell_i<=g_i`. Position
changes within a gap leave (1) unchanged. This proves the complete packet
test, including packets crossing cell zero and packets containing marked
points. It does not assume the L tokens stay at the beginnings of gaps.

For the endpoint and budget, the lift has marked labels
`sigma(i)+b-n[sigma(i)>i]`, R background labels `i+b`, and L background
labels `i+b-n`. Its displacement sum is `nb-n(A+v)=0`, and its range is
contained in `[-a,b]`. The bounded-lift result used in the preceding work
therefore makes its affine length the minimum cyclic adjacent-swap length.
The ordinal deficit identity gives this length as `ab-q`.

The existing zero-packet lemma now supplies a perfect right-jump word with
exactly `(ab-q)/3` moves. Every four-cell jump crosses three pairs, giving
the matching lower bound. Finally `q>=0` and `ab<=floor(n^2/4)`, proving
the global allowance for this family.

Failure of (4) or the packet test rules out only this initial lift/packet
condition. It does not rule out a perfect word with a different first stage,
a mixed-direction word, a different ordinary cut, or the diameter bound.

## Relation to the previous theorem

The previous assumptions `g_i>=2`, `a>=2m+D`, and `b>=2m+A+3` guarantee
`lambda_i<=g_i`, `K>=1`, and enough total triple capacity for every phase
choice. They are sufficient estimates for (4), not necessary conditions.
The new test instead uses the actual gaps, the actual L quota, and the
independent cycle phases. It also handles `v=0,1,2` through marked packets.

For background packets, eligibility is closed under adding three R or
three L backgrounds in any gap. An R addition keeps `b,v,K` unchanged and
raises that gap's capacity by one. An L addition raises `b,v` by three,
keeps all residue equations and `lambda_i` unchanged, and raises both `K`
and that gap's capacity by one. A packet can still be placed in a gap.
The exact word increment is respectively `b` or `a` moves, by (5).

This unrestricted growth statement is for background packets. Inserting
R tokens between members of a marked packet can destroy its adjacency;
the general packet test must then be run again.

## An infinite crossing two-three-cycle family

For every integer `s>=3`, take

\[
n=6s,\qquad a=b=3s,\qquad
\tau=(3,2,4,5,1,0),
\]
\[
g=(2+3(s-3),\;3+3(s-3),\;2,\;3,\;1,\;1).
\tag{6}
\]

The cycles are `(0,3,5)` and `(1,2,4)`, and cross in circular order.
Here `A=4,D=2`, the marked-only code is `(1,0,0,0,1,0)`, `q=6`,
and each cycle has charge three. Choose cumulative residues
`z=(0,2,2,2,2,2)` and L counts

\[
\ell=(3s-7,\;3,\;0,\;0,\;0,\;0).
\]

They fit (6) and sum to `v=3s-4`. The actual marked codes are

\[
(3s-3,\;3,\;0,\;0,\;3s-6,\;0).
\]

The second gap supplies a background zero packet. Thus

\[
\boxed{d_4(p_s)=3s^2-2<D(6s)=3s^2+1.}
\tag{7}
\]

At `s=3`, the first two phase choices fail to supply a packet; the third
works and produces a checked 25-move word on 18 cells. Two gaps remain one
for every `s`, so the previous uniform spacing theorem never applies to
this entire family. Independent R/L triple growth in arbitrary gaps also
extends this seed, with exact distance `(ab-6)/3`.

## A dense family with no L backgrounds

Let `3|b`, `b>=3`, `a>=1`, and `n=a+b>=5`. Take `m=b+1` consecutive
marked points with the forward ordinal cycle `tau(i)=i+1 mod m`;
all internal gaps vanish, and the final gap is `a-1`.

Then `A=b,D=1,q=b,v=0`. Every marked outgoing code is zero, while every
background code is `b`. The marked run contains a zero packet. Therefore

\[
\boxed{d_4(\rho_b\sigma)=\frac{b(a-1)}{3}.}
\tag{8}
\]

This family has unbounded support size, zero spacing between marked
points, and no L background supply. For example `a=b=3s` gives exact
distance `3s(s-1)` at `n=6s`.

## Implementation and independent validation

`residue_capacity.py` constructs the phase/count witness, chooses actual
L positions when a packet contains marked points, and invokes the existing
perfect finisher. The phase search is finite and complete for the condition
above; its worst-case number of phases is `3^(number_of_cycles-1)`.

`verify_residue_capacity.py` independently enumerates physical winding
assignments and counts outgoing inversions in the periodic window. It
does not use the constructor's congruences, charges, capacity formulas,
or code-update rules to decide feasibility. Each generated word is replayed
on its actual periodic labels; every jumper crosses three smaller targets
and the endpoint is the affine identity.

The completed report has:

- 6,019 literal background-count comparisons;
- 5,005 exhaustive full-packet comparisons on the compact domain;
- 831 verified words, with 71,368 literal moves;
- 505 samples satisfying the previous sufficient conditions retained;
- 283 count cases outside the old spacing/class-size hypotheses;
- 12 additional compact cases admitted by marked packets;
- the crossing-family seed, balanced growth through `s=14`, independent
  R/L growth in twelve arbitrary gap configurations, and six no-L examples.

The complete compact domain comprises every ordinal derangement on two
to four marked points, every gap in `0..3`, all periods `9..14`, and every
interior offset divisible by three. These are finite verification domains;
the all-size statements follow from the proofs above.

Report: `residue_capacity_verification.json`.

The full arbitrary-input upper bound remains unproved. Nonzero cycle
charges and inputs failing the capacity/initial-packet conditions still
need a different normalization or sorting argument.
