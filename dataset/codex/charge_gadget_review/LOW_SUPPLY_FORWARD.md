# Exact sorting with one L background and every gap equal to one

Let `m>=3` be divisible by three, `n=2m`, and let `sigma` be the forward
cycle on the alternating marked cells

\[
(0,2,4,\ldots,2m-2).
\]

The odd cells are fixed by `sigma`. Put `p=rho_m sigma`, with the same
cell/target convention as the preceding work. Every physical background
gap is one, the ordinary L-background quota is
`v=m-(m-1)=1`, and the unique L background is placed at cell one.

**Theorem.** For every such `m`,

\[
\boxed{d_4(p)=\frac{m^2-m+3}{3}.}
\tag{1}
\]

The displayed ordinary lift is minimum for cyclic adjacent swaps, and the
constructed word sorts that very lift at its crossing/parity lower bound.
No winding exchange, finite atlas, or bounded-search assumption is used
in the all-size construction.

## The actual source and its code

The degree-zero lift is

\[
w_i=\begin{cases}
i+2-m,&i\text{ even},\\
1-m,&i=1,\\
i+m,&i\text{ odd and }i\ge3.
\end{cases}
\tag{2}
\]

Its projection is `p`. Its displacement sum is

\[
m(2-m)-m+(m-1)m=0,
\]

and its displacement range is exactly `2m=n`.

Its outgoing code is

\[
\boxed{c=(1,0,0,m,0,m,\ldots,0,m),}
\qquad
\ell(w)=m^2-m+1.
\tag{3}
\]

To check this directly, cell zero crosses only the L background at cell
one. Every other marked cell has no outgoing inversion, since its marked
targets increase and all next-period targets exceed its label. The L
background is the minimum window label and has code zero. An R background
at odd cell `i>=3` crosses the subsequent marked cells, the preceding
marked cells in the next period, and the next copy of the L background;
their counts are respectively

\[
m-(i+1)/2,\qquad (i-1)/2,\qquad 1,
\]

which sum to `m`.

There is no initial zero packet: the longest zero run in (3) has length
two. Thus the earlier zero-packet theorem cannot be invoked on the source.
The seven-cell isolated-carrier gadget also cannot be supplied by four
L backgrounds when there is only one.

## Self-contained lower bounds and minimum-source proof

Every marked token has circular distance `m-2` to its target, and every
background token has distance `m`. Therefore the total required token
movement is at least

\[
2m(m-1).
\]

A cyclic adjacent swap supplies two unit token movements. Its length is
therefore at least `m(m-1)`. The half rotation has sign `(-1)^m`, and the
marked `m`-cycle has sign `(-1)^(m-1)`, so `p` is odd. Its cyclic adjacent
length must consequently be at least `m(m-1)+1`, which equals (3).

That source length is attained by an explicit adjacent word: mark a zero
code, and move the mark left. A preceding zero just moves the mark. A
positive predecessor swaps with the marked zero, is inverted, and changes
the code pair from `(C,0)` to `(0,C-1)`. Each actual swap lowers total code
by one. Repetition reaches the degree-zero affine identity in precisely
`ell(w)` swaps. This proves the source is minimum without relying solely
on the bounded-lift characterization.

For a wrapped four-cell cycle, the head makes three unit movements and
the other three tokens make one each: six in total. Thus a word has at
least `m(m-1)/3` moves. This integer is even, since `3|m` and
`m(m-1)` is divisible by six. Because every generator is odd and `p` is
odd, the word length is odd. It follows that

\[
d_4(p)\ge m(m-1)/3+1=(m^2-m+3)/3.
\tag{4}
\]

## A pair gadget across one zero cell

For six consecutive outgoing codes

\[
(0,U,0,V,0,0),\qquad U,V\ge2,
\]

right jumps at the second and then the third cell give

\[
\boxed{(0,U,0,V,0,0)\longmapsto(0,0,0,U-2,0,V-2).}
\tag{5}
\]

The total length change is `-4`, so waste is two. If `U,V=2 (mod3)`,
the carriers are normalized and a leading zero packet is created.

The exact inequalities follow from the adjacent update
`(a,b)->(b,a-1)` when `a>b`, otherwise `(b+1,a)`:

- If `U<=V+1`, the first jump crosses a zero, then `V` non-inverted,
  then a zero. It gives `(0,0,V+1,0,U-2,0)` with change `-1`.
  The next head passes `0,U-2,0` perfectly, since `V>=U-1`, giving (5).
- If `U>=V+2`, the first jump is perfect and gives
  `(0,0,V,0,U-3,0)`. The next jump crosses a zero, then `U-3`
  non-inverted because `V-1<=U-3`, then a zero, again giving (5).

No ordering restriction on `U,V` is needed. The code updates are local,
so positive compatible code entries outside these six cells are allowed.

## Uniform construction for m>=6

Put `H=m-3`, which is a positive multiple of three.

First apply right jumps at the descending odd starts

\[
2m-1,\;2m-3,\;2m-5,\ldots,3.
\tag{6}
\]

There are `m-1` jumps, and all are perfect. The first three source windows
have respectively the codes `(m,1,0,0)`, `(m,0,1,0)`, and `(m,0,0,1)`;
the latter is perfect because `m>=6`. The remaining source windows are
`(m,0,0,0)`.

At the end of this backwards sweep, the code is exactly:

- `H` at cells zero and two and at every even cell from six through `2m-2`;
- one at cell `2m-3`;
- zero elsewhere.

The one-code carrier has moved to the far end, and cells `3,4,5` are zero.

Now apply the following three perfect moves:

\[
(2m-4,-),\qquad (2,+),\qquad (0,+).
\tag{7}
\]

The left jump sees `(H,1,H,0)` and gives `(0,H-1,0,H-1)`.
The right jump at two crosses the zero codes at `3,4,5` and leaves
`H-3` at five. The right jump at zero crosses the now-zero codes at
`1,2,3` and leaves `H-3` at three.

The six-cell cyclic window starting at `2m-4`, including cells zero and
one after wrapping, is now

\[
(0,H-1,0,H-1,0,0).
\]

Apply (5), using right starts `2m-3` and `2m-2`. Since `H-1=2 (mod3)`,
all codes become divisible by three, with a zero packet at
`2m-4,2m-3,2m-2`. These are the only two-prefix moves with total waste
two; their individual length changes are `-1,-3`.

The full prefix has `m+4` moves. Its final code is:

- `m-6` at cells `1,3,5,2m-1`;
- `H` at every even cell from six through `2m-6`;
- zero elsewhere.

Its total code is

\[
(m-5)(m-3)+4(m-6)=m^2-4m-9.
\]

The established zero-packet finisher supplies
`(m^2-4m-9)/3` additional perfect right jumps, with affine identity as
endpoint. The resulting total is

\[
m+4+\frac{m^2-4m-9}{3}
=\frac{m^2-m+3}{3},
\]

which matches (4). Every move is on the actual lift (2), so the source
windings and full affine endpoint are explicit.

## The six-cell base

At `m=3`, the source code is `(1,0,0,3,0,3)`. The word

\[
(3,+),\quad (4,-),\quad (5,+)
\]

has changes `-1,-3,-3` and sends the code successively to

\[
(1,0,0,0,4,1),\quad (0,0,0,0,0,3),\quad (0,0,0,0,0,0).
\]

Literal replay ends at the affine identity. Its three moves attain (4).

## Relation to the diameter allowance

For this family,

\[
D(2m)=m^2/3+1,
\qquad D(2m)-d_4(p)=m/3.
\]

Thus the family fits the requested allowance at every relevant size,
while retaining one L background, unit gaps, and unbounded marked support.
The source's ordinal deficit is `q=m-1`, a single cycle charge congruent
to two modulo three. This is a genuine low-supply charged family excluded
by the earlier isolated-carrier capacity conditions.

## Construction and independent checks

`low_supply_forward.py` constructs the word directly; it uses no search.
`verify_low_supply_forward.py` replays its periodic labels independently,
checks the exact sweep and prefix codes, checks every tail jump is perfect,
and verifies both the affine identity endpoint and the matching physical
movement/parity lower bound. It also constructs literal cyclic adjacent
words at the minimum source length.

The completed test domain is
`m=3,6,9,12,15,18,21,24,27,30,45,60`, through 120 physical cells.
It contains 2,952 wrapped-cycle moves, 314 prefix moves, and 8,832 cyclic
adjacent swaps. Reports and full words are
`low_supply_forward_verification.json` and `low_supply_forward_examples.json`.
These checks support the implementation; the all-size result is proved by
(2)-(7).

The initial unpruned fixed-lift probes independently found exact words at
`n=6,12,18` in 7,13,38 native search states, respectively. None reached a
cap; the six-cell result also has an independent complete literal search.
They are retained in `low_supply_fixed_lift_probe.json`.

The one-gap pair gadget (5) is separately included in `gadgets.py` and
verified on 490 sources, including both code orders, wrapped starts, and
positive compatible codes outside the local window.

No arbitrary-input upper bound is claimed. Other low-supply cycle patterns
and the full middle-length range remain separate proof obligations.
