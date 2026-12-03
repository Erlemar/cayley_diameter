# Compatible-code waste-six status — 2026-11-20

The universal statement

\[
J(w)\le\ell(w)/3+2
\]

for every minimum degree-zero affine lift with outgoing codes divisible
by three is **still unproved**. No counterexample was established.
All computations initiated in this investigation have finished; none
has an unresolved node cap.

## Completed source domains

Sources were constructed from their full outgoing codes, checked for
degree zero and displacement range at most their period, and reduced
only by cyclic rotation. Positive words were replayed on literal
periodic target labels.

| Domain | Minimum cyclic classes | Result |
|---|---:|---|
| Codes in `{0,3}`, periods 6 through 10 | 204 | Every class has a word within the candidate bound |
| Codes in `{0,3,6}`, periods 6 through 8 | 64 | Every class has a word within the candidate bound |
| Codes in `{0,3,6}`, periods 9 and 10 | 729 | Every class has a word within the candidate bound |

The first row overlaps the other two. Their union has 793 distinct
minimum cyclic classes in the `{0,3,6}` domain at periods 6 through 10.
The completed domain searches reached no cap and no exhausted failure.
These finite gates do not prove the universal statement.

The solver for those gates was compiled from the existing `lift_solver.cpp`
with `DISABLE_PERFECT_PRUNING`. Its only exclusions are the exact affine
length lower bound, cyclic-state/budget memoization, and its explicitly
reported node cap. Initial-packet and one-perfect-release cases use
explicit perfect words rather than native search.

Reports:

- `probe_levels1.json`;
- `probe_levels2.json`;
- `probe_n9_n10_levels2.json`.

## Larger structured fixtures and the resolved cap

Thirteen structured minimum sources have complete checked words, with
386 literal moves in total. Eight have matching fixed-lift lower bounds:

| Code pattern | Period | Affine length | Range | Exact fixed-lift distance |
|---|---:|---:|---:|---:|
| `(0,6,3)^5` | 15 | 45 | 13 | 17 |
| `(0,6,3)^6` | 18 | 54 | 13 | 20 |
| `(0,6,3)^8` | 24 | 72 | 13 | 26 |
| `(0,9,3)^6` | 18 | 72 | 18 | 26 |
| `(0,9,3)^8` | 24 | 96 | 18 | 34 |
| `(0,9,6)^8` | 24 | 120 | 22 | 42 |
| `(0,6)^6` | 12 | 36 | 12 | 14 |
| `(0,6)^8` | 16 | 48 | 12 | 18 |

Each of these sources has no perfect first move. Any word of length
`ell/3` would need every move to be perfect, and the next length is
excluded by parity. The checked `ell/3+2` words therefore establish
the exact fixed-lift distances displayed above. Five additional period
20, 24, or 32 fixtures have upper words but no matching lower claim.

The period-24 `(0,9,3)^8` source first reached a one-million-state cap.
That cap was inconclusive. A retry with the existing rigorous perfect
prunes produced a 34-move word in 914,712 nodes; its full literal replay
closes the positive fixture. The conclusion uses that word, not any
negative inference from pruning. No retry remains live.

Report `verified_structured.json` contains all initial move drops,
literal source codes, complete words, and exact-versus-upper-only flags.

Fixed-lift equality is not silently promoted to physical equality.
For example `(0,6)^6` projects to the half rotation on twelve cells.
This particular minimum lift needs fourteen moves, while the physical
rotation has a twelve-move word using another lift. The parent therefore
keeps the `q=0` rotations separate from the compatible-defect argument.

## Proved structural facts

`ZERO_INVENTORY.md` proves, for every nonidentity degree-zero affine
source with least positive code `mu`, maximum code `M`, `p` positive
entries and `z` zero entries,

\[
\operatorname{range}(w(i)-i)
\ge M+\lceil\mu p/z\rceil.
\]

Its proof uses inclusion of outgoing inversion sets along a decreasing
target edge. For a minimum compatible source, this implies `z>=3`.
The same document proves that a source whose code values are exactly
`{0,M}` has minimum range at most `n` if and only if `z>=M`.

These are all-size structural lemmas, not a waste-six sorting theorem.

## Exact remaining obligation

The zero supply is now known: every nonidentity minimum compatible
source has at least three zero-code tokens. What remains is a uniform
construction bringing such a source to a state with all outgoing codes
divisible by three and a consecutive zero packet, using total waste at
most six, or an alternative complete mixed-direction word with that
same budget. The prefix length need not be bounded by a constant.
The minimum-range hypothesis must be retained unless a stronger
statement is independently proved.

If a prefix of `P` moves reaches a packet source of length `ell'`, its
waste is `W=3P+ell'-ell`. The perfect finisher makes the total word
`(ell+W)/3`, so `W<=6` proves the candidate. No observed absence of
counterexamples supplies that construction.

The parent separately verified the useful global-budget consequence:
an ordinary aligned compatible defect source has positive total charge
`q` divisible by three, so `q>=3`. Its global allowance
`B=q+(X-ab)+delta` is divisible by three and at least five, hence at
least six. A proved waste-six sorter would therefore fit `D(n)` for
those feasible sources. The budget implication is valid; its universal
sorter premise remains open.
