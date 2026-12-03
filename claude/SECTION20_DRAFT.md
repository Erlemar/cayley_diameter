## 20. The lap model, corrected and extended; the realization lemma; complete data up to 12 right-movers (2026-11-22)

**Status.** The upper bound is still not proved. This section corrects earlier statements, fixes the final form
of the one-lap model, proves that an accepted model lap is a real word of `ab/3` moves, and records exhaustive
data. All statements are about lifts without same-type crossings in which every right-mover skips one or two
left-movers (tight rings), with `3 | b`.

### 20.1 Corrections to sections 15 and 19

1. **The ring tables of 15.2 and 19.2 were incomplete.** `gap_game.build` works on a linear word and returns
   `None` when a right-mover would have to pass position 0; `jonly_tight.py` also dropped the rings whose given
   lift is not the minimal one. The class "tight block-free rings with 9 right-movers and 9 left-movers, even
   `Psi`" has **6,814** necklaces, not 4,584. `lapreal.Real` now builds the lift of a ring without a cut
   (right-mover `i` gets the lifted target `position + b - h_i`; a left-mover moves left by the number of
   right-movers that pass it).
2. **Conjecture R is false for rings with fewer left-movers than right-movers.** Exhaustive search over all
   orders of right jumps under the potential rule (`jonly.exe`, mode 0, driven by `jonly_rings.py`):

   | right-movers `a` | left-movers `b` | rings (necklaces) | with a right-jump word |
   |---|---|---|---|
   | 6 | 6 | 156 | 156 |
   | 9 | 3 | 9 | 0 |
   | 9 | 6 | 2,208 | 2,207 |
   | 9 | 9 | 6,814 | 6,814 |
   | 9 | 12 | 1,812 | 1,812 |
   | 9 | 15 | 54 | 54 |

   The exception with `(a, b) = (9, 6)` is `((1;1)(1;1)(2;0))^3`; the same word with six periods (`n = 30`) has no
   right-jump word either. In the ring `((1;1)(2;0)(2;0))^k` (three right-movers, one left-mover, repeated) no
   right jump is legal at all, because no token has two smaller tokens among the next three.
   **Conjecture R is kept only for `b >= a`.** For the diameter this is the relevant range: a ring with
   `b < a` has `3 | a` or not; if `3 | a` the mirror statement (left jumps) applies to it with the roles
   exchanged, and in any case its budget is larger by `(a - b)^2 / 4`.
3. **The statement "no local criterion for the origin" in 19.5 was an artefact.** `lapdfa.cpp` stored every run
   of six left-movers automatically and `lapfam.cpp` dropped a triple silently when the store was full. With a
   strict store (a run that would overfill the store is not allowed, no left-mover is ever stored automatically)
   universal seams exist for the full tight alphabet (20.5).
4. The search of `lapx.py` set the flag "a packet was left behind" also for drops that are recorded in the
   leftover and come back at the end. The replay on real tokens caught it ("no zero packet"); `lapx2.py` sets the
   flag only for the part that stays behind. No certified result depended on it: every reported schedule had been
   replayed.

### 20.2 The model in its final form

A ring is read from an origin `o` going left: letter `k` is `(h; g)`, `h` the need of the `k`-th right-mover and
`g` the number of left-movers between it and the right-mover read before it (which stands on its right). The
right-mover read last is the wall `W`; it stands on the right of the first one.

**Configuration.** A list of tokens (left-movers and right-movers; a right-mover carries its need, its age in
the list and the number of jumps it has made), the number `m <= 2` of stored triples, one flag "a packet was left
behind". In the ring the stored triples stand immediately on the left of the list, the right-movers not yet read
stand on the left of the store in their original arrangement, and everything on the right of the list is never
touched again.

**Moves.**

* `ADD j`: the next right-mover enters at the left end with its gap plus `3j` stored left-movers; it hops over
  the other `m - j` triples. At most three right-movers are in the list.
* `JUMP`: a right-mover jumps over the next three tokens of the list. Perfect: none of them is an older
  right-mover. Type (a): exactly one is an older right-mover `C`, the jumper and `C` both have need > 0; both
  needs drop by 1.
* `STORE`: three left-movers that stand together go to the store; every right-mover on their left hops once.
* `DROP` (general retirement): the rightmost right-mover leaves the list, with the left-movers behind it, as
  soon as its need is 0, **whatever its age**. If an older right-mover stays behind on its left, the return over
  it is a perfect jump and is made by the final sweep.
* `DROP2` (deferred pair): the two rightmost right-movers leave together if both entered with need 1, were never
  in a jump of type (a), and stand in natural order.
* No right-mover makes more than `JMAX = 3` jumps, hops included.

**Accept.** All letters read, every need in the list 0, and a packet: a stored triple, three left-movers together
in the list, or the flag.

**Loan (leftover).** The first `k0` right-movers of the lap may be dropped with a need. The string `X` of
dropped tokens stays at the wall. After the last letter `X` stands immediately on the left of the store, as the
copy of itself one period earlier, and its right-movers are younger than everything in the list. Two versions:

* *liberal* (`lapx2.py`, ring level): the first three drops are recorded, in any order and while later
  right-movers are already in the list; after the last letter the part of `X` from its leftmost needy right-mover
  on, and the stored triples, are put in front of the list and the moves go on.
* *self-finishing* (`lapxdfa3.cpp`, automaton): the first `k0 <= 5` right-movers are treated first; after a needy
  drop the next of them enters only when the list holds no right-mover; when all are dropped the lap goes on with
  the `rho` left-movers and `m` triples they left in front. After the last letter, when the list holds no
  right-mover and `t = 3m + (left-movers in the list)`, the cut part of `X` must be able to finish with these `t`
  left-movers alone. So a leftover is described by two thresholds: the least `t` with which it finishes, and the
  least `t` with which it finishes and leaves a packet.

### 20.3 Lemma 19 (realization)

**Lemma 19.** Let a tight ring have `3 | b` and `b >= 3 JMAX + 2`. If the model accepts the word read from some
origin, the ring is sorted by `ab/3` right jumps: perfect jumps and `Psi / 2` jumps of type (a) that obey the
potential rule. Hence `d <= ab/3`.

*Proof.* Lift the ring to the line. No two right-movers cross and no two left-movers cross in the lift, so the
lifted targets of the right-movers are ordered as their positions, and right-mover `i` has to pass exactly the
next `b - h_i` left-movers on its right.

*Order of tokens.* A right-mover that entered the list later stands further left in the ring, so its lifted
target is smaller: "older" means "larger". A right-mover `x` that has made at most `JMAX - 1` jumps has passed
at most `3 (JMAX - 1)` left-movers, so at least `b - 2 - 3 JMAX + 3 >= 3` of the left-movers it has to pass are
still on its right; they are the nearest ones, because left-movers never pass each other and `x` never moves
left past a left-mover (it moves left only by one place, when a right-mover jumps over it). So every left-mover
among the next three tokens of `x` is smaller than `x`. Therefore a model jump over three tokens none of which
is an older right-mover is a jump over three smaller tokens (perfect), and a model jump over exactly one older
right-mover `C` is a jump over two smaller tokens and one larger one.

*Codes.* The code of a left-mover is 0 throughout: nothing smaller ever stands on its right. The code of
right-mover `i` at the start is `b - h_i`, which is `-h_i` modulo 3. A perfect jump lowers the code of the
jumper by 3; a jump of type (a) lowers the code of the jumper by 2 and raises the code of `C` by 1 (Lemma 2). So
"need" is `-code` modulo 3 throughout, the condition "both needy" is the potential rule, and each jump of type (a)
lowers `Psi` by 2.

*The moves are real.* `ADD`: before the move the new right-mover `R` stands on the left of its `g` gap
left-movers, the `3m` stored left-movers and the list. Hopping over `m - j` triples is `m - j` perfect jumps;
afterwards `3 (m - j)` left-movers stand on its left (the new store) and `g + 3j` on its right. `STORE`: the
right-movers on the left of the triple jump over it one after the other, from right to left; each of them finds
three left-movers right behind it. Afterwards the triple stands at the left end of the list, next to the store.
`DROP` and `DROP2` do nothing to the ring. Jumps inside the list never involve a token outside it, since the
model asks for three tokens of the list behind the jumper. Nothing ever jumps over the wall, because the wall is
not in the list before it is read.

*Leftover.* The tokens dropped during the lap stand between the list and the wall. When the wall has been read,
the tokens on the left of the store are the copy, one period to the left, of everything that stands between the
list of the first step and the wall, in order; its right end is the first drop. They are right-movers of smaller
lifted target than every token of the list, and left-movers. So putting the leftover in front of the list is
again a statement about consecutive tokens of the ring, and the argument above applies to the jumps after it
(the jump counters go on, so the bound on the number of jumps holds for the whole lap).

*End.* At acceptance every right-mover that is not in a deferred pair has need 0, that is, a code divisible by
3; this includes the right-movers dropped earlier, whose codes do not change after the drop except by jumps of
type (a), and those are impossible for a token outside the list. Three left-movers stand together, so three
consecutive codes are 0. A deferred pair `(A, C)` satisfies the hypotheses of Lemma 18: both codes are 2
modulo 3; only left-movers stand between them; no right-mover has to pass `A` or `C` and neither has to pass a
right-mover, because neither was ever in a jump of type (a) and no right-mover can jump perfectly over an older
one; the number of left-movers between them in the sorted order is `g_A + h_A - h_C = g_A <= 2`.
Lemma 18 (or the sweep lemma, if there is no deferred pair) sorts the lift with perfect jumps and one jump of
type (a) per pair.

*Count.* The lift has length `ab - Psi`. Every jump of type (a) lowers the length by 1 and `Psi` by 2, every
other jump lowers the length by 3, and at the end `Psi = 0`. So there are `Psi / 2` jumps of type (a) and
`(ab - Psi - Psi/2) / 3` perfect ones, `ab/3` in all. QED

The proof uses the size of the ring only through `b >= 3 JMAX + 2 = 11`. Every schedule reported in this section
was also replayed on real tokens (`lapreal.Real`, `gsl_check.sweep_with_pairs`), with each jump checked to be
perfect or of type (a) under the potential rule and the total checked to be `ab/3`.
