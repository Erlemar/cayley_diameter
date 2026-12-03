
### 20.4 One lap is enough for every balanced ring with 9 and 12 right-movers

All tight block-free necklaces with `a = b`, `3 | b`, even `Psi`; "no origin" = the model accepts the word from
no origin.

| model | automaton states | `a = 9` (6,814 rings): no origin | `a = 12` (372,079 rings): no origin |
|---|---|---|---|
| lap of section 19 (the oldest right-mover retires first) | 47,743 | 558 | 10,969 |
| general retirement | 186,456 | 50 | 366 |
| general retirement, deferred pairs | 197,053 | not run | 355 |
| general retirement, deferred pairs, loan of at most 5 right-movers | 261,123 | 1 | **0** |
| liberal leftover with deferred pairs (ring-level search, replayed) | | 0 of the 50 | 0 of the 366 |

With the loan every ring with 12 right-movers is accepted from at least 3 of its 12 origins (10.6 on average).
The remaining ring with 9 right-movers is a small-size effect (`b = 9 < 11`, where the model is not valid
anyway); all rings with `b <= 9` are covered by the exhaustive search of 20.1.

Checks of the automaton `lapxdfa3.exe` (149,802 configurations, 261,123 states, 24 classes of leftovers, 51 start
states) against the ring-level search `lapx3.py`, which implements the same model and replays every schedule on
real tokens: for 80 random balanced rings with 12, 15 and 18 right-movers the two give exactly the same set of
accepted origins. Larger windows, a larger store, more jumps per right-mover or longer lists change nothing
(`K = 3`, `MCAP = 2 or 3`, `JMAX = 3 or 4`, `LMAX = 16 or 20` give the same failing rings for the plain lap).

### 20.5 Universal seams and the avoiding graph

A **seam** `(sigma | u)` is a pair of words: `u` the first letters read, `sigma` the last ones. It is
**universal** if the automaton accepts every word `u x sigma` of even `Psi` that it can read (every tight
block-free middle `x`, cramped or not). A ring that contains the cyclic factor `sigma u` and has more letters
than `sigma u` is then accepted when it is cut between `sigma` and `u`.

`lapxdfa3.exe 3 2 3 8 3` decides universality exactly, by backward reachability in the automaton, for all
`|u| = 3..8` and `|sigma| = 1..3`: 17,394,209 seams are universal; 55,421 of them contain no shorter universal
seam (file `sx_l5_83.txt`, longest factor 11 letters). Universal fractions: 37 of 513 for `(1 | 3)`, 21,222 of
42,963 for `(1 | 6)`, 547,192 of 822,537 for `(1 | 8)`, 10,873,660 of 15,319,503 for `(3 | 8)`.

`avoid.exe` builds the graph of the tight block-free words of length 10 that contain none of the 55,421 factors
(523,673 words; 381,655 on bi-infinite paths; growth rate 3.239 against 4.376 for all tight block-free words),
with the weight `gap - 1` on every letter, and computes the extreme cycle means exactly (policy iteration of
Howard in integers, with a certificate: potentials `X` such that `w(e) + X(head) <= X(tail)` on all 1,230,731
edges).

* **Largest cycle mean: 0.** No closed walk has positive weight. So every tight block-free ring with more
  left-movers than right-movers and at least 12 right-movers contains a universal seam.
* **Least cycle mean: -3/4.** Cramped rings without a universal seam exist in abundance, as they must (20.1).
* **Closed walks of weight 0** use only edges that are tight for the potentials. That part of the graph has 66
  nodes and 73 edges, and its only cycles are the two periodic words

      (1;1)^infinity        and        ( (1;1) (1;1) (2;0) (1;2) (2;1) )^infinity .

  The other 60 nodes are transitions between the two and lie on no closed walk.

The two periodic families are accepted for every admissible size (`xperiodic.py`: the vector of automaton states
after `P, P^2, ...` is eventually periodic): `(1;1)^k` for all `k = 0 mod 6` (states periodic from `k = 30`,
period 2), and the word of period 5 for all `k = 0 mod 6` from two of its five rotations (periodic from
`k = 6`, period 2). They contain no universal seam only because a seam has to work for every middle.

Independent checks. `seamcheck.exe` enumerates all rings and looks for the 55,421 factors directly:

| `a` | `b` | rings | without a universal seam |
|---|---|---|---|
| 12 | 12 | 372,079 | 1, the ring `(1;1)^12` |
| 12 | 15 | 131,731 | 0 |
| 12 | 18 | 8,969 | 0 |
| 15 | 15 | 22,345,602 | 0 |
| 18 | 18 | RESULT18A | RESULT18B |

`seam_test3.py` takes random rings (`a = 12, 15, 18, 30`, balanced and not), cuts each at a universal seam of the
list and asks the ring-level search for a lap from exactly that origin: 1,500 rings, 1,500 schedules, each
replayed on real tokens and sorted in `ab/3` moves.

### 20.6 Theorem 20 (tight rings with at least as many left-movers as right-movers)

**Theorem 20.** Let a lift without same-type crossings have `a` right-movers and `b` left-movers, `3 | b`,
`b >= a`, `a + b >= 9`, in which every right-mover skips one or two left-movers, consecutive letters satisfy
`g <= h_prev <= g + h`, no three adjacent right-movers have the same skip, and `Psi = sum h_i` is even. Then the
permutation is sorted by `ab/3` right jumps. In particular `d <= ab/3`, and for `a = b = n/2` this is
`d <= X/3`: the waste is at most the deficit, `W <= e`.

*Proof (computer-assisted).*

1. `a >= 12`, `b > a`. The ring word is a closed walk of positive weight in the graph of all tight block-free
   words of length 10. By 20.5 it leaves the avoiding graph, so the ring contains one of the 55,421 universal
   seams, of at most 11 < `a` letters. Cut there: the automaton accepts, and Lemma 19 applies (`b >= 12`).
2. `a = b >= 12`. Either the ring contains a universal seam, or its closed walk has weight 0 and stays in the
   avoiding graph; then it is a power of one of the two periodic words, which are accepted for all sizes.
3. `a <= 11`, `b >= 12`. Finitely many classes `(a, b)`, since `b <= 2a` in a tight ring: all rings of the 14
   classes were run through the automaton (`ring_enum.py`, `xscan.exe`); every one has an accepted origin.

   | `(a, b)` | rings | `(a, b)` | rings | `(a, b)` | rings |
   |---|---|---|---|---|---|
   | (6, 12) | 1 | (9, 15) | 54 | (11, 12) | 81,633 |
   | (7, 12) | 7 | (9, 18) | 1 | (11, 15) | 14,661 |
   | (8, 12) | 159 | (10, 12) | 14,152 | (11, 18) | 420 |
   | (8, 15) | 1 | (10, 15) | 1,140 | (11, 21) | 1 |
   | (9, 12) | 1,812 | (10, 18) | 11 | | |

4. `b <= 9`. Exhaustive search for a right-jump word under the potential rule (`jonly.exe`, all orders): found
   for every ring of the classes (3,6), (4,6), (5,6), (6,6), (5,9), (6,9), (7,9), (8,9), (9,9)
   (1, 5, 32, 156, 1, 24, 233, 1,487 and 6,814 rings). The class (3,3), `n = 6`, is excluded: three of its six
   rings have no such word. QED

What the proof rests on, apart from the text of Lemma 19, Lemma 18 and the sweep lemma: the program
`lapxdfa3.cpp` (model, subset construction, universality by backward reachability), `avoid.cpp` (avoiding graph
and cycle means), `xperiodic.py`, `ring_enum.py` with `xscan.cpp`, and `jonly.cpp`. The cross-checks listed in
20.4 and 20.5 test the first two against independent code and against real tokens. It is a proof by computation
and has not been checked by anyone else.

### 20.7 What Theorem 20 does not give

The upper bound for the diameter is **not** proved. Theorem 20 is the statement `W <= e` for one family of
elements: lifts without same-type crossings, every right-mover skipping one or two left-movers, every left-mover
skipped, `3 | b`, `b >= a`, even deficit. Missing:

1. lifts without same-type crossings that are not tight: right-movers that skip no left-mover or more than two,
   gaps of three and more, blocks (Lemma 14 removes a block but changes the class);
2. the classes with `b` not divisible by 3 (for `n = 0 mod 6` the central class is fine; for `n = 2, 3, 4 mod 6`
   no central class has `3 | a` or `3 | b`, and words that mix both jump directions are needed);
3. all lifts with same-type crossings, which is where most permutations are;
4. permutations outside the central classes, where only the weaker bound for the nearest admissible offset is
   needed, but nothing is proved.
