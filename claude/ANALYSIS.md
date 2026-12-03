# Wrapped 4-cycle diameter: review of the 2026-11-20 notes, new exhaustive data, two exact families, and what remains

Date: 2026-11-20 and 21. Author: Claude (laptop session), directory `research/wrapped4/claude_2026_11_20/`.
Reviewed: Kaggle dataset `artgor/cayley-wrapped4-diameter-notes` (448 files: Codex notes and `coordination.md`).

**Status: the universal upper bound is still unproved.** I did not find a proof. This note records what I
checked, what is new and rigorous, what is new and computational, what I got wrong on the way, and what I
think the real shape of the remaining problem is.

Target (unchanged):

    D(n) := diam Cay(S_n, wrapped consecutive 4-cycles) = floor((floor(n^2/4) + 4)/3),   n = 9 and n >= 11.

The lower bound is proved. Everything below concerns `d(x) <= D(n)` for every `x`.

## 0. Findings

1. **Exhaustive verification extended to n = 15.** Independent BFS over all `n!` states gives `D(13) = 15`
   (702 antipodes), `D(14) = 17` (6,039 antipodes) and `D(15) = 20` (1,307,674,368,000 states, 2 antipodes: the
   rotations by 7 and 8). `n = 15` is new; the notes had 13 and 14 as "recovered, not rerun".
2. **A rigorous lower bound when 3 divides n** (section 5). A move makes exactly one adjacent swap at each
   residue class of cuts mod 3. Counting rightward crossings per class gives `d(x) >= LB(x)`, often stronger
   than the length bound `f(L)`. A covering version holds for every `n` but is much weaker there.
3. **Theorem A, proved in full** (`THEOREM_A.md`). For `n = 6M`, `M >= 2`, and every set `C` of cells,

       d( rho_{3M} * prod_{j in C} (3j, 3j+1) ) = 3M^2 + (|C| mod 2) = D(n) - 1 + (|C| mod 2).

   Lower bound by class flow, upper bound by an explicit word built from two gadgets and a sweep. So `2^(n/3-1)`
   explicit elements sit at distance exactly `D(n)`, with deficit `X - L` up to `n/3 - 1`, and on them the
   waste is exactly one unit per defect plus 3. The budget of the notes is **tight on a band of linear depth**.
   The statement does not extend to swaps in general position: that version holds for every instance with
   `n <= 12` and fails from `n = 13` (section 5). In grids with `3 | a` and `3 | b` a second colouring
   (Proposition C, proved) is a new necessary condition for a waste-free word. With class flow it decides all
   38 three-swap patterns computed. For six swaps it is not sufficient.
4. **The per-offset conjecture I proposed from the data for n <= 14 is false** (sections 3 and 4.5). At `n = 15`
   the grid `(10,5)` has 90 elements at distance 19 where the formula allows 18. Theorem B (`THEOREM_A.md`)
   explains them and gives failures for every grid with `a >= b + 6`, `b = 2 (mod 3)`, `3 | n`, confirmed by
   exact search at `(13,5)` and `(16,8)`. What survives in all exhaustive data is the bound at the admissible
   offset closest to `n/2`.
5. **Exact distances beyond BFS range.** Exact depth-bounded search (validated against the `n = 12` table on
   60,000 instances) verifies every element of the top band: deficit at most 5 at `n = 16`, at most 4 at
   `n = 17` and `n = 18`, at most 2 at `n = 21`. No element above `D(n)`. No counterexample anywhere.
6. **The notes check out where I could test them**, and are honest about scope. Their sample exact-distance
   claims and the RESIDUE_CAPACITY theorem agree with BFS on all 1,373 instances with `n <= 12`. The dataset is
   not self-contained: its verifiers import two modules that are not included.
7. **Proof strategies ruled out or limited by data** (section 7): a purely linear argument, waste monotonicity
   under rigid-packet deletion, fixed 3x3 blocks, bar tilings of a single grid, and any induction that carries
   the naive per-offset formula off the diagonal.
8. **Assessment** (section 8). The proved part of the programme is a correct local calculus plus one global
   theorem for well-separated defects. The open part contains every configuration with two defects closer
   than 8. Item 3 shows that part cannot be handled with slack, and also shows it is not hopeless: the
   densest aligned configurations are solved exactly by two gadgets.

## 1. Notation

Positions `Z_n`; `arr[p]` is the home of the token at position `p`; a move rotates four cyclically consecutive
positions by one step. `L(x)` is the cyclic adjacent-transposition distance and `X = floor(n^2/4)` its maximum.

    d(x) >= f(L(x)),   f(L) = (L + 2 (L mod 3))/3;      W(x) := 3 d(x) - L(x) = Wmin + 6k,  Wmin = 2 (L mod 3).

`delta(m) = 3, 2, 4` for `m = 0, 1, 2 (mod 3)`, so `floor((m+4)/3) = (m + delta(m))/3`.

## 2. The dataset

| Result in the notes | File | Independent check here |
|---|---|---|
| `3 | b`, all codes divisible by 3, zero packet: `d = (ab - q)/3` | `codex/RESIDUE_CAPACITY.md` | all 1,373 instances with `K >= 1`, `n = 9..12`: BFS distance and `L = ab - q` agree, 0 mismatches |
| Dense forward-cycle family `d = b(a-1)/3` | same, eq. (8) | BFS agrees, `n = 8..12` |
| One-L-background family `d = (m^2 - m + 3)/3`, `n = 2m` | `charge_gadget_review/LOW_SUPPLY_FORWARD.md` | BFS agrees at `n = 12` |
| Protected cores, waste `2 sum r` | `full_goal/binary_front/PROTECTED_CORE.md` | identities (3)-(5) re-derived by hand |
| Sparse theorem, gaps >= 8, `W <= q + 3` | `full_goal/binary_front/SPARSE_EIGHT.md` | read only |
| `D(13)`, `D(14)` "recovered, not rerun" | `RECOVERED_CONTEXT.md` | rerun here: 15 and 17; `D(15) = 20` added |

What I would flag:

* **Not reproducible from the dataset.** About 40 of 105 scripts import `nr_check` and `code_finish` from
  `/home/artgor/cayley/theory/diameter/`, which is not in the dataset. The JSON reports cannot be regenerated.
* **Scope.** Open by the notes' own account: any gap below 8 (clusters), far offsets, the middle range of
  deficits, and all `n >= 15` outside family theorems.
* **"Promoted sources".** `promoted_source_review/INTERFACE_AUDIT.md` shows the aligned-offset selector can
  choose a lift needing more than `D(n)` moves. Section 3 explains why: away from the best offset the naive
  radius is simply wrong.
* **Induction by packets.** `general_induction_goal/INDUCTION_FRAMEWORK.md` found raw contraction is not
  universal; section 7.2 measures how often.
* **Exactness at doubly aligned offsets** is left open in `coordination.md` ("exact except doubly aligned").
  Theorem A settles the family of aligned swaps completely.

I found no false statement in what I tested.

## 3. Admissible offsets: what is true per offset

Put `e_p = (arr[p] - p) mod n`, `K = #{p : arr[p] < p}`. The lift in which the `K` largest `e_p` go left
(`e_p - n`) and the rest go right has spread at most `n`, hence is minimal. I checked the resulting `L`
against BFS in the adjacent-swap graph for all permutations with `n = 7, 8, 9`.

`x` has a zero-sum displacement vector inside `[-(n-b), b]` exactly for `b` in the interval

    B(x) = [ e_(K+1), e_(K) ]        (the (K+1)-st and K-th largest values).

Write `x in Adm(a,b)` if `b in B(x)`, `a = n - b`, and `e(x) = ab - L(x)` ("bumps"). These lifts are the bounded
affine permutations, equal to the Kottwitz-Rapoport admissible set of the minuscule coweight `omega_b`:
everything below a rotation lift in Bruhat order, i.e. the cross/bump fillings of a cylindric `a x b` grid whose
cells are the meetings of `a` right-moving and `b` left-moving particles.

Budget identity: `d(x) <= floor((ab+4)/3)` if and only if `W(x) <= e(x) + delta(ab)`. One unit of waste per bump.

**Conjecture F (first version, now refuted).** For `a, b >= 5`, `a + b >= 11`: every `x in Adm(a,b)` has
`d(x) <= floor((ab+4)/3)`. This held in all data for `n <= 14`. It fails at `n = 15` for `(10,5)` (section 4.5),
and Theorem B shows it fails for infinitely many grids away from the diagonal.

**Conjecture F\* (best offset).** Let `b*` be the element of `B(x)` closest to `n/2`, `a* = n - b*`. If
`min(a*, b*) >= 4` then `d(x) <= floor((a* b* + 4)/3)`.

* F\* implies the diameter bound for every `x` with an admissible offset in `[4, n-4]`. The remaining elements
  have `L <= 3(n-3)` and need only a crude bound.
* F\* is checked exhaustively: `n = 9, 11, 12` from the distance tables (`fstar.cpp`, 0 violations; `n = 10` has
  the 20 known exceptions at `(5,5)`), `n = 13` (no per-offset excess for `b >= 4` at all), `n = 14` and `n = 15`
  (every flagged state has a better admissible offset where the bound holds).
* F\* is tight inside the off-centre grids too: at `n = 15`, 8,451 elements whose only admissible offset is 6
  sit at distance `19 = floor(58/3)`.
* I hold F\* with much less confidence than I held F a day ago. F died at the first new `n`.

Where the naive per-offset radius fails, `max d` against `floor((ab+4)/3)`:

* thin grids `b <= 3`, every `n`;
* `(10,4)` at `n = 14`: 15 against 14 (28 elements, not explained by any lower bound I have);
* `(10,5)` at `n = 15`: 19 against 18 (90 elements, class flow plus parity);
* `(13,5)` at `n = 18`: 24 against 23, and `(16,8)` at `n = 24`: 45 against 44 (Theorem B, exact by search).

## 4. Exhaustive data

### 4.1 Radius of `Adm(a,b)`: `max d / floor((ab+4)/3)`, `*` exceeds

    n= 9 D= 8  (8,1):6/4*   (7,2):7/6*   (6,3):8/7*    (5,4):8/8
    n=10 D=10  (9,1):7/4*   (8,2):8/6*   (7,3):9/8*    (6,4):10/9*   (5,5):10/9*
    n=11 D=11  (10,1):7/4*  (9,2):9/7*   (8,3):10/9*   (7,4):10/10   (6,5):11/11
    n=12 D=13  (11,1):8/5*  (10,2):10/8* (9,3):11/10*  (8,4):12/12   (7,5):13/13   (6,6):13/13
    n=13 D=15  (12,1):9/5*  (11,2):10/8* (10,3):12/11* (9,4):13/13   (8,5):14/14   (7,6):15/15
    n=14 D=17  (13,1):10/5* (12,2):11/9* (11,3):13/12* (10,4):15/14* (9,5):16/16   (8,6):17/17   (7,7):17/17
    n=15 D=20  (14,1):10/6* (13,2):12/10* (12,3):14/13* (11,4):16/16 (10,5):19/18* (9,6):19/19   (8,7):20/20

### 4.2 Waste by number of bumps

First `e` at which `k = (W - Wmin)/6` reaches 1, 2, 3:

| grid | `ab`, `delta` | k>=1 | k>=2 | k>=3 |
|---|---|---|---|---|
| (6,6) | 36, 3 | 3 | 15 | 24 |
| (7,5) | 35, 4 | 4 | 14 | 23 |
| (7,6) | 42, 3 | 3 | 15 | 27 |
| (8,5) | 40, 2 | 4 | 13 | 25 |
| (9,4) | 36, 3 | 3 | 12 | 21 |
| (7,7) | 49, 2 | 4 | 19 | 31 |
| (8,6) | 48, 3 | 3 | 18 | 30 |
| (9,5) | 45, 3 | 3 | 15 | 27 |
| (10,4) | 40, 2 | 4 | 10 | 22 |
| (8,7) | 56, 4 | 5 | 11 | 32 |
| (9,6) | 54, 3 | 3 | 9 | 30 |
| (10,5) | 50, 4 | 4 | 5 | 26 |
| (11,4) | 44, 4 | 2 | 8 | 23 |

For `n <= 14` this looks like bounded waste (`k <= 1` up to 14 bumps). **That is a small-n effect.** At `n = 15`
the second level already starts at 11 bumps in the top grid, and Theorem A gives `W >= e` for arbitrarily many
defects when `6 | n`.

### 4.3 Layers where no excess is allowed

The budget forces `k = 0` exactly for

    ab = 0 (mod 3): e in {0, 1, 2, 4}        ab = 1: e in {0, 1, 2, 3, 5}        ab = 2: e in {0, 1, 3}.

All of these hold in the data through `n = 15`, in every grid with `b >= 4`.

### 4.4 Antipodes at n = 14

6,039 permutations at distance 17: the rotation by 7; all 2,730 two-bump elements of the `7 x 7` grid and the
182 one-bump elements of `8 x 6`, `6 x 8`; 2,681 with deficit 4; 445 with deficit 6.

### 4.5 n = 15

Run: `bfs3 15` on a GCP `n2d-standard-224`, 327 GB of state bits, 10,543 s. All `15!` states reached.

    layer sizes 0..20:  1, 30, 615, 10705, 164010, 2204025, 25743750, 253824526, 1997855329, 11828815405,
                        50087220158, 145880301326, 283989411037, 359677024986, 285325417205, 132954438822,
                        32333096742, 3240386631, 78275151, 177544, 2

* Diameter 20 = `D(15)`. The two antipodes are the rotations by 7 and by 8 (`L = 56`, `f = 20`).
* Layer 19 has 177,544 states with `L` = 45 (450), 47 (7,920), 49 (15,192), 51 (27,072), 53 (126,700),
  55 (210). The length bound explains 126,910 of them, the covering bound of section 5 another 25,458, and
  25,176 are at distance 19 for no reason I can name.
* Admissible intervals on layer 19: `[7,7]` and `[8,8]` 76,916 each; `[6,6]` and `[9,9]` 8,451 each; `[6,7]`,
  `[8,9]` 2,340 each; `[7,8]` 2,040; `[5,6]`, `[9,10]` 45 each.
* **Per-offset excess.** 90 states have distance 19 and are admissible at offset 5 or 10, where the formula
  gives 18. They form 2 orbits under rotation, reflection and inversion. Representative:

      x = [4, 9, 7, 8, 12, 10, 11, 0, 13, 14, 3, 1, 2, 6, 5],   lift displacement (4,-7,5,5,-7,5,5,-7,5,5,-7,5,5,-7,-9)

  that is, the rotation by 5 composed with a one-cell shift of one residue class of positions and one adjacent
  transposition. `L = 45`, `f(L) = 15`, class flow 18, parity makes it 19. All 90 are also admissible at
  offset 6 or 9, where the bound is 19. So F fails and F\* holds.

## 5. Class flow, the covering bound, and the two families

Cut `p` separates positions `p` and `p+1`. A move on `(i, i+1, i+2, i+3)` is the product of the adjacent swaps at
cuts `i, i+1, i+2`. If `3 | n` these lie in three different classes mod 3.

**Proposition (class flow).** Let `3 | n`, let a word of `m` moves sort `x`, and let `w` be its affine lift.
Let `phi_w(p)` be the number of tokens whose lifted path crosses cut `p` to the right, and
`Phi_k(w) = sum_{p = k mod 3} phi_w(p)`. Then `m >= Phi_k(w)` for `k = 0, 1, 2`.

*Proof.* Each adjacent swap at cut `p` moves exactly one token from `p` to `p+1`, so the number of swaps at cut
`p` is at least `phi_w(p)`. Each class of cuts receives exactly `m` swaps. QED

Removing a lap from a lift does not raise `phi` anywhere, so binary lifts suffice (token `p` moves `e_p` or
`e_p - n`, exactly `K` of them left). The minimum over binary lifts of `max_k Phi_k` is a maximum over 7 token
types and is computed exactly in microseconds (`tight2.cpp`, `phistar`). With the length bound and parity:

    d(x) >= LB(x) := parity-round( max( ceil(L/3),  min over binary lifts of max_k Phi_k ) ).

Checks: `LB <= d` for every permutation of `S_9` and `S_12` (0 violations). At `n = 12` it is tight for
302,592,635 of 479,001,600 permutations, and for 1,964 of the 3,504 antipodes.

**Covering bound (every n).** With `m_s` moves at window `s`, cut `q` receives `m_q + m_{q-1} + m_{q-2}` swaps.
So the number of moves is at least

    C(phi_w) = min { sum_s m_s : m >= 0 integer, m_q + m_{q-1} + m_{q-2} >= phi_w(q) for all q },

minimised over binary lifts (`covbound.cpp`; the greedy evaluation is checked against an exact dynamic
programme on 12,000 random profiles). For `3 | n` it contains class flow. Checks: 0 violations on all of `S_10`
and on the top layers of `n = 14, 15`. It adds little when 3 does not divide `n`: at `n = 14` it explains none
of the 3,126 antipodes that the length bound misses, and none of the 28 exceptions in `(10,4)`.

**Theorem A (swap family).** `n = 6M`, `M >= 2`, `C` any set of cells: `d(x_C) = 3M^2 + (|C| mod 2)`.
Statement and complete proof in `THEOREM_A.md`. The construction is checked by `swap_family.py`, which builds
the word, asserts every length change and replays it with literal moves: all 5,456 sets for `M = 2..6` and
4,000 random sets each for `M = 7, 8` (`n = 42, 48`). The `n = 12` table agrees on all 16 sets.

The upper bound uses only three things, which is the part I think is reusable:

* a **pair gadget**: two defect tokens of residue 2 cancel with one move that lowers the length by 1;
* a **lone gadget**: one defect is converted, by a move that is perfect in a lift two units longer, into two
  adjacent tokens of residue 2, which then cancel;
* the **packet sweep** of the notes once all codes are divisible by 3.

A counting lemma on the gaps shows the gadgets always fit. Note that the optimal word for odd `|C|` follows a
non-minimal lift.

**Theorem A does not extend to swaps in general position.** Let `P` be any set of pairwise non-adjacent cuts
and `x_P = rho_b * prod_{p in P} (p, p+1)`. For every instance with `n <= 12`, `min(a,b) >= 4` and `3 | ab` the
exact tables give `d(x_P) = ab/3 + (|P| mod 2)`: all 322 sets in the `6 x 6` grid, all 199 in `(6,5)`, all 123
in `(6,4)`. I expected this to be a theorem. It is false from `n = 13` on (`swap_law.py`): at `n = 13`, `b = 6`,
`P = {1, 3, 8}` has `d = 13 = f(L)`, not 15. The exact picture at `n = 18`, `b = 9` (`gap_patterns.py`, one
instance per cyclic gap pattern):

* three swaps, 19 patterns: `d = 26 = f(L)` exactly for `(4,4,10)`, `(4,7,7)`, `(5,5,8)`, that is, three
  different classes and no gap equal to 2. The other 16 have `d = 28 = D`. Class flow forces 13 of them (a
  class is used twice). The remaining three, `(2,2,14)`, `(2,5,11)`, `(2,8,8)`, have one swap in each class and
  a pair at gap 2; neither class flow nor the covering bound sees why they cost 6 units of waste.
* five swaps, 57 patterns: 38 have `d = 26 = f(L)` and 19 have `d = 28`. Class flow forces 16 of the 19 (a
  class is missing). The other three are `(2,2,2,2,10)`, `(2,2,2,3,9)`, `(2,2,2,6,6)`. The rule for three swaps
  does not predict five: `(2,2,3,2,9)` has `d = 26` although each of its three-class triples contains a gap
  of 2.

**Proposition C (second colouring) explains the pair at gap 2.** When `3 | a` and `3 | b` the pairs (R token,
L token) carry two colourings, `i + j` and `i - j` mod 3, and every move of a waste-free word removes one pair
of each colour in both. The first is class flow. The second is new: the defect at cut `p_t` has second colour
`p_t + j_t`, where `j_t` counts the left-movers before it, and two swaps at gap 2 always get the same one.
Statement and proof in `THEOREM_A.md`. The resulting test (`second_colouring.py`) is necessary for a word of
length `L/3`. It decides every three-swap pattern I computed and is not sufficient for six swaps:

| grid | swaps | patterns | no excess | blocked by first colouring | blocked by second | excess but not blocked |
|---|---|---|---|---|---|---|
| `6 x 6` | 3 | 7 | 0 | 4 | 3 | 0 |
| `6 x 6` | 6 | 1 | 0 | 0 | 1 | 0 |
| `9 x 6` | 3 | 12 | 2 | 8 | 2 | 0 |
| `9 x 9` | 3 | 19 | 3 | 13 | 3 | 0 |
| `9 x 9` | 6 | 50 | 0 | 38 | 10 | 2 |

This is what the notes call the doubly aligned case. It also explains why every three-swap element of the
`6 x 6` grid has excess: there is no room to balance the second colouring. Two six-swap patterns,
`(2,3,2,3,2,6)` and `(2,3,2,3,5,3)`, pass both colourings and still have excess, so there is a third
obstruction. The three five-swap patterns above are not covered either: for `L = 1 (mod 3)` the optimal word
is not waste-free and the argument needs an extension I have not done.

**Theorem B (class-rotated rotations).** `n = 3m`, `b = 2 (mod 3)`, `y_b` the rotation by `b` composed with a
one-cell shift of the positions `= 1 (mod 3)`: `d(y_b) >= (a-1)(b+1)/3`. Proof in `THEOREM_A.md`. Exact values by
search, all equal to the bound:

| n | b | `L` | `f(L)` | bound | exact `d` | formula at `(a,b)` |
|---|---|---|---|---|---|---|
| 15 | 5 | 46 | 16 | 18 | 18 | 18 |
| 18 | 5 | 60 | 20 | 24 | 24 | 23 |
| 21 | 5 | 80 | 28 | 30 | 30 | not admissible at 5 |
| 21 | 8 | 98 | 34 | 36 | 36 | 36 |
| 24 | 5 | 100 | 34 | 36 | 36 | not admissible at 5 |
| 24 | 8 | 121 | 41 | 45 | 45 | 44 |

**Can class flow refute the conjecture?** I do not think so. Contracting each cell between consecutive cuts of
one class to a point turns `Phi_k` into the flow cost of a cyclic arrangement with three tokens per site, whose
maximum is about `X/3`; the families above reach `X/3` (which is `D - 1`) and parity adds at most one. A
hill-climb over `S_18` (24 restarts of 150,000 steps) found no element with `LB > D(18)`. This is a heuristic
remark and a search, not a theorem.

## 6. Exact search beyond BFS range

`tight2.cpp` and `band.cpp`: depth-first search with threshold `T`, pruning by `LB`, and a memo of exhausted
states with exact 128-bit keys. "Exhausted at `T`" proves `d > T`.

* Validation: on 60,000 random near-rotation elements of `S_12` the search finds a word at `T = d` and exhausts
  at `T = d - 2`, in agreement with the BFS table every time.
* Random campaign at `n = 18`: 20,000 elements with `LB in {27, 28}` (rotation by 8, 9, 10 composed with up to 9
  local defects, or short random walks from them). All have `d = LB`. Largest search: 774,270 nodes.
* Band enumeration: all `x` with `X - L(x) <= Delta0`, generated from the rotations by transpositions that
  lower `L` by exactly one, one representative per orbit of the dihedral group and inversion. At `n = 12` the
  element counts 1, 68, 1562, 18370, 133487 equal the BFS histogram.

Top bands. "at D" marks orbits at distance exactly `D(n)`. No orbit is above `D(n)` and no search hit its
node limit.

| n | `X`, `D` | deficit | `f(L)` | elements | orbits | `d = f(L)` | `d = f(L)+2` |
|---|---|---|---|---|---|---|---|
| 16 | 64, 22 | 0 | 22 | 1 | 1 | 1 | 0 |
| 16 | | 1 | 21 | 122 | 9 | 9 | 0 |
| 16 | | 2 | 22 | 5,000 | 169 | 169 | 0 |
| 16 | | 3 | 21 | 104,160 | 2,417 | 2,417 | 0 |
| 16 | | 4 | 20 | 1,332,242 | 24,289 | 24,207 | 82 (at D) |
| 16 | | 5 | 21 | 11,683,184 | 190,612 | 190,612 | 0 |
| 17 | 72, 25 | 0 | 24 | 2 | 1 | 1 | 0 |
| 17 | | 1 | 25 | 272 | 8 | 8 | 0 |
| 17 | | 2 | 24 | 12,242 | 217 | 217 | 0 |
| 17 | | 3 | 23 | 276,352 | 4,236 | 4,225 | 11 (at D) |
| 17 | | 4 | 24 | 3,791,680 | 56,552 | 56,552 | 0 |
| 18 | 81, 28 | 0 | 27 | | 1 | 1 | 0 |
| 18 | | 1 | 28 | | 10 | 10 | 0 |
| 18 | | 2 | 27 | | 240 | 240 | 0 |
| 18 | | 3 | 26 | | 4,469 | 4,398 | 71 (at D; 56 forced by class flow) |
| 18 | | 4 | 27 | | 57,116 | 57,116 | 0 |
| 21 | 110, 38 | 0 | 38 | 2 | 1 | 1 | 0 |
| 21 | | 1 | 37 | 420 | 10 | 10 | 0 |
| 21 | | 2 | 36 | 29,262 | 405 | 405 | 0 |

The `n = 21` run was stopped by the machine's memory guard during deficit 3; the queued runs for
`n = 19, 20, 24` did not start.

These runs are evidence on the layers where the bound is tightest. They are not a proof of `D(n)`. They do not
reach the middle deficits. For `n = 16` the conjecture also needs, for instance, that no element with `L = 53`
has `k >= 2`; nothing here tests that.

## 7. What the data rule out

### 7.1 A purely linear argument

Without wrap-around windows, the band set (displacements in `[-a,b]`) has radius 14 for `(6,6)`, against 13,
already at two bumps.

### 7.2 Waste monotonicity under rigid-packet deletion

For each `x in S_12` with a rigid triple `T` and child `x'` (paired with the lifted target so the child lift has
degree zero), `d(x) - d(x') - c(T)` is

    -4: 30,108     -2: 5,910,528     0: 38,319,024     +2: 3,628,596     +4: 11,904      (47,900,160 triples).

Insertion costs more than the crossing count in 7.6 percent of cases. Children have 9 tokens here, where
small-n anomalies exist, so this is evidence only. It agrees with the notes' obstruction.

### 7.3 Fixed 3x3 blocks

Exact cost of merging two sorted triples, by number of crosses (stable from `n = 10`):

    0: 0    1: 5    2: 4    3: 1 or 5    4: 2 or 4    5: 3 or 5    6: 2 or 6    7: 3    8: 4    9: 3

One bump costs a block 4 against its budget 3. Two bumps in different blocks cost 2 extra where the truth is 0.

### 7.4 Bar tilings of one grid

Three bumps are colour-balanced in under 5 percent of positions, yet 91 percent of three-bump elements of the
`6 x 6` grid have zero waste. Optimal words use pairs of tokens that cross and re-cross.

### 7.5 "Every element is dominated by one two steps above it"

At `n = 11`, grid `(6,5)`: all but 11 of the elements with `2 <= e <= 14` have a two-step Bruhat ancestor at
least as far from the identity. The 11 exceptions are the rotations of `rho * (five adjacent swaps)`.

### 7.6 The naive radius off the diagonal

`max { d(x) : x in Adm(a,b) } = floor((ab+4)/3)` is false for `a >= b + 6` whenever Theorem B applies, and by
parity already at `a = b + 5`. Any induction on the grid must either stay within about `|a - b| <= 4` or carry
the true radius, which nobody knows. The identities `D(a,b) - D(a,b-3) = a` are true of the formula and say
nothing about the radius outside that window.

## 8. Assessment

1. **The target is right as far as anyone can compute.** No counterexample through `n = 15` exhaustively, on
   the top bands at `n = 16, 17, 18, 21`, or on the extremal families up to `n = 48`.
2. **There is no slack to exploit when `6 | n`.** Theorem A kills the hope, suggested by the small-n tables, that
   sparse defects cost a bounded amount, and it shows the bound `W <= q + 3` of the notes is an equality for
   every odd `q` up to `n/3`.
3. **Work at the best offset.** A per-offset statement is only plausible at the admissible offset closest to
   `n/2`. Bad offsets are not repaired by "promotion"; away from the diagonal the element can really be that
   far. This is the content of the notes' interface audit, seen from the other side.
4. **Use the search as an oracle.** `tight2` and `band` give exact distances for near-top elements up to
   `n = 24` in seconds. Any proposed cluster lemma can be tested on whole layers before proving it. Two of my
   own conjectures in this session were killed this way within hours.
5. **A concrete next problem.** Theorem A handles defects at aligned positions with gaps of any size down to 1.
   For swaps at arbitrary positions the answer is not a parity law (section 5). In doubly aligned grids the
   two colourings of Proposition C decide every three-swap case I computed, and miss 2 of 50 six-swap cases.
   Three things are missing: the third obstruction behind those two cases, the same analysis for words with
   one or two imperfect moves (the five-swap tables in `gap_patterns_n18_q5.txt` say what it has to predict),
   and the matching constructions. The exact tables make each of these a finite question.

What still has no route that I can see: a uniform treatment of clusters of unbounded width with mixed
residues, and the range `16 <= n < ~40` where neither BFS nor a general bound reaches.

## 9. Literature

From a search run by a subagent (I did not re-read these sources myself):

* No published value or proof for the wrapped 4-cycle diameter. "CayleyPy Growth" (arXiv:2509.19162) lists it as
  unknown; "CayleyPy-4" (arXiv:2603.22195) proves only `ceil((n(n-1)-2)/6) <= D <= n(n-1)/6 + O(n)` for the
  linear generators.
* The window lifts are the bounded affine permutations: Knutson, Lam, Speyer (arXiv:1111.3660); He, Lam
  (arXiv:1106.2586); Kottwitz, Rapoport (Manuscripta Math. 102, 2000). Affine pipe dreams: Snider
  (arXiv:1011.3705).
* Nearest exact diameter for a restricted block move: `ceil(C(n,2)/2)` for short block moves (Heath, Vergara).
* Bar tilings: Kenyon and Kenyon (FOCS 1992); Pak, ribbon tile invariants (Trans. AMS 352, 2000).

## 10. Reproducibility

| File | Purpose |
|---|---|
| `THEOREM_A.md` | statements and proofs of Theorems A and B |
| `bfs3.cpp` | exhaustive BFS, 2 bits per state, histogram over (offset, bumps, distance) |
| `bfs_dist.cpp`, `dist_lookup.py` | byte tables for `n <= 12` |
| `show_hist2.py`, `decode_viol.py` | tables of section 4, decoding of flagged states |
| `fstar.cpp` | best-offset bound on the distance tables |
| `check_claims.py`, `check_residue_capacity.py` | checks of the notes |
| `classflow.cpp`, `covbound.cpp` | class-flow and covering bounds: exhaustive checks, hill-climb |
| `swap_family.py`, `trace_word.py` | Theorem A construction and a tracer of words in affine codes |
| `swap_law.py`, `gap_patterns.py` | commuting swaps in general position: exact distances by search |
| `tight2.cpp` | exact search: single instance, self-test, family, campaigns |
| `band.cpp` | exhaustive top-band verification |
| `packet_mono.cpp`, `lin_band.cpp`, `block_costs.py`, `bruhat_dom.cpp` | section 7 |
| `out/`, `gcs/`, `hist2_n13.txt`, `band_*.txt`, `family_*.txt`, `campaign_*.txt` | results |
| `gap_patterns_*.txt`, `swap_law_n13_18.txt` | results for commuting swaps (`gap_patterns_n24_q3.txt` is a partial run) |

`n <= 13` ran on the laptop. `n = 14` (636 s) and `n = 15` (10,543 s) ran on a GCP `n2d-standard-224`; results
are in `gs://wrapped4-bfs-0977634337/` and the small files are copied to `gcs/`. The VM `w4bfs`
(`us-central1-b`) powered itself off after the run. It is stopped, not deleted: the session was not allowed to
delete it. To remove it:

    gcloud compute instances delete w4bfs --zone=us-central1-b --quiet

## 11. Addendum 2026-11-21: monotone words and the phantom calculus

### 11.1 Monotone words suffice at the top

A word is *monotone* in its own affine lift if every move lowers the affine length, by 3 or by 1. A *binary*
lift moves every token right by e_p or left by n - e_p. Let dmono(x) be the least number of moves of a monotone
word that sorts some binary lift of x. Then dmono >= d with the same parity, and a monotone word of T moves in a
lift of length l has exactly m1 = (3T - l)/2 moves of type -1, so

    W = (l - L) + 2 m1.

| n | tested | result |
|---|---|---|
| 9 | all 362,879 | dmono = d for every x with deficit E <= 6 and every x with d >= 7. Largest dmono is 8 = D. 41 elements (E >= 11, d <= 6) have no monotone word of length <= d + 8 |
| 11 | all 39,916,799 | dmono = d for every x with E <= 9 and every x with d >= 9. Largest dmono is 11 = D. 189 elements (E >= 18, d <= 7) have none of length <= d + 6 |
| 12 | all 933,493 with d >= 12, plus every 60th element | dmono = d for all with d >= 12, including the 3,504 antipodes, and for every sampled x with E <= 10. Largest dmono is 13 = D. 105 sampled elements (E >= 25) have none of length <= d + 4 |
| 14 | all 6,039 antipodes | every one has a monotone optimal word in a minimal lift, with m1 = 1, 2, 3, 4 for 1, 2912, 2681, 445 elements |
| 15 | both antipodes, 2,960 of the 177,544 states at distance 19 | all monotone in a minimal lift |
| 18 | 8 swap patterns with excess, including the two that pass both colourings | all monotone in a minimal lift, m1 = W/2 |

No node limit was hit in any run. So near the top nothing is lost by forbidding moves that raise the affine
length and lifts that are not binary. The exceptions are short elements far below the diameter. In this model
the conjecture reads: some binary lift w of x has a monotone word with

    (l(w) - L) + 2 m1 <= E + delta.

For every antipode tested at n = 14 and n = 15 the minimal lift is enough and m1 = W/2.

Tools: mono_test.cpp (table driven, n <= 12), mono_one.cpp (one permutation, prints the word, moves of type -1
are starred), mono_layers.py (runs mono_one over a layer file). Outputs: mono_n9.txt, mono_n11.txt, mono_n12.txt,
mono_n14_antipodes.txt, mono_n15_layer19.txt.

### 11.2 Phantom calculus

Write s_j for the transposition of positions j, j+1 and c_i = s_i s_(i+1) s_(i+2) for a move. The following hold
for all i (checked numerically in S_11, and each is a one-line consequence of the braid relations):

    s_(i+1) c_i = c_i s_i
    s_(i+2) c_i = c_i s_(i+1)
    s_(i-1) c_i = c_(i-1) s_(i+2)
    c_i s_(i+2) = s_(i-1) c_(i-1)       a block without its last letter  = reflection times shifted block
    s_i c_i     = c_(i+1) s_(i+3)       a block without its first letter = shifted block times reflection
    s_j c_i     = c_i s_j               for j outside i-1 .. i+3

There is no identity of this shape for s_(i+3) c_i. Mirror identities hold for the inverse moves.

Every x in Adm(a,b) is a subword of any reduced word of a rotation lift (section 3), in particular of a perfect
word c_(i_1) ... c_(i_M) when 3 | ab. A block that lost its first or last letter is a full block next to a
simple reflection, a *phantom*. The identities move a phantom through the word without changing the number of
blocks, and two equal adjacent phantoms cancel. Since the rotation conjugates s_p to s_(p +- b), a phantom can
also be carried from one end of the word to the other. If all phantoms cancel in pairs, x is a product of M
moves. For 3 | ab the conjecture at the diagonal is d <= M + 1, and by parity d <= M when e is even. It would follow if
phantoms can always be paired off, with one left over when e is odd. I read the pair gadget of Theorem A as one
such cancellation and the moves of type -1 in 11.1 as the places where a pair cancels. That reading is not yet
written out as a derivation.

Not done: no proof that pairing is always possible; a deleted middle letter gives a reflection that is not
simple; nothing is proved about pairs that get in each other's way. A damaged block alone is not a product of
two moves (checked), so a single phantom is resolved only together with neighbouring blocks.

### 11.3 Whole top layers at n = 16, 17, 18 (monotone check)

band_mono.cpp repeats the band verification of section 6 and, for every orbit, searches for a monotone word of
length exactly d in a minimal lift.

| n | deficits | orbits | monotone in a minimal lift | not monotone | node limit |
|---|---|---|---|---|---|
| 16 | 0..5 | 217,497 | 217,497 | 0 | 0 |
| 17 | 0..4 | 61,014 | 61,014 | 0 | 0 |
| 18 | 0..4 | 61,836 | 61,836 | 0 | 0 |

In every case the number of moves of type -1 is exactly W/2. Outputs: band_mono_n16_d5.txt, band_mono_n17_d4.txt,
band_mono_n18_d4.txt.

## 12. Addendum 2026-11-21: the tiling model, and three things that do not work

This section is a model and a set of measurements. Nothing in it is a proof of the upper bound.

### 12.1 Tiling model

Fix a binary lift, that is a typing of the tokens as right-movers (R) and left-movers (L). The rotation with
that typing crosses every R with every L exactly once: its cells are the pairs (R-lane, L-lane), a cylindric
a x b grid with the heap order "ahead rows first, earlier columns first". An element of Adm(a,b) is this word
with e cells deleted (bumps). In the lane grid:

* a move that lowers the length by 3 is a straight tromino: three consecutive cross cells in a row lane (a jump
  to the right) or in a column lane (a jump to the left);
* a move of type -1, together with the later move that undoes its extra crossing, covers four cells in two
  adjacent parallel lanes. If the two lanes are s = 0, 1, 2 cells apart at that moment the four cells are

      s = 0:  (i; J, J+1), (i+1; J, J+1)          a 2 x 2 square
      s = 1:  (i; J, J+1), (i+1; J+1, J+2)        a skew tetromino
      s = 2:  (i; J, J+1), (i+1; J+2, J+3)        two dominoes touching at a corner

  (row i behind, row i+1 ahead). So any two adjacent rows that each need a domino can be served by one such pair,
  whatever their offset mod 3. This extends the pair gadget of Theorem A, which is the case s = 2.
* By 11.1 and 11.3 the conjecture, near the top, is the statement: for a suitable typing, the cross cells can be
  tiled by straight trominoes and at most (e + delta)/2 such pairs.

Two consequences that are easy to check by hand.

*Spacing rule.* If 3 | b and a row lane is covered by horizontal trominoes except at some cells (bumps, or cells
covered vertically), then the k-th such cell of the row sits at offset k mod 3 from the start of the row, and
their number is divisible by 3. A gap between two consecutive ones costs 0, 1 or 2 dominoes according to its
length mod 3 being 0, 2 or 1.

*Where the bumps are.* Write x = rho_b * pi with pi(p) = p + sigma_p. Tokens with sigma_p = 0 are free (they can
be typed either way), sigma_p < 0 forces type R with shortfall k = -sigma_p, sigma_p > 0 forces type L with
shortfall k = sigma_p. A right-mover at p and a left-mover at q fail to cross exactly when q is to the left of p
at distance at most k_p + k_q; two tokens of the same type cross exactly when their shortfalls differ by more
than their distance. Hence e = H - I, where H counts opposite-type inversions of pi and I same-type inversions,
and all bumps lie in the last cells of their rows and columns, near the places where an L-run meets an R-run.

### 12.2 Measurements (tools engine_bound.cpp, single_junction.cpp, pair_removal.cpp)

1. **Rows only is not enough.** If every code is divisible by 3 the sweep lemma finishes, and a move of type -1
   repairs one residue unit on each of two tokens. Counting units optimistically over all binary lifts of excess
   at most 2, for rows or for columns, gives a bound that exceeds D for part of the top: in the 6 x 6 grid at
   n = 12 (1 in 97 sampled) it fails for 1 of 11 elements with e = 2, 53 of 1019 with e = 4, 525 of 16036 with
   e = 6. The simplest failure is the rotation times a reversal of four adjacent tokens (e = 2, W = 2, the
   count gives 8). Optimal words there mix left and right jumps.
2. **One junction is not enough either way.** Everything below the contiguous lift in the 6 x 6 grid is
   22,934,773 permutations, with max d = 13 = D. The excess k = (W - Wmin)/6 is 0 or 1 up to e = 14 and reaches
   3 for e >= 24. So "one cluster costs a bounded amount" is false at this size.
3. **Deleting two adjacent consecutive tokens** (n to n - 2) does not give an induction: for antipodes at n = 12
   the distance drops by 5 or 7 for every falling pair, against an allowed step of 4.

### 12.3 What a proof in this model still needs

A construction, for every bump set and a suitable typing, of a tiling with at most (e + delta)/2 pairs. The row
version works when no two left-movers cross (all holes at the ends of rows): then the row demands add up to at
most e, and the remaining questions are the matching of adjacent rows and the supply of free tokens of each
type. When left-movers cross each other and right-movers cross each other in the same cluster, vertical
trominoes are needed near the junction, and I have no general rule for placing them.

### 12.4 Block reversals are cheap; the tiling of a reversal

The rotation times a reversal of 2h adjacent tokens has e = h bumps (h^2 opposite-type pairs that do not cross,
h(h-1) same-type pairs that do). Exact values found by mono_one, all in a minimal lift at the first lift tried:

| n | 2h | e | d | f(L) |
|---|---|---|---|---|
| 12 | 4 | 2 | 12 | 12 |
| 18 | 4, 6, 8, 10 | 2, 3, 4, 5 | 27, 26, 27, 26 | the same |
| 24 | 6, 8 | 3, 4 | 47, 48 | the same |

So these clusters cost only the parity minimum, although no rows-only or columns-only word reaches it.
tiling_view.py draws a word as a tiling of the crossing grid. For 2h = 6 at n = 18 the tiling is vertical
trominoes everywhere except one diagonal seam of horizontal trominoes that joins the triangle of L-L crossings
to the triangle of R-R crossings; every column meets the seam in exactly three cells. A same-type crossing is
an extra rightward crossing whose cut class can be chosen, which is why it does not force waste the way a
hole does.

### 12.5 A complete description of perfect tilings, and how the problem localizes

Two statements that follow directly from the model in 12.1.

1. A set of cross cells is tiled by straight trominoes exactly when its cells can be marked H or V so that every
   maximal horizontal run of H cells and every maximal vertical run of V cells has length divisible by 3 (and
   the pieces can be played in heap order).
2. For a typing with R-runs of sizes alpha_1..alpha_m and L-runs of sizes beta_1..beta_m, the grid is the union
   of the m^2 full rectangles (R-run g) x (L-run g'). All bumps and all same-type crossings of a cluster sit in
   the one rectangle where its L-run meets its R-run. Every other rectangle is perfect as soon as 3 divides
   one of its two sides.

So with enough free tokens to pad the runs, the whole question is local to the junctions plus the matching of
dominoes between neighbouring junctions. What is missing is (a) for one junction, which rows and columns can be
left needing a domino, as a function of the cluster, and a proof that their number is at most the number of
bumps in the right sense; (b) the matching along the cycle with the supply of free tokens of each type; (c) the
dense case, where there are not enough free tokens to pad.

In the reversal tilings of 12.4 the bulk is vertical and the horizontal pieces form two small staircases, one at
the start of the columns and one at their end. An R-R crossing can only be covered by a right jump of the
larger token, so a triangle of R-R crossings forces such a staircase; the L-L triangle forces the complementary
one, and for 2h = 6 they match exactly.

### 12.6 Single clusters: an empirical law

cluster_scan.cpp takes x = rho_b * pi for every permutation pi of a window of m adjacent positions that moves
both ends of the window, and finds the least T with a monotone word of T moves (an upper bound for d, equal to d
when T = f(L)). Excess k = (W - Wmin)/6.

| n, grid | m | clusters | result |
|---|---|---|---|
| 18, (9,9) | 3..7 | 4,365 | k = 0 unless e = 0 (mod 3); there k is 0 or 1 (198 clusters with k = 1); never k >= 2 |
| 17, (9,8) and (8,9) | 6 | 501 each | k = 1 only for e = 3 (3 clusters) and e = 6 (8) |
| 19, (10,9) | 6 | 501 | k = 1 only for e = 3 (2) and e = 6 (8) |
| 16, (8,8) | 6 | 504 | k = 1 only for e = 4 (2 clusters) |
| 15, (8,7) | 6 | 504 | k = 1 only for e = 5 (4 clusters) |

In every case k = 1 occurs only when L = 0 (mod 3). So for one cluster in a rotation background the data say

    W = 2 (L mod 3)   or   W = 6 with 3 | L,

that is W is one of 0, 2, 4, 6, whatever the size of the cluster. Unbounded waste (Theorem A) needs many
junctions.

A way to read this. Give a cell the class (row index mod 3, column index mod 3) inside an aligned block. A
horizontal tromino takes one cell of each column class in one row class, a vertical one the transpose. So a
perfect tiling needs the 3 x 3 matrix of cell counts to be of the form h_i + v_j. These are four independent
integer conditions, not conditions mod 3; this is the two-colouring obstruction of Proposition C in its sharp
form, and it explains why q aligned holes cost about q: their "charge" adds up in a lattice of rank 4.

## 13. Pointer (2026-11-21, later)

The later work of 2026-11-21 is written up in `TILING_MODEL.md`:

* sections 1 to 5: code rules, pair move at any offset, three in a row, the tiling model and the normal form;
* section 6: code words, the Bruhat cover as two code changes, transport across a balanced block, typed
  rotations, dense periodic families, the tiling group `Z_3 * Z_3`, the particle picture;
* section 7: commuting swaps in general position sorted in `a b / 3` moves when the ring is not jammed
  (`swap_general.py`, `swap_general2.py`).

The upper bound for the diameter is still not proved. What is missing is unchanged in substance: a
construction that costs at most one unit of waste per bump for dense elements, where the lift is forced and
right-jump and left-jump pair tiles have to be mixed, and a normal form for arbitrary clusters.
