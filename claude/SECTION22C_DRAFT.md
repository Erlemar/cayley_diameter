
### 22.7 The offline form of the stream game: antichains of credit functions (2026-11-22, later)

The diameter bound is still **not** proved. This subsection replaces the online game of 22.6 by the offline
question and records what it gives so far.

**Offline question.** The player knows the whole word. After a prefix `u` the state is the function
`F_u(configuration) = largest credit the player can hold there`. A letter acts on `F` deterministically. `F` is
stored by its generators (stopping configurations whose value does not follow from another one by moves and forced
drops). A new function `G` is not explored when a kept function `F` lies below it, since every word that can be
read from `F` can be read from `G`. If the search ends and no function is empty, every word can be read. The kept
functions are then a certificate that can be checked on its own. Tools: `thin6.cpp` (plain subset construction,
does not close), `thin7.cpp` (antichain, on the table of `thin4.cpp`), `thin9.cpp` (antichain on a compact table,
alphabet mask `THIN9_ALPHA`, start state `THIN9_SK`, `THIN9_HP`; it reproduces `thin7` exactly at window 10).

**Lookahead in the online game was an artefact.** `patch_thin4_reach.py`: the pairs (configuration, queue) that
were reported as safe with lookahead 2 and 3 cannot occur in a play from the start (0 of 3,861,939 and 0 of
16,872,643 at window 9). So the online game is lost at 4/3 for every lookahead that was tried.

**Results of the antichain search at 4 units for each letter, 3 for each move.**

| alphabet | window | credit cap | functions kept | largest depth | result |
|---|---|---|---|---|---|
| all six letters | 10 | 12 | 36,194 | 29 | a word of 10 letters cannot be read |
| all six letters | 11 | 12 | 102,958 | 34 | a word of 11 letters cannot be read |
| all six letters | 10 | 30 | 617,196 | 56 | a word of 37 letters cannot be read |
| without `(2;2)` | 9 | 12 | 9,147 | 24 | a word of 6 letters cannot be read |
| without `(2;2)` | 10 | 12 | 64,863 | 32 | a word of 11 letters cannot be read |
| without `(2;2)` | 11 | 12 | 374,419 | 39 | a word of 16 letters cannot be read |

Every one of these words can be read when it is tested alone with one more unit of window or with the larger cap
(`thin4.exe` in word mode): the 11-letter word needs window 12, the 37-letter word needs window 11, the 16-letter
word needs window 12 or cap 30. So the search closes (the antichain is finite), and what fails is the size of the
window and the cap, not the rate. The run with all six letters at window 12 (39,916,336 configurations) had
462,880 kept functions at depth 16 and no empty function when this was written.

**The sharper form T4' of 22.5 is false.** The ring `((1;1)(1;1)(2;1))^4 (1;1)` with `a = b = 13` has
`d(z_4) = 17 = a + 4` (exact, `thin_h_word.py`). The same family with `a = 10` has `d(z_4) = 13`, with `a = 7` the
remainder is not defined by this pattern alone. The budget of T4 is 14 and 18, so T4 holds on this family with one
move to spare. The full rings have `d = 16, 31, 54` for `a = 7, 10, 13` (`W = 8, 6, 10`; budgets 17, 34, 57).

**Rates of periodic words in the stream model** (`thin4.exe` in word mode with the move cost as a parameter,
`THIN4_MC`; window 12 to 14):

| word (reading order) | codes | rate |
|---|---|---|
| `(1;1)` | 3 | 1 |
| `(2;1)`, `(2;2)`, `(2;0)` | 2 | 1 |
| `(1;1)(2;1)(2;1)` | 3 2 2 | 1 |
| `(1;1)(2;1)(2;1)(2;1)` | 3 2 2 2 | above 1, at most 13/12 |
| `(1;1)(2;1)` | 3 2 | above 10/9, at most 7/6 |
| `(1;1)(1;1)(1;1)(2;1)` | 3 3 3 2 | above 7/6, at most 4/3 |
| `(1;1)(1;1)(2;1)` | 3 3 2 | exactly 4/3 (no strategy at 13/10, windows 12 to 14) |

So T4 has no slack in the rate: a right-mover of code 2 that stands alone between right-movers of code 3 costs
one extra move, and with two right-movers of code 3 between them this uses the whole budget. The play that the
model finds for `3 3 2` is: one perfect right jump, and for the pair (code 3, code 2) written `A a B b c`
(`A`, `B` right-movers, the rest left-movers) the three left jumps `b` over `(A, a, B)`, `c` over `(A, a, B)`,
`a` over `(b, c, A)`. Neither `A` nor `B` jumps.

**The letter `(2;2)` cuts a ring.** Let `rho` be a right-mover with letter `(2;2)`, `a b` its two left-movers
and `sigma` the right-mover on its right. Tightness forces `sigma` to have `h = 2`. Let `rho` jump over
`(a, b, sigma)` first. No token has to cross between `b` and `sigma` any more: the right-mover on the left of
`rho` passes at most its own left-movers and `a`, `b`. So the ring has become a line. At the other end of the line
`sigma` has to pass `rho` and its two nearest left-movers, which is one perfect jump. Hence a ring with `j`
letters `(2;2)` splits into `j` independent lines, each from the state "two finished left-movers" to a last letter
with `h = 2` that is read as a letter of code 3 with one more left-mover. If each line with `m` letters costs `M`
moves with `3M <= 4m + 1`, the ring costs at most `4a/3` moves. So for T4 the alphabet can be reduced to five
letters, at the price of these boundary conditions. Rings without `(2;2)` need a seam of another kind. Two
neighbouring right-movers of code 2 with at least two left-movers between and behind them give a cut in the same
way, when the right-mover on their left does not reach beyond the first one.

**What is still missing for T4.** A window and cap at which the antichain search ends without an empty function;
the flag for a usable moment (left-movers in cyclic order and a right-mover with three left-movers on its right);
the boundary conditions of the lines; a seam for rings without a cut. T4 itself covers only tight rings with
`b = 1 mod 3` (mirror: `a = 1 mod 3`). The upper bound for the diameter is not proved.
