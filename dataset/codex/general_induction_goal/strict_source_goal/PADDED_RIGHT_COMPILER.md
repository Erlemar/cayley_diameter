# A zero-waste child right-jump compiler for every gap-residue profile

Use an actual affine parent with markers and headers. Headers have
incoming code zero. Four consecutive markers have targets
`A,B,C,D`, with `A>B,C,D`, so their ordinal child admits a perfect
right four-cell move. Let the three header gaps between them have
sizes `g_1,g_2,g_3` and let `a` be the position of `A`.

Write `r_j=g_j mod3` and choose the least `H>=sum r_j` with
`H=2 mod3`. Thus `H` is two, five or eight. Put

\[
h_j=H-\sum_{k=1}^j r_k\qquad (j=1,2,3).
\]

These are nonnegative and nonincreasing. Across all 27 residue
profiles their largest value `h_1` is at most six. Assume the
gap immediately before `A` has at least `h_1` headers, and that
these last `h_1` headers have targets greater than each of
`B,C,D`.

**Theorem.** The child right move has an exact parent word using
only perfect left four-cell moves. Move `B`, then `C`, then `D`
left, respectively by

\[
\ell_j=1+\sum_{k=1}^j g_k+h_j
      =1+H+3\sum_{k=1}^j\lfloor g_k/3\rfloor
\]

cells. Each journey has length divisible by three. The resulting
marked positions and order are

\[
B:a-h_1,\quad C:a+1-h_2,\quad
D:a+2-h_3,\quad A:a+3.
\]

No two lower markers cross each other, since `h_1>=h_2>=h_3`.
The right-child permutation `(A,B,C,D)->(B,C,D,A)` is therefore
realized exactly. The parent length drop is

\[
\ell_1+\ell_2+\ell_3
=3+3g_1+2g_2+g_3+h_1+h_2+h_3,
\]

and its move count is this quantity divided by three. Its waste
is zero; the headers retain incoming code zero.

## Why all passes are inverted

Any header initially between `A` and a lower actor has target
greater than `A`: otherwise it would have an incoming inversion
from `A`. The three lower actors therefore pass these headers
and `A` in inverted comparisons. Previously borrowed headers
have the assumed target dominance and retain their labels.
Each lower actor's journey passes `A` and headers only.
Nonincreasing padding prevents crossing the lower
markers already placed on the left. Grouping each journey into
successive triples gives the claimed perfect four-cell moves.

The three journeys consume nested suffixes of the preceding
header gap, of lengths `h_1,h_2,h_3`. Thus its original inventory
`h_1` suffices, rather than their sum. The resulting internal
header gaps between `B,C,D,A` are
`h_1-h_2,h_2-h_3,h_3`; all are nonnegative. The argument holds
across a cyclic cut with periodic targets and distinct cells.

For the initial ordinary maximum-row source, target dominance
of the preceding headers is automatic. After translating by
`M`, a marker's target is another marker strictly behind it.
Every header in the gap immediately before that marker has a
larger translated target. In particular these headers lie above
`A` and hence above `B,C,D`. In a later compiler state, the
actual target inequality must be checked again.

This generalizes the smaller nonwrapped phase choice
`h_j=(-1-sum_(k<=j)g_k) mod3`: its three values are monotone
only on ten profiles. Unwrapping them by the common `H` handles
all 27 profiles without a non-inverted pass, at the expense of
up to six preceding headers.

`padded_right_compiler.py` constructs and literally replays the
word. Its report checks all 27 profiles, 324 words and 1,620
perfect moves on ordinary strict sources with several child
star heights and with padding crossing the period cut.

This is a conditional local word theorem. A full maximum-row
compiler still must supply the preceding headers at later
steps, control their target inequalities, and close the cyclic
phase/bank. Arbitrary small gaps and arbitrary nonperfect child
words are not covered by this theorem.
