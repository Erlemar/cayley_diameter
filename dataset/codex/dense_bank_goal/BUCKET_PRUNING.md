# A necessary invariant for normal bank-kernel searches

This is a search reduction for source-valid normal rows. It is not a
diameter proof or an absence certificate for a capped search.

Write n=6s, h=3s. For a degree-zero lift define

    P(w) = sum_i |floor(w_i/3) - floor(i/3)|.

An aligned I/A/B/C source w_i=sigma_i+h-n B_i has P=6s^2 for every
binary choice B, because sigma preserves the containing triple.
The two tokens crossing triple boundaries in a four-cycle each move
by one bucket; all other tokens stay in their buckets. Therefore a
move decreases P by at most two. The periodic label adjustments at a
wrapped window preserve these bucket differences.

Every proposed normal row on the four legacy banks can be embedded
in an EVEN closed schedule using: an IA zero reset before the row
when its own state is charged; the frozen IA/IB/IC zero-to-charged
emitter after it when its input is charged; and an identity anchor
with at least twelve cells. All source quotas telescope. The two
extra normal costs are +1 and -1 when both are present. Their source
corrections and wastes, together with the row, give total cost zero.
The complete word supplied by the bank composition and perfect
finisher has exactly 3s^2 moves. Thus EVERY move in it, including
each move of the local row, must decrease P by exactly two.

For a six-triple charged-own row the least convenient embedding
height used here is 21 for a charged input and 18 for a zero input.
Both are in the advertised domains (18 or 15). Identity padding
provides any larger multiple of three. This argument applies to
nonminimum binary sources as well as ordinary minimum sources.

The exact affine labels of a supplied five-cell bank are obtained
by replaying the frozen emitter. With local source size N they are:

| Bank | Affine lifted labels, relative to the local origin |
| --- | --- |
| Z0 | N-h, N+1-h, N+2-h, N+3-h, N+4-h |
| Z1 | N+4-h, N+h, N+5-h, N+6-h, N+7-h |
| Z2 | N-h, N+5-h, N+1+h, N+6-h, N+7-h |
| Z3 | N+5-h, N+4-h, N+h, N+6-h, N+7-h |

The source cells have labels sigma_i+h-2h B_i. A right jump is
permitted by P only when its jumper's target bucket is strictly
to its right and the unique boundary passive token's target bucket
is strictly to its left. A left jump has the opposite conditions.
These checks reject tokens moving beyond their own target bucket,
which the older R/L coefficient guard does not detect.

`multisource_bucket_solver.cpp` rotates these labels alongside the
code and checks this condition at the valid embedding height. It
independently checks every initial source against the affine code:
if L is the number of local L labels and kappa is a label's constant
term, the code assigned to a label is its ordinary inversion count
to the right plus

    0                                      for an L label,
    h - L + #{local L labels with kappa'<kappa}  for an R label.

The native producer remains bounded. A positive row is replayed by
the existing exact quota/budget verifier and the independent affine
checker, then embedded on literal labels by `verify_repair6_words.py`.
Only a fully drained search with a separately verified reduction
could support a nonexistence conclusion; no such conclusion is made
from a node or state cap.
