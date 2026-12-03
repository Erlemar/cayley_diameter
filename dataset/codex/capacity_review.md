# Independent audit of the residue-capacity proof

Reviewed by the capacity_proof_audit subagent, 2026-11-20.

**Verdict:** the exact phase/count/initial-packet theorem and both displayed
infinite exact-distance families are sound under their stated ordinary-source
assumptions. I found no mathematical gap or counterexample. Their scope remains
conditional; they do not prove the full diameter upper bound.

The audited constructor is `residue_capacity.py`, SHA-256
`7ad831ee562adb2ec307bbba9eea296a9ae583b36f00442dfd397a40ab623380`.
This review treats the bounded-lift minimum theorem and the affine code update
rules as established dependencies from `ORDER_DEFICIT.md`, `README.md`, and
`CODE_FINISH.md` in the restored theory. It does not replace their proofs.

## Main proof checks

1. **All residue solutions are included.** Consistency is exactly the vanishing
   of each cycle's charge modulo three. Adding a constant independently on each
   cycle describes the full kernel of the difference equations. The actual
   cumulative count at point zero is zero, so fixing that cycle's phase loses no
   admissible background assignment.
2. **The count condition is necessary and sufficient.** Every count has the
   form `lambda_i+3k_i`. The integer intervals `0<=k_i<=C_i` realize every total
   between zero and `sum C_i`. The wrap residue is correct: the telescoping sum
   of all least gap residues is congruent to `v` modulo three.
3. **The packet cases are complete for this condition.** If `K>=1`, a count of
   at least three yields a background packet. If `K=0`, all counts are forced.
   A cyclic three-cell window is realizable as a packet exactly when its marked
   codes vanish and each gap has enough L inventory for its required cells.
   Filling the unused quotas cannot change marked codes. The implementation
   handles windows crossing cell zero and does not restrict all L tokens to
   the beginning of their gaps.
4. **The minimum-length and endpoint arguments are valid.** The quota equality
   gives degree zero, and marked displacements are strictly inside `[-a,b]`.
   Background endpoints are in the same interval. Its width is `n`, so the
   established minimum-lift theorem applies. The exact ordinal length is
   `ab-q`; the zero-packet finisher attains its three-crossing lower bound.
5. **Both explicit families have the claimed codes and budgets.** For the
   crossing two-three-cycle family, `A=4,D=2,E=2,q=6`, the interaction is one,
   and the two cycle charges are three. Its displayed L counts give exactly
   `(3s-3,3,0,0,3s-6,0)` on the marked points and distance `3s^2-2`. For the
   dense consecutive cycle, the marked-only lift is the identity, `q=b,v=0`,
   and every marked code vanishes. Its distance is exactly `b(a-1)/3`.
6. **Growth is properly restricted.** The unrestricted R/L triple-growth claim
   is for background packets. The text correctly excludes inserting R tokens
   inside a marked packet without rechecking adjacency.

The existing report's exhaustive full-packet checks match the claimed compact
domain. I did not rerun the large completed suite; the audit concerned the
mathematical argument and implementation branches.

Two minor precision improvements would help future callers:

- The 505 legacy checks invoke the old constructor on newly sampled gap
  profiles. Describing these as “505 samples satisfying the old sufficient
  conditions” is more exact than suggesting byte-identical original examples.
- The public `make_lift(...,left_cells=...)` helper currently checks only total
  size and exclusion of marked cells. Its normal constructor callers supply
  valid sets. External gadget callers should also validate the cell range and
  the count in every gap, or independently check their actual source codes.
  This is an input-contract issue, not a hole in `certificate()`.

## Useful exact extension: prescribed residues and boxed counts

The same proof handles a prescribed marked residue vector `r_i` whenever

\[
\sum_{i\in C}r_i=\sum_{i\in C}h_i\pmod3
\quad\hbox{on every cycle }C.
\]

Solve `z_tau(i)-z_i=r_i-h_i mod3`. Suppose gap `i` has required count
bounds `l_i<=ell_i<=u_i`, with `0<=l_i<=u_i<=g_i`. For each phase set

\[
\lambda'_i=l_i+((\lambda_i-l_i)\bmod3),\quad
C'_i=\left\lfloor\frac{u_i-\lambda'_i}{3}\right\rfloor,
\quad K'=\frac{v-\sum_i\lambda'_i}{3}.
\]

Then source counts exist exactly when `lambda'_i<=u_i` for every gap and
`0<=K'<=sum C'_i`. The proof is the same bounded integer-sum argument.

This encodes actual L/R reservations for charge gadgets. If disjoint specified
L and R cell sets in a gap have sizes `p_i` and `q_i`, use
`l_i=p_i,u_i=g_i-q_i`. After choosing counts, place those reserved cells first
and fill the remaining L quota in cells not reserved as R. This source
feasibility statement does not by itself prove any subsequent gadget word;
the prefix and the resulting tail must still be checked on those labels.

For the parent's single-charge-1 construction, the reservations in the two
adjacent gaps become exactly `[1,g_left-1]` and `[2,g_right]`. The associated
three-left-jump pattern `(A,0,C,0,0)` with `3|A,A>=3,C=2 mod3,C>=2` has code
updates

\[
(1,A-1,0,C-1,0),\quad
(1,1,A-2,0,C-2),\quad
(0,0,0,A-3,C-2).
\]

These create a packet and spend four wasted crossings. This verifies the
mathematical local interface; the parent's new caller is validated separately.

## Further growth facts

Adding three L backgrounds in any gap is safe even for a marked packet: all
code residues remain zero and the new L cells themselves can form a packet.
In fact it works from any code-divisible ordinary source, even one without an
initial packet. The new source has exact distance `(ab-q+3a)/3`; this does not
infer that the original source had a perfect word.

Adding three R backgrounds is also safe for a marked packet if its insertion
gap does not lie between members of the chosen packet. Marked codes are
unchanged because `v`, the gap L counts, and their cumulative sums do not change.
The packet can retain its three-cell adjacency, and the exact move increment
is `b`. Arbitrary R insertion inside that packet remains excluded.

## A strict perfect-sorting extension beyond initial packets

If all codes are divisible by three and a six-cell pattern is
`(0,0,A,0,B,C)` with `A>max(B,C)`, a perfect right jump of `A` creates a packet
in the three cells ending at its former position. The finisher then gives
`ell/3` moves including that first jump. Thus the initial-packet condition
can fail while a perfect right word still exists.

The frozen n=15 example is in `packet_release_example.json`. It has minimum
displacement range thirteen, ordinary offset six, zero L quota, compatible
cycle charges `(12,12)`, length thirty, and no initial packet. Its ten-move
word is

\[
(2,+),(14,+),(13,+),(11,+),(10,+),
(8,+),(7,+),(5,+),(4,+),(3,+).
\]

Every move was independently replayed using periodic target comparisons.

The parent's requested scaled extension is proved in
[DENSE_PACKET_RELEASE.md](DENSE_PACKET_RELEASE.md): exact distance `10r^2`
at every period `15r`. The base scaled-code reconstruction has range at most
`6r+9ceil(r/2)+ceil(3r/14)<15r` for `r>=2`; the r=1 source has range thirteen.
This gives minimum physical lifts at the expanded periods, without assuming
that the period-fifteen base is physically minimum.

`verify_dense_packet_release.py` independently checked literal outgoing
codes, degree zero, minimum-range conditions, and translated wave words for
`r=1..6`: six words and 910 moves. Its report is
`dense_packet_release_verification.json`. All these additions retain the
explicit limitation that the full diameter upper bound is still open.
