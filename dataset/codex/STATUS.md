# Current upper-proof status — 2026-11-20

The full exact diameter upper bound remains unproved.

Completed in this continuation:

1. Recovered the two prior theory sessions and the November 19 Drive backup.
2. Established live coordination with Claude session
   `d1499db7-1bf8-417d-9dc6-2784dac83012`.
3. Proved the exact phase/count/zero-packet criterion in
   `RESIDUE_CAPACITY.md`, replacing the old coarse spacing and capacity
   assumptions, including packets containing marked points and zero L quota.
4. Proved an infinite crossing two-three-cycle family with exact distance
   `3s^2-2` at `n=6s`, and a dense consecutive-cycle family with exact
   distance `b(a-1)/3`.
5. Completed 6,019 background-count comparisons, 5,005 full-packet
   comparisons, and 831 full-word checks (71,368 moves).
6. Proved the prescribed-residue source theorem with exact per-gap intervals,
   including disjoint L/R reservations and actual source-to-tail linkage.
   It yields exact `g(L)` words for one bad cycle and for two residue-two
   carriers across an arbitrary L-only background gap. The source tests
   check 21,024 targets; 281 charged minimum-lift words (21,189 moves) pass.
7. Proved the complete one-L-background alternating forward-cycle family:
   `n=2m`, `3|m`, exact distance `(m^2-m+3)/3`. Its independent verifier
   checks twelve parameters through 120 cells, with a self-contained
   circular-movement/parity lower bound and explicit minimum adjacent words.
8. Proved a dense compatible family beyond the initial-packet condition:
   exact `10r^2` at `n=15r`, by one perfect packet-creating jump and a
   general minimum-displacement bound. Six expanded wave words pass.
9. Independent mathematical audits passed for the capacity and charged
   source theorems. The local affine gadget suites separately verify 2,138
   short-gadget sources and 1,164 arbitrary-corridor sources.
10. Proved the broader balanced forward-cycle class with gaps in `{0,1,2}`
    summing to `m`, at `n=2m`, `3|m>=6`: its distance is between
    `G=(m^2-m+3)/3` and `G+2`, both within `D(n)`. All-one profiles and
    profiles containing `(1,2)` attain `G` exactly. The verifier checks
    all 141 profiles at `m=6`, all 3,139 at `m=9`, and thirty larger
    samples: 3,310 full words and 88,240 four-cycle moves. See
    `charge_gadget_review/low_supply_profiles/PROFILE_UPPER.md`.
11. Proved the aligned selector's exhaustive ordinary/high/low classification
    and the promoted source-code interface, with 15,164 literal checks.
    Its deterministic default already matches a known n=12 fixed-lift
    obstruction: source length32 but fixed-lift distance at least14,
    exceeding D13. The same physical permutation has another lift with
    twelve moves. See `promoted_source_review/INTERFACE_AUDIT.md`.
12. Proved zero-inventory constraints for minimum compatible sources,
    including at least three zero-code tokens. The candidate general
    waste-six sorter remains open. Its completed investigation checked
    793 minimum cyclic classes and thirteen larger fixtures, with no
    unresolved caps. See `zero_corridor_review/compatible_packet_bound/STATUS.md`.

13. Proved and independently audited a global protected-core sorter:
    arbitrarily many disjoint charged cores share one cyclic zero packet,
    with exact waste `2 sum r`. Its all-height compatible motif gives a
    waste-six word. The independent suite checks 742 complete words,
    30,568 moves and 4,670 wrapped moves. See
    `full_goal/binary_front/PROTECTED_CORE.md`.
14. Proved the general sparse theorem at minimum background gap eight,
    for every ordinal derangement and any cycle count. Sufficient exact
    quotas are `3|b`, `b>=3m+2k-2`, `a>=3m+k-2`; near-central aligned
    offsets automatically meet them. One explicit forest plan and source
    produce `W<=q+3`, hence a word within `D(n)`, without fallback search.
    The full suite checks 14,152 words and 4,775,702 moves through 438 cells;
    the independently audited quota refinements add 96 boundary words and
    70,278 moves. See `full_goal/binary_front/SPARSE_EIGHT.md`.
15. Proved five general six-cell insertion variants with exact increments
    `n+3-u`, `u=0..4`, unchanged affine waste and an inherited safe anchor.
    Their 9,305 literal words and 137,780 moves pass. The exact induction
    budget includes source excesses and child parity/slack. Raw packet
    reduction is not universal: a zero-folding zigzag family has no rigid
    packet in any lift, and a sixteen-cell raw balanced contraction can
    reach a ten-cell child exceeding `D(10)`. See `general_induction_goal/`.
16. Proved that the frozen I/A/B/C four-bank language is not universal,
    with a checked 124-letter cyclic rejection at 372 physical cells. This
    refutes that library's covering premise, not the diameter bound.
    New reserve and ordered-pair bank kernels repair some missing local
    transfers; complete expanded-bank closure remains open. See
    `dense_bank_goal/OBSTRUCTION.md`.
17. Proved the complete minimum compatible-source theorem with incoming
    code at most five and arbitrary outgoing height: fixed affine waste
    is at most six. The assembled verifier checks 4,708 minimum sources,
    31,662 moves and 9,477 wrapped moves, including every binary cyclic
    class in its domain through period sixteen. See
    `zero_corridor_review/general_compatible_goal/INCOMING_FIVE.md`.
18. Proved an all-height right-normal compatible-source theorem in the
    quotient-star capacity strip `a<=floor((M+4)/2)`, with arbitrary
    lower star heights and counts. Its independent review and 294 literal
    words pass, including maximum codes through 120. Exact maximum-row
    deletion, clipping, ordered charged pairs, uniform finite-bank lifting,
    and two further charged-core orientations are also proved. See
    `zero_corridor_review/general_compatible_goal/STAR_CAPACITY.md`.
19. Proved a constructive conditional closure theorem for the expanded
    I/A/B/C grammar, reducing its missing physical kernels to 144 actual
    receiving columns. Every charged output phase is allowed; no extra
    artificial pair transfers are needed. The geometric verifier checks
    63,517 cyclic words and 1,906 existing concrete interface columns.
    Four families use two existing quads; all 864 concrete macro columns
    pass. The current local symbolic catalogue covers 204 of the former
    216 obligations, and 137 of the refined 144. The retained catalogue's
    full physical replay is still being completed. See
    `full_goal/BANK_GEOMETRY.md`; the remaining kernels and their uniform
    height gates remain obligations.
20. Proved perfect height-three clipping whenever two consecutive support
    gaps are divisible by three, and perfect sorting of arbitrarily many
    disjoint uniform positive blocks of length divisible by three with
    one shared zero packet. The independent suite checks 216 words and
    6,712 moves. See `full_goal/PERFECT_SUPPORT.md`.
21. Proved and independently hand-reviewed the arbitrary-height alternating
    maximum-row theorem when the exact maximum-deletion quotient has
    incoming at most one. Any number and heights of quotient stars share
    one waste-six construction. Its physical word fits D(n); the boundary
    half rotation uses the already proved alternate lift. The literal
    suite checks 522 words and 30,074 moves. See
    `zero_corridor_review/general_compatible_goal/ALTERNATING_MAXIMUM_STARS.md`.

Next proof obligations:

- Normalize arbitrary nonzero cycle residues while preserving an actual
  feasible source and a tail packet in dense and mixed clusters. The
  sparse aligned case is now proved at gap eight for all cycle counts.
- Handle compatible inputs whose ordinary source cannot satisfy the exact
  capacity/initial-packet test.
- The universal affordable aligned selector can use promoted marked winding
  bits; it does not universally supply an ordinary aligned minimum source.
  In particular small defects of a rotation at a nonaligned offset cannot
  be handled merely by changing the reference offset. That source interface
  is explained by the completed audit in `promoted_source_review/`.
- The canonical selector cannot be normalized universally within the budget.
  The proof must jointly choose an affordable source and an actual word.
  For a nonminimum or promoted source of length `E`, use the actual bound
  `W<=3D-E`; the ordinary formula `ab-q` need not apply.
- Cover the full remaining middle-length range, not only special families.
- Replace the frozen bank language by a universal dense
  construction. No closure invariant exists for the old table.
- The strict-source/max-row branch has a reduced adjacent compiler that
  avoids independent-factor length inflation, and a perfect padded-right
  compiler for all 27 local residue profiles. Global header supply and
  a full four-cycle compiler remain open. Successful finite gates are
  not a universal compiler.
- Assemble the global quantifiers and move budget. No finite successful
  subset or capped search discharges these obligations.

Run validation from this directory with `python3 verify_residue_capacity.py`.
The charged suite is `python3 verify_prescribed_source.py`; the independent
low-supply and dense-family verifiers are saved with their proofs.
The constructor currently imports the restored `code_finish` and `nr_check`
modules under `/home/artgor/cayley/theory/diameter/`.
The gap-eight constructor bundles the reviewed forest/phase/finisher
functions with exact origin hashes in `frozen_routing_manifest.json`;
it does not require the live Claude files to run.
