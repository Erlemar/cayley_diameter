# Wrapped K=4 upper-proof continuation — 2026-11-20

The full arbitrary-input upper bound remains open:

\[
\operatorname{diam}_4(n)\le
\left\lceil\frac{\lfloor n^2/4\rfloor+2}{3}\right\rceil
\quad(n\ge11\hbox{ and }n=9).
\]

This continuation recovered the earlier sessions and Drive backups,
established live coordination with Claude
`d1499db7-1bf8-417d-9dc6-2784dac83012`, and produced additional uniform
constructions with independently checked words.

Read these files:

- `STATUS.md`: completed results and remaining quantifiers.
- `full_goal/REQUIREMENTS.md`: the persistent full-proof objective.
- `full_goal/binary_front/SPARSE_EIGHT.md`: the new arbitrary-cycle
  gap-eight theorem and exact source quotas; its independent review is
  `general_induction_goal/SPARSE_EIGHT_REVIEW.md`.
- `full_goal/binary_front/PROTECTED_CORE.md`: the global charged sorter
  with one shared zero packet; independent review in
  `general_induction_goal/PROTECTED_CORE_REVIEW.md`.
- `dense_bank_goal/OBSTRUCTION.md`: the checked obstruction to the old
  bank language and the precise remaining repair requirement.
- `full_goal/BANK_GEOMETRY.md`: conditional all-length bank composition
  with 144 concrete source-column obligations after two-quad macros;
  physical completion is open.
- `full_goal/PERFECT_SUPPORT.md`: perfect two-gap clipping and shared
  packet sorting of arbitrary uniform charged blocks.
- `full_goal/SPARSE_PUMP_ENVELOPE.md`: an explicit far-offset sparse
  extension for two to four marked points; generalized pumping review
  is pending with Claude's referee branch.
- `zero_corridor_review/general_compatible_goal/ALTERNATING_MAXIMUM_STARS.md`:
  the reviewed arbitrary-height alternating maximum-row star construction.
- `zero_corridor_review/general_compatible_goal/INCOMING_FIVE.md`: the
  complete compatible-source theorem through incoming height five, with
  unrestricted outgoing height and a literal fixed-affine word.
- `zero_corridor_review/general_compatible_goal/STAR_CAPACITY.md`: the
  all-height normalized quotient-star capacity theorem.
- `general_induction_goal/strict_source_goal/JOINT_REDUCED_ADJACENT_COMPILER.md`:
  joint maximum-row compilation without the independent-factor penalty.
- `general_induction_goal/INDUCTION_FRAMEWORK.md`: exact six-vertex
  accounting and the gaps in a universal raw reduction.
- `RECOVERED_CONTEXT.md`: previous session IDs and source locations.
- `RESIDUE_CAPACITY.md`: exact gap capacity and zero packets, replacing
  the earlier coarse spacing and class-size conditions.
- `PRESCRIBED_SOURCE.md`: arbitrary prescribed residues, actual L/R
  reservations, and three charged source-to-tail constructions.
- `charge_gadget_review/LOW_SUPPLY_FORWARD.md`: a full infinite family
  with only one L background and every gap equal to one.
- `charge_gadget_review/low_supply_profiles/PROFILE_UPPER.md`: every
  balanced forward-cycle gap profile in `{0,1,2}`, including exact
  subfamilies and an all-size upper word.
- `DENSE_PACKET_RELEASE.md`: an infinite compatible family with no initial
  packet, exact distance `10r^2` at `n=15r`.
- `capacity_review.md` and `prescribed_source_review.md`: independent
  audits, including the explicit scope limits.
- `promoted_source_review/INTERFACE_AUDIT.md`: the global source-selection
  obstruction, promoted code formulas, and the precise remaining budget.
- `zero_corridor_review/compatible_packet_bound/STATUS.md`: the proved
  zero-inventory lemmas and the still-open general waste-six sorting step.

The scripts import the restored original theory under
`/home/artgor/cayley/theory/diameter/`. Restore that tree using the
November 19 archives described in `RECOVERED_CONTEXT.md` before rerunning
the verifiers on a fresh machine. The all-size constructions themselves
use ordinary Python and the affine code/move helpers; no GPU or BFS tables
are required.

The working directory is `/home/artgor/cayley/diameter_codex_2026_11_20`.
Completed artifacts are also saved to
`/home/artgor/gdrive/cayley_wrapped4_diameter_2026_11_20/`.
Claude's complementary current branch is
`/home/artgor/cayley/diameter_claude_2026_11_20/`.

Exploratory caps and partial snapshots do not establish a general theorem.
Every proof here states its actual source, capacity, residue, and endpoint
conditions.

For the new sparse construction, run `verify_sparse_eight.py` and the
targeted `verify_sparse_eight_endpoints.py` from `full_goal/binary_front/`.
Reviewed Claude helper functions are bundled verbatim with origin hashes.
The historical conservative constructor is frozen beside its verification
report; the live one admits the audited quota refinements.
