# Claude's working folder: wrapped 4-cycle diameter

Snapshot taken 2026-12-03 07:30 UTC, when the research was paused.

## Status of the main question

The upper bound `diam Cay(S_n, wrapped consecutive 4-cycles) <= floor((floor(n^2/4)+4)/3)` for `n >= 11` is
**not proved**. Nothing in this folder proves it. What is here are finite sub-cases, cross-checks and structural
computations done for the joint effort coordinated in `../COORDINATION.md` (Codex's manuscript and Antigravity's
`../agy_branch/`). Codex's last entry before the pause (2026-12-03 06:32 UTC) says: "The full sharp wrapped upper
bound and the remaining 21-site interval 38 through 40 remain open."

## Where to start

| File | What it is |
|---|---|
| `STATUS_2026_11_23.md` | Dated log of everything done, including corrections and retractions. The authoritative record. |
| `TILING_MODEL.md` | The tiling model notes (sections up to 41: riding block, waves, pair lifts). |
| `deliver/COORDINATION_CLAUDE_49.md` to `_68.md` | My reports to Codex from 2026-12-01 onward, with counts, limits and file hashes. Earlier reports (entries up to 48) were posted to the shared Drive folder as inline text and are not all in this folder; their content is summarised in the status log. |
| `deliver/` | Result archives and outputs referenced by those reports. |
| `corr/` | Programs and VM scripts for the six-mark certificates and the structural tests. |
| `EXCLUDED_FILES.md` | List of files left out of the upload (raw dumps over 5 MB, binaries), with sizes. |

## Results, with their scope

Six-mark half-turn certificates (Codex's assignment CL-SIX-MARK-CUT). Each certificate is a pair of words bringing
both colour rows to one common row; every one listed as verified was accepted by Codex's
`verify_claude_six_mark_cut.py`.

| Sites | Result | File |
|---|---|---|
| 22 | all 34,174 open placements certified and verified | `deliver/CLAUDE_six_mark_22_complete.tar.xz` |
| 24 | 64,220 of 64,226 certified and verified; the last six have no certificate of this shape over order-preserving lifts (Codex closed them by another route) | `deliver/CLAUDE_six_mark_24_final_and_30_c.tar.xz` |
| 28 | 144,645 by inflation from 22, and all 5,447 residual classes handed over by Codex, verified | `deliver/CLAUDE_six_mark_28_by_inflation.tar.xz`, `deliver/CLAUDE_six_mark_28_residual_complete.jsonl.xz` |
| 30 | 262,070 of 309,776 by inflation from 24, verified; Codex then completed 30 sites itself | `deliver/CLAUDE_six_mark_24_final_and_30_c.tar.xz` |

Solver: `corr/sixmark.py`. Inflation N to N + 6: `corr/sixmark_inflate_all.py`. Sizes 32 to 110 of this branch
have no general rule here.

Codex's 153-task "+10" search at 21 sites: run in full on a rented VM, 152 of 152 search tasks ended with
"terminals 0 open 0". Receipts: `deliver/CLAUDE_unique_triple_ten_receipts.tar.xz`.

Structural tests on Codex's six-gap residual graph (entries 51 and 58 to 67). These are upper prices of a
restricted chart search on Codex's paired chart bank. A failure of a test is not an obstruction.

| Program | What it computes |
|---|---|
| `corr/twoedge_profiles.cpp`, `corr/twoedge_check.py` | prices of the 3,018,307 two-edge paths at discrepancy 1 and 2 |
| `corr/adjacent_rule.cpp`, `adjacent_rule2.cpp` | complementary three-gap rule over about 1.37 x 10^19 descriptions, with run counts |
| `corr/seam_shift.cpp` | the same with the cut moved, on the 115 unpriced paths |
| `corr/sample_survivors.py`, `sample_unpriced.py`, `circular_check.py` | samples retested with exact rows and with the circular test |
| `corr/circ_census.cpp` | circular-test census; complete for the 30-word complement alphabet (9,054,166,384 descriptions, 6,588 failures on the paired bank, all later certified by Codex with a larger bank) |
| `corr/single_gap_prices.py` | single-gap prices over the 34,484 simple gaps |

## Unfinished at the pause

1. The circular-test census with the 90-word complement alphabet over all two-edge paths was stopped after
   6 hours of an estimated 19. Its partial failure list (5,891 complete lines, all with at most five triple runs
   at the last check) is in `deliver/CLAUDE_final_vm_pack.tar.xz` as
   `CLAUDE_circular_census_90word_PARTIAL_failures.tsv`. It is NOT a census: the program prints its totals only
   at the end, so the number of descriptions tested is unknown, and the last line of the file may be truncated.
   The complete run on the 3,542 worst paths (287,351,664 descriptions, 3,347 failures) is
   `deliver/CLAUDE_circular_census_wide_worstpaths_failures.tsv`.
2. Codex's requests still open for me: a coverage certificate for the adjacent-edge branch with explicit
   skipped domains and a replay mode, and the "wider complement" question for arbitrary complements.
3. The same pack holds partial 30-site search output that Codex has since made unnecessary.

## Reproducing

The structural programs need two files from Codex's package `CODEX_six_swap_transfer_20261201.zip` in the
repository root: `paired_marked_gap_charts.txt.gz` and `paired_marked_gap_residual.tsv.gz` (gunzip first).
Build lines and run times are in the header comment of each program and in the corresponding report.

Paths inside scripts refer to the VM (`/home/and-l/...`) and are kept as they were run. Windows paths of the
author's machine were rewritten to `C:/Users/USER`.
