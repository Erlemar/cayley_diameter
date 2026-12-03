# Referee report: BAD_OFFSET_GENERAL.md section 9 (Part II: protected cores, gaps >= 8)

Referee: subagent H, 2026-11-20 (second task; the first report, REFEREE_REPORT.md, covers sections 0-8).

Under review: section 9 (Theorems G8, G2', G'8, the Corollary with A''; Lemmas C', K, S8, P) and agent G's code
(bo_core.py, exhaustive_core.py, batch_core.py, results/exhC*, cb_*, core_*; verify_H5.py, run_H5.sh).  Inputs
re-derived: Codex's PROTECTED_CORE.md / protected_core.py (core rounds and closings, multi-core circulation),
ROUTING.md section 11 (Lemma K, core tables, Lemma C), agent F's REFEREE_REPORT_S11.md (S11-1).

## Verdict

**Theorems G8, G2' and G'8, and the Corollary (with A''), hold as stated.**  The one exception is the last
sentence of 9.0, which overstates exactness (S9-7).

My independent verifier refG8.py is built from the text and imports none of G's code.  It built and replayed
968,192 words in the claimed regimes, with 0 failures.
- Lemma S8 is checked step by step, exhaustively, at:
  - m = 5 (bad, 17,600);
  - m = 6 (bad, 327,540);
  - m = 5 and m = 6 (half-aligned, gaps 9: 14,256 + 257,580);
  - two 1/400 shards of m = 7 (33,579).
- The counting is exactly tight at m = 6, gaps 8: L-need = v' = 4m = 24 occurs, e.g. tau = (3,0,5,2,1,4),
  b = 26, n = 54.  It still passes.
- The exhaustive bases behind every Lemma P claim agree with G's instance counts.

- G8: 3 !| a, 3 !| b, |n - 2b| <= 3, every gap >= 8, any m >= 2, any tau => d4 = g(ab - q) <= D(n), waste r(L).
- G2': exactly one of a, b divisible by 3, |n - 2b| <= 3, every gap >= 9 (>= 8 for m <= 6, >= 7 for m <= 5) =>
  d4 = g(ab - q).  G8 also holds at gaps >= 7 for m <= 5.
- G'8: picture with 3 !| b', m >= 5, every gap >= 8, v' >= 4m, n - m - v' >= 3m + 2 => d4 = g(ab - q).
- Corollary: every offset with |n - 2b| <= 3 and gaps >= 8 has d4 <= D(n).  It is exact at bad offsets, and
  at half-aligned offsets when gaps >= 9 or m <= 6 (S9-7).  At doubly aligned offsets (3 | a and 3 | b) only
  d4 <= D(n) is known, by A''; exactness there is open.

I found **no gap of the T1 kind and nothing that changes a statement.**  Lemma C' is true, but its proof
misses one pass (S9-1).  Its only uncovered case cannot occur, by an identity the text does not state.  The
other findings are precision and housekeeping.

**H5 adoption.**  G cross-checked H5 correctly, but the text still records the old state (S9-4).
- verify_H5.py is a literal implementation of H5's case split on G's own construction.  run_H5.sh finished at
  07:10-07:11, after the last edit of the document (07:07).
- Its counts agree with mine.  G's m = 6 enumeration has 6,360 instances: outside the sub-case 5,388, Case A
  960, Case B 12.  The Case A / Case B counts equal those of my half_caseB1_search.py.  Random: 3,994
  instances; min slack 6; 0 failures.
- Sections 0, 4, 6 and 7 still say "6 <= m <= 12 at gaps 10-11 OPEN" and that the case split is "not used in
  any statement".  That is stale twice over: H5 proves G2 at gaps >= 10, and G2' (gaps >= 9) supersedes it.

## Findings

### S9-1. Lemma C': the long sweep's pass over p_{d-1} is not covered by F4  [proof gap, lemma true]

For v = 1, corridor d's beta sweepers continue through run d-1.  When the pre sweepers pass p_{d-1} (x_{d-1} =
0, Delta_{d-1} != 0), they pass p_{d-1} too.  These sweepers are L's of gap d.  F4 compares p_{d-1} only with
backgrounds of gaps d-2 and d-1.  The proof's sentence "an L over ... a marked token of ... (long sweep, hops)
the adjacent one ... inverted by F4" therefore does not cover this pass.

The label check:
- label(p_{d-1}) = t + b, where t is the marked position sigma(p_{d-1}) shifted into (p_{d-1} - n, p_{d-1}),
  so t lies in [p_d - n, p_{d-2}].  label(L at Q in gap d) = Q + b - n.
- So the pass is inverted iff t > Q - n, which holds iff t != p_d - n, i.e. iff tau(d-1) != d.
- If tau(d-1) = d, the pass would be non-inverted (waste 2 each).

**Why that case never occurs.**
- (a) If tau(e) = e + 1 (mod m), the marked-only code is e_e = 0.  In Lemma K applied to the marked-only lift
  (offset A, no backgrounds), the count mu_e equals A - 1: of the A tokens right of e whose target is <= e,
  exactly one is sigma^{-1}(e).
- (b) Hence lambda_{d-1} = r_{d-1} - e_{d-1} = r_{d-1} (mod 3).  This comes from z_d = z_{d-1} + r_{d-1} -
  h_{d-1}; the term v[tau < k] cancels against lambda_{m-1} = v - z_{m-1} in the wrap case.
- (c) For v = 1, l_end = 0 (mod 3), so x_{d-1} = r_{d-1} (mod 3).
- So x_{d-1} = 0 forces Delta_{d-1} = r_{d-1} = 0, and the pre sweepers never pass p_{d-1}.  Constraint (b)
  then rules out the remaining combination (x > 0 with Delta != 0).

Lemma C' is therefore correct for every admissible choice.  Lemma S8's rule never meets the case anyway: with
>= 2 cycles d-1 and d lie in different cycles, and with one cycle v = 0 for m >= 4.

Checks:
- drive8.py lemmae: e_e = 0 at all 6,644 successor points; lambda_{d-1} = r_{d-1} in all 33,124 v = 1 plans
  with tau(d-1) = d.
- s9_longsweep_probe.py: G's own bo_core with every choice that forces r_{d-1} = beta at such d, m = 3 and 4.
  Every plan is rejected by constraint (b) (12,546 plans).

Fix: one sentence in the proof of Lemma C', with (a)-(c).

### S9-2. The reserved packet triple needs a home; the text does not say where  [precision]

The rule's last resort is "one reserved L triple", which must fit in a corridor with Cmax - Cmin >= 3.  At g = 8
a normal corridor with lo = 4 can have room 0.  The home exists whenever the rule needs it:
- beta = 1, case "every normal lo <= 3": Cmin <= min(3, eta_k + 2) and g + eta_k - eta_{k+1} >= 6 + eta_k
  give room >= 1, hence >= 3 (rooms are multiples of 3).
- beta = 2, cases (ii) and (iii) with all receivers at lo = 2 (the only beta = 2 cases with a reserve): those
  lo = 2 corridors have room >= 2, hence >= 3.
The audit below checks that a home exists in every instance.  Fix: one sentence in 9.4.

### S9-3. 9.4 does not treat L = 0 mod 3 (no core)  [precision]

With no core there is no pre corridor and m normal corridors.  The same packet analysis gives L-need <= 4m:
- beta = 1: a lo = 4 corridor gives a free packet; otherwise L-need <= 3m + 3;
- beta = 2: cases (i)-(iii), with m - 1 receiving corridors in (iii).
The code handles it (rule8 with no core), and so does my audit.

### S9-4. Stale Part I text  [housekeeping]

Sections 0, 4, 6 and 7 still describe G2 as proved at gaps >= 10 only for m <= 5, and 6 <= m <= 12 as open.
They should cite G2' (gaps >= 9), and H5 as the independent proof at gaps >= 10.  G's own verify_H5.py
results (results/H5_*.json) belong in section 6.  The Corollary in section 0 is superseded by section 9's.

### S9-5. Per-corridor table notes  [note]

Brute force over every local parameter (drive8.py table):
- normal corridors fit at g >= 6;
- pre corridors fit at g >= 5 (beta = 1, v = 0), 6 (beta = 2, v = 0) and 4 (v = 1);
- an arbitrary startpk needs g >= 8 (beta = 1) or 7 (beta = 2).

The rule uses only free conversions, for which "as normal" is right.  The stated bounds are all sufficient.

### S9-6. The stated reason for excluding variant 1 at m = 2 is inaccurate  [note; harmless]

9.2 says v = 1 is not used when m = 2 because "the long sweep would meet R's hopped out of gap d itself".
- Those R's start to the right of the sweepers in gap d, so the label comparison makes the pass inverted
  (R at P - n against L at Q < P).  By S9-1 the pass over p_{d-1} never occurs (a 2-cycle has tau(d-1) = d).
- s9_v1m2_probe.py enabled v = 1 at m = 2 for every core point and shift, gaps [8,10]^2 and [12,14]^2, bad
  and half-aligned offsets: 140 words built and replayed with every move's waste asserted.  92 of them put
  such hopped R's into the long sweep.
- Nothing depends on this, since G's m = 2 base never uses v = 1.  The remark should simply say that v = 1 is
  not needed at m = 2.

### S9-7. One sentence of the Corollary overstates  [precision]

9.0 ends: "This matches D's G0 = 8 and makes it exact away from the doubly aligned class."  At gaps 8,
exactness is proved for bad offsets (G8) and for half-aligned offsets only when m <= 6 (G2' needs gaps >= 9
for m >= 7; 9.7 says so).  The sentence should carry the same qualifier as the line before it.

## Hand check (all correct, apart from S9-1 to S9-3)

**9.1 (the core lemma).**
- Codex's hypotheses are: codes (B, C, R) with B, C = 0 and R = r (mod 3), B, C >= R + 3 - r; every other
  code = 0; one zero packet outside the core.  The conclusion is waste 2r.
- I re-derived the round and both closings with the swap rule (u, v) -> (v, u - 1) if u > v, else (v + 1, u).
- core_tables_check.py confirms them at code level for every B, C, R <= 60, B != C included: 4,940 rounds and
  400 + 400 closings.  Each closing leaves (0, 0, 0, B - 3, C - 3, 0); waste 2 for r = 1 and 4 for r = 2.

**9.2 (plan and closure).**
- r_d = rho + v beta, Delta_d = v beta, Delta_k = r_k otherwise.  T_k = 0 if Delta_k = 0, else 2, and this
  equals -beta Delta_k (mod 3).
- sum T = -beta (sum r - rho) = -D + beta (q + rho), and sum (g - lambda) = a - D.  So the hops close iff
  rho = ab - q = L (mod 3).  refG8 asserts this on every plan.

**Corridors.**
- Hops into a corridor with x start L's: the R jumps over (L, L, p), (L, p, L) or (p, L, L).  I traced all
  three cell by cell.
  - The R of gap k-1 is above p_k (F4) and above the start L's of gap k (distance <= 3).
  - Two hops keep the R's in order, and the run is whole afterwards.
- Pre corridor.
  - All end-block L's pass the run: coverage l_end, which is beta (v = 0) or 0 (v = 1) mod 3.
  - They pass p_{d-1} iff x = 0 and Delta_{d-1} != 0.  The span is C or C + 1, a multiple of 3 by T.
  - With x > 0 they stop after the start L's, and constraint (b) makes this consistent.
  - After the pre sweep run d-1 is next to p_d.  With eta_d > 0 (allowed by Lemma C', excluded by the rule)
    the hop-piece L's belong to the end block and sweep too, so the pads are still adjacent.
- Long sweep (v = 1).
  - The span C_d + 1 + pre_span(d-1) is a multiple of 3, and the coverage of run d-1 is l_end + beta = beta.
  - L(gap d) over an R of run d-1, including R's hopped in from gap d-2: distance <= g_{d-1} + g_d + 5 < n
    for m >= 3.
  - L(gap d) over p_{d-1}: see S9-1.
- startpk.
  - Start L's x = 3 - beta, C = 0 (mod 3).
  - The beta sweepers stop after the start L's and form a block of x + beta = 3 zeros.

**Codes after the prefix.**
- L's: 0.
- Run R's: b - beta (minus 3 for each hop).
- p_k with k != d: r_k - Delta_k = 0.
- p_{d-1} with x = 0 and Delta != 0: loses l_end + v beta = beta.
- p_d: r_d - v beta = rho.

**9.3 (core condition).**
- Lemma K's proof uses only degree zero and displacements <= b.  The flux identity #{j > c : w(j) <= c + b}
  = b holds at every offset.
- Pads have code b - cov, with cov = l_end + v beta (exact: the pads are never hopped and are passed only by
  the pre sweep and, for v = 1, by the long sweep).
- code(p_d) = c_d - v beta <= b - 1 - l_d - v beta <= b - 1 - cov, since the end block is in gap d-1, inside
  p_d's arc.
- pads = 0 and b - 1 - cov = 2 (mod 3), and code(p_d) = rho.  So code(p_d) <= pads + rho - 3, which is
  Codex's condition.  Also pads >= 3.

**9.4 (Lemma S8).**
- Rule.
  - v: with >= 2 cycles and |C(d)| >= 3, v = 0.  A 2-cycle core has candidate partner residues s0 and
    s0 - beta, and one of them is in {0, beta}.  With one cycle and m >= 4, v = 0 and the pattern avoids d - 1.
  - The free phase is on whichever of C(d-1), C(d) does not contain 0.  It moves lambda_{d-1} by +-1, so
    x_{d-1} = 0 is reachable.
  - eta_d = 0 removes the hop piece, so l_end = beta or 0.
- Bounds.
  - R-need <= 3(m - 2) + 6 + 2 = 3m + 2.
  - L-need <= 4m, by the case analysis below, re-derived:
    - beta = 1: a lo = 4 normal corridor leaves 3 code-0 L's after its sweeper (free); otherwise
      <= 3(m - 1) + 3 + 3.
    - beta = 2, (i): startpk at lambda in {0, 1} is free (up(3, lambda) = up(2, lambda)).
    - beta = 2, (ii): two Delta = 0 corridors with lo = 2 save 4.
    - beta = 2, (iii): at least m - 3 normal predecessors receive 2 sweepers each, giving a free block or
      saving 2 each.
  - Plus S9-2 and S9-3.
- Supplies.
  - Bad offsets, larger picture: v' >= (n - m)/2 >= 4m and R-supply >= (7m - 1)/2 >= 3m + 2 for m >= 5.
  - Half-aligned at gaps >= 9: both supplies >= ceil((10m - 3)/2) - (m - 1) = 4m.

**9.5 (Lemma P).**
- Residues, the plan, the kinds, x and the core point are invariant.
- An L triple goes to an end block: for the pre corridor this is coverage + 3, and l_d grows too, so Lemma K
  still gives the core condition.  An R triple goes to a run.
- Blocks only grow.  The inversion of every pass depends only on tau, the corridor structure and spans that
  stay < n.  So a certified base stays certified.
- Tested with the explicit pumped arrangement (below).

**9.6.**  Every result file G cites exists, with the stated counts and 0 failures.
- results/exhC*: every row of the exhaustive table.
- results/cb_*, core_*: the random table; the only failures are at gaps 5, 344/400, below the theorems.

## Independent verifier (refG8.py, drive8.py, drive8b.py)

Built from section 9's text.  It never imports bo_core, bo_general or protected_core.  It reuses my refG.py
helpers (setup with h read off actual codes, mirror, q, lift, Runner, finisher) and the nr_check /
code_finish primitives.

- **Plan.**  Core point and variant, residues, the cycle walk, lambda, Delta, T, eta (closure asserted), the
  kinds, x of the pre corridor and constraint (b), and optional startpk.
- **Intervals.**  Taken from the 9.4 table: lo, Cmin, and Cmax = g + eta_in - eta_out - lo.
- **Packet rule.**  The predicted blocks follow the text: a normal corridor gives counts - beta plus incoming
  sweepers; startpk gives x + beta; a pre corridor with x > 0 gives a block.  The order is free block, then
  free startpk, then a reserved triple.
- **Fill.**  Greedy (rule) or uniformly random (stress).
- **Word.**
  - Hops with the x pattern.  The window types are asserted (R; L, L, p / L, p, L / p, L, L).
  - Corridor normal form, read by token types.
  - Pre sweep of the whole end block, then normal and startpk sweeps, then the long sweep.  Each swept token
    must belong to the corridor's run or point; for the long sweep, also to run d-1 and p_{d-1}.
  - The waste of every move is asserted, and my incremental code vector (jump_code) is checked against
    right_code after the prefix.
  - Core condition, other codes = 0, a zero packet.
  - My own circulation: packet sweep with perfect right jumps, rounds as 3 perfect left jumps, closing waste
    2 rho.  Then my finisher.
- **Final checks.**  On the original picture: lift of p, range <= n, ell = ab - q, check_path,
  3|word| = L + W, W = r(L), |word| = g(L) <= D(n).
- **Audit (audit8).**  Lemma S8's rule in the proof's picture, no fallback.  It asserts:
  eta_d = 0; every corridor fits; R-need <= 3m + 2; L-need <= 4m; both supplies; the reserved triple has a
  home; the case of the 9.4 analysis (b1:lo4 needs no reserve; b1:le3 has L-need <= 3m + 3; b2:i needs no
  reserve; b2:ii has lo = 2 on every Delta = 0 corridor; b2:iii has >= m - 3 receiving corridors).  Then it
  builds and replays the word.

My rule reproduces G's rule8 choices statistically: variant 1 is used in 1,428 and startpk in 3,531 of the
17,600 bad m = 5 instances, exactly G's counts.  So the audit tests the same rule from an independent
implementation.

## Coverage (every "ok" = a word built by refG8 and replayed with all final checks; 0 failures unless stated)

| check | regime | instances | result |
|---|---|---|---|
| Lemma S8 audit, exhaustive | bad, gaps {8,9,10}^5, every bad b | 17,600 | 0 violations; cases b1:le3 4,414, b1:lo4 4,538, b2:i 7,562, b2:ii 184, b2:iii 902; max L-need 4m - 1; min L-slack 3 |
| Lemma S8 audit, exhaustive | bad, gaps {8,9,10}^6 | 108,650 + 108,650 + 110,240 = 327,540 | 0 violations; cases b1:lo4 100,510, b1:le3 77,476, b2:i 147,318, b2:ii 1,636, b2:iii 600; max L-need = 4m exactly; min L-slack 0, so L-need = v' = 4m occurs and passes: the counting is tight |
| Lemma S8 audit, exhaustive (G2') | half, gaps {9,10,11}^5 | 14,256 | 0 violations; b1:le3 4,076, b1:lo4 3,052, b2:i 6,804, b2:ii 324; max L-need 4m - 2; min L-slack 6 |
| Lemma S8 audit, exhaustive (G2'; beyond G's m = 5) | half, gaps {9,10,11}^6 | 64,416 + 64,380 + 64,416 + 64,368 = 257,580 | 0 violations; b1:le3 46,842, b1:lo4 81,948, b2:i 120,042, b2:ii 6,318, b2:iii 2,430; max L-need = 4m exactly; min L-slack 6 |
| G8 base, exhaustive scan | bad, {8,9,10}^m, m = 2, 3, 4 | 14 + 96 + 1,188 | all ok (G's counts) |
| G2' base, exhaustive scan | half, {9,10,11}^m, m = 2, 3, 4 | 12 + 72 + 972 | all ok |
| G2' at gaps >= 8, m <= 6, exhaustive scan | half, {8,9,10}^m, m = 2..6 | 12 + 72 + 972 + 14,256 + (128,832 + 128,748) = 272,892 | all ok (G's count) |
| gaps >= 7 for m <= 5 (G8 and G2'), exhaustive scan | bad / half, {7,8,9}^m, m = 2..5 | 16 + 84 + 1,260 + 17,336 / 12 + 72 + 972 + 14,256 | all ok (G's counts) |
| identities for S9-1 (drive8.py lemmae) | random tau, m 2..12 | 6,644 successor points; 33,124 v = 1 plans with tau(d-1) = d | e_e = 0 and lambda_{d-1} = r_{d-1} in every case |
| S9-1 probe with G's own code (s9_longsweep_probe.py) | m = 3, 4, every choice forcing r_{d-1} = beta | 12,546 plans | all rejected by constraint (b) |
| core tables (core_tables_check.py) | B, C, R <= 60 | 5,740 | exact |
| per-corridor table (drive8.py table) | all local parameters, g = 4..12 | all | see S9-5 |
| zero-slack instances of the counting (s9_tight.py) | bad, m = 6, every gap 8 (n = 54), every tau | 530 | 3 with L-need = v' = 4m = 24, e.g. tau = (3,0,5,2,1,4), b = 26; all pass |
| Lemma C' stress, random admissible choices (core point, variant, pattern, phases, shift, packet, fill) | bad exactly 8, m 2..20 / half near 8, m 2..18 | 500 / 300 | all ok |
| Lemma C' adversarial shapes (drive8b.py adv) | m 3..9, gaps 8/9 with one huge gap; d = 0 (pre = wrap corridor), v = 1, startpk on corridor d, random shifts | 300 instances, 4,633 runs | 3,651 words replayed; 982 runs infeasible by the constraints; 0 missing packets; d = 0: 1,678; v = 1: 1,740; startpk on d: 1,037; eta_d != 0 (hop piece in the pre end block): 2,384; long-sweep passes over p_{d-1}: 196 (all with tau(d-1) != d, all inverted) |
| Theorem G'8 at arbitrary offsets, both supply extremes (drive8b.py genG8) | m 5..14 (n <= 178); m 15..32 (n <= 468) | 802 + 200 | 0 violations; min L-slack 0 at the least admissible offset (passes) |
| Lemma P, explicit pumped arrangement (same picture and choices, + LLL / RRR) | G0 = 8, 9, 7; bad and half; random admissible bases | 400 + 300 + 200 | all ok; 0 pumped infeasible; pre corridor pumped 67 / 47 / 27 times |
| Lemma S8 audit, random, gaps exactly 8 | bad, m 5..46 (n <= 414; exactly 8 forces n = 9m = 0 mod 3) | 500 | 0 violations; every L mod 3 class; b1:le3 101, b1:lo4 195, b2:i 199, b2:ii 1, b2:iii 4 |
| Lemma S8 audit, random, gaps near 8 (each 8 with prob. 1/2, else 8..11) | bad, m 5..30, every n mod 3 (case II included) | 300 | 0 violations |
| Lemma S8 audit, random, gaps exactly 9 (G2') | half, m 5..37 (n <= 370) | 400 | 0 violations; min L-slack 6 |
| Lemma S8 audit, random, gaps near 9 (G2') | half, m 5..28 (n <= 313) | 300 | 0 violations; all five cases |
| Lemma S8 audit, sample of the exhaustive m = 7 box | bad, gaps {8,9,10}^7, shards 0 and 1 of 400 | 16,787 + 16,792 = 33,579 | 0 violations; all five cases; max L-need 4m - 1; min L-slack 3 |

## Summary: proved, measured, failed

- **Proved (refereed here).**
  - G8: bad offsets, |n - 2b| <= 3, gaps >= 8, any m, any tau => exact, waste r(L).  m >= 5 by Lemmas S8 and
    C'; m <= 4 by the exhaustive base and Lemma P.
  - G2': half-aligned offsets, gaps >= 9 (>= 8 for m <= 6, >= 7 for m <= 5) => exact.
  - G8 at gaps >= 7 for m <= 5.
  - G'8: the general form.
  - Corollary with A'': d4 <= D(n) at every offset with |n - 2b| <= 3 and gaps >= 8.  It is exact at bad
    offsets, and at half-aligned offsets when gaps >= 9 or m <= 6 (S9-7).
  - All of these hold with the precision fixes S9-1 to S9-3.
- **Only measured.**  Gaps exactly 7 for m >= 6, gaps 6 and 5 (G's batches), and half-aligned offsets at gaps 8
  for m >= 7.  The last case still has d4 <= D(n) by A''.
- **Failed.**  Nothing in a claimed regime.

## Files (this directory)

- refG8.py: the independent constructor for section 9, with the circulation implemented from the tables.
- drive8.py: table / lemmae / exh (audit, scan) / batch (audit, random) / pump.
- drive8b.py: genG8 (G'8 at arbitrary offsets), adv (forced shapes).
- s9_longsweep_probe.py (S9-1, with G's code), s9_v1m2_probe.py (S9-6), s9_tight.py (zero-slack instances),
  core_tables_check.py.
- s9run1.sh to s9run4.sh: the runs.  wait_files.py is a poll helper.  out/s9_*: outputs.
- NOTES.md: running log (task 2 section).
