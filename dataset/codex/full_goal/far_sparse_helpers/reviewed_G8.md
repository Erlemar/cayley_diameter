# Bad offsets, general sparse sigma: exact distance with no routing (agent G, 2026-11-20)

Changelog: 2026-11-20 ~09:00 -- Part II refereed by H (agents/H_referee_G/REFEREE_REPORT_S9.md: G8, G2', G'8 and
the Corollary hold; 968,192 words, independent verifier, 0 failures).  Applied its fixes, documentation only:
S9-1 the long sweep's pass over p_{d-1} closed in the proof of Lemma C' (9.2); S9-2 home of the reserved packet
triple (9.4); S9-3 L = 0 mod 3, no core (9.4); S9-4 stale Part I text (sections 0, 4, 6, 7); S9-5 notes to the
per-corridor table (9.4); S9-6 reason for not using variant 1 at m = 2 (9.2); S9-7 last sentence of 9.0
qualified.  No statement changed.

Changelog: 2026-11-20 ~08:00 -- Theorem G2 strengthened to every gap >= 10 for EVERY m (section 4): referee H's
H5 argument (REFEREE_REPORT.md), re-checked independently by hand and by verify_H5.py / check_m2_bases.py /
exhaustive.py / check_n22.py (counts identical to H's), and adopted with credit to H.  The Corollary is now exact at gaps >= 10 for every
offset except the doubly aligned one.

Changelog: 2026-11-20 ~07:20 -- PART II added (section 9): protected cores (Codex PROTECTED_CORE.md, ROUTING.md
section 11) replace the defect gadgets.  New: Theorem G8 (bad offsets, all gaps >= 8, exact), Theorem G2' (half-
aligned, all gaps >= 9, exact; >= 8 for m <= 6; >= 7 for m <= 5, also for G8), general form G'8, and the Corollary
at gaps >= 8 (with D's A'').  Part II is NOT yet refereed; sections 0-8 (gaps >= 10 / 12) are unchanged and
refereed by H.

Changelog: 2026-11-20 ~06:10 -- applied referee H's text fixes (agents/H_referee_G/REFEREE_REPORT.md): H1 n = 138
remark corrected (section 5); H2 all hops precede steps 2-4 (2.4, Lemma C); H3 span bound for the R/L comparisons
(F4); H4 Lemma P read inside the picture used; H5 G2 at gaps >= 10 for m <= 5 (sections 0, 4, 6, 7); H6 normal
corridors fit at g >= 6 (table, section 7); H7 Jerrum's criterion marked as cited (F1).  Statements of G, G1, G2
and the Corollary unchanged.

Status: **proved and refereed** (agent H: Theorems G, G1, G2 and the Corollary hold as stated; 520,443 words built
by an independent verifier from the text and replayed, 0 failures).  Theorem G1 for bad offsets with all gaps >= 10;
Theorem G2 for half-aligned offsets with all gaps >= 10 for every m (strengthened from >= 12 by referee H's H5
argument, re-checked here; the refined count of section 4 is H's and is checked by G, not by a third referee);
Theorem G for any offset with a transport picture under explicit supply inequalities.  Finite exhaustive
computations for the small cases m <= 5 (G1: 19,676 instances; G2 at gaps >= 10: 15,312 instances plus the m = 2
bases), every word replayed literally (check_path) on the original instance's lift.  Part II (section 9: Theorems
G8, G2', G'8 and the Corollary at gaps >= 8 with A'') is refereed too (agent H, REFEREE_REPORT_S9.md; 968,192
words, 0 failures) and supersedes G1, G2 and the Corollary of section 0.  Nothing here is a proof of the full
diameter conjecture: the hypotheses are sparse sigma (all gaps >= 10; >= 8 / >= 9 in Part II) and
|n - 2b| <= 3 (G1, G2).

## 0. Results

Notation as in CHARGES.md / ROUTING.md: p = rho_b sigma, a = n - b, sigma has m >= 2 marked (non-fixed) cells
p_0 = 0 < p_1 < ... < p_{m-1}, gap k = the g_k cells strictly between p_k and p_{k+1} (indices mod m), tau the
ordinal derangement (sigma(p_k) = p_tau(k)), A = #{k : tau(k) > k}, D = m - A, q = q(tau) the ordinal deficit
(ORDER_DEFICIT.md), L = ab - q, D(n) = ceil((floor(n^2/4) + 2)/3), g(.) the parity lower bound, r(L) = 3 g(L) - L.

**Theorem G (general form, any offset with a transport picture).**  Suppose that in one of the two pictures
(direct: offset b'= b, tau' = tau; mirror: offset b' = a, tau' = the reflected tau, A' = D) we have 3 !| b', and
put v' = b' - A' (L-supply) and n - m - v' (R-supply).  If m >= 3, every gap is >= 10, and

    v' >= 4m + 6,        n - m - v' >= 3m + 2,

then d4(rho_b sigma) = g(ab - q) <= D(n), with an explicit word of waste r(L) (sections 2-3).

**Theorem G1 (bad offsets).**  Let 3 !| b, 3 !| a, |n - 2b| <= 3, and let every gap satisfy g_k >= 10 (any m >= 2,
any cycle structure of tau, nonlocal cycles allowed).  Then

    d4(rho_b sigma) = g(ab - q) <= D(n),

with an explicit word of waste exactly r(L) on the ordinary minimum lift.

**Theorem G2 (half-aligned offsets).**  Let exactly one of a, b be divisible by 3, |n - 2b| <= 3, and every gap
g_k >= 10 (any m >= 2).  Then d4(rho_b sigma) = g(ab - q) <= D(n), explicit word.  (Originally stated with gaps
>= 12; the strengthening to gaps >= 10 for every m is referee H's argument (REFEREE_REPORT.md, H5), re-checked
here and adopted in section 4.  The one configuration without a word of this construction, n = 22, tau = (1 0),
gaps (10, 10), is exact by Theorem A'.  Superseded by Theorem G2' of section 9: gaps >= 9 for every m; H5
remains an independent proof at gaps >= 10.  Likewise G1 is superseded by Theorem G8, gaps >= 8.)

**Corollary (with ROUTING.md Theorem A', refereed by agent F).**  For every n and every offset b with |n - 2b| <= 3
and every sigma whose gaps are all >= 10: d4(rho_b sigma) <= D(n), with an explicit word.  (3 | b: Theorem A';
3 | a: Theorem A' in the mirror picture; neither: Theorem G1.)  Moreover d4 = g(ab - q) exactly unless
3 | a and 3 | b (n = 0 and b = 0 mod 3), for every sigma with gaps >= 10 (G1, G2).  (Superseded by the Corollary
of section 9.0: gaps >= 8, with A''.)

What is new compared with the aligned case.  At an aligned offset the R backgrounds have code b = 0 (mod 3) and
carry nothing; residues of different cycles must be cancelled against each other by 2-blocks along a forest
(ROUTING.md + ROUTING_LEMMA.md), and exactness can fail for 2-block-only plans.  At a bad offset every R background has
code b != 0 and MUST be passed beta = b mod 3 times (mod 3); the sweep that does this can be extended through the
marked point at the left end of each corridor, which then receives exactly beta passes.  So every marked point
independently gets residue 0 or beta for free, any cycle sum is realized inside its own cycle (at most two points
per cycle carry beta), and no routing between cycles is needed at all.  The only global constraint is the total
L mod 3, which costs L mod 3 waste-2 defects, i.e. exactly the unavoidable waste r(L).  Case II (n = 1 mod 3) is
no harder than case I' in the sparse regime (the difficulty agent A met for adjacent swaps comes from gap 0
between the two tokens of a swap, see section 7).

## 1. Facts used (all-size, from the cited files)

F1 (lift and length; ORDER_DEFICIT.md, CODE_FINISH.md).  The ordinary lift: marked token at p_k gets label
p_tau(k) + b - n[tau(k) > k]; a background at cell c gets c + b (R) or c + b - n (L), exactly v = b - A of them L
(needs 0 <= v <= n - m).  Its displacements lie in [b - n, b] (range <= n), so it is a minimum lift by Jerrum's
criterion -- cited, not re-proved here, as in ORDER_DEFICIT.md and by referees C, F and H (H's MILP spot check was
abandoned for time) -- and ell(w) = ab - q for EVERY placement of the v L backgrounds.  q >= 0.

F2 (codes).  Right code c_t = number of tokens to the right of t (periodic infinite window) with a smaller label.
R background: b.  L background: 0.  Marked: c(p_k) = h_k + Z_tau(k) - Z_k, with Z_k = number of L backgrounds in
gaps 0..k-1 and h_k = e_k + v[tau(k) < k] (e_k = marked/marked contribution, a function of tau only).
Proof sketch (no use of 3 | b): put t(Q) = label(Q) - b for a marked token at Q; then Q - n < t(Q) < Q and t(Q) is
a marked position.  (i) For an L at P every token to its right has a larger label.  (ii) For an R at P the smaller
tokens to its right are the v L backgrounds of (P, P + n) and the marked tokens Q > P with t(Q) < P; the number of
marked tokens crossing a cut is the same N for every cut (it is constant inside a gap, and at a marked point one
token stops crossing and one starts), and summing over the n cuts of a period gives nN = sum (Q - t(Q)) = nA, so
c = v + A = b.  (iii) The background part of a marked code is the number of L's between the token and its target
(CODE_FINISH): Z_tau(k) - Z_k if tau(k) > k, v + Z_tau(k) - Z_k if tau(k) < k.

F3 (pass calculus; CHARGES section 2, CODE_FINISH).  A move is three adjacent transpositions of the jumper.  When
x (left) and y (right) swap: if label(x) > label(y) then c_x drops by 1 (an inversion is removed), otherwise c_y
rises by 1.  No other code changes.  Waste of a move = 3 + (change of ell) = 2 * (number of non-inverted passes).

F4 (comparisons).  R background at P vs L background at Q: R is larger iff Q - P < n.  Two R's (two L's): the one
further left is smaller.  Marked token at p_k vs a background originally in gap k-1 or gap k: R above, L below.
(Proof: t(p_k) is a marked position in (p_k - n, p_k), so p_{k+1} - n <= t(p_k) <= p_{k-1}; an R in
(p_{k-1}, p_{k+1}) has label > p_{k-1} + b >= label(p_k), an L there has label < p_{k+1} + b - n <= label(p_k).
This is ROUTING.md Lemma M restricted to the two adjacent gaps.)
Span (referee H, H3): the R/L comparisons of section 2.4 are always between tokens of one corridor.  After the hops
corridor k consists of tokens originally in (p_k - 5, p_{k+1}) -- the hopped R's come from the last eta_k + 2 <= 4
cells of gap k-1 -- so every compared pair has Q - P <= g_k + 4 < n, because n >= g_{k-1} + g_k + 2 >= g_k + 12.
(ROUTING.md Lemma B states its analogue; referee F's F2.)

F5 (zero-packet finisher; CODE_FINISH.md).  If every right code is = 0 (mod 3) and three consecutive codes vanish,
perfect right jumps sort the lift.

F6 (teleportation; CHARGES Lemma 2).  For any vector r with sum_{i in C} r_i = sum_{i in C} h_i (mod 3) on every
cycle C of tau, there is z in Z_3^m, z_0 = 0, with r_i = h_i + z_tau(i) - z_i; z is unique up to one free phase
per cycle not containing point 0.

F7 (budget).  B := 3D(n) - L = (3D - X) + (X - ab) + q >= 2 (3D >= X + 2, X = floor(n^2/4) >= ab, q >= 0), and
B = -L = r(L) (mod 3).  Since r(L) in {0, 2, 4}: r(L) <= B always, i.e. g(L) <= D(n) for every such p.
Lower bound: every lift of p has ell = parity(p) (mod 2) and g is monotone on each parity class, so
d4(p) >= g(min ell) = g(ab - q) (F1; agent F's remark F10).

## 2. The construction (Lemma C)

Work in one picture whose offset b satisfies 3 !| b (the mirror c -> -c gives the picture with offset a, with
tau'(j) = -tau(-j) mod m, A' = D -- descents of tau become ascents except at the two points 0 and tau^-1(0), whose
types are kept, and these are one ascent and one descent -- and v' = a - D; the mirror swaps R and L backgrounds,
preserves ell, and words are mapped back by (i, d) -> (-i - 3, -d)).  beta := b mod 3 in {1, 2}.

**2.1 Residues.**  For every cycle C put sigma_C = sum_{i in C} h_i and N_C = beta * sigma_C (mod 3) in {0,1,2};
choose N_C points of C (|C| >= 2 >= N_C) and set r = beta there, 0 elsewhere.  Then sum_C r = N_C beta =
beta^2 sigma_C = sigma_C (beta^2 = 1).  By F6 choose z, and put lambda_k = z_{k+1} - z_k (k < m - 1),
lambda_{m-1} = v - z_{m-1}.  If gap k holds l_k = lambda_k (mod 3) L backgrounds, then Z_k = z_k and by F2
c(p_k) = r_k (mod 3).

**2.2 Targets, defects, hops.**  Let Delta be a set of |Delta| = L mod 3 corridors (corridor k = gap k).  Target
run lengths T_k (mod 3) and kinds:
- normal corridor: T_k = 2 beta r_k  (beta = 1: T = 2r in {0, 2}; beta = 2: T = r in {0, 2});
- beta = 1, k in Delta: type I if r_k = 0 (T_k = 1), type II if r_k = 1 (T_k = 0);
- beta = 2, k in Delta: type P, T_k = r_k + 2.
In all cases T_k = -beta r_k + beta [k in Delta] (mod 3).  Hops: eta_0 = s (a free shift), eta_{k+1} = eta_k + g_k -
lambda_k - T_k (mod 3), eta_k in {0, 1, 2}.

*Closure lemma.*  eta_m = eta_0.  Proof: sum_k T_k = -beta sum_C sigma_C + beta |Delta| = -beta (bD - q) +
beta |Delta| = -D + beta q + beta |Delta| (beta = b, beta^2 = 1), using sum_C sigma_C = sum h = bD - q
(CYCLE_INTERACTION_DEFICIT: sum_{i in C} c_i = b D_C - rho_C).  And sum_k (g_k - lambda_k) = n - m - v = a - D.  These
agree iff beta (q + |Delta|) = a, i.e. |Delta| = beta a - q = ab - q = L (mod 3).  QED

**2.3 Arrangement.**  Choose run lengths C_k = T_k (mod 3) (for I/II, C_k = r is the run INCLUDING the carrier)
and put l_k = g_k + eta_k - eta_{k+1} - C_k (then l_k = lambda_k by the hop recursion).  Gap k is written
(eta' := eta_{k+1}, hop piece H = R^eta' L L if eta' > 0, empty otherwise):
- normal / P: R^(C_k - eta_k) L^(l_k - 2[eta' > 0]) H;
- I / II: R^(C_k - 1 - eta_k) T R L^(l_k - 1 - 2[eta' > 0]) H   (T is an L background, the following R is the carrier).
Constraints: C_k >= eta_k (normal, P), C_k >= eta_k + 1 (I, II); l_k >= 2 if eta' > 0; normal: l_k >= beta;
P: C_k >= 2, l_k >= 2; I: C_k >= 4, l_k >= 5; II: C_k >= 3, l_k >= 5; and sum_k C_k = a - D (equivalently
sum l_k = v).  Write lo_k for the least admissible l_k (in its class) and Cmin_k for the least admissible C_k;
Cmax_k := g_k + eta_k - eta_{k+1} - lo_k.  The constraints are exactly C_k in [Cmin_k, Cmax_k], C_k = T_k (mod 3),
sum C_k = a - D.  Zero-triple condition (Z): some I/II corridor exists, or some corridor k has E_k >= 3, where
E_k = (L's left at the end of corridor k after the prefix) = l_k - beta[C_k > 0] (normal) or l_k - 2 (P), plus
beta / 2 / 1 if the next corridor's sweepers pass p_{k+1} (normal with C = 2, P with C - 2 = 2 (mod 3) and C > 2,
type II).  (In the proof of Lemma S we simply reserve l_k* >= lo_k* + 3 in one corridor; then E_k* >= 3.)

**2.4 The word** (all positions recomputed after each move; tokens identified by labels).  The steps are executed in
this order: ALL hops (step 1, every k) first, then steps 2, 3, 4, 5; within a step the corridors may be taken in any
order (see the proof of Lemma C for why the hops must come first).
1. Hops: for each k, eta_k times, the R just left of (L, L, p_k) jumps right over them.  Perfect (F4: an R of gap k-1
   is above the two L's of gap k-1 and above p_k).  Afterwards corridor k reads p_k R^C_k L^l_k (I/II: p_k R^(C-1) T
   R L^(l-1)): the hop piece R^eta L L p_k became L L p_k R^eta, the R's keeping their order.
2. Type P (beta = 2): the last two run R's R1 R2 and the first two L's: R1 jumps right over (R2, L, L) -- R2 is
   larger (F4), one non-inverted pass, waste 2 -- then R2 jumps right over (L, L, R1), perfect.  Codes: R1 -2,
   R2 +1 - 3 = -2.  Corridor: R^(C-2) L L R1 R2 L^(l-2).
3. Sweeps.  Normal: the beta leftmost L's of the block, leftmost first, each pass the run and, iff C = 2 (mod 3),
   p_k (span C or C + 1 tokens, a multiple of 3).  P: the two L's now after R^(C-2) pass R^(C-2), and p_k iff
   C - 2 = 2 (mod 3).  I: T passes A_(C-1), ..., A_1 (C - 1 = 0 mod 3).  II: T passes A_(C-1), ..., A_1, p_k
   (C = 0 mod 3).  Every pass is an L of gap k over an R originally in gap k (or hopped from the end of gap k-1)
   or over p_k: inverted by F4.  Perfect.
4. I/II gadget (Codex's residue-one gadget, gadgets.single_one_prefix; agent A's Theorem A2): on the window
   A_(C-2) A_(C-1) A_C L1 L2 L3 L4 at cells s..s+6 (codes b-1, b-1, b, 0, 0, 0, 0 -- minus 3 for a hopped R --,
   the first two already passed by T; only label comparisons decide which passes are inverted):
   (s, left) -- L1 passes A_C, A_(C-1), A_(C-2), perfect; (s+3, right) -- A_C over L2, L3, L4, perfect;
   (s+1, right) -- A_(C-2) over A_(C-1) (non-inverted, waste 2), L2, L3; (s+1, right) -- A_(C-1) over L2, L3,
   A_(C-2), perfect.  Codes end b-4, b-4, b-4 and the zero triple L1 L2 L3 at s..s+2.
5. Zero-packet finisher (F5).

**Lemma C.**  If the constraints of 2.3 and (Z) hold, the word of 2.4 sorts the lift of 2.3, which is the ordinary
minimum lift of rho_b sigma (ell = ab - q, F1), with waste exactly 2 |Delta| = r(L); hence it has g(ab - q)
moves.

Proof.  Moves 1-4 are valid as shown (each move's window holds exactly the stated tokens, windows of different
corridors are disjoint, and by F3 codes change only for the tokens passed or jumping, so the order of corridors
WITHIN EACH STEP is immaterial).  The order of the steps is not: all hops (step 1) must precede steps 2-4
(referee H, H2).  When eta_{k+1} > 0 and the L block of corridor k is mostly the hop piece -- normal with
l_k - 2 < beta, P with l_k in {2, 3}, I/II with l_k <= 6 -- the L's used by corridor k's sweep, pair rule or gadget
include gap k's hop-piece L L, which sit behind R^(eta_{k+1}) until the hops at p_{k+1} are made; done earlier,
those L's would pass R's of corridor k+1 and leave the cells the hops need.  (This is frequent: the greedy fill
often leaves l_k = lo_k = 2 with eta_{k+1} > 0.  bo_general.execute performs all hops first.)  Codes after the
prefix, mod 3:
- L backgrounds: never the left member of an inverted pair that swaps, never passed non-invertedly: code 0.
- R's: each run R is passed by exactly beta sweepers (normal: beta; P: 2 on R^(C-2); I/II: once by T), hops and
  right jumps subtract 3; so b - beta = 0.  P's R1, R2: b - 2 = 0 (beta = b = 2).  I/II: A_1..A_(C-3): b - 1 = 0,
  the window: b - 4 = 0 (beta = b = 1).
- p_k: starts at r_k (2.1) and loses one per sweeper passing it: normal r = 0 -> C = 0 -> none; r = beta -> T = 2
  beta^2 = 2 -> C = 2 -> beta passes.  P: r = 0 -> C = 2, C - 2 = 0 -> none; r = 2 -> C = 1 -> 2 passes.  I: r = 0,
  none.  II: r = 1, one (T).  No other move touches marked tokens.
So all codes are 0 (mod 3); (Z) gives three consecutive zero codes; F5 finishes perfectly.  Non-inverted passes:
one per defect move pair, so W = 2|Delta| = 2 (L mod 3) = r(L), and |word| = (L + r(L))/3 = g(L).  QED

## 3. Space and supply (Lemma S) and the proof of Theorem G1

Per-corridor bounds (any choices, any shift): both Cmin_k + lo_k and g_k + eta_k - eta_{k+1} are = T_k + lambda_k
(mod 3), so Cmin_k <= Cmax_k as soon as g_k + eta_k - eta_{k+1} >= Cmin_k + lo_k - 2.  The values:

| kind | lo_k | Cmin_k | Cmin + lo | fits when |
|---|---|---|---|---|
| normal | up(max(beta, 2[eta_{k+1} > 0]), lambda) <= 4 | up(eta_k, T) <= 3 (T in {0,2}) | <= 7 | g_k >= 6 (brute force over all local parameters, referee H; the bound "<= 7" alone gives g_k >= 7) |
| P | up(2, lambda) <= 4 | up(max(eta, 2), T) <= 4 | <= 8 | g_k >= 8 |
| II | up(5, lambda) <= 7 | 3 | <= 10 | g_k >= 10 |
| I | up(5, lambda) <= 7 | 4 | <= 11 | g_k >= 11, or g_k = 10 and not (lambda = 1 and (eta_k, eta_{k+1}) = (0, 2)) |

(up(x, c) = least integer >= x that is = c mod 3.)  As s runs over Z_3 the pair (eta_d, eta_{d+1}) runs over the
three pairs (u, u + delta) with delta fixed, so a type-I corridor of size 10 forbids at most one shift; with
|Delta| <= 2 some shift is allowed for all of them.  For g_k >= 10 a normal corridor has Cmax - Cmin >= g - 2 - 7
>= 1, hence >= 3 (same residue): room for the reserved packet triple.

Totals (the eta's telescope: sum_k (R's in gap k) = sum_k C_k):
L-need := sum lo_k + 3 [no I/II corridor] <= 4m + 6;   R-need := sum Cmin_k <= 3(m - |Delta|) + 4|Delta| <= 3m + 2.
In the picture used (offset b', L-supply v' = b' - A', R-supply n - m - v' = a' - D'), a choice with C_k in
[Cmin_k, Cmax_k] (and C_k* <= Cmax_k* - 3 for the packet corridor) summing to n - m - v' exists iff
R-need <= n - m - v' and L-need <= v': the C_k range over residue classes and sum T_k = n - m - v' (mod 3) by the
closure lemma.

**Lemma S.**  In a picture with 3 !| b', let m >= 3, all g_k >= 10, v' >= 4m + 6 and n - m - v' >= 3m + 2.  Take
the first N_C points of each cycle for the residues, zero phases, Delta = the first L mod 3 corridors, a shift
allowed for the type-I corridors, the packet in the first normal corridor, and fill greedily from Cmin.  Then all
constraints of Lemma C hold.  (This proves Theorem G.)

Proof.  Per-corridor fits and the packet room by the table (a normal corridor exists since m >= 3 > |Delta|).
L-need <= 4m + 6 <= v' and R-need <= 3m + 2 <= n - m - v'.  The greedy fill reaches sum C_k = a' - D' = n - m - v'
because sum Cmin <= n - m - v' <= sum Cmax - 3[packet] and all quantities are in the right residue classes.  QED

**Supply in the half-rotation regime.**  Let |n - 2b| <= 3 and all g_k >= G0, so n - m >= G0 m.  Then
(b - A) + (a - D) = n - m, and min(b - A, a - D) >= (n - 3)/2 - (m - 1) (a, b >= (n - 3)/2; A, D <= m - 1 since
every cycle of tau has an ascent and a descent).
- Bad offsets, G0 = 10, picture with the larger L-supply: v' >= (n - m)/2 >= 5m >= 4m + 6 iff m >= 6, and
  n - m - v' = min(...) >= (11m - 3)/2 - m + 1 = (9m - 1)/2 >= 3m + 2.
- Half-aligned offsets (one picture), G0 = 12: both supplies >= (13m - 3)/2 - m + 1 = (11m - 1)/2 >= 4m + 6 iff
  m >= 5 (and >= 3m + 2).  With G0 = 10 the same bound gives m >= 13 only.

**Lemma P (pumping).**  If Lemma C's constraints hold for (tau, b, gaps) with some choices, they hold for
(tau, b', gaps') where gaps' adds 3 to one gap k and b' in {b, b + 3} with |n + 3 - 2b'| <= 3, with the same
choices (same picture; b, v and the gap index are those of the picture: for a base certified in the mirror picture,
pumping gap k of the original pumps gap (-k - 1) mod m of the mirror, and b' = b + 3 reads a' = a there, i.e.
three more R's in the mirror's terms -- referee H, H4): all residues (h, sigma_C, r, z, lambda, L mod 3, T, eta) are unchanged mod 3 (n, b, v change by 0 or 3);
if b' = b + 3 put three more L's into corridor k (l_k + 3, Cmax_k + 3), else three more R's (C_k + 3,
Cmax_k + 3).  Every interval constraint and (Z) persist.  Conversely every (n + 3, b') with |n + 3 - 2b'| <= 3
arises from some (n, b) with |n - 2b| <= 3 (b = b' if n - 2b' >= -3, else b = b' - 3), with the same residues of
a and b.  Hence, for fixed m, tau, it suffices to verify gap vectors in [G0, G0 + 2]^m.  QED

**Proof of Theorem G1.**  m >= 6: the supply bound above, Lemmas S and C.  m <= 5: exhaustive.py checked every
derangement tau of m points, every gap vector in {10, 11, 12}^m and every bad b with |n - 2b| <= 3 (m = 2, 3, 4, 5:
16 + 96 + 1,260 + 18,304 instances; results/exhG1_m*.json, final code), building and replaying the word of the
rule mode (choices as in Lemma S, both pictures in the auto order, first feasible shift) -- all succeed; Lemma P
extends them to all gaps >= 10.  Then F7.  QED

## 4. Theorem G2 (half-aligned offsets)

Only the picture with beta != 0 is available (3 | b: the mirror picture with offset a; 3 | a: the direct one), so
the L-supply may be the smaller one: L-supply >= (n - 3)/2 - (m - 1).  With all g_k >= 12 (n >= 13m) this is
>= (11m - 1)/2 >= 4m + 6 for m >= 5, the R-supply bound is the same, and at g_k >= 12 every kind fits for every
shift (table).  m <= 4: exhaustive (gaps in {12, 13, 14}^m, all half-aligned b): see section 6.  Lemma P and F7
as before.

**G2 at gaps >= 10 for every m (referee H's argument, H5; re-checked and adopted here).**

*Part 1, m <= 5.*  Every derangement, every gap vector in {10, 11, 12}^m and every half-aligned b with
|n - 2b| <= 3, rule mode: m = 2: 10/12 (the two failures are n = 22, tau = (1 0), gaps (10, 10), b in {10, 12};
L supply 9 < 10), m = 3: 72/72, m = 4: 972/972, m = 5: 14,256/14,256 -- found by H (agents/H_referee_G/out/
exh_half10_m*_rule.json) and reproduced identically here (results/H5_exh_half10_m*.json).  For m = 2, gaps
(g0, g1) in [10, 21]^2 and every half-aligned b: 192 configurations, only (10, 10) fails (H's half_m2_bases.py;
reproduced, results/H5_m2_bases.json).  So the bases (13, 10) and (10, 13) with Lemma P cover every m = 2
configuration with gaps >= 10 except (10, 10) itself (a configuration = (1, 1) mod 3 other than (10, 10) has a
gap >= 13 and reduces to (13, 10) or (10, 13)), and (10, 10) is exact by Theorem A' (agent F's report: W = 4 =
r(L), 41 = g(L) = D(22) moves; re-run here with F's refA.certify for both b, b = 10 through the reflection:
L = 119, 41 moves, check_n22.py).  For m = 3, 4, 5 Lemma P extends the box to all gaps >= 10.

*Part 2, m >= 6* (the transport picture, Lemma S's rule pattern: first N_C points, zero phases -- this fixes r and
lambda; Lemma C allows any Delta with |Delta| = L mod 3 and any shift; the fill needs only: every corridor fits,
L-need <= v', R-need <= n - m - v').
- Supply, with integrality: the picture's offset is >= ceil((n - 3)/2) and A' <= m - 1, so with n >= 11m,
  v' >= ceil((11m - 3)/2) - (m - 1) = 4.5m (m even) or 4.5m - 1/2 (m odd), which is >= 4m + 3 for every m >= 6
  (27 >= 27 at m = 6, 31 >= 31 at m = 7).  The R-supply has the same bound, >= 3m + 2 >= R-need.
- Not (beta = 1 and L = 2 mod 3): Delta = the first L mod 3 corridors; Lemma S's table gives L-need <= 4m + 3
  (beta = 2: normal and P corridors lo <= 4, plus the packet; beta = 1, |Delta| = 0: the packet; beta = 1,
  |Delta| = 1: one I/II corridor, lo <= 7, no packet).  At most one type-I corridor forbids at most one shift.
- beta = 1 and L = 2 (|Delta| = 2, two I/II corridors, no packet): call corridor k BAD if g_k = 10, lambda_k = 1,
  r_k = 0.  By the table only a bad corridor can misfit as a defect (type I, exactly at (eta_k, eta_{k+1}) = (0, 2)).
  - Case A, at least two non-bad corridors: put Delta on two of them; every shift fits.  For a normal corridor
    (beta = 1) lo = up(1, lambda) if eta_{k+1} = 0, else up(2, lambda); as the shift runs over Z_3, eta_{k+1}
    takes each value once, so the sum of lo over the three shifts is up(1, lambda) + 2 up(2, lambda) = 9, 9, 6
    for lambda = 0, 1, 2.  Some shift has a normal part <= 3(m - 2), hence L-need <= 3(m - 2) + 7 + 7 = 3m + 8
    <= 4m + 3 (m >= 5).
  - Case B, at most one non-bad corridor.  A bad corridor has increment g - lambda - T = 10 - 1 - T, i.e. 0 as a
    normal corridor (T = 2r = 0) and 2 as a type-I defect.  If every corridor were bad, any Delta would give total
    increment 2 + 2 = 1 (mod 3), contradicting the closure lemma; so there is exactly one non-bad corridor j.  Take
    Delta = {j, j+1}: closure forces inc_j = 1 (mod 3).  The normal corridors j+2, ..., j-1 form one arc with
    increments 0, so eta is a constant e* at the points x_{j+2}, ..., x_j; choose the shift with e* = 0.  Then
    eta_{j+1} = 1, so the bad type-I corridor j+1 has (eta, eta') = (1, 0) and fits; j fits because it is not bad;
    every normal corridor has lo = up(1, 1) = 1 (no hop piece).  L-need <= (m - 2) + 7 + 7 = m + 12 <= v'.
    (Same bound as H's proof; the m + 11 in H's check lines is a measured maximum.  All 12 Case B instances below
    also have L-need 17 = m + 11.)

Re-check (verify_H5.py: H's choices applied literally, every word built with that choice and replayed, every
stated bound asserted): m = 6 with gaps all 10 except at most one in {11, 12}, every derangement and every
half-aligned b (mirror picture when 3 | b): 6,360 instances -- 5,388 outside the sub-case (every fitting shift has
L-need <= 4m + 3), 960 in Case A (every shift fits; best L-need <= 3m + 8), 12 in Case B (L-need <= m + 12),
never "all bad".  H's half_caseB1_search.py runs the same enumeration but counts only the beta = 1 pictures: its
3,180 instances with 972 in the sub-case (960 A + 12 B) are exactly my beta = 1 part; my other 3,180 instances
are the beta = 2 pictures (n = 68), all in "outside".  Random m = 6..14 (gaps 10 or 10..12): 3,994 instances (3,296
outside, 698 Case A), all certified; minimum slack v' - L-need = 6.  The hand check of every step above agrees
with H.
(Superseded by Theorem G2' of section 9, refereed: the core construction gives G2 at gaps >= 9 for every m.  H5 stays
as an independent proof at gaps >= 10.)

## 5. Why exactness, and comparison with the aligned case

The word has W = r(L), the least waste compatible with L (W even, W = -L mod 3), on a minimum lift (F1), so
d4 = g(ab - q) (F7).  At aligned offsets (3 | b) the same construction gives only coverage 0 on R's, hence residue
0 on every marked point, and cancellation between cycles needs ROUTING.md's forest of 2-blocks.  D's n = 138
instance (ROUTING.md section 7) shows that 2-block-only plans can be non-exact at aligned offsets (best 2-block plan
W = 8), but D's 3-segment gadget restores W = W_min = 2 there (1,585 moves = g(L), so d4 = g(L) for it); no aligned
instance with d4 > g(ab - q) is known.  At bad offsets no inter-cycle routing is needed at all (referee H, H1,
corrected citation).  In the half-aligned case
3 | b, 3 !| a the transport is carried by the LEFT codes (the mirror picture), which is why Theorem G2 strengthens
Theorem A' to exactness there.  The doubly aligned case (3 | a and 3 | b) has no transport in either picture.

## 6. Verification (every word replayed: check_path on the original lift, ell = ab - q, W = r(L),
## |word| = g(L) <= D(n) asserted inside certify)

Exhaustive (exhaustive.py; every derangement tau, every gap vector in [G0, G0 + 2]^m, every offset of the class):

| check | G0 | mode | instances | result |
|---|---|---|---|---|
| G1 proof part, m = 2, 3, 4, 5 (results/exhG1_m*.json; also exh_m{2..5}_rule.json, earlier fill step) | 10 | rule, full replay | 16 + 96 + 1,260 + 18,304 = 19,676 | all ok |
| G1 sanity, m = 6 (exh_m6_rule_s{0,1,2}.json, earlier fill step) | 10 | rule, full replay | 327,540 | all ok |
| G1 sanity, m = 7 (exh_m7_arith_s{0,1}.json, earlier fill step) | 10 | rule, arithmetic only | 6,837,552 | all feasible |
| G2 proof part, m = 2, 3, 4 (results/exhG2_m{2,3,4}.json) | 12 | rule, full replay | 12 + 72 + 972 = 1,056 | all ok |
| G2 at gaps >= 10, m = 2..5 (referee H's independent verifier, agents/H_referee_G/out/exh_half10_m*_rule.json, half_m2_bases.py; reproduced here, results/H5_exh_half10_m*.json, H5_m2_bases.json) | 10 | rule, full replay | 12 + 72 + 972 + 14,256; m = 2 bases in [10, 21]^2: 192 | all ok except n = 22, gaps (10, 10), b in {10, 12} (exact by Theorem A'; check_n22.py) |
| H5 case split, m = 6 (verify_H5.py, H's choices literally; results/H5_caseB_m6.json) | 10, at most one gap in {11, 12} | fixed choice, full replay | 6,360 | 5,388 outside the sub-case, 960 Case A, 12 Case B, never "all bad"; every stated bound holds |
| H5 case split, random m = 6..14 (results/H5_rand_{a,b}.json) | 10 or 10..12 | fixed choice, full replay | 1,990 + 2,004 = 3,994 | 3,296 outside, 698 Case A; min slack v' - L-need = 6 |

Random (batch.py; results/*.jsonl, summarized by aggregate.py; 20% of draws have every gap exactly G0):

| batch | offsets | G0 | mode | instances | ok | notes |
|---|---|---|---|---|---|---|
| rand, mixed, pairs, k1heavy, local, long, fwd, bwd, fwdblocks, rand (m >= 6) | bad | 10 | rule | 2,291 | 2,291 | n = 22..154, m <= 14, <= 7 cycles; zero-slack (B = W) cases occur |
| mixed, pairs (n <= 420) | bad | 10 | rule | 27 | 27 | n = 82..394, m <= 34, <= 17 cycles |
| mixed, pairs, RANDOM choices first (stress test of Lemma C) | bad | 10 | random | 574 | 574 | every word built from random patterns / phases / defects / shift |
| mixed, m >= 5 | half | 12 | rule | 300 | 300 | |
| rand, fwd, bwd | half | 10 | rule | 640 | 612 | all 28 failures are ONE instance (below) |
| mixed | bad | 9 | search | 298 | 298 | |
| mixed | bad | 8 | search | 365 | 363 | failures: m = 4, all gaps 8 |
| mixed | bad | 7 | search | 302 | 297 | failures: m <= 7, all gaps at the minimum |
| pump_test.py: base gaps in [G0, G0+2], one gap +3, SAME picture/shift/choices (Lemma P) | bad | 10 / 8 | fixed | 300 + 300 | 600 | every pumped word replayed |

Every "ok" row: check_path on the original lift, ell = ab - q (also against ORDER_DEFICIT's formula for q),
3|word| = L + W, W = r(L), |word| = g(L) <= D(n).  The half-aligned failure at G0 = 10 is the smallest instance
m = 2, tau = (1 0), gaps (10, 10), n = 22, b in {10, 12}: L = 119 = 2 (mod 3) needs two beta = 1 defects (>= 10 L's)
but the only transport picture has v' = 9; it fails in search mode too (rerun_fails.py).  It is covered by Theorem
A' (agent F's report: W = 4 = r(L), 41 = g(L) = D(22) moves), so it is exact as well.  Worked examples with full
words: worked_example.json (case II, n = 46, b = 23, crossing pairs, W = 0, 175 = g(L) moves; case I', n = 68,
b = 34, nested pairs, one type-I defect, W = 2, 385 = g(L) moves).

## 7. Remarks, limits, obstructions

- Brief, item 2 (case II, n = 1 mod 3): in the sparse regime the case-II budget absorbs everything with room to
  spare -- the word has W = r(L), the minimum, for every sigma; no triple grouping of residue-1 charges is needed,
  because a residue on a marked point is never "stuck": the two sweepers of its own corridor deliver 0 or 2 units
  to it, and the cycle sums are met inside each cycle.  The triple-grouping phenomenon agent A found belongs to
  the swap tokens of adjacent transpositions, whose residues are forced.
- Adjacent swaps (agent A) are NOT sparse in this sense: the two tokens of a swap are at distance 1 (gap 0).  An empty
  gap has no hop piece and no sweepers, so its two endpoints cannot receive independent residues; that is where
  agent A's forced flux and the case-II difficulty come from.  The present construction needs every gap >= 10
  (>= 6 for normal corridors, larger only for the one or two defect corridors and for the supply count).
- Brief, item 1 (case I' with D's machinery): not needed.  D's pieces (2-blocks, sinks) are replaced by the
  corridor normal form; E's routing lemma is not used.  The residue-one gadget of agent A's Theorem A2 / Codex is
  reused verbatim as the beta = 1 defect.
- G0 below 10: the per-corridor table allows 6 (normal; referee H's brute force), 8 (P), 10 (I/II); the binding constraints are the two
  supplies (L-need <= 4m + 6 against L-supply >= G0 m / 2 needs G0 >= 9 and m >= 12) and the beta = 1 defect
  footprint (R R T R L L L L plus rounding).  Measured with the search mode: G0 = 9 never failed (298), G0 = 8 and 7
  fail only on small all-minimal configurations (section 6).  Not a theorem for THIS construction; Part II
  (section 9) proves gaps >= 8 at bad offsets (G8) by replacing the defect gadgets with a protected core.
- Half-aligned offsets at gaps >= 10: now proved for every m (section 4: referee H's H5 argument, re-checked;
  m <= 5 exhaustive + Lemma P, m >= 6 by the refined count).  The only configuration without a word of this
  construction is n = 22, tau = (1 0), gaps (10, 10), b in {10, 12}, which is exact by Theorem A'.  Superseded
  by G2' (section 9): gaps >= 9 for every m, >= 8 for m <= 6.
- Doubly aligned offsets (n = 0 mod 3, b = 0 mod 3): untouched here.  ROUTING.md Theorem A' gives d4 <= D(n);
  exactness there is open (only 2-block-only plans are known to be non-exact, see section 5).

## 8. Files

- bo_general.py: the constructor (plan / bounds / arrange / execute / certify; pictures direct, mirror, auto; rule
  and search modes).  bo_general_v1.py: first version (forced mirror for b = 2, a = 1).
- batch.py: random batch verifier (families rand, pairs, local, long, mixed, k1heavy, fwd, bwd, fwdblocks; offset
  classes bad / half; JSON line per instance).
- exhaustive.py: small-m exhaustive verification (full replay or arithmetic only), sharded; offset class bad / half.
- run_exh.sh, run_batches.sh, run_batches2.sh: the runs; exh_*.json and results/ (jsonl, json, lane logs): outputs.
- aggregate.py (summaries of result files), rerun_fails.py (re-run failed rows in another mode), pump_test.py
  (Lemma P with fixed choices), run_exh_final.sh (G1 proof part with the final code).
- worked_example.py -> worked_example.json (two instances with arrangement, plan and the full replayed word).
- NOTES.md: running log.

## 9. PART II (task 2): protected cores, all gaps >= 8  [refereed: agent H, REFEREE_REPORT_S9.md]

### 9.0 Results

**Theorem G8 (bad offsets).**  3 !| a, 3 !| b, |n - 2b| <= 3, every gap >= 8, any m >= 2, any tau (nonlocal cycles
allowed)  =>  d4(rho_b sigma) = g(ab - q) <= D(n), with an explicit word of waste exactly r(L).

**Theorem G2' (half-aligned offsets).**  Exactly one of a, b divisible by 3, |n - 2b| <= 3, every gap >= 9  =>
d4(rho_b sigma) = g(ab - q) <= D(n).  For m <= 6 every gap >= 8 suffices, and for m <= 5 every gap >= 7 (section
9.6; the same m <= 5, gaps >= 7 strengthening holds for G8).

**Theorem G'8 (general form).**  In a picture with 3 !| b' (offset b', L-supply v' = b' - A', R-supply n - m - v'),
if m >= 5, every gap >= 8, v' >= 4m and n - m - v' >= 3m + 2, then d4(rho_b sigma) = g(ab - q) <= D(n).

**Corollary (with ROUTING.md Theorem A'', refereed in agents/F_referee_A/REFEREE_REPORT_S11.md).**  For every
offset b with |n - 2b| <= 3 and every sigma whose gaps are all >= 8: d4(rho_b sigma) <= D(n), explicit word
(3 | b or 3 | a: Theorem A'', in the mirror picture when 3 | a; neither: Theorem G8).  Exact, d4 = g(ab - q), at
every such offset except 3 | a and 3 | b -- for gaps >= 8 at bad offsets, >= 9 at half-aligned offsets (>= 8 when
m <= 6).  This matches D's G0 = 8 and makes it exact at bad offsets, and at half-aligned offsets when gaps >= 9
or m <= 6.  At gaps 8, exactness is open for half-aligned offsets with m >= 7 (A'' still gives d4 <= D(n)
there), and at doubly aligned offsets for every gap bound.

### 9.1 What changes

Sections 1-2 stand: F1-F7, the corridor normal form, the sweeps, residues in {0, beta}, teleportation, hops, the
closure lemma.  The L mod 3 defect corridors of 2.2-2.4 (types I/II: R R R T R L^4 plus rounding, 9-11 cells;
type P: the pair rule) are replaced by ONE protected core: the mismatch rho := L mod 3 in {1, 2} is left on one
marked point p_d and removed at the end by Codex's multi-core circulation (PROTECTED_CORE.md; ROUTING.md 11.2,
Lemma C; used verbatim through protected_core.multi_core_word, read-only import).  Its hypotheses: core codes
(B, C, R) on three consecutive cells with B, C = 0, R = rho (mod 3) and B, C >= R + 3 - rho; every other code
= 0 (mod 3); one zero packet (three consecutive zero codes) outside the core.  Its conclusion: a word whose only
non-perfect moves are the closing, waste 2 rho = r(L).  (The code may also use two residue-1 cores when L = 2;
the proof uses one core of residue 2.)

### 9.2 The construction (Lemma C')

Plan (2.1-2.2 with these changes).
- Core point d and variant v in {0, 1}: r_d := rho + v beta (mod 3); the other points of C(d) carry {0, beta} with
  the right cycle sum (count = beta (sigma_C - r_d) mod 3); all other cycles as in 2.1.  Delivered units
  Delta_k := r_k (k != d), Delta_d := v beta; T_k := 0 if Delta_k = 0 else 2 (so T_k = -beta Delta_k mod 3).
- Closure: sum_k T_k = -beta sum_k Delta_k = -beta (sum_k r_k - rho) = -beta (bD - q - rho) = -D + beta (q + rho),
  and sum_k (g_k - lambda_k) = a - D, so the hops close iff beta (q + rho) = a, i.e. rho = ab - q = L (mod 3).
Corridor kinds (gap strings before the hops; the hop piece at the end of gap k is R^eta_{k+1} L^hl):
- normal: R^c L^l, the beta leftmost L's sweep the run and p_k iff Delta_k != 0 (as in 2.4);
- PRE (corridor d - 1): L^x R^c L^l_end.  All l_end end-block L's sweep the run (and p_{d-1} iff x = 0 and
  Delta_{d-1} != 0); l_end = beta (v = 0) or 0 (v = 1) (mod 3); x = lambda_{d-1} - l_end (mod 3), x in {0,1,2};
  if x > 0 then Delta_{d-1} = 0 (constraint (b)).  The pads are the last two R's of its run, required not hopped:
  C_{d-1} >= eta_{d-1} + 2.
- corridor d (normal): for v = 1 its beta sweepers pass run d, p_d and then continue through corridor d-1's run
  (and p_{d-1} when the pre sweepers do), after the pre corridor's own sweep; coverage of that run l_end + beta =
  beta.  (v = 1 is not used when m = 2, because it is not needed: the m = 2 base (9.5) is certified without it.
  The reason stated earlier, that the long sweep would meet R's hopped out of gap d itself, was wrong.  Those R's
  start to the right of the sweepers, so these passes are inverted (R at P - n against L at Q < P), and by the
  proof of Lemma C' the pass over p_{d-1} never occurs (a 2-cycle has tau(d-1) = d).  Referee H enabled v = 1
  at m = 2 and built and replayed 140 such words, 92 of them with hopped R's in the long sweep (S9-6).)
- startpk (optional packet corridor): a normal corridor k with Delta_k = 0 and x_k = 3 - beta start L's; its beta
  sweepers pass the run (C_k = 0 mod 3) and stop after the start L's: x_k + beta = 3 consecutive zero codes.
- Hops into a corridor with x start L's jump over (L, L, p), (L, p, L), (p, L, L) for x = 0, 1, 2; the hop piece at
  the end of the previous gap then holds hl = 2, 1, 0 L's, and the hopped R's join the run.
Word: all hops (first, H2); the pre sweeps; the normal / startpk sweeps (the variant-1 long sweep after the pre
sweep); Codex's multi-core circulation from one zero packet; the zero-packet finisher.

**Lemma C'.**  If C_k in [Cmin_k, Cmax_k] (same definition as in 2.3 with the kinds above), sum_k C_k = a' - D',
constraint (b) holds and a zero packet exists after the prefix, the word sorts the ordinary minimum lift with
waste exactly 2 rho = r(L), hence in g(ab - q) moves.

Proof.  Prefix: as Lemma C -- every pass is an L over an R or a marked token of its own corridor or (long sweep,
hops) of the adjacent one, or an R over L's and a marked point: inverted by F4, the spans being < n (one corridor:
g_k + 4 < n; long sweep: gaps d-2's last cells to gap d, < n since m >= 3).  One pass is not of this kind (referee
H, S9-1): for v = 1, corridor d's sweepers are L's of gap d, and they pass p_{d-1} when x_{d-1} = 0 and
Delta_{d-1} != 0.  Label check: label(p_{d-1}) = t + b with t = sigma(p_{d-1}) shifted into (p_{d-1} - n,
p_{d-1}), so t lies in [p_d - n, p_{d-2}].  An L of gap d at Q has label Q + b - n.  The pass is inverted iff
t > Q - n, i.e. iff tau(d-1) != d (for d = 0, read the same check in the frame with gap m - 1 before gap 0).  The
case tau(d-1) = d cannot occur here:
  (a) tau(e) = e + 1 (mod m) implies e_e = 0.  Lemma K on the marked-only lift (offset A, no backgrounds) gives
      e_e = A - 1 - mu_e, and mu_e = A - 1: of the A tokens right of e whose target is <= e, exactly one is
      sigma^{-1}(e).
  (b) Hence lambda_{d-1} = r_{d-1} - e_{d-1} = r_{d-1} (mod 3), from z_d = z_{d-1} + r_{d-1} - h_{d-1}.  In the
      wrap case d = 0 the term v[tau(m-1) < m-1] of h_{m-1} cancels against lambda_{m-1} = v - z_{m-1} (v here is
      the L count of 2.1, not the variant).
  (c) For v = 1, l_end = 0 (mod 3), so x_{d-1} = lambda_{d-1} = r_{d-1} (mod 3).  Hence x_{d-1} = 0 forces
      Delta_{d-1} = r_{d-1} = 0, and the pre sweepers do not pass p_{d-1}.
  Constraint (b) excludes the remaining combination, x_{d-1} > 0 with Delta_{d-1} != 0.  The rule (9.4) never
  meets the case anyway: with >= 2 cycles, d - 1 and d lie in different cycles, and with one cycle and m >= 4 it
  takes v = 0.  Checks: H's drive8.py (e_e = 0 at 6,644 successor points, lambda_{d-1} = r_{d-1} in 33,124 v = 1
  plans with tau(d-1) = d) and s9_longsweep_probe.py (G's own code: 12,546 plans forcing r_{d-1} = beta, all
  rejected by constraint (b)); here check_s9_1.py (every derangement, m = 2..8: e_e = 0 at 19,505 successor
  points; lambda_k = r_k at every successor point in 120,297 plans).
Codes after the prefix (mod 3): L's
stay 0; every run R has coverage beta -- normal beta, pre v = 0 l_end = beta, pre v = 1 l_end + beta = beta,
startpk beta -- plus multiples of 3 (hops), hence code b - beta = 0; p_k (k != d) loses Delta_k = r_k; p_d keeps
r_d - v beta = rho.  The core condition holds (9.3); the zero packet lies in an L block, away from the core;
Codex's Lemma C then gives waste 2 rho and leaves every code = 0 with a zero packet; the finisher is perfect.  QED

### 9.3 The core condition is automatic

Lemma K (ROUTING.md 11.1; its proof uses only degree zero and the flux identity, so it holds at every offset):
in the ordinary lift a marked token x has code c_x = b - 1 - l_x - mu_x <= b - 1 - l_x, with l_x the number of L
backgrounds in x's arc (s_x, x).  After the prefix the pads have code b - cov with cov = l_end + v beta (they are
never hopped and are passed only by the pre sweep and, for v = 1, by corridor d's sweepers), and p_d has
code c_d - v beta <= b - 1 - l_d - v beta <= b - 1 - cov, because the end block lies in gap d - 1, inside p_d's arc.
Now code(p_d) = rho (mod 3) and b - 1 - cov = 2 (mod 3), so code(p_d) <= b - cov + rho - 3 = pads + rho - 3.
(F's S11-1 argument, with pads b - cov instead of b.)

### 9.4 Space and supply (Lemma S8)

**Rule** (explicit; bo_core.rule8_choice, mode "rule8", no fallback):
- picture with the larger L-supply (bad offsets) / the transport picture (half-aligned);
- d = the first interface (C(d - 1) != C(d)) if tau has >= 2 cycles, else d = 0;
- v = 0 if C(d) \ {d} can carry its residue sum (for one cycle: avoiding d - 1), else v = 1 -- one of the two
  always works (|C(d)| >= 3: v = 0; a 2-cycle: the two candidate partner residues differ by one unit, so one of
  them is in {0, beta});
- the pattern of C(d - 1) avoids d - 1 when it can (always when tau is one cycle and m >= 4); if still
  r_{d-1} != 0, the free phase at the interface sets lambda_{d-1} = l_end, i.e. x_{d-1} = 0: constraint (b) holds;
- shift with eta_d = 0 (no hop piece at the end of the pre corridor, so l_end = beta or 0);
- packet: an L block of size >= 3 after the prefix if one exists at the least L counts (counting the sweepers
  that arrive from the next corridor -- sizes only grow with the fill), else a free startpk conversion, else one
  reserved L triple; then the greedy fill from Cmin.

Per-corridor bounds (eta_d = 0; LHS = lo + Cmin and RHS = g + eta_k - eta_{k+1} agree mod 3, so RHS >= LHS - 2
suffices):

| corridor | lo | Cmin | fits |
|---|---|---|---|
| normal (incl. d) | up(max(beta, hl), lambda) <= 4 | up(eta_k, T_k) <= 3 | g >= 7 (6 by referee H's brute force) |
| pre d - 1 | x + l_end <= 2 + beta (v = 0), <= 2 (v = 1) | up(eta_{d-1} + 2, T) <= 6 | g >= 6 (LHS <= eta_{d-1} + 8, RHS = g + eta_{d-1}) |
| startpk | = lo of the same normal corridor (only free conversions) | up(eta_k, 0) | as normal |

Table notes (referee H's brute force over every local parameter, drive8.py table; S9-5): normal corridors fit at
g >= 6; pre corridors at g >= 5 (beta = 1, v = 0), 6 (beta = 2, v = 0) and 4 (v = 1); an ARBITRARY startpk needs
g >= 8 (beta = 1) or 7 (beta = 2).  The rule uses only free conversions (startpk lo = the normal lo), for which
"as normal" is right.  Every bound stated in the table is sufficient.

R-need = sum Cmin <= 3(m - 2) + 6 + 2 = 3m + 2 (corridor d: up(0, T_d) <= 2).
L-need = sum lo + 3 [reserved triple] <= 4m:
- beta = 1: a normal corridor with lo = 4 keeps 3 code-0 L's after its single sweeper: a free packet, so
  L-need <= 4(m - 1) + 3.  Otherwise every normal lo <= 3: L-need <= 3(m - 1) + 3 + 3 = 3m + 3 <= 4m (m >= 3).
- beta = 2: lo_k = up(2, lambda_k) in {2, 3, 4}.  (i) A normal corridor with Delta = 0 and lambda in {0, 1}
  converts to startpk at no cost (x = 1, l = lo): free packet.  (ii) Otherwise every normal Delta = 0 corridor has
  lo = 2; two of them save 4 >= 3.  (iii) Otherwise at most one normal corridor has Delta = 0, so at least m - 3
  points k != d with Delta_k = 2 have a normal predecessor corridor k - 1 whose end block receives the two
  sweepers of corridor k: lo_{k-1} >= 3 gives a free block (lo - 2 + 2 >= 3), lo_{k-1} = 2 saves 2; with
  m - 3 >= 2 this is a free packet or a saving >= 4.  So L-need <= 4m for m >= 5.
- Home of the reserved triple (S9-2).  It needs a corridor with room Cmax - Cmin >= 3; rooms are multiples of 3,
  since Cmax = Cmin = T (mod 3).  The rule reserves a triple only in two cases.  (1) beta = 1 with every normal
  lo <= 3: such a corridor has Cmin = up(eta_k, T_k) <= min(3, eta_k + 2) (T_k in {0, 2}) and, at g >= 8,
  g + eta_k - eta_{k+1} >= 6 + eta_k, so room >= 6 + eta_k - 3 - (eta_k + 2) = 1, hence >= 3.  (2) beta = 2 in
  cases (ii) or (iii) with every receiver at lo = 2: those lo = 2 corridors have room >= 8 + eta_k - 2 - 2 -
  (eta_k + 2) = 2, hence >= 3.  (H's audit asserts that a home exists in every instance.)
- L = 0 mod 3, no core (S9-3).  There is no pre corridor; all m corridors are normal; R-need <= 3m.  The same
  packet analysis gives L-need <= 4m: beta = 1, a corridor with lo = 4 gives a free packet, otherwise L-need
  <= 3m + 3; beta = 2, cases (i)-(iii) as above, with m - 1 receiving corridors in (iii).  The word is the
  prefix followed directly by the zero-packet finisher (no circulation).  bo_core's rule8 handles this case, and
  so does H's audit.
Supplies: bad offsets, larger picture: v' >= (n - m)/2 >= 4m and n - m - v' >= (n - 3)/2 - (m - 1) >= (7m - 1)/2
>= 3m + 2 (n >= 9m, m >= 5).  Half-aligned offsets at gaps >= 9 (one picture): both supplies are
>= (10m - 3)/2 - m + 1 = 4m - 1/2, hence >= 4m (integers), and >= 3m + 2.

**Lemma S8.**  Under the rule, if m >= 5, all gaps >= 8, v' >= 4m and n - m - v' >= 3m + 2, all constraints of
Lemma C' hold.  (This is Theorem G'8; with the supply bounds it gives G8 and G2' for m >= 5.)

### 9.5 Pumping and the small cases

Lemma P holds verbatim for the core construction: +3 cells leave every residue, the plan, the kinds, the x's and
the core point unchanged; an L triple goes to an end block (for the pre corridor: three more sweepers, coverage +3),
an R triple to a run; the core condition is re-derived by Lemma K on the pumped instance; zero blocks only grow.
- G8, m <= 4: exhaustive_core.py, every derangement, gaps {8, 9, 10}^m, every bad b: 14 + 96 + 1,188 = 1,298
  instances (single-core scan), all certified.
- G2', m <= 4, gaps {9, 10, 11}^m: 12 + 72 + 972 = 1,056 certified.  G2 at gaps >= 8 for m <= 5, gaps {8, 9, 10}^m:
  12 + 72 + 972 + 14,256 = 15,312 certified.
- Lemma S8 itself (rule8, the single explicit choice, no fallback): bad G0 = 8, m = 5: 17,600; m = 6: 108,650 +
  108,650 + 110,240 = 327,540; half G0 = 9, m = 5: 14,256 -- all certified.
Proof of G8: m >= 5 by Lemmas S8, C'; m <= 4 by the exhaustive base and Lemma P; then F7.  G2' likewise.

### 9.6 Verification (every word replayed on the original lift: check_path, ell = ab - q, W = r(L), |word| = g(L) <= D(n))

Exhaustive (exhaustive_core.py; every derangement, every gap vector in [G0, G0 + 2]^m, every offset of the class):

| check | gaps | mode | instances | result |
|---|---|---|---|---|
| G8 base, m = 2, 3, 4 (results/exhC8_bad_m{2,3,4}.json) | {8,9,10} | rule (core scan) | 14 + 96 + 1,188 = 1,298 | all certified |
| Lemma S8 itself, bad, m = 5 (exhC8_bad_m5_rule8.json) | {8,9,10} | rule8, no fallback | 17,600 | all certified |
| Lemma S8 itself, bad, m = 6 (exhC8_bad_m6_rule8_s*.json) | {8,9,10} | rule8, no fallback | 108,650 + 108,650 + 110,240 = 327,540 | all certified |
| G2' base, m = 2, 3, 4 (exhC9_half_m*.json) | {9,10,11} | rule | 12 + 72 + 972 = 1,056 | all certified |
| Lemma S8, half, m = 5 (exhC9_half_m5_rule8.json) | {9,10,11} | rule8 | 14,256 | all certified |
| G2 at gaps >= 8, m = 2..6 (exhC8_half_m*.json) | {8,9,10} | rule | 12 + 72 + 972 + 14,256 + 257,580 = 272,892 | all certified |
| below the theorems: bad, m = 2..5 (exhC7_bad_*) | {7,8,9} | fast | 16 + 84 + 1,260 + 17,336 = 18,696 | all certified |
| below the theorems: half, m = 2..5 (exhC7_half_*) | {7,8,9} | fast | 12 + 72 + 972 + 14,256 = 15,312 | all certified |

By Lemma P the last four rows also PROVE: G2 at gaps >= 8 for m <= 6, and both G8 and G2 at gaps >= 7 for m <= 5.

Random (batch_core.py; results/cb_*.jsonl and core_g*.jsonl; aggregate.py):

| batch | offsets | gaps | mode | instances | certified |
|---|---|---|---|---|---|
| rand, k1heavy, fwd, bwd, local, fwdblocks (m 5..30); mixed, pairs, long (m 5..16) | bad | exactly 8 | rule8 | 3,320 | 3,320 |
| pairs | bad | 8, half of them exactly | rule8 | 323 | 323 |
| mixed, m 20..45 (n <= 405, <= 13 cycles) | bad | exactly 8 | rule8 | 50 | 50 |
| mixed (bad); mixed, pairs (half) | both | exactly 9 | rule8 | 272 + 700 | 972 |
| rand, pairs, mixed (m <= 16) | bad | exactly 8 | rule (scan) | 1,200 | 1,200 |
| random patterns / phases / shifts / core points / variants first (Lemma C' stress) | bad | exactly 8 | random | 800 | 800 |
| mixed, pairs, m <= 30 | half | 8, half of them exactly (exactly 8 gives n = 0 mod 3: no half-aligned offset) | fast | 800 | 800 |
| rand (rule), mixed, pairs (fast) | bad | exactly 7 | rule / fast | 204 + 270 + 254 | 728 |
| rand, mixed | bad | exactly 6 | fast | 241 + 244 | 485 |
| rand | bad | exactly 5 | fast | 400 | 344 (failures: normal corridors need g >= 6, constraint (b)) |

Every certified row: check_path on the original lift, ell(w) = ab - q (and q against ORDER_DEFICIT's formula),
3|word| = L + W, W = r(L) = 2 (L mod 3), |word| = g(L) <= D(n); zero-slack instances (B = W) occur at gaps 7 and 6.
Codex's multi_core_word re-checks every core condition and the final identity inside each word.

### 9.7 Limits

- G0 = 7: the L-supply of the larger picture is only >= 3.5m against a worst-case L-need of 4m (every lambda = 1
  with hops, or beta = 2 with every lambda = 1 and few beta-points), so the counting cannot reach 7.  Proved only
  for m <= 5 (exhaustive {7,8,9}^m + Lemma P); measured for larger m (728 at gaps exactly 7, 485 at exactly 6,
  no failure); gaps 5 fail (a normal corridor needs g >= 6 in the worst case).
- Half-aligned offsets at gaps 8 with m >= 7: one picture, L-supply >= (9m - 3)/2 - m + 1 = 3.5m - 1/2 only;
  proved for m <= 6 (exhaustive), measured for m <= 30 (800 near-8, no failure).  d4 <= D(n) holds there by
  Theorem A'' in any case.
- Doubly aligned offsets (3 | a and 3 | b): no transport in either picture; Theorem A'' gives d4 <= D(n).

Files (Part II): bo_core.py (constructor; modes rule / rule8 / fast / search / random), batch_core.py,
exhaustive_core.py, run_core_exh.sh, run_core_batches.sh, run_core_batches2.sh, run_core_batches3.sh,
run_core_exh7.sh, patch_core1.py / patch_core2.py (applied edits), results/exhC*_*.json, results/cb_*.jsonl,
results/core_*.jsonl.  H5 re-check (section 4): verify_H5.py, check_m2_bases.py, check_n22.py, run_H5.sh,
results/H5_*.json.  S9-1 identity: check_s9_1.py.
