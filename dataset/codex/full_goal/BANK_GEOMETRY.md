# Constructive bank-language closure with 144 physical source obligations

This proves a conditional language and phase-composition theorem. The
remaining six-tile sorting words, their exact source quotas, budgets and
uniform height domains are still needed. It is not the full diameter proof.

Let an even cyclic word of length at least four have alphabet I,A,B,C
and contain at least one I. I has parity zero; A,B,C have parity one.
A normal tile changes bank parity by its word parity. Let
E={ABCC,BAAB,BACC,BBBC,BBCC,CBCC}. Use these roles:

- I-leading pairs with charged own parity, plus the terminal II zero role.
- I-leading quads with zero own parity, accepting each compatible following
  bank by the existing normal anchor's phase A followed by phase B.
- OI terminal pairs with charged own and zero following parity.
- O-leading noncritical quads with either parity; E quads with both banks zero.
- E·XY six-tiles with charged own parity and the corresponding following parity.
- One four-letter anchor with own bank zero. A normal anchor uses following
  word parity and excludes BAII/BICC. A special anchor uses the opposite
  following parity and has no exclusions.

The anchor is special exactly when the whole word has odd parity.
Choose a cut immediately after an I. A suitable normal anchor exists:
if its first four letters are BAII, its first internal I is followed
by I, whose after-I cut starts with I and is not excluded. If they
are BICC, the internal I is followed by C, whose cut starts with C
and is not excluded. For a special anchor any after-I cut works.
The remaining even-length row ends in I.

Start that row in the following parity of the anchor. At an I with
own parity zero and at least four letters remaining, use a quad reset.
At a charged-owned I use a pair. At an O use a quad unless its first
four letters lie in E and the current parity is charged; then use six or the two-quad macro below.
An E prefix is impossible when only four letters remain, since the
row ends in I. The last pair is II or OI. Ending in zero forces II
zero-to-zero or OI charged-to-zero. Every selected role is available
in the abstract table, and the anchor event makes the final parity zero.
This is an all-length constructive proof, without a clause-state search.
Pure all-O words use the separately proved ALL_ODD_BUCKET_SWAPS theorem.

A critical prefix followed by AA,AC,BC or CA uses an eight-letter
macro instead of a new six-tile. There are two further letters yz:
the sixth letter is odd, while the remaining row ends in I. The second
quad S·yz, for S in {AA,AC,BC,CA}, always supplies an OWN phase in {1,2}
for every compatible following bank. Every critical first quad accepts
both of those receiving phases. Thus E·S·yz is composed from two old
quads, with an actual intermediate phase and the same telescoping
source quota and cost potential. The two-quads act in the ordinary
backwards tile order. The direct frozen-table audit checks all 864
compatible macro columns; no parity-only identification is used.

The refined greedy rule uses this macro whenever applicable, and six
otherwise. A six-tile is selected only with charged OWN parity, so only
144 concrete receiving columns are required:

- 108 even-word columns: six E prefixes, the six remaining even suffixes
  II,AB,BA,BB,CB,CC, and three charged receiving banks.
- 36 odd-word columns: six E prefixes, six mixed suffix pairs,
  and the zero receiving bank.

A charged own bank may be any of Z1,Z2,Z3. Each receiving column must
have an actual kernel; equal bank inventory or potential alone does
not justify identifying the phases.

The state rule eliminates the two artificial pair roles IB/IC receiving
Z3 and emitting Z0. Every nonterminal zero-owned I uses a four reset.
A charged I pair is II receiving a charged following bank, or IA/IB/IC
receiving the unique zero bank. The terminal I-start pair is II with
both banks zero. All these concrete pair columns already exist. No
fake-pair merge and no restriction to Z1/Z2 output is required.

For an I quad reset, concatenate the existing anchor's phase A and B.
Phase A operates inside the raw block and creates its zero header;
phase B excludes that header and consumes the prepared following bank.
Their concatenation is therefore a valid early kernel with the same
source and budget. I-leading anchors avoid both B-leading exceptions.
Existing noncritical O quads are input-complete as well.

Lift the parity tiling backwards, starting with the anchor's own Z0.
At each tile the following concrete bank is known. Its required
receiving column supplies some own bank of the specified parity.
The preceding normal role accepts that bank. This reaches the chosen
four-letter anchor, which accepts every compatible following phase
and resets to Z0. The already-proved bank inventory and cost-potential
ledgers then telescope. All old interfaces were checked directly
against the frozen table; only the new 144 six columns remain.

Small heights are separated from abstract closure. At six letters
(n=18), the four-anchor leaves only a terminal pair; no six-tile is
needed. All 3,367 I-containing words have a concrete schedule at h9,
using the checked four-letter anchors and exact terminal pair roles.
At eight letters (n=24) no critical six-tile occurs either.
At ten (n=30), a selected critical six-tile can only be terminal E·OI:
E·II has current parity zero and uses quad+pair. The eighteen needed
zero-receiving rows are EAI,EBI,ECI. Sixteen are old-row compositions;
CBCCAI and CBCCCI now have source-valid words at h9 and h6 respectively.
Larger six-row height domains still require their own certificates.

The geometric proof therefore supplies the small family gates through
the existing bank-composition theorem, while larger six-column obligations
remain open. It does not declare arbitrary permutations or all sizes of
the physical diameter theorem covered.

bank_geometry.py constructs the tiling. Its edge checker removes the
artificial pair rows and unused zero-owned six rows from the bank agent's
abstract table before verification. It checks every I-containing word
of lengths four,six,eight and 1,000 additional long words: 63,517 checks.
It separately scans existing concrete phase columns in the frozen table.
The table SHA256 is
48d09c252fd3e3ce90d587809db8f1273c77153e66ed9bf953d56008b1d89559.
The report additionally checks the 864 actual two-quad macro columns.
The verification report distinguishes this conditional language proof
from any physical kernel or complete diameter certificate.
