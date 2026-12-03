# Literature checked against the actual generator set

The goal uses all wrapped rotations of four consecutive cyclic cells
by one step, with inverses included, on S_n. The exact upper bound is
`ceil((floor(n^2/4)+2)/3)` for `n=9` and `n>=11`.

The recovered general-K theorem concerns the distance of one reversal
permutation. Its all-size arc construction does not imply a graph diameter
upper bound for arbitrary inputs.

The public paper CayleyPy Growth (arXiv 2509.19162) explicitly distinguishes
`consecutive_k_cycles` from `wrapped_k_cycles`; in the loaded table the
wrapped four-cycle diameter entries are unknown. This is contextual
evidence, not a proof that no later theorem exists.

The web record for CayleyPy-4 Conjecture 11 is a refutation in the
**nonwrapping** graph. At six cells its generators are the rotations on
0123, 1234, 2345 and their inverses. It refutes the proposed formula
`n(n-1)/6-1`, using the six-cell reversal. It is not this wrapped graph,
this formula or this size domain. The independent tiny-ball check and
scope record are in `../general_induction_goal/nonwrapping_n6_ball4.json`
and `literature_lead_scope.json`.

The recovered Four-Cycle Sorting paper concerns comparison queries.
Circular Sorting concerns adjacent swaps up to rotation. Neither
establishes the fixed-target wrapped K=4 diameter bound.

Sources: https://arxiv.org/abs/2509.19162,
https://arxiv.org/abs/2603.22195,
https://www.trureturing.org/research/chervov-2026-cayleypy4-conjecture-eleven-refutation/.
The paper text and generator definitions were checked; a title or search
excerpt alone was not treated as a matching theorem.
