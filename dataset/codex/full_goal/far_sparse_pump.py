"""Reuse one refereed sparse base plan at farther offsets with fixed choices.

The reviewed corridor helpers are bundled with exact origin hashes.
This never searches for a new target plan.
"""

from copy import deepcopy
from pathlib import Path
import sys

sys.dont_write_bytecode = True
CLAUDE = Path('/home/artgor/cayley/diameter_claude_2026_11_20/agents/G_bad_offset_general')
BUNDLED = Path(__file__).resolve().parent / 'far_sparse_helpers'
sys.path.insert(0, str(BUNDLED))
import frozen_bo_core as bo_core


def far_sparse_word(tau, b, gaps):
    tau, gaps = tuple(tau), tuple(gaps)
    m, n = len(tau), len(tau) + sum(gaps)
    a = n - b
    if m not in (2, 3, 4) or min(gaps) < 8 or b % 3 == 0 or a % 3 == 0:
        raise ValueError('Use 2..4 marked points, all gaps at least8, both offset sides nonaligned')
    base_gaps = tuple(8 + (g - 8) % 3 for g in gaps)
    base_n = m + sum(base_gaps)
    base_offsets = [x for x in range(1, base_n)
                    if abs(base_n - 2 * x) <= 3 and x % 3 == b % 3
                    and x <= b and base_n - x <= a]
    if not base_offsets:
        raise ValueError('The target is outside the explicit sparse pumping envelope')
    b0 = min(base_offsets, key=lambda x: (abs(base_n - 2 * x), x))
    base_a = base_n - b0
    last_error = None
    for picture in ('direct', 'mirror'):
        if picture == 'direct':
            base_tau, picture_gaps, picture_b = tau, base_gaps, b0
            target_tau, target_gaps, target_b = tau, gaps, b
        else:
            base_tau, picture_gaps = bo_core.mirror_config(tau, base_gaps)
            target_tau, target_gaps = bo_core.mirror_config(tau, gaps)
            picture_b, target_b = base_a, a
        try:
            _, _, _, _, _, choice = bo_core.try_picture(
                base_tau, picture_b, picture_gaps, None, 60, 'rule')
        except (bo_core.SpaceError, bo_core.PlanError) as error:
            last_error = error
            continue
        break
    else:
        raise RuntimeError('Refereed sparse base unexpectedly failed: ' + str(last_error))
    target = bo_core.problem_any(target_tau, target_b, target_gaps)
    plan = bo_core.plan(target, deepcopy(choice))
    counts, C, arrangement, plan = bo_core.arrange(target, plan, None)
    source, word, waste, prefix_moves = bo_core.execute(target, plan, arrangement)
    if picture == 'mirror':
        source = bo_core.mirror_lift(source)
        word = bo_core.mirror_word(word, n)
    return dict(source=source, path=word, moves=len(word), waste=waste,
                tau=tau, gaps=gaps, n=n, b=b, a=a,
                base_gaps=base_gaps, base_n=base_n, base_b=b0,
                added_L_triples=(b - b0) // 3,
                added_R_triples=(a - base_a) // 3,
                fixed_picture=picture, fixed_base_choice=choice,
                normalization_moves=prefix_moves,
                scope='one fixed sparse base plan; arbitrary offset pumping inside its explicit envelope')
