"""Rational interval proof of the improved unrestricted asymptotic coefficient."""

from fractions import Fraction as Q


def bound_cell(lo, hi, delta):
    """Return an upper bound for normalized 3*d-T, or None for an empty cell."""
    fixed_hi = Q(1)
    fixed_lo = Q(1,5)
    for _ in range(3):
        if lo*lo > 3*fixed_hi*delta:
            return None
        lam = 1-hi/fixed_lo
        assert 0 < lam <= 1
        # Equation (476), and separately the positive 2*lambda*z term before (468).
        indicators = 12*delta/lam
        h_lo = max(0, lo-3*delta/lam)
        runs = 4*hi+2*indicators
        removed = 3*hi
        empty = 12*delta+4*runs+7*removed
        adjacent = 6*delta+2*indicators+58*runs
        # Both counts are normalized by the circumference.
        shared = Q(3)
        if h_lo:
            shared = min(shared, (6*fixed_hi*delta-2*lo*lo)/h_lo)
        empty = min(empty, shared)
        adjacent = min(adjacent, shared/2)
        fixed_hi = min(fixed_hi, (1+adjacent)/2)
        fixed_lo = max(fixed_lo, (1-empty)/2)
        if fixed_lo > fixed_hi:
            return None
    # A unit of empty-gap count has greater payoff per unit of the shared constraint.
    priced_empty = min(empty, shared)
    priced_adjacent = min(adjacent, (shared-priced_empty)/2)
    return (Q(5,8) + Q(13,8)*priced_adjacent + Q(11,8)*priced_empty
            + Q(19,6)*runs + Q(3,4)*hi + Q(53,12)*removed)


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    epsilon = Q(1,2_500_000)
    delta = 3*epsilon
    step = Q(1,5_000_000)
    # u^2 <= 3*F*delta <= 3*delta.
    cells = 0
    worst = (Q(-1), -1)
    while (cells*step)**2 <= 3*delta:
        upper = bound_cell(cells*step, (cells+1)*step, delta)
        if upper is not None:
            worst = max(worst, (upper, cells))
        cells += 1
    surplus = Q(2,3)-delta-worst[0]
    assert surplus > Q(4,10000)
    assert worst[1] == 419 and cells == 9487
    print(f'{cells:,} rational cells. The largest upper bound occurs in cell {worst[1]}.')
    print(f'3*d-T divided by n is below 2/3-3/{epsilon.denominator:,} '
          f'by more than 1/2500 (computed margin {float(surplus):.9f}).')
    print(f'The limsup coefficient is at most 2/9 - 1/{epsilon.denominator:,}.')


if __name__ == '__main__':
    main()
