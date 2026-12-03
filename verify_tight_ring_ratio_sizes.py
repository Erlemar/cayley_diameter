"""Check the additional sizes in the physical 17/22 population-ratio theorem."""
from pathlib import Path

from verify_tight_ring_offset_tiles import add_bounds, equal_residue_tables, population_filter
from verify_tight_ring_ordered_tiles import get_profiles, load_charts, read_chart_file


def verify():
    profiles = get_profiles()
    expected = {
        55: {(32,23,32,(0,2)), (32,23,34,(0,))},
        57: {(24,33,33,(0,)), (33,24,33,(0,))},
        59: {(34,25,34,(0,))},
    }
    for n, cases in expected.items():
        assert population_filter(profiles,n) == cases
    above_minimum = {row for rows in expected.values() for row in rows if row[2] > max(row[:2])}
    assert above_minimum == {(32,23,34,(0,))}
    charts = load_charts()
    charts.update(read_chart_file(Path(__file__).with_name('tight_ring_offset_tiles.txt.gz')))
    local, _ = equal_residue_tables(charts)
    quotas = (5,6,6,6)
    tables = [{(t,z): excess for (q,t,z),excess in local.items() if q == quota}
              for quota in quotas]
    assert sum(quotas) == 23 and len(quotas)*2 < 23
    charge = add_bounds(tables,2,11)
    assert charge == 14 and (23*32+charge)//3 == 250
    print('Physical cap at sizes 55, 57 and 59. Constant-residue ceiling at 55 is 250.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
