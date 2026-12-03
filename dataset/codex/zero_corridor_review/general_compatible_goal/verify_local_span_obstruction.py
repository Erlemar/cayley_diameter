"""Check the finite internal-packet obstruction by literal periodic codes."""

from itertools import permutations
from pathlib import Path
import json
import sys

sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from verify_zero_corridor import literal_code


def main():
    cases,goals = 0,0
    for M in (6,9,12):
        n = 2*M
        source = tuple(i-M if i%2==0 else i+M for i in range(n))
        initial = literal_code(source)
        assert initial==[0,M]*M
        assert sum(source)==n*(n-1)//2
        assert max(source[i]-i for i in range(n))-min(source[i]-i for i in range(n))==n
        external = {}
        for i,target in enumerate(source[:6]):
            internal = sum(target>x for x in source[i+1:6])
            external[target] = initial[i]-internal
        assert [external[source[i]] for i in (1,3,5)]==[M-2,M-1,M]
        assert all(external[source[i]]==0 for i in (0,2,4))
        for local in permutations(source[:6]):
            state = local+source[6:]
            code = literal_code(state)
            assert code[6:]==initial[6:]
            expected = [external[target]+sum(target>x for x in local[i+1:])
                        for i,target in enumerate(local)]
            assert code[:6]==expected
            packet = any(code[i:i+3]==[0,0,0] for i in range(4))
            compatible = all(c%3==0 for c in code)
            goals += packet and compatible
            cases += 1
    assert goals==0
    report = dict(complete=True,local_permutations=cases,positive_levels=[6,9,12],
                  compatible_internal_packet_goals=goals,
                  verification='full literal periodic inversion codes',
                  scope='six-cell internal packet obstruction; global W6 bound not refuted')
    here = Path(__file__).resolve().parent
    (here/'local_span_obstruction_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report))


if __name__=='__main__':
    main()
