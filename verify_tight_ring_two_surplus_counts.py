"""Count the physical boards of prescribed two-surplus lifts, independently of interval generation."""
from itertools import combinations, combinations_with_replacement
from math import comb


def counts(n,m):
    k=n-m
    assert 4<=m<=k
    rooted=n*comb(k+1,m-1)
    double=(m-3)*rooted
    assert double%2==0
    peak=n*comb(k-1,m-1)
    return double//2,rooted,4*peak,3*peak


def both_orientations(n,min_difference):
    assert min_difference>=5
    rows=[counts(n,m) for m in range(4,(n-min_difference)//2+1)]
    return 2*sum(sum(row[:3]) for row in rows),2*sum(row[3] for row in rows)


def count_targets(n,m):
    """Place negative targets literally, then count strict bijections to the remaining targets."""
    k=n-m
    total=disordered=0
    sites=set(range(n))
    def increasing(values):
        return all(a<b for a,b in zip(values,values[1:]+[values[0]+n]))
    for positives in combinations(range(n),m):
        negatives=sorted(sites.difference(positives))
        for x,y in combinations_with_replacement(negatives,2):
            neg_targets=[i-1-(i==x)-(i==y) for i in negatives]
            used={i%n for i in neg_targets}
            if len(used)!=k:continue
            targets=sites-used
            nonordered=not increasing(neg_targets)
            def finish(j,free,left,assigned):
                if j==m:
                    if left:return 0,0
                    return 1,int(nonordered or not increasing(assigned))
                who=positives[j]
                all_count=bad=0
                for target in free:
                    travel=(target-who)%n
                    if not 0<travel<=left-(m-j-1):continue
                    a,b=finish(j+1,free-{target},left-travel,assigned+[who+travel])
                    all_count+=a
                    bad+=b
                return all_count,bad
            a,b=finish(0,targets,k+2,[])
            total+=a
            disordered+=b
    return total,disordered


def run():
    checked=0
    for n in range(8,15):
        for m in range(4,n//2+1):
            a,b,c,h=counts(n,m)
            assert count_targets(n,m)==(a+b+c,h),(n,m)
            checked+=a+b+c
    print('Literal low-size physical realizations',checked)
    for d in (12,13,14):
        print('At 100 sites, difference at least',d,'all boards and disordered boards',*both_orientations(100,d))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    run()
