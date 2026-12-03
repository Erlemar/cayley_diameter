"""Count unrestricted and low-crossing diagrams with no central closed arc."""
from functools import lru_cache
from itertools import permutations
from math import factorial

from verify_connected_crossing_layers import distributions
from verify_fixed_label_bound import q_value
from verify_twentyone_one_crossing import closed_interval


def powers(rows,cap):
    @lru_cache(None)
    def coefficient(copies,size,degree):
        if not copies:
            return int(size==degree==0)
        return sum(rows[s][j]*coefficient(copies-1,size-s,degree-j)
                   for s in range(size+1) for j in range(min(cap,degree)+1) if rows[s][j])
    return coefficient


def connected(rows):
    cap=len(rows[0])-1
    p=powers(rows,cap)
    result=[[0]*(cap+1)]
    for n in range(1,len(rows)):
        result.append([rows[n][d]-sum(result[k][j]*p(2*k,n-k,d-j)
                                      for k in range(1,n) for j in range(d+1) if result[k][j])
                       for d in range(cap+1)])
        assert min(result[-1])>=0
    return result


def avoid(cores,low,high):
    cap=len(cores[0])-1
    root=[[1]+[0]*cap]
    primitive=[[0]*(cap+1)]
    p=powers(root,cap)
    for n in range(1,len(cores)):
        primitive.append([sum(cores[k][j]*p(2*k-1,n-k,d-j)
                              for k in range(1,n+1) for j in range(d+1) if cores[k][j])
                          for d in range(cap+1)])

        def concatenate(marks,weights):
            x=marks[-1]
            if x==n:
                return weights
            total=[0]*(cap+1)
            for y in range(x+1,n+1):
                if any(low<=y-j<=high for j in marks):
                    continue
                ways=primitive[y-x]
                next_weights=[sum(weights[j]*ways[d-j] for j in range(d+1)) for d in range(cap+1)]
                if any(next_weights):
                    for j,v in enumerate(concatenate((*marks,y),next_weights)):
                        total[j]+=v
            return total

        root.append(concatenate((0,),[1]+[0]*cap))
    return root


def run():
    scores=distributions(21)
    low=connected([scores[j] for j in range(22)])
    all_orders=connected([[factorial(j)] for j in range(22)])
    for n in range(3,9):
        a=(n+2)//3
        exact=[0]*4
        total=0
        for p in permutations(range(n)):
            pairs=[(2*i,(2*y-1)%(2*n)) for i,y in enumerate(p)]
            if any(closed_interval(pairs,j,2*w,2*n) for j in range(2*n) for w in range(a,n-a+1)):
                continue
            g=q_value(p)-sum(y>i for i,y in enumerate(p))
            if g<=3:
                exact[g]+=1
            total+=1
        assert avoid(low[:n+1],a,n-a)[-1]==exact
        assert avoid(all_orders[:n+1],a,n-a)[-1]==[total]
    outside=avoid(low,8,13)[21]
    assert outside[1]==26523982380
    for j,v in enumerate(outside):
        print('Crossing score',j,'with central closed arc',scores[21][j]-v,'without',v,flush=True)
    remaining=avoid(all_orders,8,13)[21][0]
    print('All 21-site permutations, with central closed arc',factorial(21)-remaining,'without',remaining,flush=True)
    return outside,remaining


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    run()
