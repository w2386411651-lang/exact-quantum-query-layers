"""Check all label tables on 2T+1 of the 2T+2 layers, n=2T+1."""
from math import comb, lcm
from collections import defaultdict
import json


def half(values):
    totals = [0]
    for value in values:
        totals.extend([t+value for t in totals])
    return totals


def table(T,u):
    # l=weight-T, with l=u the unspecified weight and l=0 labelled zero.
    scale2 = lcm(*range(1,T+3))
    points = [l for l in range(-T,T+2) if l not in (0,u)]
    scale = lcm(*range(1,T+2))
    c = {l:(-1 if l%2 else 1)*comb(2*T+1,T+l) for l in range(-T,T+2)}
    vec = [c[l]*(l-u)*(scale//l) for l in points]
    sums = defaultdict(list)
    for m,val in enumerate(half(vec[:T])):
        sums[val].append(m)
    passed = good = 0
    survivors = []
    for n,val in enumerate(half(vec[T:])):
        for m in sums.get(-val,()):
            mask = (n<<T)+m
            if not mask:
                continue
            passed+=1
            A = [l for i,l in enumerate(points) if mask&(1<<i)]
            # Full-grid divided difference of order 2T+1 vanishes.
            num = -sum(c[l] for l in A)
            den = c[u]
            if num*den<=0 or abs(num)>=abs(den):continue
            good+=1
            if u!=1:
                zero = A if 1 not in A else [l for l in points+[0] if l not in A]
                if sum(c[l]*(l-u)*(scale//(l-1)) for l in zero): continue
            survivors.append(A)
    # Expanded central strip forces label zero at -1. The highest
    # index is absent from P, so P'(-1) must vanish as well.
    final = [A for A in survivors if -1 not in A and
             sum(c[l]*(l-u)*(scale2//(l+1)) for l in A)==0]
    return dict(gap=u,first=passed,strict=good,survivors=survivors,final=final)


def run(T):
    tables = [table(T,u) for u in range(1,T+2)]
    return dict(T=T,raw=(T+1)*(4**T-1),first=sum(t['first'] for t in tables),
                strict=sum(t['strict'] for t in tables),
                after_both=sum(len(t['survivors']) for t in tables),
                final=sum(len(t["final"]) for t in tables),remaining=[t for t in tables if t['survivors']])


if __name__=='__main__':
    data = [run(T) for T in range(1,13)]
    if any(row["final"] for row in data): raise ArithmeticError("unresolved small table")
    print(json.dumps(data,indent=2))
