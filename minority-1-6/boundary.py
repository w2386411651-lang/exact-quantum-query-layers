"""Exact checks for minority count three. No unbounded loops."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,prod
from collections import Counter
import json

def short():
    s = Counter()
    rest = []
    for m in range(4,9):
        inner = set(range(1-m,m))
        for A in combinations(sorted(inner),3):
            for B in combinations(sorted(inner-set(A)),2):
                if not (min(A)<min(B) and max(B)<max(A) and sum(A)==sum(B)):
                    continue
                s["raw"]+=1
                S = A+B+(-m,m)
                def P(x):
                    return sum(F(prod(x-y for y in S if y!=a),
                                 prod(a-y for y in S if y!=a)) for a in A)
                def diff(x):
                    return sum(F(sum(prod(x-y for y in S if y!=a and y!=t)
                                     for t in S if t!=a),
                                 prod(a-y for y in S if y!=a)) for a in A)
                if any(not 0<=P(i)<=1 for i in inner):
                    continue
                s["grid"]+=1
                if any(diff(i) for i in S if abs(i)<=m-3):
                    continue
                s["derivative"]+=1
                rest.append((m,A,B))
    return s,rest

def boundary():
    results=[]
    for L in range(3,9):
        for b in range(1,L):
            y=L**2-b**2
            if 2*b*b>=L*L or y>4*L+2:
                continue
            target=F(b**4,y*y)
            low=F(1,comb(2*L,L))
            def ratio(d):
                m=L+d
                return low*F(comb(m+L,L),comb(m,L))
            assert ratio(2)==F(prod(h*h-L*L for h in (L+1,L+2)),((L+1)*(L+2))**2)
            if target<=low:
                results.append([L,b,"limit"])
            elif target>ratio(2):
                results.append([L,b,"at 2"])
            else:
                for d in range(2,10001):
                    if ratio(d)<target:
                        assert d>2 and ratio(d-1)>target,(L,b,d)
                        results.append([L,b,d-1,d])
                        break
                else:
                    raise ArithmeticError((L,b))
    return results

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Require assertions.")
    print(json.dumps(dict(short=short(),boundary=boundary())))
