"""Direct Lagrange checks for the two smallest nontrivial minority counts."""
from fractions import Fraction as F
from math import prod
from collections import Counter
import json


def run(v):
    stats = Counter()
    excluded=[]
    for m in range(7,36):
        L=m-(7-v)
        for a in range(1,L+1):
            for b in (range(1,a) if v==3 else [0]):
                A=[-a,a]+([0] if b else [])
                B=[-b,b] if b else [0]
                S=A+B+[x for h in range(L+1,m+1) for x in (-h,h)]
                assert len(set(S))==len(S)==13
                def base(r,x):
                    return prod(x-t for t in S if t!=r)
                def dot(r,x):
                    return sum(prod(x-t for t in S if t!=r and t!=s) for s in S if s!=r)
                def P(x):
                    return sum(F(base(r,x),base(r,r)) for r in A)
                def diff(x):
                    return sum(F(dot(r,x),base(r,r)) for r in A)
                stats['cases']+=1
                if any(not 0<=P(x)<=1 for x in range(L+1)):
                    continue
                stats['grid']+=1
                if any(diff(x) for x in A+B if abs(x)<=m-6):
                    continue
                stats['stationary']+=1
                assert m==7 and 2 in A+B
                w1=prod(h*h-1 for h in range(2,8))
                dw2=-4*prod(h*h-4 for h in range(3,8))
                val=1-P(1) if 2 in A else P(1)
                dval=-diff(2) if 2 in A else diff(2)
                last=dval*F(w1,dw2)
                assert last<0
                excluded.append(dict(m=m,A=sorted(A),B=sorted(B),U1=str(val),last=str(last)))
    assert stats['stationary']==len(excluded)==1
    return dict(stats=stats,excluded=excluded)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Do not disable assertions.")
    print(json.dumps({v:run(v) for v in (2,3)},indent=2))
