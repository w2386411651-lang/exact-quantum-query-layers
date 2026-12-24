"""Exact finite part of the four-minority argument, L=4,...,10.

The proof supplies the monotone limit for each fixed geometry.  No
predetermined cutoff is used to decide whether a d is still admissible.
"""
from collections import Counter
from fractions import Fraction as Q
from math import factorial, prod
import json


def initial(L):
    for a,c in [(L,i) for i in range(1,L)]+[(L-1,L-2)]:
        for b in range(1,a):
            if b!=c:
                yield a,c,b


def inspect(L,d,a,c,b,val):
    A,B,C=a*a,b*b,c*c
    grid=[h*h for h in range(L+1,L+d+1)]
    def W(t):
        return prod(k-t for k in grid)
    def G(t):
        return t*W(t)*(L*L-t)*((L-1)**2-t)
    def F(t):
        return Q(t*(t-B)**2*W(t), A*(A-B)**2*W(A))
    assert val==F(C)
    gamma=(1-val)/G(C) if b==L-1 else Q(0)
    assert gamma>=0
    def P(t):
        return F(t)+gamma*G(t)
    assert P(B)==P(0)==0 and P(C)==P(A)==1
    row=dict(L=L,d=d,a=a,c=c,b=b,F_at_c=str(val))
    for x in range(1,L+1):
        p=P(x*x)
        if not 0<=p<=1:
            return dict(**row,rejected='grid',x=x,value=str(p))
    # Evaluate the low part at zero by Lagrange interpolation.
    low=sum(Q(A*A*C*C,(k-A)**2*(k-C)**2)
            *prod(Q(j,j-k) for j in grid if j!=k) for k in grid)
    if low>1:
        return dict(**row,rejected='low',value=str(low))
    # These cases have no contribution from the level d+2 to R.
    assert c<=L-2 and b==L-1 and a==L
    dp=(Q(1,C)+2*val/(C-B)-sum(Q(1,k-C) for k in grid)
        -(1-val)*(Q(1,L*L-C)+Q(1,(L-1)**2-C)))
    # Independent direct product-rule calculation at t=c^2.
    def derivative(roots):
        return -sum(prod(v-C for j,v in enumerate(roots) if j!=i)
                    for i in range(len(roots)))
    direct=(-Q(derivative([0,B,B]+grid), A*(A-B)**2*W(A))
            -gamma*derivative([0,L*L,(L-1)**2]+grid))
    assert dp==direct
    assert (c==L-2 and dp<0) or (c<L-2 and dp!=0)
    return dict(**row,rejected='slope',value=str(dp))


def run():
    results=[]
    survivors=[]
    total=Counter()
    for L in range(4,11):
        stats=Counter()
        stop=0
        for a,c,b in initial(L):
            stats['geometries']+=1
            val=Q(c*c*(c*c-b*b)**2,a*a*(a*a-b*b)**2)
            limit=val*Q(factorial(L-a)*factorial(L+a),
                        factorial(L-c)*factorial(L+c))
            if limit<=1:
                assert b!=L-1
                stats['limit']+=1
                continue
            h=L
            while True:
                h+=1
                val*=Q(h*h-c*c,h*h-a*a)
                assert val<limit
                if val>1:
                    stop=max(stop,h-L)
                    break
                if val<1 and b!=L-1:
                    continue
                stats['exact' if val==1 else 'extra']+=1
                row=inspect(L,h-L,a,c,b,val)
                stats[row['rejected']]+=1
                survivors.append(row)
        assert stats['geometries']==(L-2)*(L-1)+L-3
        results.append(dict(L=L,first_over_max=stop,**stats))
        total.update(stats)
    assert total['grid']+total['low']+total['slope']==len(survivors)
    assert total['exact']+total['extra']==len(survivors)
    return dict(complete=True,totals=dict(total),by_L=results,candidates=survivors)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    print(json.dumps(run(),indent=2))
