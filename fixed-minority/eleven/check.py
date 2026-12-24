"""Exact necessary tests for T=5 on 11 promised layers. Python 3.12, stdlib."""
from itertools import combinations
from collections import Counter
from math import prod,comb
from fractions import Fraction as F
import json

def V(A,x):
    return prod(x-a for a in A)

def low(n,E,A):
    # H interpolates U_A(x)^(-2) on E. Require degree <= len(E)-2.
    den=[V(A,x)**2*V(tuple(y for y in E if y!=x),x) for x in E]
    p=abs(prod(den))
    coef=[p//z for z in den]
    if sum(coef):return None
    rows=[[y for y in E if y!=x] for x in E]
    G=[sum(c*V(R,t) for R,c in zip(rows,coef))*V(A,t)**2 for t in range(n+1)]
    assert all(G[x]==p for x in E)
    return G,p

def bound(n,A,B,w,ii):
    # All j>d are forced zero on the nearer peak by counting roots.
    fn=lambda z:w[z]*V(B,z)**2
    left=A[0]; right=A[-1]
    a=left if left<=n-right else right
    b=right if left<=n-right else left
    m=fn(a)
    assert m
    if min(b,n-b)<=min(a,n-a)+1 and fn(b)!=m:return False
    return all(fn(x)<=m for x in ii)

def stationary(n,A,Z):
    fixed=A+Z
    assert len(set(fixed))==len(fixed)==11
    for X,Y in [(A,Z),(Z,A)]:
        terms=[(y,V(tuple(i for i in fixed if i!=y),y)) for y in Y]
        for x in X:
            if 5<=x<=n-5:
                den=[(x-y)*h for y,h in terms]
                m=prod(den)
                if sum(m//z for z in den):return False
    return True

def last_term(n,A,Z):
    # U vanishes at 4. Its first four nonconstant-weight components
    # and its unweighted component have zero derivative there.
    assert (4 in A) != (4 in Z)
    out=0 if 4 in A else 1
    ones=Z if out==0 else A
    S=A+Z
    P={i:V(tuple(y for y in S if y!=i),i) for i in S}
    derivative=sum(F(P[4],(4-x)*P[x]) for x in ones)
    U5=sum(F(V(tuple(y for y in S if y!=x),5),P[x]) for x in ones)
    w5=prod((5-j)*(n-5-j) for j in range(5))
    dw4=(n-8)*prod((4-j)*(n-4-j) for j in range(4))
    last=derivative*w5/dw4
    assert 0<=U5<=1 and not (0<=last<=U5), (n,A,Z,last,U5)
    return dict(n=n,A=list(A),Z=sorted(Z),output=out,U5=str(U5),last=str(last))

def screen(n,v):
    d=6-v
    E=(*range(d),*range(n-d+1,n+1))
    w=[prod((x-t)*(n-x-t) for t in range(d)) for x in range(n+1)]
    ii=sorted(range(d,n-d+1),key=lambda x:min(x,n-x))
    stats=Counter()
    left=[]
    for A in combinations(range(d,n-d+1),v):
        k=comb(A[-1]-A[0]+1-v,v-1)
        if not k: continue
        stats['endpoint_tables']+=k
        stats['minority_sets']+=1
        if v==5:
            a,b,c,f,g=A
            if a*b*c*f*g!=(n-a)*(n-b)*(n-c)*(n-f)*(n-g):continue
        r=low(n,E,A)
        if r is None:continue
        stats['outer_interpolation']+=k
        G,p=r
        if not all(0<=y<=p for y in G):continue
        stats['low_range']+=k
        high=[j for j in range(d,6) if sum(j<=a<=n-j for a in A)<=5-j]
        inn=[x for x in range(A[0]+1,A[-1]) if x not in A and
             (G[x]==p or any(j<=x<=n-j for j in high))]
        stats['reachable']+=comb(len(inn),v-1)
        for B in combinations(inn,v-1):
            if not bound(n,A,B,w,ii):continue
            stats['peak_bound']+=1
            if not stationary(n,A,E+B):continue
            stats['stationary']+=1
            left.append(last_term(n,A,E+B))
    s=n-2*d+1
    assert stats['endpoint_tables']==comb(s,2*v-1)*comb(2*v-3,v-2)
    assert stats['minority_sets']==sum((s-h+1)*comb(h-2,v-2) for h in range(2*v-1,s+1))
    return stats,left

def run():
    rows={}
    tot=Counter()
    by_v={v:Counter() for v in range(2,6)}
    rejected=[]
    for n in range(11,50):
        counts=Counter()
        for v in range(2,6):
            stats,left=screen(n,v)
            rejected.extend(left)
            by_v[v].update(stats)
            counts.update(stats)
        rows[n]=counts
        tot.update(counts)
    assert tot['stationary']==len(rejected)==4
    return dict(n=[11,49],totals=tot,by_v=by_v,rejected=rejected,by_n=rows)

if __name__=='__main__':
    if not __debug__:raise SystemExit("Assertions required")
    print(json.dumps(run(),indent=2))
