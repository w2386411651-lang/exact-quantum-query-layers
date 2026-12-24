"""Finite certificate for the nonrigid v=5 and v=6 branches. Python >=3.10."""
import json
from pathlib import Path
from itertools import product
from math import factorial as fac, prod, isqrt
from itertools import combinations
from collections import Counter
from fractions import Fraction as Q

cuts={
 (5,0):[(1,29,(28,18,0)),(2,17,(16,9,0)), (5,10,(9,5,0)), (10,8,(7,4,0))],
 (5,1):[(1,50,(48,30,0)),(2,27,(25,15,0)), (5,15,(13,7,0)), (10,12,(10,5,0))],
 (6,0):[(1,42,(41,30,11)),(2,23,(22,16,6)), (5,13,(12,8,3)), (10,10,(9,6,2))],
 (6,1):[(1,72,(70,52,19)),(2,37,(35,25,9)), (5,19,(17,11,4)), (10,14,(12,8,3))],
 (6,2):[(1,101,(98,72,26)),(2,51,(48,34,12)), (5,25,(22,14,5)), (10,18,(15,9,3))]
}
def bound(v,p,d):
    return min(L for d0,L,ys in cuts[v,p] if d0<=d)
def w(d,L,x):
    return prod(t*t-x*x for t in range(L+1,L+d+1))
def grid(a):
    return range(-a,a+1)
def options(v,p,L):
    a=L-p
    edges=lambda h:tuple(i for i in grid(a-1) if abs(i)>L-h)
    for h in range(2,v):
        edge=edges(h)
        if len(edge)<h:continue
        for e in combinations(edge,h):
            for inner in combinations([x for x in grid(a-1) if x not in e],v-1-h):
                B=tuple(sorted(e+inner))
                if tuple(b for b in B if abs(b)>L-h)[:h]!=e:continue
                if any(sum(abs(b)>L-j for b in B)>=j for j in range(2,h)):continue
                yield B
def U(B,x):
    return prod(x-b for b in B)
def extras(v,L,B):
    return tuple((h,sum(abs(b)>L-h for b in B)-h) for h in range(2,v) if sum(abs(b)>L-h for b in B)>=h)

def verify_cuts(v,p):
    data=[]
    for d,L,half in cuts[v,p]:
        a=L-p
        ys=half+tuple(-x for x in half if x)
        if len(set(ys))!=v or max(map(abs,ys))>=a: raise ArithmeticError(ys)
        upper=0
        for x in ys:
            val=Q(w(d,L,a),w(d,L,x))*prod(Q(a-y,x-y)**2 for y in ys if y!=x)
            upper+=isqrt(int(10**12*val))+1
        if upper>=10**6: raise ArithmeticError((v,p,L,d,upper))
        data.append(dict(d=d,L=L,upper_millionths=upper))
    return data


def main_small(v,p):
    cnt=0
    for d in range(1,10):
        for L in range(v,bound(v,p,d)):
            a=L-p
            W={x:w(d,L,x) for x in grid(a)}
            ys=[x for x in grid(a) if isqrt(W[a]*W[x])**2==W[a]*W[x]]
            for z in combinations(ys[:-1],v-1):
                A=z+(a,)
                if not any(sum(abs(x)>L-h for x in A)>h for h in range(1,v)):continue
                cnt+=1
                V=[Q(W[a],isqrt(W[a]*W[x])*prod(x-y for y in A if y!=x)) for x in A]
                for signs in product((-1,1),repeat=v-1):
                    C=[z*s for z,s in zip(V,signs+(1,))]
                    if sum(t*x for t,x in zip(C,A)):continue
                    if sum(C)<=0:continue
                    B=[x for x in range(A[0]+1,a) if x not in A and sum(t*prod(x-y for y in A if y!=i) for t,i in zip(C,A))==0]
                    if len(B)==v-1 and all(W[x]*U(B,x)**2<=W[a]*U(B,a)**2 for x in grid(a)):
                        raise ArithmeticError((v,p,L,d,A,B))
    return cnt

def tail(v,p):
    c=Counter()
    for L in range(v,bound(v,p,10)):
        a=L-p
        W={x:w(10,L,x) for x in grid(a)}
        Fac={x:fac(L+x)*fac(L-x) for x in grid(a)}
        for B in combinations(grid(a-1),v-1):
            ua=U(B,a)
            if B[0]==1-a and abs(U(B,-a))!=ua:continue
            if any(W[x]*U(B,x)**2>ua**2*W[a] for x in grid(a)):continue
            c['pass']+=1
            excess=[x for x in grid(a-1) if Fac[a]*U(B,x)**2>ua**2*Fac[x]]
            if len(excess)<v-2:continue
            c['excess']+=1
            def cmp(d,x):
                return Fac[a]*U(B,x)**2*prod(L+d-j+1 for j in range(abs(x)+1,a+1))-ua**2*Fac[x]*prod(L+d+j for j in range(abs(x)+1,a+1))
            def sign(d):
                return max(cmp(d,x) for x in excess)
            lo,hi=9,10
            while sign(hi)<0:hi*=2
            while lo+1<hi:
                mid=(lo+hi)//2
                if sign(mid)<0:lo=mid
                else:hi=mid
            A=[x for x in grid(a) if cmp(hi,x)==0]
            if len(A)>=v:raise ArithmeticError((L,hi,A,B))
    return c

def maxima(v,p,L,a,B):
    ua=U(B,a)
    if B[0]==1-a and abs(U(B,-a))!=ua:return 0
    if any(((L+1)**2-x*x)*U(B,x)**2>ua**2*((L+1)**2-a*a) for x in grid(a)):return 0
    return 1

def residual(v,d,L,a,A,B,ex,G,ua):
    def gen(x):
        yield from (U(A,x)**2*x**k for k in range(2*d-1))
        for h in range(1,v):
            AA=[t for t in A if abs(t)<=L-h]
            s=v-1-h-len(AA)
            for k in range(2*s+1):
                yield w(d+h,L-h,x)*U(AA,x)**2*x**k
        for y in G.get(x,[]):yield w(d,L,x)*y
        if x not in G:
            for y in G[0]:yield 0
    M=[list(gen(x))+[w(d,L,a)*ua**2-w(d,L,x)*U(B,x)**2] for x in grid(L+d)]
    ans=solve(M)
    if ans is False:return False
    if ans is None:return True
    # Each remaining polynomial is a sum of squares, so its value at 0 is nonnegative.
    offset=2*d-1
    groups=[]
    for h in range(1,v):
        s=v-1-h-sum(abs(t)<=L-h for t in A)
        if s>=0:groups.append(("R",h,s))
    groups.extend(("P",h,s) for h,s in ex)
    for side,h,s in groups:
        if ans[offset]<0:
            negatives.append(dict(v=v,L=L,d=d,A=A,B=B,side=side,h=h,value=str(ans[offset])))
            return False
        offset+=2*s+1
    return True

def solve(M):
    m,n=len(M),len(M[0])-1
    i=0
    for j in range(n):
        h=next((k for k in range(i,m) if M[k][j]),None)
        if h is None:continue
        M[i],M[h]=M[h],M[i]
        M[i]=[Q(u,M[i][j]) for u in M[i]]
        for r in range(m):
            if r!=i and M[r][j]:
                M[r]=[u-M[r][j]*z for u,z in zip(M[r],M[i])]
        i+=1
    if any(r[-1] for r in M[i:]):return False
    if i<n:return None
    return [r[-1] for r in M[:n]]
def check_extra(v,p):
    c=Counter()
    for L in range(v,bound(v,p,1)):
        a=L-p
        for B in options(v,p,L):
            c["templates"]+=1
            M=maxima(v,p,L,a,B)
            if not M:continue
            c["passes_first"]+=1
            ex=extras(v,L,B)
            small=min(h for h,s in ex)
            def cols(x):
                for h,s in ex:
                    u=U([b for b in B if abs(b)<=L-h],x)
                    base=w(h,L-h,x)*u*u
                    for i in range(2*s+1):yield base*x**i
            G={x:list(cols(x)) for x in grid(L)}
            ua=U(B,a)
            As=[]
            for z in combinations([x for x in range(-a,a) if x not in B],v-1):
                A=z+(a,)
                if A[0]>=B[0] or sum(A)!=sum(B):continue
                if any(abs(x)==a and abs(U(B,x))!=ua for x in A):continue
                As.append(A)
            W={x:1 for x in grid(L)}
            for d in range(1,2000):
                W={x:z*((L+d)**2-x*x) for x,z in W.items()}
                H={x:W[a]*ua**2-W[x]*U(B,x)**2 for x in grid(L)}
                if any(H[x]<0 for x in grid(a)):
                    c["last_excluded_d"]=max(c["last_excluded_d"],d)
                    break
                if min(H.values())<0:continue
                for A in As:
                    if any(abs(x)>L-small and H[x]!=0 for x in A):continue
                    coeff=solve([[g*W[x] for g in G[x]]+[H[x]] for x in A])
                    if coeff is False:continue
                    if coeff is not None:
                        if any(not 0<=sum(u*z for u,z in zip(G[x],coeff))*W[x]<=H[x] for x in grid(L)):continue
                    c["joint_systems"]+=1
                    if residual(v,d,L,a,A,B,ex,G,ua):raise ArithmeticError((L,d,A,B))
            else:raise AssertionError
    return c

negatives=[]
if __name__=="__main__":
    rows=[]
    for v,p in cuts:
        rows.append(dict(v=v,p=p,cuts=verify_cuts(v,p),small_A=main_small(v,p),
                         tail_B=tail(v,p),high=check_extra(v,p)))
    result=dict(rows=rows,negative_constants=negatives,survivors=0)
    print(json.dumps(result,indent=2))
