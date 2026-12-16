"""Exact length-polynomial test for fixed minority count. No external packages."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, lcm, prod
from pathlib import Path
import json
from check_total import balanced, acceptance, truncation


def require(test,*details):
    if not test:
        raise ArithmeticError(details)


def mul(p,b):   # multiply ascending coefficients by T+b
    return [x+b*y for x,y in zip([0]+p,p+[0])]


def divide(p,b):   # exact quotient by T+b
    q=[0]*(len(p)-1)
    rem=p[-1]
    for i in range(len(q)-1,-1,-1):
        q[i]=rem
        rem=p[i]-b*rem
    require(rem==0,"remainder",b)
    return q


@cache
def basis(r,kind,i):
    # D=prod(T+1,...,T+r). kind 0: D L_i, 1: D^2 L_i, 2: D^2 L_i H_i.
    p=[(-1)**i]
    for j in range(1,r+1):
        p=mul(p,1-j if j<=i else j)
    if kind==0:
        return p
    for j in range(1,r+1):
        p=mul(p,j)
    if kind==1:
        return p
    return list(map(sum,zip(*(divide(p,j) for j in range(1-i,i+1)))))


def equation(r,A):
    coefficients=Counter()
    if any(-a not in A for a in A):
        kind,ell="center",0
        for a in A:
            if a:
                coefficients[0,abs(a)]+=Q(1,a)
    else:
        for ell in range(1,r):
            I=set(range(-ell,ell+1))
            if abs(2*len(I&A)-len(I))>=3:
                break
        else:
            raise ArithmeticError("alternation should have been excluded",r,A)
        if 2*len(I&A)<len(I):
            kind="outside"
            for a in A:
                if a>ell:
                    coefficients[0,a]+=Q(a*prod(a-b for b in I&A),
                                           prod(a-z for z in I-A))
        else:
            kind="inside"
            for z in I&A:
                if z<=0:
                    continue
                w=Q(z*prod(z-b for b in I-A),prod(z-a for a in I&A if a!=z))
                coefficients[2,z]+=w
                for a in A:
                    if a!=z:
                        coefficients[1,abs(a)]+=w/(z-a)
    den=lcm(*(c.denominator for c in coefficients.values() if c))
    p=[0]*(2*r+1)
    for (k,i),c in coefficients.items():
        if c:
            scalar=int(den*c)
            for j,value in enumerate(basis(r,k,i)):
                p[j]+=scalar*value
    while p and not p[-1]:
        p.pop()
    require(p,"identically zero",r,sorted(A))
    return p,kind,ell,den


def val(p,t):
    x=0
    for a in reversed(p):
        x=x*t+a
    return x


def roots(p,start):
    # Horner enclosure for p(T)/T^degree on 0<=1/T<=1/b.
    b=start
    while True:
        lo=hi=p[0]
        scale=1
        for a in p[1:]:
            scale*=b
            lo,hi=scale*a+min(0,lo),scale*a+max(0,hi)
        if lo>0 or hi<0:
            break
        b*=2
    # Exhaust all remaining integers with interval Horner and bisection.
    pending=[(start,b-1)] if b>start else []
    hits=[]
    while pending:
        left,right=pending.pop()
        lo=hi=p[-1]
        for a in reversed(p[:-1]):
            lo=a+lo*(left if lo>=0 else right)
            hi=a+hi*(right if hi>=0 else left)
        if lo>0 or hi<0:
            continue
        if left==right:
            require(val(p,left)==0,"singleton",p,left)
            hits.append(left)
        else:
            mid=(left+right)//2
            pending.extend([(mid+1,right),(left,mid)])
    return hits,b


def compare_original(T,r,A,poly,kind,ell,den):
    # Direct moment on the original exterior nodes.
    I=set(range(-ell,ell+1))
    outside=set(range(-T,T+1))-I
    Z=I&A if 2*len(I&A)>len(I) else I-A
    opposite=outside-A if Z<=A else outside&A
    power=int(ell>0)
    moment=sum(Q(x**power,prod(x-y for y in outside if y!=x)*prod(x-z for z in Z)**2)
               for x in opposite)
    D=prod(range(T+1,T+r+1))
    mult=den*factorial(T)**2*D**(1+(kind=="inside"))
    require(abs(moment*mult)==(1+power)*abs(val(poly,T)),"moment",T,r,sorted(A))


def segment(low,high,development,reference):
    rows=[]
    for v in range(low,high+1):
        r=v-1
        stats=Counter()
        exceptions=[]
        tail=0
        for B in balanced(r):
            stats["balanced"]+=1
            A={x-r for x in range(2*r+1) if x not in B}
            if A==set(range(-r,r+1,2)):
                stats["alternating"]+=1
                continue
            p,kind,ell,den=equation(r,A)
            stats[kind]+=1
            if development:
                for T in (v,v+3):
                    compare_original(T,r,A,p,kind,ell,den)
                    stats["direct_moment"]+=1
            Ns,cut=roots(p,v)
            tail=max(tail,cut)
            for T in Ns:
                row=dict(T=T,shape=sorted(A),test=kind)
                stats["integer_roots"]+=1
                if not acceptance(T,r,B):
                    row["status"]="acceptance_excluded"
                elif T<=500 and (j:=truncation(T,r,B)):
                    row.update(status="other_moment_excluded",j=j)
                else:
                    row["status"]="unresolved"
                stats[row["status"]]+=1
                exceptions.append(row)
        require(stats["balanced"]==reference[v] and stats["alternating"]==1,"count",v)
        rows.append(dict(v=v,endpoints=comb(2*r-1,r),counts=stats,
                         max_tail=tail,exceptions=exceptions))
        print(v,dict(stats),tail,flush=True)
    return rows


if __name__=="__main__":
    for p,expected in [([6,-5,1],[2,3]),([4,-4,1],[2]),([1,0,1],[]),
                       ([-10**12,1],[10**12]),([0,3],[ ]),([1],[])]:
        require(roots(p,1)[0]==expected,"control",p)
    root=Path(__file__).resolve().parent
    first=json.loads((root/"total_results.json").read_text(encoding="utf-8"))
    reference={row["v"]:row["balanced"] for part in first.values() for row in part["rows"]}
    records=segment(2,9,True,reference)+segment(10,18,False,reference)
    totals=sum((row["counts"] for row in records),Counter())
    (root/"fixed_v_results.json").write_text(
        json.dumps(dict(totals=totals,records=records),indent=2)+"\n",encoding="utf-8")
    print(totals)
