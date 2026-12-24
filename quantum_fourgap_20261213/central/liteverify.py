"""Exact verification of separating derivative inequalities. No solver required."""
from fractions import Fraction as F
from math import comb,prod
import json
from pathlib import Path

def rad(t):
    return abs(t)
def L(h,r):
    if r>h:return F(0)
    return F(comb(2*h,h-r),comb(2*h,h))
def rows(vals,N=35,extended=False,cut=6):
    # linear forms given by (key: coeff) with constants L, D separated
    eq={}
    ineq={}
    def sign(t):return 1-2*(t%2)
    def add(row,key,v):
        row[key]=row.get(key,0)+v
    K=max(map(rad,vals))
    def P(row,x,v):
        if x not in vals:add(row,('p',x),v)
        elif vals[x]:add(row,('L',rad(x)),v)
    for x in range(-N,N+1):
        if x not in vals:ineq[('prob',x)]={('L',rad(x)):1,('p',x):-1}
    W={}
    for z in [0,1]:
        for h in range(2,min(K,cut)):
            zero=[t for t in range(-h,h+1) if vals.get(t)==z]
            # z = 0 uses P, z=1 uses R
            j=h-2-len(zero)
            if j<0:continue
            pts=[t for t in range(-h,h+1) if t not in zero]
            pts.sort(key=rad)
            bases=pts[:2*j+1]
            pf=lambda x:prod((x-u)**2 for u in zero)
            def coefs(x):
                return {('v',z,h,t):F(pf(x),pf(t))/L(h,rad(t))*prod(F(x-s,t-s) for s in bases if s!=t) for t in bases}
            for t in pts:
                C={k:w*L(h,rad(t)) for k,w in coefs(t).items() if w}
                W[z,h,t]=C
                if t not in bases:ineq[('sos',z,h,t)]=C
            if j>0 and extended:
                for t in [x for s in range(h+1,K+1) for x in [-s,s]]+[F(s,2) for s in range(-2*K+1,2*K,2)]:
                    ineq[('sos',z,h,t)]=coefs(t)
        for x in range(-K+1,K):
            row={}
            for h in range(max(2,rad(x)),K):
                for k,w in W.get((z,h,x),{}).items():add(row,k,-w)
            if not row:continue
            if z:add(row,('L',rad(x)),1)
            P(row,x,1-2*z)
            ineq[('sum',z,x)]=row
    # derivative at i
    for i in vals:
        if rad(i)>cut:
            if any(sum(vals.get(t)==vals[i] for t in range(-h,h+1))<=h-2 for h in range(2,rad(i))):continue
        req={('unit',1):1}
        if i and vals[i]:add(req,('D',rad(i)), -sign(i)*(1 if i>0 else -1))
        for x in range(-N,N+1):
            if x!=i:P(req,x,F(sign(x),x-i))
        for h in range(2,rad(i)):
            for t in range(-h,h+1):
                for k,w in W.get((vals[i],h,t),{}).items():
                    add(req,k,w*F(-sign(vals[i])*sign(t),t-i))
        eq[i]=req
    return eq,ineq

N=26
Q=5
def tail(deriv,N=N):
    K = max(map(abs,deriv))
    assert N>K and sum(deriv.values())==0
    exact=sum(abs(sum(c*i**s for i,c in deriv.items()))*F(2,s*N**s)
              for s in range(1,Q))
    remainder=sum(abs(c*i**Q) for i,c in deriv.items())*F(2*(N+1),Q*N**Q*(N+1-K))
    return exact+remainder

def check_form(vals,cert):
    eq,ineq=rows(vals,N,True,cert["cut"])
    out={}
    deriv={i:F(v) for i,v in zip(eq,cert['coeff'],strict=True)}
    def add(row,c):
        for k,v in row.items():
            out[k]=out.get(k,F(0))+v*c
    for i in eq:add(eq[i],deriv[i])
    for idx,v in cert["add"]:
        assert F(v)>=0 and idx>=0
        add(list(ineq.values())[idx],F(v))
    assert not out['unit',1]
    # Use 0<=L_x P(x)<=L_x and the same bound for every basis ordinate.
    for (tag,*t),v in list(out.items()):
        if tag in ('p','v') and v>0:
            k=('L',rad(t[-1]))
            out[k]=out.get(k,F(0))+v
    out['L',0]=out.get(('L',0),F(0))+tail(deriv)
    return {k:v for k,v in out.items() if k[0] in ('L','D') and v}

def ev(form,m):
    def term(tag,r):
        if m is None:return int(tag=='L')
        if r>m:return 0
        return L(m,r)*(sum(F(1,m+i) for i in range(1-r,r+1)) if tag=='D' else 1)
    return sum(v*term(*k) for k,v in form.items())

def polynomial(form,start):
    # Denominator prod_{i=1}^N(m+i) prod_{i=1}^K(m+i); set m=start+z.
    K=max([0]+[r for (tag,r) in form if tag=='D'])
    out=[F(0)]*(N+K+1)
    for (tag,r),v in form.items():
        factors=[1-i for i in range(1,r+1)]+list(range(r+1,N+1))+list(range(1,K+1))
        for omit in ([None] if tag=='L' else list(range(1-r,r+1))):
            z=factors.copy()
            if omit is not None:z.remove(omit)
            coeff=[1]
            for b in z:
                coeff=[(start+b)*p+q for p,q in zip(coeff+[0],[0]+coeff)]
            for i,p in enumerate(coeff):out[i]+=p*v
    return out
