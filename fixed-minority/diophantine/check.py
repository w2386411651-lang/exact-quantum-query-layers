"""Regression checks of constants and individual local divisibility constraints."""
from fractions import Fraction as F
from itertools import groupby
from math import comb, factorial, lcm, prod
import json


def val(n,p):
    if n==0:
        return float("inf")
    k=0
    while n%p==0:
        n//=p
        k+=1
    return k


def build(q):
    profiles={}
    segments=[]
    for idx in range(4):
        w={i:i*i if idx<2 else 2*(q*q-i*i) for i in range(-q,q+1)}
        profiles[idx]=w
        for b in range(1,max(w.values())+1):
            for keep,items in groupby(w,lambda i:w[i]>=b):
                group=list(items)
                if keep:segments.append((idx,group[0],len(group)))
    S=sum(n for idx,start,n in segments)
    assert len(segments)==8*q*q
    assert 3*S==(2*q+1)*(10*q*q-2*q)
    assert 3*S<20*q*q*(q+1)
    if q>=7:assert 4*S>3*len(segments)*(q+1)
    assert max(n for idx,start,n in segments)<=2*q
    return segments


def run():
    # 768<e^7 and final inequalities with no floating-point comparisons.
    assert sum(F(7**j,factorial(j)) for j in range(20))>768
    assert F(61*4096,16384)>14
    assert F(16,15)**10<2 and F(1,16384)+F(1,10)+F(13,3)<F(9,2)
    assert 14*(F(1,3)-F(1,256))>F(9,2)
    assert (1-F(1,16384))**2-F(1,16)**2>F(15,16)
    profiles=local=hits=0
    for q in range(1,42):
        seg=build(q)
        for j in range(-q,q+1):
            for k in range(-q,q+1):
                if (j+k)%2: continue
                assert j*j+k*k+2*(2*q*q-((j+k)//2)**2-((j-k)//2)**2)==4*q*q
                profiles+=1
        if q<2 or q>8:continue
        for p in (2,3,5,7,11,13,17,19):
            t=val(lcm(*range(1,2*q+1)),p)
            f=val(factorial(q),p)
            # Force high valuations in matched pairs, allowing a denominator
            # loss of t per peak. No claim of a global extremizer.
            r=10*t+10
            m=128*p**(2*r)+p**r+q//2
            a,c=4*p**(2*r)+1,2*p**(2*r)-1
            Z=[2*a,2*c,a+c,a-c]
            E=[]
            for z in (a,c):
                w=[h*h-z*z for h in range(m-q,m+1)]
                E.append(val(prod(w),p))
                frac=sum(F(2*z,h) for h in w)
                assert val(frac.denominator,p)<=t
            delta=min(E)-2*f-4*(2*t)-2*t-val(2,p)
            assert delta>0
            count=0
            for idx,start,n in seg:
                upper=Z[idx]-start
                B=comb(upper,n)
                assert B*factorial(n)==prod(range(upper-n+1,upper+1))
                count+=val(B,p)
                hits+=1
            assert count>=4*q*q*delta
            local+=1
    return dict(profile_sizes=41,parallelogram_cases=profiles,local_congruences=local,binomial_checks=hits)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    print(json.dumps(run(),indent=2))
