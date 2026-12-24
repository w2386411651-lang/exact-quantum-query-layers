"""Cross-check the binary and prefix cases without importing the first verifier.

The upper tail from s=97 uses partial fractions, and the pole test recomputes
the root count on every support. Input: the frozen distance-screen remainder.
"""
import json
from collections import Counter
from functools import cache
from fractions import Fraction as F
from math import comb, factorial, prod, lcm
from pathlib import Path

K = 96
harmonic = [F()]
for i in range(1, K+25):
    harmonic.append(harmonic[-1] + F(1,i))


def kernel(d,H,y):
    return F(factorial(d-1)*prod(y+h for h in H)**2, prod(y+j for j in range(1,d)))


@cache
def bound(d,H):
    total = u = F()
    for j in range(1,d):
        residue = (d-1)*(-1)**(j-1)*comb(d-2,j-1)*prod(h-j for h in H)**2
        total -= residue*harmonic[K+j]
        u += j*residue*harmonic[K+j]
    assert u > K*total > 0
    return total,u


@cache
def ratio(a,r,m):
    if m is None:return F(1)
    if m<r:return F(0)
    if r==a:return F(1)
    return ratio(a,r-1,m)*F(m-r+1,m+r)


def prefix_check(d,H,a,lo,hi,counts):
    b=d-a
    depth=min(9,lo-b)
    p0={x for x in range(-b+1,a) if a-x not in H}
    grid=[x for i in range(K+1) for x in (a+i,-b-i)]
    weights=[(-1)**abs(x-a)*kernel(d,H,x-a) for x in grid]
    tails=[bound(d,H),bound(d,tuple(sorted(d-h for h in H)))]
    @cache
    def constraint(tag):
        if tag in ('unity','right','left'):
            def factor(x):
                return {'unity': 1,'right':x-a,'left':x+b}[tag]
        else:
            def factor(x): return F(1,x-tag) if x!=tag else F(0)
        lower,upper=[],[]
        for x,w in zip(grid,weights):
            z=w*factor(x)
            lower.append(z*ratio(a,abs(x),lo if z>0 else hi))
            upper.append(z*ratio(a,abs(x),hi if z>0 else lo))
        tail=F(0)
        for (v,u),r in zip(tails,(a,-b)):
            z=ratio(a,abs(r)+K+1,hi)
            if tag=='unity':tail+=v*z
            elif tag in ('right','left'):tail+=(abs(factor(r))*v+u)*z
            else:tail+=v*z/(K+1-depth)
        rows=[]
        for arr in (lower,[-t for t in upper]):
            cap=tail+sum(max(-t,0) for t in arr[2*(depth+1):])
            row=arr[:2*(depth+1)]
            den=lcm(cap.denominator,*(v.denominator for v in row))
            rows.append((int(cap*den),[int(v*den) for v in row]))
        return rows

    def walk(bits):
        n=len(bits)
        def disallowed(tag):
            for cap,c in constraint(tag):
                v=sum(t for t,b in zip(c,bits) if b)
                if v>cap+sum(max(-t,0) for t in c[n:]):return True
            return False
        if any(disallowed(t) for t in ('unity','left','right')):
            counts['linear']+=1
            return 2**(2*(depth+1)-n)
        zeros={x for x,b in zip(grid,bits) if not b}
        for x in sorted(zeros):
            if all(sum(abs(z)<=h for z in zeros|p0)>h-2 for h in range(2,abs(x))):
                if disallowed(x):
                    counts['pole']+=1
                    return 2**(2*(depth+1)-n)
        assert n < 2*(depth+1),(d,H,a,lo,hi,bits)
        return walk(bits+[0])+walk(bits+[1])
    assert walk([1,1])==4**depth
    counts['windows']+=1


def subset_check(d,H,a,m):
    # Factor out the known coefficient at the positive endpoint.
    b=d-a
    fixed=F(0)
    v=[]
    for x in range(-m,m+1):
        if -b<x<a:continue
        w=kernel(d,H,x-a)*(-1)**abs(x-a)*comb(2*m,m-x)
        if x in (a,-b): fixed+=w
        else:v.append(w)
    # Branch over the weights in descending order of magnitude.
    den=lcm(fixed.denominator,*(t.denominator for t in v))
    terms=[int(t*den) for t in v]
    target=-int(fixed*den)
    def possible(i,n):
        if n==0:return True
        if i==len(v) or abs(n)>sum(map(abs,terms[i:])):return False
        return possible(i+1,n) or possible(i+1,n-terms[i])
    terms.sort(key=abs,reverse=True)
    assert not possible(0,target)


def verify():
    rows=json.loads(Path(__file__).with_name('tails.json').read_bytes())['residual']
    counts=Counter()
    for d,*g,a in rows:
        H=tuple(g)
        b=d-a
        if a==3 and b>13 and H[:3]==(1,2,3):
            m={(18,4):15,(18,5):15,(19,4):16,(20,4):17,(20,5):18,(21,4):19,(23,4):22}[d,H[-1]]
            subset_check(d,H,a,m)
            counts['binary']+=1
        if d<15:continue
        if b>9 and not(a>=7 and d>=17 and H==(1,2,d-2,d-1)): continue
        start=13
        for stop in [*range(13,21),30,40,55,70,80,90,100,110,120,160,210,270,350,460,
                     600,800,1100,1500,2100,3000,5000,10000,20000,None]:
            prefix_check(d,H,a,start,stop,counts)
            if stop is not None:start=stop+1
        counts['prefix']+=1
    assert counts['binary']==7 and counts['prefix']==26
    return counts


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(json.dumps(verify(),indent=2))
