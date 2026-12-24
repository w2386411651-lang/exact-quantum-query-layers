"""Uniform interval tests for all finite binary extensions of each endpoint.
Used by far.py. See proof.md for the signed moment and exterior pole formulas.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, lcm, prod
from tails import endpoint, eta

def children(d,H,a,start,stop,width=9,verbose=False):
    b=d-a
    assert b+width<=start and len(H)==4 and b<=d-3 and min(a,b)>=3
    # position t=0 right a, t=1 left -b
    R=[a,b]
    HH=[H,tuple(d-h for h in reversed(H))]
    stats=Counter()
    pending=[]
    max_i=40
    assert width<max_i
    W=[[F(prod(i+h for h in hh)**2,comb(d-1+i,i)) for i in range(max_i+1)] for hh in HH]
    remain=[]
    for t in [0,1]:
        p,q,u,den=endpoint(d,HH[t])
        rem0=F(q,den)-sum(W[t][::2])
        rem1=W[t][0]-F(p,den)-sum(W[t][1::2])
        rem2=F(u,den)-sum(i*w for i,w in enumerate(W[t]) if i%2)
        assert min(rem0,rem1,rem2)>0
        remain.append((rem0,rem1,rem2))
    def ratio(i,t,m):
        if m and i+R[t]>m:return 0
        return eta(a,R[t]+i,m)
    wt=[[(W[t][i]*ratio(i,t,start),W[t][i]*ratio(i,t,stop)) for i in range(max_i+1)] for t in [0,1]]
    # 0 for equality, 1 for tilt, 2 for pole
    def coeff(q,s,j,i,t):
        sign=1 if i%2==0 else -1
        if q==0:return sign*(1-2*t)
        if q==1:return sign*(i+(0 if j==t else d))
        if i==s and j==t:return 0
        return F(sign,i+(-s if t==j else s+d))
    @cache
    def row(q,s,j):
        tail=[F(0),F(0)]
        # sign left for pole same after reversal; sign left for zeroth opposite
        for t in [0,1]:
            cap=ratio(max_i+1,t,stop)
            for parity in [0,1]:
                w=remain[t][parity]
                if q==0:
                    tail[parity^t]+=cap*w
                elif q==1:
                    if parity:tail[1]+=cap*(remain[t][2]+(0 if j==t else d)*w)
                else:
                    tail[parity]+=cap*w/(max_i+1+(-s if t==j else s+d))
        vals=[]
        for i in range(max_i,-1,-1):
            col=[]
            for t in [0,1]:
                f=coeff(q,s,j,i,t)
                x,y=[f*w for w in wt[t][i]]
                col.extend([min(x,y),-max(x,y)])
            if i<=width:vals.append((*tail[::-1],*col))
            tail[1]+=sum(-min(0,x) for x in col[::2])
            tail[0]+=sum(-min(0,x) for x in col[1::2])
        den=lcm(*(w.denominator for item in vals for w in item))
        return [tuple(int(w*den) for w in item) for item in vals[::-1]]
    # Each row has [negative-tail cap, positive-tail cap, right lower,
    # minus right upper, left lower, minus left upper] at each depth.
    def tryrow(keys,seen):
        for k in keys:
            q,s,j=k
            c=row(*k)
            m=len(seen)-1
            for sign in range(1 if q==1 else 2):
                if sum(c[i][sign+2]*x + c[i][sign+4]*y for i,(x,y) in enumerate(seen))>c[m][sign]:
                    return ['eq','tilt','pole'][q]
    def visit(seen):
        m=len(seen)-1
        stat=tryrow([(0,0,0),(1,0,0),(1,0,1)],seen)
        if stat:stats[(m,stat)]+=1;return
        zeros=[(2,s,j) for s,p in enumerate(seen) for j,v in enumerate(p) if v==0]
        # At least d-5 interior zeros. Each certified exterior zero
        # inside the current support cutoff extends the cutoff by one.
        cut=d-3
        for _,s,j in sorted(zeros,key=lambda x:x[1]+R[x[2]]):
            if s+R[j]<=cut:cut+=1
        good=[key for key in zeros if key[1]+R[key[2]]<=cut]
        stat=tryrow(good,seen)
        if stat:stats[(m,stat)]+=1;return
        if m==width:
            pending.append(seen)
            return
        for pair in product([0,1],repeat=2):
            visit(seen+[pair])
    visit([(1,1)])
    if verbose:print(stats)
    return stats,pending
