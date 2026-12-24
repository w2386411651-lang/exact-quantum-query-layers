"""Exact checks for the constants, endpoint estimates and padding construction."""
from fractions import Fraction as Q
from math import factorial as fac, prod
import json

def run():
    # 4*(sin(pi/8))^2=2-sqrt(2)>4/7
    assert Q(10,7)**2>2
    # L>=7T^2/4 for r=1 by (T-2)^2>=0.
    # L>=23T^2/12 for r>=2 by (T-6)^2>=0.
    k=Q(48,23)
    M=1/(1-k*k/96)
    assert M==Q(529,505)
    assert M*k**3/12<1 and k/4==Q(12,23)
    from itertools import combinations
    bounds=[Q(u*v,(7-u)*(7-v))+M*k**3*7*u*v/fac(6)
            for u,v in combinations(range(1,4),2)]
    assert max(bounds)==Q(3,10)+M*k**3*42/fac(6)<1
    anchors=0
    for T in range(2,101):
        for d in range(1,T):
            for h in range(1,T-d+1):
                for r,start,dist in [((h+2)//2,d-1,h),((h+1)//2,d+h-1-(h+1)//2,h-1)]:
                    assert dist<=2*r-1
                    assert start<=T-(3 if r>=2 else 1)
                    L=2*T*T-start
                    if r==1:assert L*4>=7*T*T
                    else:assert L>=7 and 12*L>=23*T*T
                    anchors+=1
    # Interpolation at zeros and one extra node, checked for monomials.
    for u,v in combinations(range(1,4),2):
        xs=[u,v,7]
        for i in range(3):
            assert sum(x**i*prod(Q(-y,x-y) for y in xs if y!=x) for x in xs)==0**i
    for r in range(3,120):
        assert Q(fac(2*r-1),fac(r-1)*fac(2*r))==Q(1,2*fac(r))
    constructions=0
    for n in range(1,257):
        for N in range(2,n+2):
            t=N//2+int(n%2 and N%2)
            L=n+n%2
            assert 1<=t<=L//2
            outside=(set(range(t)) | set(range(L-t+1,L+1))) & set(range(n+1))
            assert L//2<=n and L//2 not in outside and len(outside)>=N-1
            constructions+=1
    return dict(anchors=anchors, r2_bounds=list(map(str,bounds)),
                r3_bound=str(M*k**3/12), ratio_bound=str(k/4), constructions=constructions)
if __name__=='__main__':
    if not __debug__: raise SystemExit('Use Python without optimization.')
    print(json.dumps(run(),indent=2))
