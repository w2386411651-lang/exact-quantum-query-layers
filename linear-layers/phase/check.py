"""Independent algebra checks of the interpolation and phase formulas."""
from fractions import Fraction as F
from math import prod, comb, factorial
from itertools import combinations_with_replacement
import json


def divided(xs, f):
    return sum(f(x)/prod(x-y for y in xs if y!=x) for x in xs)


def complete(u, p):
    c = [F(1)] + [F(0)]*p
    for x in u:
        for j in range(1,p+1):
            c[j] += x*c[j-1]
    return c[p]


def audit():
    counts = dict(reciprocal_powers=0, normalized_ratios=0,
                  barycentric_checks=0, exact_chebyshev_identities=0,
                  integer_difference_checks=0)
    for d in range(2,10):
        for m in (d+4,4*d,10**12+d):
            xs = [F((m-i)**2,m*m) for i in range(d)]
            for k in range(d):
                for p in range(1,11):
                    c = (-1)**k * divided(xs[:k+1],lambda t: t**(-p))
                    u = [1/x for x in xs[:k+1]]
                    assert c == prod(u)*complete(u,p-1)
                    counts['reciprocal_powers']+=1
            for v in range(2,8):
                for a in combinations_with_replacement([0,xs[-1]/5,xs[-1]/2],v):
                    f = lambda t: 1/prod(t-z for z in a)
                    c = [(-1)**k*divided(xs[:k+1],f) for k in range(d)]
                    b = [c[k]*prod(xs[:k]) for k in range(d)]
                    for k in range(1,d):
                        assert 0 < b[k-1]/b[k] <= F(k,v+k-1)
                        counts['normalized_ratios']+=1
                    t=xs[-1]/10
                    w=prod(x-t for x in xs)
                    val=sum(f(x)*prod((t-z)/(x-z) for z in xs if z!=x) for x in xs)
                    ratio=val*prod(xs)/(w*sum(b))
                    assert ratio==sum(b[k]*prod(x/(x-t) for x in xs[k:]) for k in range(d))/sum(b)
                    counts['barycentric_checks']+=1
    # d=1 gives the real Chebyshev benchmark, integral locations unnecessary.
    for T in range(2,45):
        for t in (F(1,13),F(1,6),F(-7,12),F(12,13)):
            a,b,da,db = 1,t,0,1
            for k in range(2,T+1):
                a,b,da,db = b,2*t*b-a,db,2*b+2*t*db-da
            P=1-b*b
            Pprime=-2*b*db
            assert Pprime**2*(1-t*t)==4*T*T*P*(1-P)
            counts['exact_chebyshev_identities']+=1
    for k in range(1,35):
        for j in range(k+1):
            y=sum((-1)**(k-i)*comb(k,i)*(i-13)**j for i in range(k+1))
            assert y==(factorial(k) if j==k else 0)
            counts['integer_difference_checks']+=1
    return counts

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Assertions required.")
    print(json.dumps(audit(),indent=2))
