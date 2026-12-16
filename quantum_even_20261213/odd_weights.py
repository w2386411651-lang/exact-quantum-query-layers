"""Rational certificates for two end nodes of a constant interior interval."""
from fractions import Fraction as F
from math import comb, factorial, prod
import json


def bound(d, p, degree, parity):
    """Upper bound for sum_{i>=1, i%2=parity} p(i)/binom(d-1+i,i)."""
    assert d>=degree+3
    values = [p(i) for i in range(degree+1)]
    # Newton expansion, summing binom(i,k) by beta integration from i=0.
    total = -p(0)
    for k in range(degree+1):
        total += values[0]*F((d-1)*factorial(k)*factorial(d-k-3),factorial(d-2))
        values = [b-a for a,b in zip(values,values[1:])]
    total -= sum(F(p(i),comb(d-1+i,i)) for i in range(1,121) if i%2!=parity)
    return total


def run():
    rows = []
    for d,h in [(8,1),(7,2),(6,3)]:
        p = lambda t:(1+F(t,h))**2*(1+F(t,d-1) if d==8 else 1+F(2*t,d))
        upper = bound(d,p,3,1)
        assert upper<1, (d,h,upper)
        rows.append(dict(d=d,h=h,upper=str(upper)))
    # k=1 represents the physical radius 3/2. The largest displacement
    # between the two radii occurs at 3/2 and d-3/2.
    for d,h in [(7,1),(6,1),(6,2),(5,1)]:
        k=2 if (d,h)==(6,2) else 1
        ratio=prod(F(14-u,14+u) for u in range(k+1,d-k))
        left=(d-h)**2-bound(d,lambda t:(d-h+t)**2,2,1)
        right=h*h+bound(d,lambda t:(h+t)**2,2,0)
        assert ratio*left>right,(d,h,ratio,left,right)
        rows.append(dict(d=d,h=h,ratio=str(ratio),left=str(left),right=str(right),
                         margin=str(ratio*left-right)))
    return rows


if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions required")
    print(json.dumps(run(),indent=2))
