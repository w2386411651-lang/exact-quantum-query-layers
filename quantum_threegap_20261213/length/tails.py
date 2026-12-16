"""Exact interval bounds for three holes between the nearest opposite labels.

Use Python 3.10+ with assertions enabled.  Result entries are (d,h1,h2,h3,a).
The physical coordinate is l = |x|-m and b = d+1-a. Reflection chooses a<=b.
A zero upper endpoint in an m-range denotes an unbounded upper endpoint.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial, lcm
import json


@cache
def moment(d, r):
    """Sum s**r / C(d-1+s,s) over positive s by finite differences."""
    assert 0 <= r <= d-3
    row = [s**r for s in range(r+1)]
    value = -F(row[0])
    for i in range(r+1):
        beta = F((d-1)*factorial(i)*factorial(d-i-3), factorial(d-2))
        value += beta * row[0]
        row = [b-a for a, b in zip(row, row[1:])]
    return value


@cache
def poly(H):
    """Coefficients in ascending degree of the squared gap product."""
    p = [1]
    for h in H+H:
        p = [h*x+y for x, y in zip(p+[0], [0]+p)]
    return tuple(p)


def large():
    p = poly((1, 2, 3))
    value = sum(c*(moment(24, j)+moment(24, j+1)/12)
                for j, c in enumerate(p))/36
    for s in [2, 4, 6]:
        value -= sum(c*s**j for j, c in enumerate(p))*(1+F(s, 12))/(36*comb(23+s, s))
    assert value == F(193995791, 197269020) < 1
    return value


@cache
def moments(d, upper, a):
    """Integer-scaled bounds on odd and even sums for powers 0 through 7."""
    if upper:
        stop = upper+1-a
        base = comb(2*upper+1, upper+a)
        coeff = [F(comb(2*upper+1, upper+a+s), comb(d-1+s, s)*base)
                 for s in range(1, stop+1)]
    else:
        coeff = [F(1, comb(d-1+s, s)) for s in range(1, 61)]
    odd, even = [], []
    for i in range(8):
        o, e = sum(coeff[::2], F()), sum(coeff[1::2], F())
        if not upper:
            # Assign every omitted term to each parity for independent upper bounds.
            o, e = moment(d, i)-e, moment(d, i)-o
        odd.append(o)
        even.append(e)
        coeff = [j*x for j, x in enumerate(coeff, 1)]
    den = lcm(*(x.denominator for x in odd+even))
    return tuple(int(x*den) for x in odd), tuple(int(x*den) for x in even), den


def limits(d, H, a, upper):
    odd, even, den = moments(d, upper, a if upper else 0)
    p = poly(H)
    low = p[0]*den - sum(x*y for x, y in zip(p, odd))
    high = p[0]*den + sum(x*y for x, y in zip(p, even))
    slope = sum(x*y for x, y in zip(p, odd[1:]))
    return low, high, slope, den


def interval(d, H, a, low, high):
    b = d+1-a
    low = max(low, a-1, b-1)
    if high and low > high:
        return True
    p, q, u, s = limits(d, H, a, high)
    left = tuple(d-i for i in reversed(H))
    l, r, v, t = limits(d, left, b, high)
    # A tilt c exists with both tilted lower bounds positive.
    if p > 0 and l > 0 and d*p*l > u*l+v*p:
        return True
    ratios = [(comb(2*m+1, m+b), comb(2*m+1, m+a)) if m else (1, 1)
              for m in [low, high]]
    if all(p*t*y > x*s*r for x, y in ratios) or all(x*s*l > q*t*y for x, y in ratios):
        return True
    return any(all(t*y*(c*p-u)+s*x*((d-c)*l-v) > 0 for x, y in ratios) for c in [0, d])


def finite(d, H, a, low, high):
    if interval(d, H, a, low, high):
        return True
    if low == high:
        return False
    mid = (low+high)//2
    return finite(d, H, a, low, mid) and finite(d, H, a, mid+1, high)


def excluded(d, H, a):
    if d < 10:
        return False
    if interval(d, H, a, 13, 0):
        return True
    return interval(d, H, a, 101, 0) and finite(d, H, a, 13, 100)


def cases(d):
    for a in range(3, (d+1)//2+1):
        b = d+1-a
        for H in combinations(range(1, d), 3):
            if a == b and H > tuple(d-i for i in reversed(H)):
                continue
            if (a == 3 and H[0] != 1) or (b == 3 and H[-1] != d-1):
                continue
            yield d, *H, a


def result():
    counts, residual = {}, []
    for d in range(5, 24):
        trials = list(cases(d))
        pending = [z for z in trials if not excluded(d, z[1:4], z[4])]
        counts[d] = (len(trials), len(pending))
        residual.extend(pending)
    return dict(large=str(large()), counts=counts, residual=residual)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(result()))
