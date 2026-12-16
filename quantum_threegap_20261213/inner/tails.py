"""Exact odd-grid checks of the two-interior-gap tail estimates."""
from math import comb
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
import json


def total(d, polynomial):
    # Sum over i=1,2,...  Polynomial degree at most d-3.
    harmonic = result = F(0)
    for j in range(1, d):
        harmonic += F(1, j)
        result += (-1)**j * (d-1) * comb(d-2, j-1) * polynomial(-j) * harmonic
    return result


def large():
    p = lambda i: (1+i)**2 * (1+F(i, 2))**2 * (1+F(2*i, 15))
    return total(15, p) - sum(p(i)/comb(14+i, i) for i in range(2, 13, 2))


def cases(d):
    for a in range(3, (d+1)//2 + 1):
        b = d+1-a
        for h, k in combinations(range(1, d), 2):
            if a == b and h+k > d:
                continue
            if (a == 3 and h != 1) or (b == 3 and k != d-1):
                continue
            yield d, h, k, a


@lru_cache(None)
def envelope(d, h, k, a, hi):
    def p(i):
        return (i+h)**2 * (i+k)**2
    def bound(poly, parity):
        if hi is None:
            return total(d, poly)-sum(F(poly(i), comb(d-1+i, i))
                                       for i in range(1+parity, 81, 2))
        return sum(F(poly(i)*comb(2*hi+1, hi+a+i), comb(2*hi+1, hi+a)*comb(d-1+i, i))
                   for i in range(2-parity, hi+2-a, 2))
    return p(0)-bound(p, 1), p(0)+bound(p, 0), bound(lambda i: i*p(i), 1)


def interval(d, h, k, a):
    if d < 8:
        return False
    b = d+1-a
    def ratio(m):
        return F(comb(2*m+1, m+b), comb(2*m+1, m+a)) if m is not None else F(1)
    lo = 13
    for hi in (20, 34, 60, 120, None):
        ratios = (ratio(lo), ratio(hi))
        p, q, u = envelope(d, h, k, a, hi)
        l, r, v = envelope(d, d-k, d-h, b, hi)
        outside = all(p > x*r for x in ratios) or all(x*l > q for x in ratios)
        if not outside:
            if not any(all(c*p-u+x*((d-c)*l-v)>0 for x in ratios)
                       for c in (F(j, 2) for j in range(2*d+1))):
                return False
        if hi is not None:
            lo = hi+1
    return True


def result():
    assert large() < 1
    counts = {}
    residual = []
    for d in range(5, 15):
        trials = list(cases(d))
        pending = [z for z in trials if not interval(*z)]
        counts[d] = (len(trials), len(pending))
        residual += pending
    return {'large': str(large()), 'counts': counts, 'residual': residual}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(result()))
