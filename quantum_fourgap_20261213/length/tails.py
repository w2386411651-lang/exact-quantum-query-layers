"""Four missing layers. Exact prefilter for m>=13 and fixed central labels.

Run python -B tails.py. Each unresolved geometry is [d, h1, ..., hk, a],
where b=d-a and the holes strictly inside (-b,a) are at a-h1,...,a-hk.
The other 4-k holes may be anywhere outside this interval's endpoints.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial, lcm, prod
import json

CUTOFF = (6, 9, 15, 24, 35)
START = 13
SPLIT = 120


def powers(H):
    c = [1]
    for h in H+H:
        c = [h*x+y for x, y in zip(c+[0], [0]+c)]
    return c


@cache
def moments(k, d, a, upper):
    """Odd/even upper bounds in ascending powers with a common denominator."""
    assert d >= 2*k+4
    stop = 96 if upper is None else upper-a
    assert stop >= 0
    odd, even = [F(0)]*(2*k+2), [F(0)]*(2*k+2)
    w = F(1)
    for s in range(1, stop+1):
        w *= F(s, s+d-1)
        if upper is not None:
            w *= F(upper-a-s+1, upper+a+s)
        row = odd if s % 2 else even
        z = w
        for j in range(len(row)):
            row[j] += z
            z *= s
    if upper is None:
        # Sum G_s - G_(s+1) from n onwards, G_s=(s+d-1)*s^j/C(d-1+s,s).
        n = stop+1
        w *= F(n, n+d-1)
        tail = []
        for j in range(len(odd)):
            z = ((n+d-1)*n**j*w + sum(comb(j+1, i)*tail[i] for i in range(j)))/(d-j-2)
            tail.append(z)
            odd[j] += z
            even[j] += z
    den = lcm(*(x.denominator for x in odd+even))
    return tuple(int(x*den) for x in odd), tuple(int(x*den) for x in even), den


def endpoint(d, H, a=0, upper=None):
    C = powers(H)
    odd, even, den = moments(len(H), d, a, upper)
    return (den*C[0]-sum(i*j for i, j in zip(C, odd)),
            den*C[0]+sum(i*j for i, j in zip(C, even)),
            sum(i*j for i, j in zip(C, odd[1:])), den)


def universal(k):
    d = CUTOFF[k]
    p, _, u, den = endpoint(d, tuple(range(1, k+1)))
    scale = den * factorial(k)**2
    bound = F((scale-p)*d+2*u, d*scale)
    assert 0 < bound < 1
    return bound


@cache
def eta(a, b, m):
    if m is None:
        return F(1)
    assert a <= b <= m
    return F(prod(range(m-b+1,m-a+1)), prod(range(m+a+1,m+b+1)))


def excludes(d, a, right, left, low, upper):
    # Find the possible ratio t for signed endpoint sums X=tY. The tilted
    # identity gives dX<=u+t*v. Compare only integers after clearing scales.
    p, q, u, s = right
    l, r, v, z = left
    b = d-a
    lower = eta(a, b, low)
    higher = eta(a, b, upper)
    n, e = lower.numerator*s, lower.denominator*z
    N, E = higher.numerator*s, higher.denominator*z
    for A, B in ((p, r), (-q, -l), (d*p-u, v), (-u, v-d*l)):
        if B > 0 and A*e > B*n:
            n, e = A, B
        elif B < 0 and A*E > B*N:
            N, E = -A, -B
        elif B == 0 and A > 0:
            return True
    return n*E > N*e


def finite(d, a, H, rev, lo, hi):
    right = endpoint(d, H, a, hi)
    left = endpoint(d, rev, d-a, hi)
    if excludes(d, a, right, left, lo, hi):
        return True
    if lo == hi:
        return False
    middle = (lo+hi)//2
    return (finite(d, a, H, rev, lo, middle)
            and finite(d, a, H, rev, middle+1, hi))


def lengths(d, H, rev):
    for a in range(3, d//2+1):
        b = d-a
        if a == b and H > rev:
            continue
        if (a <= 5 and 1 not in H) or (b <= 5 and d-1 not in H):
            continue
        yield a


def screen(k, d):
    count, pending = 0, []
    for H in combinations(range(1, d), k):
        rev = tuple(d-h for h in reversed(H))
        possible = list(lengths(d, H, rev))
        count += len(possible)
        if not possible:
            continue
        if d < 2*k+4:
            pending.extend((d, *H, a) for a in possible)
            continue
        right = endpoint(d, H)
        left = endpoint(d, rev)
        p, _, u, _ = right
        l, _, v, _ = left
        # This strict test works for every a and every m at once.
        if p > 0 and l > 0 and d*p*l > u*l+v*p:
            continue
        for a in possible:
            lo = max(START, d-a)
            if excludes(d, a, right, left, lo, None):
                continue
            if (excludes(d, a, right, left, SPLIT+1, None)
                    and finite(d, a, H, rev, lo, SPLIT)):
                continue
            pending.append((d, *H, a))
    return count, pending


def result():
    bounds = {}
    counts = {}
    residual = []
    for k, cutoff in enumerate(CUTOFF):
        bounds[k] = str(universal(k))
        counts[k] = {}
        for d in range(6, cutoff):
            count, pending = screen(k, d)
            counts[k][d] = (count, len(pending))
            residual.extend(pending)
    assert (6, 1, 2, 4, 5, 3) in residual
    return dict(cutoffs=CUTOFF, bounds=bounds, counts=counts, residual=residual)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(result()))
