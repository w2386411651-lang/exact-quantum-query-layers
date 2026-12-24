"""Independent arithmetic and coverage audit of four-gap length/tails.json.

No imports from the search. Use a binomial polynomial basis, exact all-index
sums and parity subtractions. Test feasibility by the smallest common sum.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, lcm, prod
from pathlib import Path
import json


@cache
def functionals(d, k, radius, cap):
    """Even and odd tail sums for polynomials supplied on 0,...,2k+1."""
    n = 2*k+1
    assert n <= d-3
    # At infinity start with the exact all-index sum (excluding s=0).
    # Deduct the other parity up to 96. At finite cap use exact binomials.
    if cap is None:
        all_s = [F(d-1, (d-2)*comb(d-3,r)) - (r == 0) for r in range(n+1)]
        last = 96
    else:
        last = cap-radius
        assert last >= 0
    weights = [[F(0)]*(n+1) for _ in range(2)]
    for s in range(1, last+1):
        weight = F(1, comb(s+d-1, d-1))
        if cap is not None:
            weight *= F(comb(2*cap, cap+radius+s), comb(2*cap, cap+radius))
        for r in range(min(s,n)+1):
            weights[s%2][r] += weight*comb(s,r)
    if cap is None:
        weights = [[x-y for x,y in zip(all_s,row)] for row in reversed(weights)]
    # Newton coefficients are forward differences of the supplied values.
    direct = [[sum((-1)**(r-i)*comb(r,i)*row[r] for r in range(i,n+1))
               for i in range(n+1)] for row in weights]
    unit = lcm(*(v.denominator for row in direct for v in row))
    even, odd = [[int(unit*v) for v in row] for row in direct]
    return unit, even, odd


def endpoint(d, holes, radius=0, cap=None):
    scale, even, odd = functionals(d, len(holes), radius if cap is not None else 0, cap)
    values = [prod(i+h for h in holes)**2 for i in range(len(odd))]
    origin = values[0]*scale
    low = origin - sum(x*y for x,y in zip(odd,values))
    high = origin + sum(x*y for x,y in zip(even,values))
    tilt = sum(i*x*y for i,(x,y) in enumerate(zip(odd,values)))
    return low, high, tilt, scale


def charged_bound(k, d):
    H = tuple(range(1, k+1))
    p, _, u, unit = endpoint(d, H)
    c = unit*prod(H)**2
    limit = F(c-p, c) + F(2*u, d*c)
    assert 0 < limit < 1
    return str(limit)


@cache
def ratio(d, a, cap):
    return F(1) if cap is None else F(comb(2*cap, cap+d-a), comb(2*cap, cap+a))


def feasible(d, a, right, left, first, last):
    # p <= X <= q, l*t <= X <= r*t, d*X <= u+v*t.
    p, q, u = (F(x,right[-1]) for x in right[:3])
    l, r, v = (F(x,left[-1]) for x in left[:3])
    least = ratio(d, a, first)
    greatest = ratio(d, a, last)
    assert 0 < least <= greatest and r >= l and min(u,v) >= 0
    if l <= 0:
        t = greatest
        x = max(p, t*l)
    else:
        x = max(p, least*l)
        t = min(greatest, x/l)
    return x <= min(q, r*t, (u+v*t)/d)


def classify(d, a, H, J, right, left):
    lo = max(13,d-a)
    if not feasible(d, a, right, left, lo, None):
        return False
    if feasible(d, a, right, left, 121, None):
        return True
    pending = [(lo,120)]
    while pending:
        low, high = pending.pop()
        if not feasible(d, a, endpoint(d,H,a,high),endpoint(d,J,d-a,high),low,high):
            continue
        if low == high:
            return True
        width = (high-low)//3+1
        pending.extend((j,min(j+width-1,high)) for j in range(low,high+1,width))
    return False


def burnside(k,d):
    oriented = fixed = 0
    for a in range(3,d-2):
        b = d-a
        fixed_holes = (a <= 5)+(b <= 5)
        if k < fixed_holes:
            continue
        oriented += comb(d-1-fixed_holes,k-fixed_holes)
        if a == b:
            fixed = comb(a-1-fixed_holes//2, (k-fixed_holes)//2)
    assert (oriented+fixed)%2 == 0
    return (oriented+fixed)//2


def screen(k,d):
    pending = set()
    count = 0
    for H in combinations(range(1,d),k):
        J = tuple(d-x for x in H[::-1])
        choices = [a for a in range(3,d-2) if (a,H) <= (d-a,J) and
                   (a >= 6 or 1 in H) and (d-a >= 6 or 1 in J)]
        count += len(choices)
        if not choices:
            continue
        if d < 2*k+4:
            pending.update((d, *H, a) for a in choices)
            continue
        right = endpoint(d,H)
        left = endpoint(d,J)
        p, _, u, _ = right
        l, _, v, _ = left
        if min(p,l) > 0 and u*l+v*p < d*l*p:
            continue
        for a in choices:
            if classify(d,a,H,J,right,left):
                pending.add((d,*H,a))
    assert count == burnside(k,d), (k, d, count, burnside(k,d))
    return count, pending


def audit():
    limits = [6,9,15,24,35]
    bounds = {str(k): charged_bound(k,d) for k,d in enumerate(limits)}
    counts = {str(k): {} for k in range(5)}
    waiting = set()
    for k, limit in enumerate(limits):
        for d in range(6,limit):
            count, pending = screen(k,d)
            waiting.update(pending)
            counts[str(k)][str(d)] = [count,len(pending)]
    # All decisions precede access to the target file.
    archive = json.loads((Path(__file__).resolve().parents[1]/"length"/"tails.json").read_bytes())
    assert limits == archive["cutoffs"] and bounds == archive["bounds"]
    assert counts == archive["counts"]
    expected = set(map(tuple,archive["residual"]))
    assert len(expected) == len(archive["residual"]) and waiting == expected
    report = {}
    for k, limit in enumerate(limits):
        total = sum(v[0] for v in counts[str(k)].values())
        deferred = sum(v[1] for v in counts[str(k)].values())
        report[str(k)] = dict(universal_from=limit, geometries=total,
                             strictly_excluded=total-deferred, deferred=deferred)
    return dict(verified=True, by_inner_holes=report, pending=len(waiting))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    print(json.dumps(audit()))
