"""Independent exact tail check for all two- and three-hole intervals.

Run python -B interval_check.py.  Neither tails.py nor the LP verifier is
imported.  The only external input is the list of branch roots in
separators.json.  All geometry and bounds are regenerated below.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, lcm, prod
from pathlib import Path
import json


@cache
def moments(d, a, upper, degree):
    """Bound odd and even moments. Upper=None denotes an unbounded interval."""
    assert degree <= d-3
    sums = [[F(0)]*(degree+1) for _ in range(2)]
    stop = 96 if upper is None else upper+1-a
    assert stop >= 0
    w = F(1)
    for s in range(1, stop+1):
        w *= F(s, d-1+s)
        if upper is not None:
            w *= F(upper+2-a-s, upper+a+s)
        row = sums[s % 2]
        term = w
        for j in range(degree+1):
            row[j] += term
            term *= s

    if upper is None:
        # w_s = 1 / C(d+s-1,s). Sum G_s-G_(s+1) from n to infinity with
        # G_s = (s+d-1) s^j w_s and G_(s+1) = (s+1)^(j+1) w_s.
        n = stop+1
        w *= F(n, d-1+n)
        tail = []
        for j in range(degree+1):
            lower = sum(comb(j+1, i)*tail[i] for i in range(j))
            total = ((n+d-1)*n**j*w + lower)/(d-2-j)
            tail.append(total)
            # Charging the full positive remainder to each parity is safe.
            for row in sums:
                row[j] += total
    den = lcm(*(v.denominator for row in sums for v in row))
    even, odd = [tuple(int(v*den) for v in row) for row in sums]
    return den, even, odd


@cache
def coefficients(holes):
    """Elementary symmetric sums for the squared product."""
    roots = holes*2
    return tuple(sum(prod(t) for t in combinations(roots, i))
                 for i in reversed(range(len(roots)+1)))


def endpoint(d, a, holes, upper):
    c = coefficients(holes)
    den, even, odd = moments(d, 0 if upper is None else a, upper, len(c))
    p = c[0]*den - sum(t*u for t, u in zip(c, odd))
    q = c[0]*den + sum(t*u for t, u in zip(c, even))
    u = sum(t*v for t, v in zip(c, odd[1:]))
    return p, q, u, den


def universal(d, size):
    # Bound the normalized odd tail after multiplication by y+d/2.
    p, _, u, den = endpoint(d, 0, tuple(range(1, size+1)), None)
    k = den*prod(range(1, size+1))**2
    bound = F(d*(k-p)+2*u, d*k)
    assert 0 < bound < 1
    return str(bound)


@cache
def ratio(a, b, m):
    if m is None:
        return F(1)
    assert 3 <= a <= b <= m+1
    return prod((F(m+2-j, m+j) for j in range(a+1, b+1)), start=F(1))


def impossible(d, a, holes, lo, hi):
    """Eliminate the unknown endpoint ratio by intersecting linear constraints."""
    b = d+1-a
    p, q, u, right_den = endpoint(d, a, holes, hi)
    opposite = tuple(sorted(d-h for h in holes))
    l, r, v, left_den = endpoint(d, b, opposite, hi)
    # Rescale the endpoint ratio by the two moment denominators. If the
    # signed zeroth moment on the right is X and its left counterpart Y,
    # then X=tY, p<=X<=q, l<=Y<=r, and dX<=u+t*v by the first moment.
    scale = F(right_den, left_den)
    lower = ratio(a, b, lo)*scale
    upper = ratio(a, b, hi)*scale
    for A, B in [(p, r), (-q, -l), (d*p-u, v), (-u, v-d*l)]:
        # All four necessary conditions have the form A <= t*B.
        if B > 0:
            lower = max(lower, F(A, B))
        elif B < 0:
            upper = min(upper, F(A, B))
        elif A > 0:
            return True
    return lower > upper


def separated(d, a, holes):
    start = max(13, d-a)
    if impossible(d, a, holes, start, None):
        return True
    if not impossible(d, a, holes, 121, None):
        return False
    ranges = [(start, 120)]
    while ranges:
        lo, hi = ranges.pop()
        if impossible(d, a, holes, lo, hi):
            continue
        if lo == hi:
            return False
        mid = (lo+hi)//2
        ranges.extend([(lo, mid), (mid+1, hi)])
    return True


def geometries(d, size):
    reps = set()
    for a in range(3, d-1):
        b = d+1-a
        for gaps in combinations(range(2-b, a), size):
            if (a == 3 and 2 not in gaps) or (b == 3 and -1 not in gaps):
                continue
            direct = (a, tuple(sorted(a-g for g in gaps)))
            reflected = (b, tuple(g+b-1 for g in gaps))
            reps.add(min(direct, reflected))
    return reps


def verify():
    data = json.loads(Path(__file__).with_name('separators.json').read_text(encoding='utf-8'))
    roots = {tuple(map(int, k.split('/')[0].split('.'))) for k in data if not k.startswith('S')}
    # Add the roots of the two non-LP branches explicitly.
    roots.update([(6, 1, 2, 4, 3), (8, 2, 4, 6, 4)])
    assert all(len(k) in (4, 5) for k in roots)
    result = {}
    for size, cutoff in [(2, 15), (3, 24)]:
        deferred = {z for z in roots if len(z) == size+2}
        total = checked = 0
        for d in range(5, cutoff):
            for a, holes in geometries(d, size):
                total += 1
                key = (d, *holes, a)
                if key in deferred:
                    deferred.remove(key)
                    continue
                assert d >= 2*size+4 and separated(d, a, holes), key
                checked += 1
        assert not deferred, deferred
        result[str(size)] = dict(geometries=total, strictly_excluded=checked,
                                 deferred=total-checked, universal_from=cutoff,
                                 odd_tail_bound=universal(cutoff, size))
    return dict(verified=True, by_inner_holes=result)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(verify(), indent=2))
