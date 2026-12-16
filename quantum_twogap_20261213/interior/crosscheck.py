"""Second exact calculation of the two-gap separators.

Run python -B crosscheck.py. Only the final comparison uses the original
verifier. The independent calculation uses factorial ratios, derivatives of
the product weights, and interpolation in the integer parameter m.
"""
from collections import defaultdict
from fractions import Fraction as R
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path
import json


@lru_cache(None)
def weight(m, t):
    if abs(t) > m:
        return R(0)
    return R(factorial(m)**2, factorial(m-t) * factorial(m+t))


def differences(row):
    return [y-x for x, y in zip(row, row[1:])]


def moment(d, degree, poly):
    """Sum poly(s)/C(d+s-1,s) for s >= 1 in a binomial basis."""
    assert degree <= d-3
    row = [poly(x) for x in range(degree+1)]
    ans = -R(row[0])
    for j in range(degree+1):
        beta = R((d-1)*factorial(j)*factorial(d-j-3), factorial(d-2))
        ans += beta * row[0]
        row = differences(row)
    return ans


def extreme_bounds():
    def large(s):
        return (1+s)**2 * (1+R(s, 2))**2 * (1+R(2*s, 15))

    def late(s):
        return (1+R(s, 6))**3 * (1+R(s, 5))**2 * (1+R(s, 7))**2

    x = moment(15, 5, large) - sum(large(j)/comb(14+j, j) for j in range(2, 13, 2))
    y = moment(12, 7, late)
    assert x < 1 and 2*y < 1
    return [str(x), str(y)]


@lru_cache(None)
def endpoint(d, u, v, a, short):
    def poly(s):
        return (s+u)**2 * (s+v)**2

    def term(s):
        factor = weight(30, a+s)/weight(30, a) if short else 1
        return factor * R(poly(s), comb(s+d-1, d-1))

    odd = sum(term(s) for s in range(1, 61, 2))
    even = sum(term(s) for s in range(2, 61, 2))
    tilt = sum(s*term(s) for s in range(1, 61, 2))
    if not short:
        # Charge the entire uncomputed tail to each parity separately.
        tail = moment(d, 4, poly) - odd - even
        slope = moment(d, 5, lambda s: s*poly(s)) - sum(s*term(s) for s in range(1, 61))
        assert tail > 0 and slope > 0
        odd += tail
        even += tail
        tilt += slope
    return poly(0)-odd, poly(0)+even, tilt


def separates(d, h, k, a):
    b = d-a
    for short in [False, True]:
        eta = [weight(m, b)/weight(m, a) for m in ([14, 30] if short else [31])]
        if not short:
            eta.append(R(1))
        p, q, u = endpoint(d, h, k, a, short)
        low, high, v = endpoint(d, d-k, d-h, b, short)
        margins = [min(p-t*high for t in eta), min(t*low-q for t in eta)]
        for j in range(2*d+1):
            margins.append(min(R(j, 2)*(p-t*low) + t*d*low-u-t*v for t in eta))
        if max(margins) <= 0:
            return False
    return True


def geometries(d):
    """Enumerate actual hole coordinates, then quotient by reflection."""
    out = set()
    for a in range(2, d-1):
        b = d-a
        for g, j in combinations(range(1-b, a), 2):
            if (a == 2 and j != 1) or (b == 2 and g != -1):
                continue
            both = [(d, a-j, a-g, a), (d, b+g, b+j, b)]
            out.add(min(both, key=lambda z: (z[1]+z[2], z[-1])))
    return out


def enumerate_leaves(certs):
    seen = {}
    geometry = {}

    def cover(root, known, order, control=False):
        # A prefix-free binary code covers every extension iff its Kraft sum is 1.
        codes = {}
        for key in certs:
            head, *bits = key.split('/')
            if head == root:
                assert all(b in ('0', '1') for b in bits)
                codes[''.join(bits)] = key
        if control:
            assert root == '4.1.3.2' and '111111' not in codes
            assert known == {-2: 1, 0: 0, 2: 1} and set(order) == {-5, -4, -3, 3, 4, 5}
            codes['111111'] = None
        assert set(order).isdisjoint(known) and len(set(order)) == len(order)
        assert all(len(tag) <= len(order) for tag in codes)
        assert sum(R(1, 2**len(tag)) for tag in codes) == 1
        for a, b in combinations(codes, 2):
            assert not a.startswith(b) and not b.startswith(a)
        for tag, key in codes.items():
            if key is not None:
                assert key not in seen
                seen[key] = {**known, **dict(zip(order, map(int, tag)))}

    for u in range(2, 8):
        vals = {-1: 0, 1: 1, -2: 0}
        if u != 2:
            vals[2] = 1
        order = [x for i in (3, 4, 5, 6) for x in (-i, i) if x != u]
        cover('split'+str(u), vals, order)

    for d in range(4, 15):
        group = {}
        for z in sorted(geometries(d)):
            _, h, k, a = z
            if z == (6, 2, 4, 3):
                group[z] = 'balanced'
            elif d >= 8 and separates(*z):
                group[z] = 'interval'
            else:
                group[z] = 'derivatives'
                known = {x: int(x == a or x == a-d) for x in range(a-d, a+1)
                         if x not in (a-h, a-k)}
                outside = [x for x in range(-14, 15) if x < a-d or x > a]
                order = sorted(outside, key=lambda x: (abs(x), -x))[:6]
                cover('.'.join(map(str, z)), known, order, d == 4)
        geometry[d] = group
    assert set(certs) == set(seen)
    return seen, geometry


def parity(k):
    return 1-2*(k % 2)


def newton_coefficients(values):
    """Recover ordinary power coefficients from samples at 0,1,..."""
    cs = [R(0)]*len(values)
    basis = [1]
    for q in range(len(cs)):
        for j, x in enumerate(basis):
            cs[j] += R(x, factorial(q))*values[0]
        basis = [a-q*b for a, b in zip([0]+basis, basis+[0])]
        values = differences(values)
    return cs


def separator(vals, record):
    """Build the combined equation without constructing any derivative rows."""
    radius = max(map(abs, vals))
    assert radius <= 14
    w = dict(zip(vals, map(R, record['coeff']), strict=True))
    assert sum(w.values()) == 0
    lhs, harmonic, free = defaultdict(R), defaultdict(R), defaultdict(R)

    def put(x, c):
        if x in vals:
            lhs[abs(x)] += c*vals[x]
        else:
            free['P', x] += c

    # The order of the inequality descriptors is part of the certificate format.
    rows = []
    for x in range(-32, 33):
        put(x, parity(x)*sum(c*R(1, x-i) for i, c in w.items() if i != x))
        if x not in vals:
            rows.append(('prob', x))
        elif vals[x]:
            harmonic[abs(x)] += (-1 if x > 0 else 1)*parity(x)*w[x]

    bases, zero = {}, {}
    for z in [0, 1]:
        touched = set()
        for h in range(1, radius):
            roots = {x for x in vals if vals[x] == z and abs(x) <= h}
            if len(roots) >= h:
                continue
            pts = sorted(set(range(-h, h+1))-roots, key=lambda x: (abs(x), x))
            touched.update(pts)
            count = 2*(h-len(roots))-1
            zero[z, h], bases[z, h] = roots, pts[:count]
            for x in pts[count:]:
                rows.append(('nonneg', z, h, x, weight(h, x)))
            if count >= 3:
                for t in range(h+1, radius+1):
                    for x in (-t, t):
                        rows.append(('nonneg', z, h, x, 1))
                for t in range(-radius, radius):
                    rows.append(('nonneg', z, h, R(2*t+1, 2), 1))
        for x in sorted(touched):
            rows.append(('balance', z, x))

    def add_sos(z, h, x, factor):
        roots, pts = zero[z, h], bases[z, h]
        for t in pts:
            if x in roots or (x in pts and x != t):
                continue
            coord = prod(R(x-y, t-y)**2 for y in roots)
            coord *= prod(R(x-y, t-y) for y in pts if t != y)
            free['V', z, h, t] += factor*coord/weight(h, t)

    # Differentiate the product W_h at its simple root i. This gives
    # lambda_i W'_h(i) = (-1)^h (h!)^2 / product_{j=-h}^h (i-j).
    for z, h in bases:
        for i, c in w.items():
            if abs(i) > h and vals[i] == z:
                direct = R(parity(h)*factorial(h)**2, prod(i-j for j in range(-h, h+1)))
                add_sos(z, h, i, c*parity(z)*direct)
    for idx, f in record['add']:
        factor = R(f)
        assert 0 <= idx < len(rows) and factor >= 0
        rule, *rhs = rows[idx]
        if rule == 'prob':
            x = rhs[0]
            lhs[abs(x)] += factor
            put(x, -factor)
        elif rule == 'nonneg':
            z, h, x, scale = rhs
            add_sos(z, h, x, factor*scale)
        else:
            assert rule == 'balance'
            z, x = rhs
            lhs[abs(x)] += factor*z
            put(x, parity(z)*factor)
            for h in range(max(abs(x), 1), radius):
                if (z, h) in bases:
                    add_sos(z, h, x, -factor*weight(h, x))

    for key, c in free.items():
        if c > 0:
            lhs[abs(key[-1])] += c
    lhs[0] += sum(R(2, j*32**j)*abs(sum(c*i**j for i, c in w.items())) for j in range(1, 5))
    lhs[0] += R(2, 5*32**5)*R(33, 33-radius)*sum(abs(c*i**5) for i, c in w.items())
    maxr = max([r for r in harmonic if harmonic[r]]+[0])

    def sample(m):
        val = sum(v*weight(m, r) for r, v in lhs.items())
        val += sum(v*weight(m, r)*sum(R(1, j) for j in range(m-r+1, m+r+1))
                   for r, v in harmonic.items())
        return val * R(factorial(m+32)*factorial(m+maxr), factorial(m)**2)

    # Degree at most 32 + maxr after clearing denominators.
    return newton_coefficients([sample(m) for m in range(14, 14+33+maxr)])


def main():
    path = Path(__file__).resolve().with_name('certificates.json')
    certs = json.loads(path.read_text(encoding='utf-8'))
    bounds = extreme_bounds()
    leaves, geometry = enumerate_leaves(certs)
    polynomials = {k: separator(v, certs[k]) for k, v in leaves.items()}
    assert all(max(cs) < 0 for cs in polynomials.values())

    # Compare only after completing all independent calculations.
    import certify
    import coverage
    assert Path(coverage.__file__).resolve() == path.with_name('coverage.py')
    assert Path(certify.__file__).resolve() == path.with_name('certify.py')
    assert bounds == coverage.extremes()
    for d, group in geometry.items():
        assert set(group) == set(coverage.cases(d))
        for z, route in group.items():
            if d >= 8:
                assert (route == 'interval') == coverage.interval(*z)
    for key, vals in leaves.items():
        original = certify.polynomial(certify.check_form(vals, certs[key]), 14)
        assert polynomials[key] == original, key
    split = sum(k.startswith('split') for k in leaves)
    return dict(verified=True, bounds=bounds, geometries=sum(map(len, geometry.values())),
                certificates=len(leaves), split=split, central=len(leaves)-split,
                identical_negative_coefficients=sum(map(len, polynomials.values())))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(main(), indent=2))
