"""Cross-check the fixed odd-grid certificates with exact arithmetic.

Usage: python -B recheck.py
The split roots and residual geometries use the original case selection.
At each leaf the second calculation differentiates the product weights
directly, then interpolates the cleared polynomial by finite differences.
Only the final comparisons at each leaf call the original verifier.
"""

from collections import Counter, defaultdict
from fractions import Fraction as R
from functools import cache
from math import factorial, lcm, prod
from pathlib import Path
import json
import runpy


HERE = Path(__file__).resolve().parent
START, N = 13, 32


def unique(pairs):
    obj = dict(pairs)
    assert len(obj) == len(pairs), "duplicate object key"
    return obj


def radius(x):
    return (abs(2*x - 1) - 1) // 2


def sign(x):
    return -1 if x & 1 else 1


@cache
def scale(h, t):
    """Absolute binomial weight on the grid [-h, h+1]."""
    assert -h <= t <= h+1
    return R(factorial(h)*factorial(h+1), factorial(h+t)*factorial(h+1-t))


@cache
def outside_derivative(h, i):
    """Signed binomial weight at i times the derivative of W_h at i.

    With G_h(X) = product(X-j, -h <= j <= h+1), the normalized W_h is
    (-1)^(m-h) h! (h+1)! G_m(X) / [m! (m+1)! G_h(X)].
    At an outside node only G'_m(i) contributes.
    """
    assert radius(i) > h
    return R(sign(h+1)*factorial(h)*factorial(h+1),
             prod(i-j for j in range(-h, h+2)))


def tail(w):
    assert sum(w.values()) == 0
    # The truncated grid is [-N, N+1]. Both omitted tails have |x| >= N+1.
    extent = max(map(abs, w))
    assert extent < N
    bound = R()
    for k in range(1, 5):
        moment = sum(a * i**k for i, a in w.items())
        bound += abs(moment) * R(2, k*N**k)
    geometric = R(N+1, N+1-extent)
    return bound + R(2, 5*N**5) * geometric * sum(abs(a*i**5) for i, a in w.items())


def basis_data(labels, K):
    """Enumerate inequality descriptors in the file format's index order."""
    rows = [('bound', x) for x in range(-N, N+2) if x not in labels]
    bases = {}
    for z in (0, 1):
        touched = set()
        for h in range(1, K):
            roots = tuple(i for i in labels if labels[i] == z and radius(i) <= h)
            count = 2*(h-len(roots))-1
            if count < 1:
                continue
            # Equal radii use the smaller integer first.
            grid = [x for s in range(h+1) for x in (-s, s+1) if x not in roots]
            assert count <= len(grid)
            touched.update(grid)
            bases[z, h] = roots, tuple(grid[:count])
            rows.extend(('positive', z, h, x, scale(h, x)) for x in grid[count:])
            if count > 1:
                for s in range(h+1, K+1):
                    rows.extend(('positive', z, h, x, 1) for x in (-s, s+1))
                rows.extend(('positive', z, h, R(2*s+1, 2), 1) for s in range(-K, K+1))
        rows.extend(('balance', z, x) for x in sorted(touched))
    return bases, rows


def independent_form(labels, cert):
    assert set(cert) == {'coeff', 'add'}
    K = max(map(radius, labels))
    assert 1 <= K <= START
    w = dict(zip(labels, map(R, cert['coeff']), strict=True))
    bases, rows = basis_data(labels, K)
    fixed, free = defaultdict(R), defaultdict(R)

    def probability(x, value):
        if x in labels:
            fixed['L', radius(x)] += labels[x]*value
        else:
            free['P', x] += value

    def sos(z, h, x, factor):
        # Interpolate S_{z,h}(x) after dividing by the forced double roots.
        roots, pts = bases[z, h]
        if not factor or x in roots:
            return
        for t in pts:
            if x in pts and x != t:
                continue
            numerator = prod(x-j for j in roots)**2 * prod(x-j for j in pts if j != t)
            denominator = prod(t-j for j in roots)**2 * prod(t-j for j in pts if j != t)
            free['V', z, h, t] += factor * R(numerator, denominator) / scale(h, t)

    # Group the off-diagonal terms by evaluation point x, not by derivative i.
    for x in range(-N, N+2):
        c = sum(a/(x-i) for i, a in w.items() if i != x)
        probability(x, sign(x)*c)
    # At nodes -r and r+1 the two signs from the diagonal logarithmic
    # derivative and the signed weight combine to the same factor (-1)^r.
    for i, a in w.items():
        if labels[i]:
            r = radius(i)
            fixed['D', r] += sign(r)*a
        for h in range(1, radius(i)):
            z = labels[i]
            if (z, h) in bases:
                sos(z, h, i, sign(z)*a*outside_derivative(h, i))
    for idx, weight in cert['add']:
        assert type(idx) is int and 0 <= idx < len(rows)
        factor = R(weight)
        assert factor >= 0
        kind, *args = rows[idx]
        if kind == 'bound':
            x, = args
            fixed['L', radius(x)] += factor
            probability(x, -factor)
        elif kind == 'positive':
            z, h, x, multiplier = args
            sos(z, h, x, factor*multiplier)
        else:
            assert kind == 'balance'
            z, x = args
            fixed['L', radius(x)] += z*factor
            probability(x, sign(z)*factor)
            for h in range(max(1, radius(x)), K):
                if (z, h) in bases:
                    sos(z, h, x, -factor*scale(h, x))
    for key, c in free.items():
        if c > 0:
            fixed['L', radius(key[-1])] += c
    fixed['L', 0] += tail(w)
    return {k: v for k, v in fixed.items() if v}


@cache
def cleared(m, k, tag, r):
    """Integer value after multiplying by (m+33)!(m+k)! / [(m+1)!m!]."""
    assert tag in ('L', 'D') and 0 <= r <= N
    if r > m:
        assert tag == 'L'
        return 0
    a, b = divmod(factorial(m+N+1)*factorial(m+k),
                  factorial(m-r)*factorial(m+r+1))
    assert b == 0
    if tag == 'L':
        return a
    assert r+1 <= k
    # Compute the Lagrange diagonal at x=r+1 on the actual full grid.
    value = sum(R(a, r+1-t) for t in range(-m, m+2) if t != r+1)
    assert value.denominator == 1
    return value.numerator


def independent_coefficients(form):
    k = max([0]+[r+1 for tag, r in form if tag == 'D'])
    degree = N + k
    unit = lcm(*(v.denominator for v in form.values()))
    ints = [(v.numerator * (unit // v.denominator), tag, r)
            for (tag, r), v in form.items()]
    # Use one extra sample to check that the next difference vanishes.
    seq = [sum(a*cleared(m, k, tag, r) for a, tag, r in ints)
           for m in range(START, START+degree+2)]
    coeff = [0]*(degree+1)
    basis = [1]
    for j in range(degree+1):
        q, rem = divmod(seq[0], factorial(j))
        assert not rem
        for i, t in enumerate(basis):
            coeff[i] += q*t
        # The next basis is multiplied by z-j, with z=m-13.
        basis = [a-j*b for a, b in zip([0]+basis, basis+[0])]
        seq = [b-a for a, b in zip(seq, seq[1:])]
    assert seq == [0]
    return [R(x, unit) for x in coeff]


def leaves(certs):
    """Walk the original roots and residual geometries with fresh prefix tests."""
    import exhaust
    assert Path(exhaust.__file__).resolve() == HERE/'exhaust.py'
    seen = {}
    triples = set()
    counts = Counter()

    def visit(key, labels, lo, hi, group):
        holes = hi-lo+1-len(labels)
        assert 0 <= holes <= 3 and set(labels.values()) == {0, 1}
        assert all(lo <= x <= hi and radius(x) <= START for x in labels)
        if key in ('6.1.2.4.3/00', '8.2.4.6.4/0'):
            i = -3 if key.startswith('6.') else 4
            assert [labels[i+j] for j in (-1, 0, 1)] == [0, 1, 0]
            assert max(radius(i-1), radius(i+1)) <= 4
            assert all(sum(v == 0 and radius(x) <= h for x, v in labels.items()) >= h
                       for h in range(1, 4))
            assert key not in triples
            triples.add(key)
            return
        if key in certs:
            assert key not in seen
            seen[key] = labels
            counts[group] += 1
            return
        x = min((lo-1, hi+1), key=lambda t: (radius(t), t))
        assert radius(x) <= 7, key
        for value in (0, 1, None):
            if value is None and holes == 3:
                continue
            if value is not None and radius(x) == 2:
                neighbor = x+1 if x < 0 else x-1
                if neighbor in labels and labels[neighbor] != value:
                    continue
            more = labels if value is None else {**labels, x: value}
            visit(key+('?' if value is None else str(value)), more,
                  min(lo, x), max(hi, x), group)

    for s in exhaust.initial():
        labels = {x: int(ch) for x, ch in enumerate(s, -1) if ch != '?'}
        visit('S'+s+'/', labels, -1, 2, 'split')
    for folder in ('inner', 'length'):
        case_split = runpy.run_path(str(HERE.parent/folder/'tails.py'))['result']()
        for entry in case_split['residual']:
            d, *holes, a = entry
            labels = {x: int(x == a or x == a-d) for x in range(a-d, a+1)
                      if a-x not in holes}
            visit('.'.join(map(str, entry))+'/', labels, a-d, a, folder)
    assert len(triples) == 2 and set(seen) == set(certs)
    return seen, counts, triples


def main():
    from oddverify import check_form, polynomial
    certs = json.loads((HERE/'separators.json').read_bytes(), object_pairs_hook=unique)
    assert len(certs) == 652
    seen, counts, triples = leaves(certs)
    number = 0
    for key, labels in seen.items():
        cert = certs[key]
        form = independent_form(labels, cert)
        coeff = independent_coefficients(form)
        assert max(coeff) < 0, key
        original = check_form(labels, cert)
        assert form == original, (key, "linear form")
        expected = polynomial(original, START)
        assert len(expected) == len(coeff), (key, "degree")
        for j, (a, b) in enumerate(zip(coeff, expected)):
            assert a == b, (key, j, a, b)
        number += len(coeff)
    return dict(verified=True, start=START, cutoff=N, certificates=len(seen),
                groups=counts, three_point_prefixes=sorted(triples),
                identical_forms=len(seen), identical_negative_coefficients=number,
                zero_extra_differences=len(seen),
                shared_inputs=['exhaust.initial', 'inner/tails.py', 'length/tails.py'])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(main(), indent=2))
