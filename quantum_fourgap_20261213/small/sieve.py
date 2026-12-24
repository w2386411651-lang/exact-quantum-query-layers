"""Four missing layers on 2m bits. Integer and rational necessary tests only.

Only outputs are normalized. We use one representative per reflection orbit
of gap sets. Even for symmetric gaps no reflection symmetry of labels is used.
"""

from fractions import Fraction as R
from itertools import combinations
from math import comb, lcm, prod
from pathlib import Path
import argparse
import json


def reflect(gaps):
    return tuple(-x for x in reversed(gaps))


def sums(weights):
    out = [0]
    for w in weights:
        out += [x+w for x in out]
    return out


def join(weights):
    """All nonempty masks with weight zero. Preserve collisions on both sides."""
    k = len(weights)//2
    left = sums(weights[:k])
    right = sums([-x for x in weights[k:]])
    positions = {v: i for i, v in enumerate(left)}
    if len(positions) == len(left):
        return [positions[v] | (j << k) for j, v in enumerate(right)
                if v in positions and j]
    # The left zero sum need not be unique. Reconstruct all matches in order.
    hits = {v: [] for v in right if v in positions}
    for i, v in enumerate(left):
        if v in hits:
            hits[v].append(i)
    return [i | (j << k) for j, v in enumerate(right) if v in hits
            for i in hits[v] if i or j]


def brute(m, gaps, c):
    """At development sizes differentiate each full Lagrange basis directly."""
    D = tuple(i for i in range(-m, m+1) if i not in gaps)
    nodes = tuple(i for i in D if i != c)
    rows = []
    for j in D:
        if abs(j) > 2:
            continue
        row = []
        for i in nodes:
            if i == j:
                row.append(sum(R(1, i-x) for x in D if x != i))
            else:
                row.append(R(prod(j-x for x in D if x not in (i, j)),
                             prod(i-x for x in D if x != i)))
        unit = lcm(*(a.denominator for a in row))
        rows.append([int(a*unit) for a in row])
    return {tuple(x for j, x in enumerate(nodes) if mask & (1 << j))
            for mask in range(1, 1 << len(nodes))
            if all(sum(a for j, a in enumerate(row) if mask & (1 << j)) == 0
                   for row in rows)}


def newton(nodes, x):
    """Compute the linear interpolation functional at x by backward substitution.

    Newton's formula is sum_j [t_0,...,t_j] P * product_{i<j}(x-t_i).
    Propagate the coefficients back through the divided-difference recurrence.
    """
    a = [R(1)]
    for t in nodes[:-1]:
        a.append(a[-1]*(x-t))
    for j in range(len(nodes)-1, 0, -1):
        for i in range(j, len(nodes)):
            v = a[i]/(nodes[i]-nodes[i-j])
            a[i] = v
            a[i-1] -= v
    return a


def interpolation(nodes, gaps, rho, weights):
    rows = {}
    for x in gaps:
        # Multiply the probability by the cubic vanishing at the other gaps.
        # Its (2m)-th difference is zero.
        den = weights[x]*prod(x-t for t in gaps if t != x)
        coeff = {k: -(rho[k]//(k-x)) for k in nodes}
        if [R(coeff[k], den) for k in nodes] != newton(nodes, x):
            raise ArithmeticError(('Newton interpolation mismatch', gaps, x))
        rows[x] = den, coeff
    return rows


def exterior(m, Q, gaps):
    """Interior double roots and exact interpolation on the exterior grid."""
    for e in range(2, m):
        inner = range(-e, e+1)
        outer = tuple(k for k in Q if abs(k) > e)
        for a in (0, 1):
            roots = [i for i in inner if i not in gaps and Q[i] != a]
            if len(roots) < e-1:
                continue

            def prob(k):
                return Q[k] if a else 1-Q[k]

            def Y(k):
                return prod(k-i for i in roots)**2

            degree = 2*m-4-2*len(roots)
            coefs = [(k, R(prob(k), Y(k)*prod(k-j for j in outer if j != k)))
                     for k in outer if prob(k)]
            for j in range(min(len(outer), len(outer)-1-degree)):
                if sum(v*k**j for k, v in coefs):
                    return False
            for i in inner:
                if i in roots:
                    continue
                value = Y(i)*sum(v*prod(i-l for l in outer if l != k)
                                 for k, v in coefs)
                if not 0 <= value <= prob(i):
                    return False
    return True


def process(m, gaps, weights, scale):
    centers = [j for j in (2, -2, 1, -1, 0) if j not in gaps]
    c = centers[0]
    D = tuple(k for k in weights if k not in gaps)
    nodes = tuple(k for k in D if k != c)
    rho = {k: weights[k]*prod(k-x for x in gaps) for k in D}
    row = [rho[k]*(scale//(k-c)) for k in nodes]
    hits = join(row)
    labels = []
    if hits:
        # Each remaining derivative is a homogeneous linear function of
        # the labels at nodes, including its diagonal coefficient.
        rows = []
        for j in centers[1:]:
            r = {k: rho[k]*(scale//(k-j)) for k in D if k != j}
            r[j] = -sum(r.values())
            rows.append(r)
        for mask in hits:
            ones = tuple(k for j, k in enumerate(nodes) if mask & (1 << j))
            if all(not sum(r[i] for i in ones) for r in rows):
                labels.append(ones)
    if m <= 6:
        if set(labels) != brute(m, gaps, c) or len(set(labels)) != len(labels):
            raise ArithmeticError(('brute force mismatch', m, gaps))
        if {reflect(w) for w in labels} != brute(m, reflect(gaps), -c):
            raise ArithmeticError(('reflected brute force mismatch', m, gaps))
    passed = 0
    remaining = []
    if labels:
        rows = interpolation(D, gaps, rho, weights)
        for ones in labels:
            missing = {x: R(sum(v[i] for i in ones), den)
                       for x, (den, v) in rows.items()}
            if not all(0 <= y <= 1 for y in missing.values()):
                continue
            passed += 1
            Q = {i: int(i in ones) for i in D}
            Q.update(missing)
            if exterior(m, Q, gaps):
                remaining.append(dict(gaps=gaps, ones=ones,
                                      probabilities=[str(missing[k]) for k in gaps]))
    return c, (len(hits), len(labels), passed, len(remaining)), remaining


def run(m):
    weights = {k: (-1 if k % 2 else 1)*comb(2*m, m+k) for k in range(-m, m+1)}
    scale = lcm(*range(1, 2*m+1))
    orbits = total = 0
    counts = [0]*4
    sparse, remaining = [], []
    for gaps in combinations(weights, 4):
        reverse = reflect(gaps)
        if gaps > reverse:
            continue
        mult = 1 if gaps == reverse else 2
        c, values, survivors = process(m, gaps, weights, scale)
        orbits += 1
        total += mult
        counts = [a+mult*b for a, b in zip(counts, values)]
        if values[0]:
            sparse.append([*gaps, c, mult, *values])
        remaining.extend(survivors)
        if mult == 2:
            for t in survivors:
                remaining.append(dict(gaps=reverse, ones=reflect(t['ones']),
                                      probabilities=t['probabilities'][::-1]))
    expected = comb(2*m+1, 4)
    if total != expected or 2*orbits != expected+comb(m, 2) or len(remaining) != counts[3]:
        raise ArithmeticError(('coverage error', m))
    if not any(t['gaps'] == (-2, -1, 1, 2) and t['ones'] == tuple(i for i in weights if abs(i) >= 3)
               for t in remaining):
        raise ArithmeticError(('generalized Deutsch-Jozsa missing', m))
    return dict(m=m, T=m-2, orbits=orbits, gap_sets=total,
                total=total*((1 << (2*m-4))-1), first=counts[0], all_centers=counts[1],
                bounded=counts[2], exterior=counts[3], remaining=remaining, sparse=sparse)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--start', type=int, default=3)
    parser.add_argument('--stop', type=int, default=16)
    parser.add_argument('--quick', action='store_true',
                        help='recompute 3..13, compare to the archived tables without writing')
    args = parser.parse_args()
    if args.quick:
        args.start, args.stop = 3, 13
    recap = []
    if not 3 <= args.start <= args.stop:
        parser.error('require 3 <= start <= stop')
    for m in range(args.start, args.stop+1):
        result = run(m)
        path = Path(__file__).with_name(f'm{m:02}.json')
        if args.quick:
            if result['exterior'] != 1:
                raise ArithmeticError(('additional candidates', m, result['remaining']))
            if json.loads(json.dumps(result)) != json.loads(path.read_bytes()):
                raise ArithmeticError(('archive mismatch', m))
            recap.append(result)
            continue
        path.write_text(json.dumps(result, separators=(',', ':'))+'\n', encoding='utf-8')
        del result['sparse']
        print(json.dumps(result), flush=True)
    if args.quick:
        fields = ['orbits', 'gap_sets', 'total', 'first', 'all_centers', 'bounded', 'exterior']
        print(json.dumps(dict(verified=True, start=3, stop=13,
                              totals={k: sum(r[k] for r in recap) for k in fields},
                              all_gdj=True)))
