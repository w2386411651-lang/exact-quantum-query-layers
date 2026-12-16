"""Exact tests for all choices of three missing layers on 2m+1 bits.

Only the output labels are normalized.  There is no symmetry assumption
on the missing weights or the labels.  Adapted from the earlier two-gap test.
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb, lcm, prod
from pathlib import Path
import json


def subsets(weights):
    """The sum indexed by a mask appears at the index given by that mask."""
    values = [0]
    for w in weights:
        values += [v + w for v in values]
    return values


def matches(weights):
    """All nonempty zero-sum subsets in increasing mask order."""
    split = len(weights) // 2
    left = {}
    for low, value in enumerate(subsets(weights[:split])):
        left.setdefault(value, []).append(low)
    for high, value in enumerate(subsets(weights[split:])):
        for low in left.get(-value, ()):
            mask = low | (high << split)
            if mask:
                yield mask


def exhaustive(nodes, center):
    """Small-size control with rows obtained from Lagrange products."""
    points = nodes + (center,)
    row = [F(prod(center - j for j in points if j not in (center, k)),
             prod(k - j for j in points if j != k)) for k in nodes]
    scale = lcm(*(a.denominator for a in row))
    ints = [int(scale * a) for a in row]
    return [mask for mask in range(1, 1 << len(nodes))
            if not sum(a for j, a in enumerate(ints) if mask & (1 << j))]


def newton_at_gaps(P, gaps):
    """Independent interpolation control using Newton divided differences."""
    nodes = sorted(P)
    coeff = [F(P[j]) for j in nodes]
    for d in range(1, len(nodes)):
        for j in range(len(nodes) - 1, d - 1, -1):
            coeff[j] = (coeff[j] - coeff[j - 1]) / (nodes[j] - nodes[j - d])
    for x in gaps:
        z = coeff[-1]
        for j in range(len(nodes) - 2, -1, -1):
            z = z * (x - nodes[j]) + coeff[j]
        yield z


def complete(P, gaps, weights):
    """Recover each missing value with a quadratic vanishing at the others."""
    Q = P.copy()
    for x in gaps:
        y, z = (j for j in gaps if j != x)
        num = -sum(weights[k] * (k - y) * (k - z) for k in P if P[k])
        Q[x] = F(num, weights[x] * (x - y) * (x - z))
    if [Q[x] for x in gaps] != list(newton_at_gaps(P, gaps)):
        raise ArithmeticError(("inconsistent completion", gaps, P))
    return Q


def exterior(m, Q, gaps):
    """After dividing out interior double roots, interpolate on the exterior."""
    for e in range(1, m):
        inner = range(-e, e + 2)
        outer = tuple(k for k in Q if k not in inner)
        for a in (0, 1):
            roots = [i for i in inner if i not in gaps and Q[i] != a]
            if len(roots) < e:
                continue

            def probability(k):
                return Q[k] if a else 1 - Q[k]

            def Y(k):
                return prod(k - i for i in roots)**2

            degree = 2 * m - 2 - 2 * len(roots)
            terms = [(k, F(probability(k),
                           Y(k) * prod(k - j for j in outer if j != k)))
                     for k in outer if probability(k)]
            for s in range(min(len(outer), len(outer) - 1 - degree)):
                if sum(c * k**s for k, c in terms):
                    return False
            for i in inner:
                if i in roots:
                    continue
                num = Y(i) * sum(c * prod(i - j for j in outer if j != k)
                                 for k, c in terms)
                if not 0 <= num <= probability(i):
                    return False
    return True


def table(m, gaps):
    grid = range(-m, m + 2)
    centers = tuple(i for i in (0, 1, -1, 2) if i not in gaps)
    c = centers[0]
    nodes = tuple(k for k in grid if k not in gaps and k != c)
    weights = {i: (-1 if i % 2 else 1) * comb(2*m + 1, m + i) for i in grid}
    rho = {i: weights[i] * prod(i - x for x in gaps) for i in grid if i not in gaps}
    scale = lcm(*range(1, 2*m + 2))
    rows = {j: {i: r * (scale // (i - j)) for i, r in rho.items() if i != j}
            for j in centers}
    first = list(matches([rows[c][i] for i in nodes]))
    if m <= 6 and first != exhaustive(nodes, c):
        raise ArithmeticError(("mismatched masks", m, gaps))

    def stationary(P, points):
        return all(not sum(b * (P[i] - P[j]) for i, b in rows[j].items())
                   for j in points)

    # These controls are not included in the nonconstant-label counts.
    for value in (0, 1):
        P = dict.fromkeys(rho, value)
        Q = complete(P, gaps, weights)
        if (not stationary(P, centers) or any(Q[i] != value for i in grid)
                or not exterior(m, Q, gaps)):
            raise ArithmeticError(("constant control failed", m, gaps, value))

    counts = dict(total=(1 << len(nodes)) - 1, first=len(first), centers=0,
                  bounded=0, exterior=0)
    remaining = []
    for mask in first:
        P = {k: (mask >> j) & 1 for j, k in enumerate(nodes)}
        P[c] = 0
        if not stationary(P, centers[1:]):
            continue
        counts["centers"] += 1
        Q = complete(P, gaps, weights)
        if not all(0 <= Q[i] <= 1 for i in gaps):
            continue
        counts["bounded"] += 1
        if not exterior(m, Q, gaps):
            continue
        counts["exterior"] += 1
        remaining.append(dict(gaps=gaps, ones=sorted(k for k in P if P[k]),
                              missing=[str(Q[i]) for i in gaps]))
    return dict(gaps=gaps, center=c, counts=counts, remaining=remaining)


def run(m):
    tables = [table(m, gaps) for gaps in combinations(range(-m, m + 2), 3)]
    counts = {k: sum(t["counts"][k] for t in tables) for k in tables[0]["counts"]}
    remaining = [r for t in tables for r in t["remaining"]]
    triples = comb(2*m + 2, 3)
    if (len(tables) != triples or counts["total"] != triples * ((1 << (2*m-2)) - 1)
            or counts["exterior"] != len(remaining)):
        raise ArithmeticError(("coverage or count failed", m))
    return dict(m=m, n=2*m+1, T=m-1, triples=triples, counts=counts,
                remaining=remaining, tables=tables)


if __name__ == "__main__":
    data = []
    for m in range(2, 15):
        item = run(m)
        print(m, item["triples"], item["counts"], item["remaining"][:5], flush=True)
        data.append(item)
    Path(__file__).with_name("sieve.json").write_text(
        json.dumps(data, indent=1) + "\n", encoding="utf-8")
