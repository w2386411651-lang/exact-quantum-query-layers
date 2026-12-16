"""Exact necessary tests for all two-gap promises on 2m bits, 2 <= m <= 14.

Only the output labels are normalized.  No input reflection, endpoint
restriction, symmetry of the missing weights, or floating-point arithmetic is used.
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb, lcm, prod
from pathlib import Path
import json


def half(values):
    """Entry j is the sum selected by the bits of j. Keep equal sums."""
    sums = [0]
    for a in values:
        sums += [x + a for x in sums]
    return sums


def matches(weights):
    cut = len(weights) // 2
    left = {}
    for mask, total in enumerate(half(weights[:cut])):
        left.setdefault(total, []).append(mask)
    for mask, total in enumerate(half(weights[cut:])):
        for first in left.get(-total, ()):
            answer = first | (mask << cut)
            if answer:
                yield answer


def naive_matches(nodes, c):
    """Small-order control via the derivative of each Lagrange polynomial."""
    points = nodes + (c,)
    der = [F(prod(c - i for i in points if i not in (a, c)),
             prod(a - i for i in points if i != a)) for a in nodes]
    den = lcm(*(d.denominator for d in der))
    ints = [int(d * den) for d in der]
    return [mask for mask in range(1, 1 << len(nodes))
            if not sum(t for j, t in enumerate(ints) if mask & (1 << j))]


def complete(P, weights, u, v):
    """Use the two vanishing leading coefficients in the full grid."""
    a = sum(weights[i] for i in P if P[i])
    b = sum(i * weights[i] for i in P if P[i])
    p = F(b - v * a, (v - u) * weights[u])
    q = F(u * a - b, (v - u) * weights[v])
    if (a + weights[u] * p + weights[v] * q != 0 or
            b + u * weights[u] * p + v * weights[v] * q != 0):
        raise ArithmeticError(("invalid completed polynomial", P, u, v))
    if not (0 <= p <= 1 and 0 <= q <= 1):
        return None
    return {**P, u: p, v: q}


def exterior(m, P, gaps):
    """Interpolate the truncated probability after division by double roots."""
    for e in range(1, m):
        inner = range(-e, e + 1)
        outer = tuple(k for k in P if abs(k) > e)
        for label in (0, 1):
            roots = [i for i in inner if i not in gaps and P[i] != label]
            if len(roots) < e:
                continue

            def prob(x):
                return P[x] if label == 1 else 1 - P[x]

            def Y(x):
                return prod(x - a for a in roots)**2

            # The divided polynomial has degree <= 2m-2-2*len(roots).
            bound = 2 * m - 2 - 2 * len(roots)
            coeffs = [(k, F(prob(k), Y(k) * prod(k - j for j in outer if j != k)))
                      for k in outer if prob(k)]
            for power in range(min(len(outer), len(outer) - 1 - bound)):
                if sum(c * k**power for k, c in coeffs):
                    return False
            for i in inner:
                if i in roots:
                    continue
                z = Y(i) * sum(c * prod(i - j for j in outer if j != k)
                               for k, c in coeffs)
                if not 0 <= z <= prob(i):
                    return False
    return True


def table(m, gaps):
    grid = range(-m, m + 1)
    u, v = gaps
    centers = [i for i in (0, -1, 1) if i not in gaps]
    c = centers[0]
    nodes = tuple(i for i in grid if i not in (u, v, c))
    weights = {i: (-1 if i % 2 else 1) * comb(2 * m, m + i) for i in grid}
    scale = lcm(*range(1, 2 * m + 1))
    row = {j: {i: weights[i] * (i - u) * (i - v) * (scale // (i - j))
               for i in grid if i not in (u, v, j)} for j in centers}
    first = list(matches([row[c][i] for i in nodes]))
    if m <= 6 and first != naive_matches(nodes, c):
        raise ArithmeticError(("mismatched masks", m, gaps))
    totals = dict(nonconstant=(1 << len(nodes)) - 1, first=len(first),
                  centers=0, bounded=0, exterior=0)
    split = None
    if c == -1 and 1 in centers:
        split = dict(nonconstant=1 << (len(nodes) - 1), first=0,
                     centers=0, bounded=0, exterior=0)
    remaining = []
    for mask in first:
        P = {i: (mask >> j) & 1 for j, i in enumerate(nodes)}
        P[c] = 0
        opposite = split is not None and P[1] == 1
        if opposite:
            split["first"] += 1
        if any(sum(coef * (P[i] - P[j]) for i, coef in row[j].items())
               for j in centers[1:]):
            continue
        totals["centers"] += 1
        if opposite:
            split["centers"] += 1
        Q = complete(P, weights, u, v)
        if Q is None:
            continue
        totals["bounded"] += 1
        if opposite:
            split["bounded"] += 1
        if not exterior(m, Q, gaps):
            continue
        totals["exterior"] += 1
        if opposite:
            split["exterior"] += 1
        remaining.append(dict(gaps=gaps, ones=sorted(k for k in P if P[k]),
                              gap_probabilities=[str(Q[u]), str(Q[v])]))
    return dict(gaps=gaps, center=c, totals=totals, split=split, remaining=remaining)


def run(m):
    tables = [table(m, gaps) for gaps in combinations(range(-m, m + 1), 2)]

    def sums(name):
        return {k: sum(t[name][k] for t in tables if t[name] is not None)
                for k in tables[0]["totals"]}
    return dict(m=m, T=m-1, totals=sums("totals"), split=sums("split"),
                remaining=[a for t in tables for a in t["remaining"]], tables=tables)


def verify(row):
    """Post-run checks only. Any additional survivors trigger an error."""
    m = row["m"]
    total = comb(2*m+1, 2) * ((1 << (2*m-2)) - 1)
    split = (2*m-2) * (1 << (2*m-3))
    if (row["totals"]["nonconstant"] != total or
            row["split"]["nonconstant"] != split or row["split"]["centers"]):
        raise ArithmeticError(("coverage or split count", m))
    probability = str(F(m-1, 2*m))
    expected = [dict(gaps=(-1, 1), ones=[i for i in range(-m, m+1) if abs(i) >= 2],
                     gap_probabilities=[probability, probability])]
    if m == 3:
        expected.append(dict(gaps=(-1, 1), ones=[-2, 2], gap_probabilities=["2/5", "2/5"]))
    if sorted(row["remaining"], key=lambda a: a["ones"]) != expected:
        raise ArithmeticError(("unexpected survivor list", m, row["remaining"]))


if __name__ == "__main__":
    data = []
    for m in range(2, 15):
        item = run(m)
        print(m, item["totals"], item["split"], item["remaining"][:5], flush=True)
        data.append(item)
    Path(__file__).with_name("sieve.json").write_text(
        json.dumps(data, indent=1) + "\n", encoding="utf-8")
    for item in data:
        verify(item)
    print("All coverage, split, and survivor checks passed.")
