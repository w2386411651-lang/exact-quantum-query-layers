"""Exact branch probabilities for the two-query, six-bit construction.

The six-dimensional vector is represented in units of 1/sqrt(6).
The pair register stores actual amplitudes.
"""
from fractions import Fraction as F
from itertools import combinations, product
import json

N = 6
PAIRS = list(combinations(range(N), 2))


def split(a):
    c = sum(a, F()) / N
    return ([c - F(4, 5)*(x-c) for x in a],
            {(i, j): F(3, 5*N)*(a[i]-a[j]) for i, j in PAIRS})


def dot(u, v):
    return sum((a*b for a, b in zip(u, v, strict=True)), F())


def audit():
    basis = [tuple(int(i == k) for i in range(N)) for k in range(N)]
    for a, b in product(basis, repeat=2):
        u, p = split(a)
        v, q = split(b)
        assert dot(u, v)/N + dot(p.values(), q.values()) == dot(a, b)/N
    counts = [0]*(N+1)
    layers = [None]*(N+1)
    for bits in product((0, 1), repeat=N):
        s = tuple(1-2*t for t in bits)
        w = sum(bits)
        p, pairs_out = split(s)
        b = tuple(x*y for x, y in zip(p, s, strict=True))
        norm = dot(b, b)/N
        accept = norm - (sum(b)/N)**2
        assert 0 <= accept <= norm
        pair_norm = pair_accept = F()
        for (i, j), amp in pairs_out.items():
            assert (amp == 0) == (s[i] == s[j])
            r = [s[k] for k in range(N) if k != i and k != j]
            pair_norm += amp**2
            pair_accept += amp**2 * F(sum(r), len(r))**2
        assert norm + pair_norm == 1 and 0 <= pair_accept <= pair_norm
        x = w-3
        assert accept == F((9-x*x)*x*x, 25)
        assert pair_accept == F((9-x*x)*x*x, 100)
        out = accept + pair_accept
        if w in (0, 1, 3, 5, 6):
            assert out == int(w in (1, 5))
        if counts[w]:
            assert layers[w] == out
        counts[w] += 1
        layers[w] = out
    return {'strings': sum(counts), 'promised': sum(counts[w] for w in [0, 1, 3, 5, 6]),
            'isometry_entries': N*N, 'layers': [str(x) for x in layers]}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps(audit(), sort_keys=True))
