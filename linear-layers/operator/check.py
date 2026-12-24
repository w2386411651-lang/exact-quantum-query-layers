"""Exact tests for the query-removal lemma, using only the standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod
import json


def pair(z, i, k):
    return ((z >> i) & 1) - ((z >> k) & 1)


def test_slice(m, p, out):
    # Permutation symmetry lets us choose adjacent pairs and i=2p.
    n, M, i = 2*m, m-p, 2*p
    for x in range(-M, M+1):
        rho = F(M+x, 2*M)
        count = 2**p*comb(2*M, M+x)
        by_t = [count*(1-rho), count*rho]
        count_next = 2**(p+1)*comb(2*M-2, M+x-1) if abs(x)<M else 0
        # Test all point masses, hence the two linear functionals on the layer.
        signed = []
        for z in range(1 << n):
            if z.bit_count() != x+m:
                continue
            P = prod(pair(z, j, j+1) for j in range(0, i, 2))
            t = z >> i & 1
            on_slice = F(P, by_t[t]) if P else F(0)
            on_layer = F(P, count)
            diff = 0
            if count_next:
                diff = 2*sum(F(P*pair(z, i, k), count_next)
                             for k in range(i+1, n))/(2*M-1)
                assert (2*t-1)*on_slice == diff
            assert on_layer + (t-rho)*diff == on_slice
            out['slice_point_masses'] += 1
            if P:
                signed.append((z, P*(t-rho)))
        # (t-rho)P is orthogonal to every monomial of degree <= p.
        for mon in range(1 << n):
            if mon.bit_count() <= p:
                assert not sum(c for z, c in signed if z & mon == mon)
                out['orthogonality'] += 1
        # Compare both evaluation coefficients in (8).
        for A, B in [(1, 0), (0, 1)]:
            z0, z1 = A-(x+M)*B, A+(M-x)*B
            assert (1-rho)*z0-rho*z1 == F((x*x-M*M)*B-x*A, M)
            out['phase_equalities'] += 1


def monic(roots):
    # Descending coefficients.
    row = [1]
    for a in roots:
        row = [x-a*y for x, y in zip(row+[0], [0]+row)]
    return row


def symmetric(S):
    return all(-a in S for a in S)


def test_recurrence(m, v, d, A, B, out):
    # Unnormalised (9), valid even if an intermediate leading term vanishes.
    # Record a zero pad to subtract equal-degree multiples directly.
    D, E = monic(A), monic(B)
    for p in range(d-1, -1, -1):
        M = m-p
        shifted = [x-E[0]*y-M*M*z for x,y,z in
                   zip(E+[0,0],D+[0],[0,0]+E)]
        assert shifted[0] == 0
        q = d-p
        gap = sum(a**(2*q-1) for a in A) - sum(b**(2*q-1) for b in B)
        assert shifted[1]*(2*q-1) == gap
        out['moment_coefficients'] += 1
        if gap:
            return
        E = shifted[2:]
    out['all_odd_moments'] += 1
    outer = all(prod(t-a for a in A) == prod(t+a for a in A)
                for t in range(m-d+1,m+1))
    if outer:
        out['both_conditions'] += 1
        if v <= 2*d:
            assert symmetric(A) and symmetric(B)
            out['reflection_range'] += 1


def main():
    out = Counter()
    for m in range(1,6):
        for p in range(m):
            test_slice(m,p,out)
    for m in range(1,7):
        for d in range(1,m+1):
            S = range(d-m,m-d+1)
            for v in range(1,m-d+2):
                for A in combinations(S,v):
                    for B in combinations([x for x in S if x not in A],v-1):
                        test_recurrence(m,v,d,A,B,out)
                        out['disjoint_root_sets'] += 1
    return dict(out)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    print(json.dumps(main(), indent=2, sort_keys=True))
