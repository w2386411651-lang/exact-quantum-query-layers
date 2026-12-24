"""Exact arithmetic checks for the two boundary layers on either side."""
from fractions import Fraction as Q
from math import gcd, isqrt
import json


def run():
    pairs = even = odd = square = coprime = 0
    for m in range(3, 256):
        M, L = m*m, (m-1)**2
        assert gcd(M, L) == 1
        for u in range(M+1, M+1+m):
            assert gcd(u, u-M, u-L) == 1
            coprime += 1
        for a in range(1, m-1):
            r = a*a
            U = m*(m-1)-r
            W = (M-r)*(L-r)
            S = Q(1,M-r)+Q(1,L-r)
            assert U >= 3*m-4
            assert W == U*U-r
            assert S == Q(2*U+1,W)
            if S*r <= 1:
                assert r <= Q(U*U,2*U+2) < Q(U,2) < 2*U-1
                even += 1
            if S*r < 4:
                assert r < 4/S < 2*U-1
                assert (U-1)**2 < W < U*U
                odd += 1
            if isqrt(W)**2 == W:
                assert S*r >= 4
                square += 1
            pairs += 1
    return dict(coprime_tests=coprime, candidate_peaks=pairs,
                even_slope_passes=even, odd_slope_passes=odd,
                square_weights=square, square_and_slope=0)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    print(json.dumps(run(),indent=2))
