"""Independent arithmetic checks of the window and depth proofs. Python 3.9+."""
from math import comb, factorial, prod
from fractions import Fraction as F


def check_window():
    count = 0
    for u in range(1, 13):
        start = max(u, 2*u*u-2)
        for T in range(start, start+6):
            B = [comb(2*T, T+i) for i in range(T+1)]
            def b(i):
                return B[abs(i)] if abs(i) <= T else 0
            D = sum(F(1, T+i) for i in range(1-u, u+1))
            S = 0
            for a in range(2, T+u+1, 2):
                x, y = b(u-a), b(u+a)
                assert x+y <= 2*b(u)
                assert x-y <= a*D*(x+y)
                S += F(x, a*(a-1)) + F(y, a*(a+1))
            assert S < b(u)*(1+D)
            count += 1
    return count


def check_terms(k):
    r = 2*k-2
    T = 8*k*k-9*k+1
    count, direct = 0, 0
    for z, y in [(1, k), (0, k-1)]:
        for q in range(y):
            e = y-q
            if e % 2 != z:
                continue
            nu = (e+z)//2
            N = r+2*q
            sites = [q-2*j-z for j in range(q+1)]
            c = {x: prod(F(y-i, x-i) for i in sites if i != x) for x in sites}
            for j, x in enumerate(sites):
                assert abs(c[x]) == F(nu, nu+j)*comb(nu+q, q)*comb(q, j)
            a = {x: (k-x)*(k-x-1) for x in sites}
            beta = F(factorial(N)*factorial(e-1), factorial(N+e))*sum(
                F(c[x]**2*a[x], comb(N, q-x)) for x in sites)
            assert beta <= 1
            if z and nu == 1 and q in (1, 2):
                assert beta == (1 if q == 1 else F(11, 21))
            if z and q == 0 and nu == 2:
                assert beta == F(1, 35)
            count += 1
            if k > 6:
                continue
            B = lambda x: comb(2*T+r, T-x)
            for s in (r, r+4):
                W = lambda x: prod((T-x-i)*(T+s+x-i) for i in range(T-q))
                Y = -prod(T-y-i for i in range(T-q) if i != T-y)*prod(T+s+y-i for i in range(T-q))
                assert W(y) == 0 and Y*(-1)**z > 0
                lhs = sum(F(c[x]**2*a[x]*B(y)*abs(Y), B(x)*W(x)) for x in sites)
                assert lhs == beta if s == r else lhs < beta
                direct += 1
    return count, direct


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print('windows', check_window())
    results = [check_terms(k) for k in range(2, 41)]
    print('beta bounds', sum(x for x, _ in results), 'direct product checks', sum(y for _, y in results))
