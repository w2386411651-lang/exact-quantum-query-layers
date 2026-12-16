"""Exact checks of the scalar functional on individual nonnegative terms."""
from fractions import Fraction as F
from math import factorial, prod
import json


def R(j, x):
    return prod(x-j+1+2*h for h in range(j))


def H(i, x):
    return F(R(i-1, x), R(i, x))


def main():
    cases = weights = checks = zero = negative = 0
    max_ratio, min_third = F(), F(1000)
    for i in range(7, 31):
        for T in range(i+3, i+21):
            cases += 1
            p = i+1
            q = i+2
            def w(k):
                return H(i, k)*F(k, k*k-i*i)
            def v(k):
                return (F(k, i)*H(i, i)/H(i, k)
                        *F((p*p-i*i)*(q*q-i*i), (k*k-p*p)*(k*k-q*q)))
            keys = [i] + list(range(i+3, T+1))
            assert v(i)==1
            assert v(i+3)>F(9,4)
            min_third = min(min_third, v(i+3))
            for k in range(i+4, T+1, 2):
                ratio = v(k)*w(p)/w(k)
                assert ratio < F(15,2)
                max_ratio = max(max_ratio, ratio)
                weights += 1
            normalized = {k: F((-1)**(k-i),factorial(T-k)*factorial(T+k))*v(k)
                          for k in keys}
            for ell in range(T+1):
                if ell < i and ell % 2 == i % 2:
                    continue
                # The square of the monic polynomial forced by all B zeros.
                roots = [t for t in range(-ell, ell+1)
                         if (abs(t)<i and abs(t)%2 == i%2) or abs(t) in (p,q)]
                if len(roots)>ell:
                    assert ell == i+2
                    continue
                data = {k: normalized[k]*prod((a*a-k*k) for a in range(ell+1,T+1))
                        *prod((k-t)**2 for t in roots) for k in keys if k<=ell}
                for j in range(ell-len(roots)+1):
                    value = sum(c*k**(2*j) for k,c in data.items())
                    if ell == i:
                        expected = H(i,i)*F(i**(2*j), 2*i)
                    elif ell == i+1:
                        expected = H(i,i)*F(p*p-i*i, 2*i)
                    else:
                        expected = 0
                    assert value == expected, (i,T,ell,j,value,expected)
                    checks += 1
                    zero += expected == 0
                    if expected:
                        assert value>0 and -value<0
                        negative += 1
    slack = F(1)+F(15,2)*F(9,100)-F(9,4)*F(82,109)
    assert slack == -F(77,4360)
    print(json.dumps(dict(cases=cases, even_ratios=weights,
                          max_even_ratio=str(max_ratio), min_third=str(min_third),
                          terms=checks, zero_terms=zero, positive_terms=negative,
                          upper_bound=str(slack)), indent=2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    main()
