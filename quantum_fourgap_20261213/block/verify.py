"""Exact certificates for a central block surrounded by two pairs of gaps.

Run with Python 3.12. No optimization or third-party modules are needed.
The optional search in discover.py is not used here.
"""
from fractions import Fraction as F
from math import comb, prod
import json


CERTIFICATES = [
 (1,F(0),(267,-22,-534,44024,-214504,300000,-152941,23497)),
 (1,F(1,2),(418,-35,-836,36205,-100000,-5487,100000,-35079)),
 (2,None,(-93,593,-494104,282610,-600936,1000000,-88511,-137877)),
 (3,None,(-50,-2,-84153,100000,-18487,-66,4874,-2989)),
 (4,None,(1643,37,-61262003,100000000,-42881787,4211957,-12093,-89356)),
]


def product_poly(shifts):
    """Polynomial coefficients in ascending order for prod (z + b)."""
    out = [1]
    for b in shifts:
        out = [x + b*y for x, y in zip([0]+out, out+[0])]
    return out


def kernel(c, k):
    return sum(F(w, k*k-i*i) for i, w in c.items() if k != i)


def tail_bound(c):
    # C(k) < 0 at all k >= 15. Clear denominators in the variable k^2-225.
    numerator = [0] * len(c)
    for i, w in c.items():
        shifts = [225 - t*t for t in c if t != i]
        for r, a in enumerate(product_poly(shifts)):
            numerator[r] += w*a
    assert len(numerator) == 6 and max(numerator) < 0
    # Only even k have negative summands. Factor out L_m(16).
    tail = sum(F(w, i)*sum(F(1, 16-i+2*l) for l in range(i))
               for i, w in c.items())
    assert tail < 0
    return tail


def lower_bound(j, case, certificate):
    """Key k >= 0 stands for L_m(k). Key -k < 0 for L_m(k)*D_x(k)."""
    J = j+2
    h, l, *d = certificate
    indices = list(range(1, j+1)) + list(range(J+1, 9))
    c = dict(zip(indices, d, strict=True))
    ext = {i:w for i, w in c.items() if i > j}
    coeff = {}
    for k in range(J+1):
        factor = 2*(-1)**k if k else 1
        u = factor*(h+l*k*k-kernel(ext, k))
        r = factor*kernel(c, k)
        if k <= j:
            coeff[k] = r + min(u, 0)
            if k:
                coeff[k] -= F(factor*c[k], 4*k*k)
                coeff[-k] = -F(factor*c[k], 2*k)
        else:
            # V(k) <= R(k) on the two gaps. Minimize on the three vertices.
            coeff[k] = min(0, r, r+u)
    for k in range(9, 15):
        r = 2*(-1)**k * kernel(c, k)
        if k == 9 and case is not None:
            if case:
                assert r > 0
            coeff[k] = case*r
        else:
            coeff[k] = min(0, r)
    coeff[16] = tail_bound(c)
    return coeff


def polynomial(co, j):
    """Multiply by prod_{i=1}^16 (m+i) prod_{i=1}^j (m+i); write m=z+13."""
    out = [F()] * (17+j)
    for key, weight in co.items():
        k = abs(key)
        base = (list(range(1-k, 1)) + list(range(k+1, 17)) + list(range(1, j+1)))
        assert len(base) == 16+j
        for omit in ([None] if key >= 0 else range(1-k, k+1)):
            nums = base.copy()
            if omit is not None:
                nums.remove(omit)
            for r, y in enumerate(product_poly(13+t for t in nums)):
                out[r] += weight*y
    return out


def crosscheck(j, case, certificate, poly):
    """Recompute at degree+1 points using unweighted Lagrange sums and vertices."""
    J = j+2
    h, l, *d = certificate
    c = dict(zip([i for i in range(1, 9) if i <= j or i > J], d, strict=True))
    for m in range(13, 13 + len(poly)):
        def L(k):
            return F(comb(2*m, m+k), comb(2*m, m))

        def lam(k):
            return L(k) * (2*(-1)**k if k else 1)

        # Build each vertex contribution as a sum over the eight identities.
        lower = F()
        for k in list(range(J+1)) + list(range(9, 15)):
            if k <= j:
                choices = [(1, 0), (1, 1)]
            elif k <= J:
                choices = [(0, 0), (1, 0), (1, 1)]
            elif k == 9 and case is not None:
                choices = [(case, 0), (int(case > 0), 0)]
            else:
                choices = [(0, 0), (1, 0)]
            def contribution(r, v):
                val = (h+l*k*k)*v
                for i, weight in c.items():
                    if k != i:
                        val += F(weight, k*k-i*i) * (r if i <= j else r-v)
                    else:
                        val -= weight*r*sum(F(1, i*i-t*t) for t in range(m+1) if t != i)
                return lam(k)*val
            lower += min(contribution(r, v) for r, v in choices)
        # Sum the even series independently to 30 and add the telescoped suffix.
        for k in range(16, 31, 2):
            lower += 2*L(16)*sum(F(w, k*k-i*i) for i, w in c.items())
        lower += L(16)*sum(F(w, i)*sum(F(1, 32-i+2*t) for t in range(i))
                           for i, w in c.items())
        denom = prod(range(m+1, m+17))*prod(range(m+1, m+j+1))
        assert denom*lower == sum(y*(m-13)**k for k, y in enumerate(poly))


def verify():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    assert [(j, b) for j, b, _ in CERTIFICATES] == [
        (1, 0), (1, F(1, 2)), (2, None), (3, None), (4, None)]
    report = []
    for j, case, cert in CERTIFICATES:
        co = lower_bound(j, case, cert)
        poly = polynomial(co, j)
        assert min(poly) > 0
        crosscheck(j, case, cert, poly)
        report.append(dict(j=j, r9_min=str(case) if case is not None else "free",
                           negative_tail_coefficients=6, positive_coefficients=len(poly),
                           least_coefficient=str(min(poly)), vertex_checks=len(poly)))
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
