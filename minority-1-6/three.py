"""Exact three-peak checks. No external dependencies or disk writes."""
from math import comb, isqrt, lcm, prod
from fractions import Fraction as Q

C = [1]


def colcm(k):
    while len(C) <= k:
        C.append(lcm(C[-1], len(C)))
    return C[k]


def sieve(d):
    end = (d + 2)**2 - 1
    cases = set()
    # 2a < d.  The leftmost possible m already satisfies m >= d+a.
    for a in range(2, (d + 1)//2):
        t = 2*a
        cap = colcm(t) * colcm(isqrt(d + t))
        for m in range(d + a, end + 1):
            num = comb(m + a, t)
            if num > cap:
                break
            if num <= colcm(t) * comb(m - d + a, t):
                cases.add(m)
    # 2a >= d. Test whole intervals [x,y] with the weakest bound there.
    r = max(2, (d + 1)//2)
    x = max(d + r, 1 + isqrt(r*r*(d + 4)//4))
    while x <= end:
        y = min(end, x + x//4)
        upper = min(y - d, isqrt((4*y*y - 1)//(d + 4)))
        cap = colcm(d) * colcm(isqrt(d + 2*upper)) * upper**2
        if comb(x + r, d) <= cap:
            cases.update(range(x, y + 1))
        x = y + 1
    return sorted(cases)


def compare(d, m):
    hs = range(m - d + 1, m + 1)
    H = prod(hs)
    lo, hi = 2, m - d
    count = 0
    while lo <= hi:
        a = (lo + hi)//2
        count += 1
        P, S = 1, 0
        for h in hs:
            term = h*h - a*a
            P, S = P*term, S*term + P
        rhs = (a*a*S - 2*P)*H
        sign = 1 if rhs <= 0 else 4*P**3 - rhs**2
        if sign == 0:
            raise ArithmeticError(("unresolved", d, m, a))
        if sign > 0:
            lo = a + 1
        else:
            hi = a - 1
    return count


def constants():
    d = 600
    lo, hi = Q(27, 10), Q(11, 4)
    tests = [
        4*12**2 < d+4,
        Q(2*d-3, 6) >= 199,
        8/(1+Q(2, 199)) > 7 and 7*199 > 37**2,
        (3+Q(3, 2*199))/7 + Q(1, 37) < Q(49, 100),
        hi*37 < Q(6, 5)**37,
        Q(11, 12)*6*lo/Q(6, 5) > 11 and 4**17 < 11**10,
        (d+2)**2 < d**3,
        1-Q(1, 144) > Q(99, 100),
        2*hi**2 < 4**2,
        8**d * 4*d**7 < 11**d,
    ]
    if not all(tests):
        raise ArithmeticError(tests)
    return len(tests)


if __name__ == "__main__":
    print("Constant comparisons:", constants())
    rows = []
    for d in range(2, 601):
        ms = sieve(d)
        rows.append((d, len(ms), sum(compare(d, m) for m in ms)))
    print("d values:", len(rows))
    print("Last d with candidates:", max(d for d, count, _ in rows if count))
    print("Pairs:", sum(row[1] for row in rows))
    print("Sign tests:", sum(row[2] for row in rows))
    print("Unresolved: 0")
