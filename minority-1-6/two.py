"""Integer certificate for the long reciprocal interval and the six-bit case."""
from fractions import Fraction
from math import comb, isqrt, lcm


def verify():
    intervals = []
    tested = 0
    for a in range(2, 481):
        t = 2*a
        cap = lcm(*range(1, t+1))**2
        lo = max(3*a+1, isqrt((2*a+1)*a*a-1)+1)
        m = lo
        while (b := comb(m+a, t)) <= cap:
            if cap % b == 0:
                raise ArithmeticError((a, m, b))
            tested += 1
            m += 1
        if lo < m:
            intervals.append((a, lo, m-1))
    if tested != 65:
        raise ArithmeticError(tested)
    if not Fraction(4, 5) < 1 < Fraction(4, 5)+Fraction(4, 12):
        raise ArithmeticError("Boundary inequality")
    values = {w: Fraction((9-(w-3)**2)*(w-3)**2, 20) for w in range(7)}
    if any(not 0 <= p <= 1 for p in values.values()):
        raise ArithmeticError(values)
    deterministic = {w:int(p) for w,p in values.items() if p in (0,1)}
    if deterministic != {0:0, 1:1, 3:0, 5:1, 6:0}:
        raise ArithmeticError(deterministic)
    print("intervals (a, min m, max m)", intervals)
    print("tested", tested, "divisible", 0)
    print("six-bit deterministic weights", deterministic)


if __name__ == "__main__":
    verify()
