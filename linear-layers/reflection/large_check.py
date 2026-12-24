"""Integer-only checks for the numerical comparisons in large.md."""
from fractions import Fraction as F


def main():
    lo, hi = F(27, 10), F(11, 4)
    d, L, t = 500, 166, 42
    checks = {
        "outer": lo**3 > F(54, 4),
        "length": 12 / (1 + F(3, L)) > 11 and 11*L > (t-1)**2,
        "lcm_index": (3*L + F(3, 2))/(11*L) + F(1, t) < F(9, 25),
        "factorial": t * hi < F(6, 5)**t,
        "short": F(9, 10)*lo*5/F(6, 5) > 10 and 4**8 < 10**5,
        "middle_factor": 2 * hi**2 * 8**2 < 32**2,
        "middle": 32*d**10 * 8**d < F(99, 10)**d,
        "long_spacing": (1-F(1, d**2))**2 - F(1, 100) > F(98, 100),
        "long_R": (8*hi/3)**2 * 5 < 17**2,
        "long_left": d**(3*d-120) > 5000**(2*d),
        "long_right": (
            (4**4 / (F(98, 100)*lo**2))**(3*d)
            * 17**(5*d) * (2*hi**2*5**12)**3 < 4500**(3*d)
        ),
    }
    for name, ok in checks.items():
        if not ok:
            raise ArithmeticError(name)
    print("Verified", len(checks), "constant comparisons using integers and rational numbers.")


if __name__ == "__main__":
    main()
