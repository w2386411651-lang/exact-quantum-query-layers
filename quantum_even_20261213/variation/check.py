"""Independent exact product check of exterior.md equations (6) and (7)."""
from fractions import Fraction as F
from math import comb, prod
from pathlib import Path
import json


def segment(cases):
    count = nodes = coeffs = negative_controls = boundary = 0
    for i, T in cases:
        count += 1
        # Direct signed center-coordinate roots and interpolation factors.
        zeros = [a for a in range(-i - 2, i + 3)
                 if abs(a) > i or (abs(a) < i and (i - a) % 2 == 0)]
        assert len(zeros) == i + 3
        outside = range(i + 3, T + 1)
        # Compute H from a separate ratio of products.
        def H(k):
            return F(prod(k + i - 2 * a for a in range(1, i)),
                     prod(k + i + 1 - 2 * a for a in range(1, i + 1)))
        for k in outside:
            nodes += 1
            original = F(prod(i * i - a * a for a in outside if a != k),
                         prod(k * k - a * a for a in outside if a != k))
            original *= F(prod(i - y for y in zeros), prod(k - y for y in zeros)) ** 2
            s = k - i
            v = (F(k, i) * H(i) / H(k) * F((2*i+1)*(4*i+4),
                 (s-1)*(s-2)*(2*i+s+1)*(2*i+s+2)))
            simplified = (-1)**(s-3) * v * F(comb(2*T,T-k), comb(2*T,T-i))
            assert original == simplified
            if s == 3:
                assert original > 0 and original != -simplified and v > F(9, 4)
                negative_controls += 1
                if i + 3 == T:
                    boundary += 1
            if i >= 7 and s % 2 == 0:
                u = F(k * (2*i+1), (i+1) * s * (2*i+s)) * H(k) / H(i+1)
                assert v / u < F(15, 2)
                coeffs += 1
    return dict(pairs=count, exterior_nodes=nodes, even_bounds=coeffs,
                negative_controls=negative_controls, singletons=boundary)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert F(82,109)*F(9,4)-F(15,2)*F(9,100) == F(4437,4360) > 1
    result = dict(
        development=segment((i, T) for i in range(1,13) for T in range(i+3,4*i+11)),
        verification=segment((i, T) for i in range(13,21) for T in range(4*i+11,4*i+19)),
    )
    Path(__file__).with_name("check.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result)
