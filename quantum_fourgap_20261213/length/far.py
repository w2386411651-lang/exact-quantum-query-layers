"""Exact supplementary checks for geometries with b>9 or d>=15.

Run python -B far.py. This regenerates the distance screen, then verifies
the extra binary, pole and derivative tests using standard-library arithmetic.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb, lcm, prod
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'central'))
sys.path.insert(0, str(HERE))
from liteverify import check_form, polynomial
from tails import endpoint, excludes, finite, result
from extend import children


def sumsets(terms):
    sums = {0}
    for value in terms:
        sums.update({x+value for x in sums})
    return sums


def binary(d, H, a, m):
    """At a fixed m use the exact zeroth moment, with both endpoints fixed."""
    b = d-a
    fixed, free = 0, []
    for x in range(-m, m+1):
        if -b < x < a:
            continue
        y = x-a
        val = F((-1 if y % 2 else 1)*comb(2*m, m+x)*prod(y+h for h in H)**2,
                prod(y+j for j in range(1, d)))
        if x in (-b, a):
            fixed += val
        else:
            free.append(val)
    scale = lcm(fixed.denominator, *(v.denominator for v in free))
    terms = [int(scale*v) for v in free]
    cut = len(terms)//2
    left, right = sumsets(terms[:cut]), sumsets(terms[cut:])
    target = -int(fixed*scale)
    assert all(target-x not in right for x in left), (d, H, a, m)


def finite_extra(d, H, a, stats):
    """First isolate every exceptional integer m with the ordinary bounds."""
    b = d-a
    rev = tuple(d-h for h in reversed(H))
    assert excludes(d, a, endpoint(d, H), endpoint(d, rev), 121, None)
    for m in range(max(13, b), 121):
        if not excludes(d, a, endpoint(d, H, a, m), endpoint(d, rev, b, m), m, m):
            binary(d, H, a, m)
            stats['binary_instances'] += 1
    stats['binary_geometries'] += 1


def prefix_extra(d, H, a, stats):
    assert len(H) == 4 and d >= 15 and d-a <= 11
    rev = tuple(d-h for h in reversed(H))
    assert finite(d, a, H, rev, 13, 20)
    start = 21
    for stop in [30, 40, 55, 70, 80, 90, 100, 110, 120, 160, 210, 270,
                 350, 460, 600, 800, 1100, 1500, 2100, 3000, 5000, 10000, 20000, None]:
        if stop is not None and stop <= 120 and finite(d, a, H, rev, start, stop):
            start = stop + 1
            continue
        counts, pending = children(d, H, a, start, stop)
        assert not pending, (d, H, a, start, stop, pending[:1])
        assert sum(n * 4**(9-width) for (width, _), n in counts.items()) == 4**9
        stats['prefix_windows'] += 1
        for (width, kind), n in counts.items():
            stats['prefix_maxdepth'] = max(stats['prefix_maxdepth'], width)
            stats['prefix_'+kind] += n
        if stop is not None:
            start = stop+1
    stats['prefix_geometries'] += 1


def partitions(residual):
    roots = set()
    special = []
    total = 0
    for z in residual:
        d, *gaps, a = z
        b = d-a
        if b <= 9 and d < 15:
            continue
        total += 1
        H = tuple(gaps)
        assert len(H) == 4 and a <= 9 and a <= b
        if a == 3 and b > 13 and H[:3] == (1, 2, 3):
            special.append(('binary', d, H, a))
        elif b <= 9 or (a >= 7 and d >= 17 and H == (1, 2, d-2, d-1)):
            special.append(('pole', d, H, a))
        else:
            # All four holes are interior. Adjacent known labels through +5 agree.
            word = ''.join('?' if a-x in H else str(int(x >= a))
                           for x in range(-9, max(a, 5)+1))
            roots.add(word)
    return sorted(roots), special, total


def verify(residual, data=None):
    if data is None:
        data = json.loads((HERE/'far_separators.json').read_text(encoding='utf8'))
    roots, special, total = partitions(residual)
    stats = Counter(geometries=total, derivative_roots=len(roots),
                    derivative_geometries=total-len(special))
    seen = set()

    def visit(word, suffix):
        key = word+'/'+suffix
        v = {i: int(c) for i, c in enumerate(word+suffix, -9) if c != '?'}
        assert max(map(abs, v)) <= 9
        if key in data:
            assert key not in seen and 2 <= data[key]['cut'] <= 9
            seen.add(key)
            coeff = polynomial(check_form(v, data[key]), 13)
            assert max(coeff) < 0, key
            stats['negative_coefficients'] += len(coeff)
            return
        assert max(v) < 9, key
        for bit in '01':
            visit(word, suffix+bit)

    for word in roots:
        visit(word, '')
    assert set(data) == seen
    stats['separators'] = len(seen)
    for kind, d, H, a in special:
        method = finite_extra if kind == 'binary' else prefix_extra
        method(d, H, a, stats)
    assert total == 191 == stats["derivative_geometries"] + stats["binary_geometries"] + stats["prefix_geometries"]
    return dict(verified=True, **stats)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    saved = json.loads((HERE/'tails.json').read_text(encoding='utf8'))
    assert json.loads(json.dumps(result())) == saved
    print(json.dumps(verify(saved['residual']), indent=2))
