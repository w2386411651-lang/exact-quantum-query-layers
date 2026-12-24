"""Joint stationary-point tests with exact modular preprocessing."""

from fractions import Fraction as R
from math import comb, gcd, lcm, prod
from itertools import combinations
from pathlib import Path
import argparse
import json
import sieve


HERE = Path(__file__).resolve().parent
MODULI = (19, 17, 13, 11, 23, 7, 5, 3, 2, 29, 31, 37, 41, 43)
BITS = {n: [sum(1 << k for k in range(1 << n) if k & (1 << j))
            for j in range(n)] for n in range(1, 8)}


def compress(rows):
    """Merge digits that agree in all satisfying assignments of a congruence."""
    groups = [1 << j for j in range(len(rows[0]))]
    while len(groups) >= 6:
        parent = list(range(len(groups)+1))

        def root(i):
            while parent[i] != i:
                i = parent[i]
            return i

        for row in rows:
            divisor = gcd(*row)
            if not divisor:
                continue
            reduced = [v//divisor for v in row]
            for p in MODULI:
                support = [i for i, v in enumerate(reduced) if v % p]
                if not 1 <= len(support) <= 7:
                    continue
                values = sieve.sums([reduced[i] % p for i in support])
                allowed = sum(1 << k for k, x in enumerate(values) if not x % p)
                # Index 0 denotes a fixed zero digit. Other indices are one-based.
                signatures = {0: 0}
                for i, bits in zip(support, BITS[len(support)]):
                    j = signatures.setdefault(bits & allowed, i+1)
                    if j != i+1:
                        a, b = root(j), root(i+1)
                        parent[max(a, b)] = min(a, b)
        if all(i == t for i, t in enumerate(parent)):
            break
        for i in range(len(groups)):
            j = root(i+1)-1
            if j == i:
                continue
            if j >= 0:
                groups[j] |= groups[i]
                for row in rows:
                    row[j] += row[i]
            groups[i] = 0
        rows = [[x for x, active in zip(row, groups) if active] for row in rows]
        groups = [g for g in groups if g]
    return groups, rows


def masks(rows):
    groups, rows = compress(rows)
    if not groups:
        return
    rows = [r for r in rows if any(r)]
    if not rows:
        yield from sieve.sums(groups)[1:]
        return
    for mask in sieve.join(rows[0]):
        active = [j for j in range(len(groups)) if mask & (1 << j)]
        if all(not sum(r[j] for j in active) for r in rows[1:]):
            yield sum(groups[j] for j in active)


def solve(m, gaps, weights, scale):
    centers = [i for i in (2, -2, 1, -1, 0) if i not in gaps]
    c = centers[0]
    D = tuple(i for i in weights if i not in gaps)
    nodes = tuple(i for i in D if i != c)
    rho = {k: weights[k]*prod(k-x for x in gaps) for k in D}
    rows = []
    for j in centers:
        w = {k: rho[k]*(scale//(k-j)) for k in D if k != j}
        w[j] = -sum(w.values())
        rows.append([w[k] for k in nodes])
    labels = list(masks(rows))
    if m <= 6:
        check = {tuple(x for j, x in enumerate(nodes) if s & (1 << j)) for s in labels}
        if check != sieve.brute(m, gaps, c) or len(check) != len(labels):
            raise ArithmeticError(('development check failed', m, gaps))
    passed = 0
    survivors = []
    if labels:
        rows = sieve.interpolation(D, gaps, rho, weights)
        for mask in labels:
            ones = tuple(i for j, i in enumerate(nodes) if mask & (1 << j))
            missing = {x: R(sum(v[i] for i in ones), den)
                       for x, (den, v) in rows.items()}
            if not all(0 <= v <= 1 for v in missing.values()):
                continue
            passed += 1
            Q = {i: int(i in ones) for i in D}
            Q.update(missing)
            if sieve.exterior(m, Q, gaps):
                survivors.append(dict(gaps=gaps, ones=ones,
                                      probabilities=[str(missing[k]) for k in gaps]))
    return c, (len(labels), passed, len(survivors)), survivors


def run(m):
    weights = {k: (-1 if k % 2 else 1)*comb(2*m, m+k) for k in range(-m, m+1)}
    scale = lcm(*range(1, 2*m+1))
    orbits = total = 0
    counts = [0]*3
    sparse, remaining = [], []
    for gaps in combinations(weights, 4):
        reverse = sieve.reflect(gaps)
        if gaps > reverse:
            continue
        mult = 1 if gaps == reverse else 2
        c, values, survivors = solve(m, gaps, weights, scale)
        orbits += 1
        total += mult
        counts = [a+mult*b for a, b in zip(counts, values)]
        if values[0]:
            sparse.append([*gaps, c, mult, *values])
        remaining.extend(survivors)
        if mult == 2:
            for t in survivors:
                remaining.append(dict(gaps=reverse, ones=sieve.reflect(t['ones']),
                                      probabilities=t['probabilities'][::-1]))
    expected = comb(2*m+1, 4)
    if total != expected or 2*orbits != expected+comb(m, 2) or len(remaining) != counts[2]:
        raise ArithmeticError(('coverage error', m))
    if not any(t['gaps'] == (-2, -1, 1, 2) and t['ones'] == tuple(i for i in weights if abs(i) >= 3)
               for t in remaining):
        raise ArithmeticError(('generalized Deutsch-Jozsa missing', m))
    return dict(m=m, T=m-2, orbits=orbits, gap_sets=total,
                total=total*((1 << (2*m-4))-1), all_centers=counts[0],
                bounded=counts[1], exterior=counts[2], remaining=remaining, sparse=sparse)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--start', type=int, default=3)
    parser.add_argument('--stop', type=int, default=17)
    args = parser.parse_args()
    if not 3 <= args.start <= args.stop:
        parser.error('require 3 <= start <= stop')
    for m in range(args.start, args.stop+1):
        result = run(m)
        path = HERE/f'm{m:02}.json'
        if m <= 16:
            original = json.loads(path.read_bytes())
            del original['first']
            original['sparse'] = [r[:6]+r[7:] for r in original['sparse'] if r[7]]
            if original != json.loads(json.dumps(result)):
                raise ArithmeticError(('original sieve mismatch', m))
        else:
            path.write_text(json.dumps(result, separators=(',', ':'))+'\n', encoding='utf-8')
        del result['sparse']
        print(json.dumps(result), flush=True)
