"""Read-only independent verification of m=3..13 using the standard library.

No sieve imports. Recompute every gap set (both orientations) using integer
derivatives of cardinal polynomials, directly evaluate all missing values,
and test the external interpolation polynomials in the monomial basis.
"""
import json
from fractions import Fraction
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path


def all_masks(row):
    # Split by parity of the variable index, then concatenate lists of matches.
    # Right half is negated. Preserve all repeated sums, including zeros.
    def partial(weights):
        out = [0]
        for x in weights:
            out = out + [t+x for t in out]
        return out
    left = partial(row[::2])
    right = partial([-x for x in row[1::2]])
    common = set(left).intersection(right)
    if left.count(0) == right.count(0) == 1:
        common.discard(0)
    if not common:
        return
    matches = {k: [] for k in common}
    for i, x in enumerate(left):
        if x in matches:
            matches[x].append(i)
    for j, y in enumerate(right):
        if y in matches:
            for i in matches[y]:
                if i or j:
                    yield i, j


def exterior(m, gaps, values):
    D = range(-m, m+1)
    for e in range(m-1, 1, -1):
        inside = range(-e, e+1)
        outside = [t for t in D if abs(t) > e]
        for answer in (1, 0):
            roots = [x for x in inside if x not in gaps and values[x] != answer]
            if len(roots) < e-1:
                continue
            def y(t):
                return prod(t-x for x in roots)**2
            # Build the quotient by Newton updates interpolating each additional
            # node. Use the ordinary monomial basis, low coefficients first.
            def evaluate(coeff, x):
                result = 0
                for c in reversed(coeff):
                    result = result*x+c
                return result
            poly = []
            basis = [1]
            for node in outside:
                target = Fraction(abs(values[node]-(1-answer)), y(node))
                multiple = (target-evaluate(poly, node))/evaluate(basis, node)
                poly.append(0)
                poly = [a+b*multiple for a,b in zip(poly,basis,strict=True)]
                basis = [a-node*b for a,b in zip([0]+basis,basis+[0],strict=True)]
            degree = 2*m-4-2*len(roots)
            if any(poly[max(degree+1, 0):]):
                return False
            for t in inside:
                if not 0 <= y(t)*evaluate(poly, t) <= abs(values[t]-(1-answer)):
                    return False
    return True


def solve(m, gaps, c):
    D = [x for x in range(-m, m+1) if x not in gaps]
    variables = [x for x in D if x != c]
    # Multiply the polynomial by (2m)! to clear its denominators. At a node
    # j, each off-diagonal derivative of the numerator leaves a single product.
    scale = factorial(2*m)
    denom = {x: prod(x-y for y in D if y != x) for x in D}
    if any(scale % v for v in denom.values()):
        raise ArithmeticError("derivative normalization")
    def column(j, x):
        if x == j:
            return sum(scale//(x-y) for y in D if y != x)
        return (denom[j]//(j-x))*(scale//denom[x])
    row = [column(c, x) for x in variables]
    tally = [0, 0, 0, 0]
    final = []
    for i,j in all_masks(row):
        tally[0] += 1
        ones = {x for k,x in enumerate(variables) if ((i,j)[k%2] >> (k//2)) & 1}
        if any(sum(column(z, x) for x in ones)
               for z in variables if abs(z) <= 2):
            continue
        tally[1] += 1
        p = {t: int(t in ones) for t in D}
        for g in gaps:
            p[g] = sum(Fraction(prod(g-y for y in D if y != x), denom[x])
                       for x in ones)
        if not all(0 <= p[g] <= 1 for g in gaps):
            continue
        tally[2] += 1
        if exterior(m, gaps, p):
            final.append(dict(gaps=list(gaps), ones=sorted(ones),
                              probabilities=[str(p[g]) for g in gaps]))
            tally[3] += 1
    return tally, final


def run(m):
    results = {}
    labels = []
    for gaps in combinations(range(-m, m+1), 4):
        # Normalize only the output bit for each gap set separately.
        c = next(x for x in [2,-2,1,-1,0] if x not in gaps)
        if gaps > tuple(-x for x in reversed(gaps)):
            c = next(x for x in [-2,2,-1,1,0] if x not in gaps)
        results[gaps], extra = solve(m, gaps, c)
        labels.extend(extra)
    # Consult the archive only after the entire size has been computed.
    archived = json.loads(Path(__file__).with_name(f"m{m:02d}.json").read_bytes())
    matches = {}
    for a,b,c,d,_,_,*counts in archived["sparse"]:
        matches[a,b,c,d] = counts
        matches[-d,-c,-b,-a] = counts
    if {k:t for k,t in results.items() if t[0]} != matches:
        raise ArithmeticError(("gap table disagreement", m))
    if labels != archived["remaining"] or len(labels) != 1:
        raise ArithmeticError(("survivor disagreement", m))
    if labels[0]["gaps"] != [-2,-1,1,2] or labels[0]["ones"] != [
            x for x in range(-m,m+1) if abs(x)>2]:
        raise ArithmeticError(("non-GDJ survivor", m))
    if len(results) != comb(2*m+1, 4):
        raise ArithmeticError(("coverage disagreement", m))
    return [len(results), *(sum(column) for column in zip(*results.values(), strict=True))]


if __name__ == "__main__":
    data = [run(m) for m in range(3,14)]
    columns = ["gap_sets","first","all_centers","bounded","exterior"]
    print(json.dumps(dict(verified=True, start=3, stop=13,
                          totals={k:sum(v) for k,v in zip(columns,zip(*data),strict=True)},
                          all_gdj=True)))
