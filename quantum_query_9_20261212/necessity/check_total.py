"""Finite necessary-condition tests for total symmetric functions, n=2*T."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import prod, comb
from pathlib import Path
import json


def balanced(r):
    # B is a size-r subset of 1,..,2r-1 with product equal to its reflection.
    if not r:
        yield ()
        return
    bins = defaultdict(list)
    for k in range(r):
        for I in combinations(range(1, r), k):
            bins[k, Fraction(prod(I), prod(2*r-i for i in I))].append(I)
    for (k, ratio), left in bins.items():
        for center in [(),(r,)]:
            for right in bins.get((r-k-len(center), ratio), ()):
                for I in left:
                    yield I + center + tuple(2*r-i for i in reversed(right))


def acceptance(T,r,B):
    d = T-r
    N = 2*r
    # Scaled first column value.
    C = comb(d+N,N)*prod(B)**2
    high = False
    for i in range(1,r+1):
        if sum(min(b,N-b)<i for b in B) >= i:
            high = True
        for a in {i,N-i}:
            if a in B:
                continue
            val = comb(d+a,a)*comb(d+N-a,N-a)*prod(a-b for b in B)**2
            if val > C or (not high and val != C):
                return False
    return True


def truncation(T,r,B):
    d, n = T-r, 2*T
    A = set(range(d,n-d+1)) - {b+d for b in B}
    # On the inner majority the truncated opposite probability has double roots.
    for j in range(T,d-1,-1):
        I = range(j,n-j+1)
        majority = 2*sum(k in A for k in I)>len(I)
        zeros = [k for k in I if (k in A)==majority]
        outer = [*range(j),*range(n-j+1,n+1)]
        values = [(k,prod(k-i for i in outer if i!=k)*prod(k-x for x in zeros)**2)
                  for k in outer if (k in A)!=majority]
        for power in range(2*len(zeros)-len(I)):
            if sum(Fraction((k-T)**power,v) for k,v in values):
                return j


def summarize(T,r):
    d = T-r
    n = 2*T
    canonical = tuple(range(1,2*r,2))
    if not acceptance(T,r,canonical) or truncation(T,r,canonical):
        raise ArithmeticError("central positive control",T,r)
    kept = []
    count = passed = 0
    for B in balanced(r):
        count += 1
        if acceptance(T,r,B):
            passed += 1
            if not truncation(T,r,B):
                kept.append(B)
    if canonical not in kept:
        raise ArithmeticError("missing central case",T,r)
    kept.remove(canonical)
    return dict(T=T,v=r+1,endpoints=comb(2*r-1,r) if r else 1,balanced=count,
                acceptance=passed,other_A=[sorted(set(range(d,n-d+1))-{b+d for b in B})
                                           for B in kept])


def segment(a,b):
    rows = [summarize(T,r) for T in range(a,b+1) for r in range(T)]
    totals = {k:sum(row[k] for row in rows) for k in ("endpoints","balanced","acceptance")}
    totals.update(central=len(rows), other=sum(len(row["other_A"]) for row in rows))
    print(a,b,totals,flush=True)
    return dict(totals=totals, rows=rows)


if __name__ == "__main__":
    data = dict(development=segment(2,9), validation=segment(10,18))
    Path(__file__).with_name("total_results.json").write_text(
        json.dumps(data,indent=2)+"\n",encoding="utf-8")
