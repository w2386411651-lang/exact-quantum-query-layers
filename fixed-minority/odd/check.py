"""Exact regression checks for odd spans. Python 3.12 standard library."""
from fractions import Fraction
from itertools import combinations, groupby
from math import comb, factorial as fac, gcd, lcm, prod
from collections import Counter
import json


def div(a, b):
    q, rem = divmod(a, b)
    assert rem == 0
    return q


def derivative(nodes, a):
    return prod(a-x for x in nodes if x != a)


def partial(M, L):
    # Entries are the constant and residues at -1,...,-M.
    R, H = [], []
    for u in range(M//2 + 1):
        f = [1] + [(-1)**(k-1)*k*comb(u, k)*comb(M-k, u) if k <= u else 0
                   for k in range(1, M+1)]
        for k in range(1, u+1):
            numer = prod(M+1-j-k for j in range(1, u+1))
            den = prod(j-k for j in range(1, u+1) if j != k)
            assert div(numer, den) == f[k]
            assert L**3 % f[k] == 0
        # L R_u times the positive-orientation harmonic correction.
        band = range(u+1, M-u+1)
        g = [sum(L//j for j in band)*t for t in f]
        for j in band:
            g[j] -= L
            for k in range(1, u+1):
                v = div(L, j-k)*f[k]
                g[k] -= v
                g[j] += v
            expected = (-1)**(u+1)*div(L*comb(M-j, u), comb(j-1, u))
            assert g[j] == expected and L**2 % g[j] == 0
        # Check the partial fractions at M+1 arguments by multiplying out
        # the original positive product and summing its log derivative.
        for d in range(1, M+2):
            den = lcm(*range(d+1, d+M+1))
            val = lambda v: Fraction(v[0]*den+sum(v[j]*(den//(d+j)) for j in range(1,M+1)), den)
            ratio = prod(Fraction(d+M+1-j, d+j) for j in range(1,u+1))
            harmonic = sum(Fraction(1,u+j)-Fraction(1,M-u+j) for j in range(1,d+1))
            assert val(f) == ratio and val(g) == L*ratio*harmonic
            w = lambda x: prod((x+j)*(M-x+j) for j in range(1,d+1))
            assert ratio*w(u) == comb(M,u)*w(0)
        R.append(f)
        H.append(g)
    return R, H


def divisibility(M, L, stats):
    # D_j/gcd(D_j,L) are pairwise coprime. Test nontrivial zero relations
    # supported on pairs and separately test limits on whole products.
    ds = set(range(1, 257))
    ds.update(L**k-j for k in (2, 3, 5) for j in range(1,M+1) if L**k > j)
    for d in sorted(ds):
        D = list(range(d+1,d+M+1))
        for j, x in enumerate(D):
            others = lcm(*(D[:j]+D[j+1:]))
            assert L % gcd(x, others) == 0
        for x,y in combinations(D,2):
            g = gcd(x,y)
            a,b = x//g,-y//g
            assert a*y+b*x == 0
            assert a*L % x == b*L % y == 0
            assert gcd(x//gcd(x,L), y//gcd(y,L)) == 1
            stats['two_term_relations'] += 1
        for exponent in (1,2,3,5):
            selected = [x for x in D if L**exponent % x == 0]
            if selected:
                assert L**(exponent+len(selected)-1) % prod(selected) == 0
                stats['products'] += 1
                stats['multiple_products'] += int(len(selected) >= 2)


def run_m(M):
    stats = Counter()
    L = lcm(*range(1, M+1))
    R,H = partial(M,L)
    divisibility(M,L,stats)
    d = M+3
    n = 2*d+M
    Ln = lcm(*range(1,n+1))
    denom = lcm(*range(d+1,d+M+1))
    eval_weights = [denom]+[denom//(d+j) for j in range(1,M+1)]
    w0 = prod(j*(M+j) for j in range(1,d+1))
    grid = set(range(M+1))
    u = [min(j,M-j) for j in range(M+1)]
    exterior = list(range(d))+list(range(d+M+1,n+1))
    for r in range(1,M//2+1):
        for I in combinations(range(M+1),2*r+1):
            stats['promises'] += 1
            central = [a for a in I if r <= a <= M-r]
            s = len(central)
            gaps = sorted(grid-set(I))
            runs = [[p[1] for p in group] for _,group in
                    groupby(enumerate(gaps),lambda z:z[1]-z[0])]
            h = len(runs)
            assert 1 <= s and h <= 2*s
            G = prod(fac(len(run)) for run in runs)
            all_nodes = sorted(exterior+[x+d for x in I])
            K = {}
            P = {}
            for a in I:
                K[a] = div(fac(a)*fac(M-a),derivative(I,a)*G)
                compressed = prod(comb(max(abs(a-z) for z in run), len(run)) for run in runs)
                assert abs(K[a]) == compressed and L**h % K[a] == 0
                P[a] = div(fac(n), derivative(all_nodes,d+a))
            self_local = {i:sum(div(L,i-j) for j in I if j!=i) for i in central}
            self_full = {i:sum(div(Ln,d+i-j) for j in all_nodes if j!=d+i) for i in central}
            # Since all internal zeros are between the extreme ones, the
            # first and last entries of the ordered interior promise lie in A.
            for inner in combinations(I[1:-1],r-1):
                A = (I[0],*inner,I[-1])
                Ac = [a for a in central if a in A]
                Bc = [a for a in central if a not in A]
                t,m = len(Ac),len(Bc)
                assert s == t+m
                stats['tables'] += 1
                C = {}
                for i in central:
                    row = [0]*(M+1)
                    full = 0
                    for a in A:
                        v = K[a]*(self_local[i] if a==i else div(L,i-a))
                        full += P[a]*(self_full[i] if a==i else div(Ln,i-a))
                        for k,c in enumerate(R[u[a]]):
                            row[k] += v*c
                    if i in A:
                        orientation = 1 if 2*i<M else -1
                        for k,c in enumerate(H[u[i]]):
                            row[k] += K[i]*orientation*c
                    # Direct interpolation on all 2T+1 specified nodes,
                    # including the exterior, compared after scaling.
                    total = sum(c*w for c,w in zip(row,eval_weights))
                    assert total*G*fac(n)*Ln == full*denom*fac(M)*L*w0*(-1)**d
                    stats['full_derivatives'] += 1
                    if total == 0:
                        stats['vanishing_at_test_d'] += 1
                        assert all(row[k]*L % (d+k)==0 for k in range(1,M+1))
                    C[i] = row
                if t:
                    i = min(Ac,key=lambda x:u[x])
                    poles = range(M//2+1,M-u[i]+1)
                    assert 2*len(poles) >= t
                    for j in poles:
                        assert C[i][j] != 0 and L**(h+2) % C[i][j] == 0
                        stats['harmonic_poles'] += 1
                if m>=2:
                    ordered = sorted({u[a] for a in A},reverse=True)
                    assert len(ordered) >= m//2
                    for j in ordered[:m//2]:
                        target = next(a for a in A if u[a]==j)
                        roots = [a for a in A if u[a]>=j and a!=target]
                        assert j>0 and len(roots)<m
                        poly = lambda x: prod(x-b for b in roots)
                        weighted = {a:div(L**m,prod(a-i for i in Bc))*poly(a)*K[a] for a in A}
                        assert all(weighted[a]==0 for a in roots)
                        result = sum(weighted[a]*R[u[a]][j] for a in A)
                        assert result == weighted[target]*R[j][j] != 0
                        assert L**(h+2*m+1) % result == 0
                        # Compare all coefficients with the direct linear
                        # combination via partial fractions p(x)/D_Bc(x).
                        factors = {i:div(-L**(m-1),derivative(Bc,i))*poly(i) for i in Bc}
                        for k in range(M+1):
                            assert sum(weighted[a]*R[u[a]][k] for a in A)==sum(factors[i]*C[i][k] for i in Bc)
                        stats['isolated_poles'] += 1
                if s==1 and m==1:
                    row = C[Bc[0]]
                    assert any(row)
                    stats['singleton_B_constant_nonzero'] += int(not any(row[1:]))
                    assert max(map(abs,row)) <= M*L**(h+4)
                    stats['singleton_B'] += 1
                    stats['singleton_B_paired_A'] += int(all(M-a in A for a in A))
    return dict(stats)


def main():
    reports = {str(M):run_m(M) for M in range(3,12,2)}
    total = sum((Counter(c) for c in reports.values()),Counter())
    return dict(by_M=reports,total=dict(total))


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Keep assertions enabled')
    print(json.dumps(main(),indent=2))
