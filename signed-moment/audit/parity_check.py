"""Read-only rational tests of parity.md for 1 <= n <= 8.

All matrices use integer entries and a positive common denominator.
No data files, proof modules, external dependencies, or random sampling.
"""
from collections import Counter
from functools import cache
from math import comb, gcd, lcm
import json

MAX_N = 8


@cache
def layer(n, w):
    return tuple(x for x in range(1 << n) if x.bit_count() == w)


@cache
def pairs(bits, s):
    """Unoriented disjoint pair sets. Orientation only changes a vector sign."""
    if s == 0:
        return ((),)
    if len(bits) < 2*s:
        return ()
    out = list(pairs(bits[1:], s))
    for j in range(1, len(bits)):
        rest = bits[1:j] + bits[j+1:]
        out.extend(((bits[0], bits[j]),) + t for t in pairs(rest, s-1))
    return tuple(out)


def columns(grid, bits, s):
    for matching in pairs(bits, s):
        v = []
        for x in grid:
            y = 1
            for i,j in matching:
                y *= ((x >> i) & 1) - ((x >> j) & 1)
                if not y:
                    break
            v.append(y)
        yield v


def outer_projector(size, vectors, prior=()):
    """Project onto the span of vectors after removing prior directions.

    Integer Gram-Schmidt, with primitive rescaling after every subtraction.
    Covers the full supplied list including its dependent vectors.
    """
    basis = []
    orth = list(prior)
    for v in vectors:
        for norm,b in orth:
            u = sum(x*y for x,y in zip(v,b))
            if u:
                v = [norm*x-u*y for x,y in zip(v,b)]
                g = gcd(*v)
                if not g:
                    break
                if g != 1:
                    v = [x//g for x in v]
        else:
            norm = sum(x*x for x in v)
            if norm:
                basis.append((norm,v))
                orth.append((norm,v))
    den = lcm(*(d for d,_ in basis))
    mat = [[0]*size for _ in range(size)]
    for d,v in basis:
        b = [x*(den//d) for x in v]
        for j,x in enumerate(v):
            if x:
                mat[j] = [a+x*y for a,y in zip(mat[j],b)]
    g = gcd(den,*(gcd(*r) for r in mat))
    return tuple(tuple(a//g for a in r) for r in mat), den//g, basis


def projectors(n, stats):
    """Build H_s from monomials; compare with pair products and K."""
    bits = tuple(range(n))
    blocks = {}
    for w in range(n+1):
        grid = layer(n,w)
        rank = min(w,n-w)
        prior = []
        loc = {x:i for i,x in enumerate(grid)}
        edges = [[loc[x ^ (1 << i) ^ (1 << j)] for i in bits if x >> i & 1
                  for j in bits if not (x >> j & 1)] for x in grid]
        for s in range(rank+1):
            mon = ([int((x&t)==t) for x in grid] for t in layer(n,s))
            h,d,base = outer_projector(len(grid),mon,prior)
            assert len(base) == comb(n,s)-(comb(n,s-1) if s else 0)
            prior.extend(base)
            check,e,_ = outer_projector(len(grid),columns(grid,bits,s))
            assert (h,d) == (check,e)
            # The actual transposition sum on this layer must act by s(n+1-s).
            for r,nb in enumerate(edges):
                for c in range(len(grid)):
                    assert sum(h[t][c] for t in nb) == (len(nb)-s*(n+1-s))*h[r][c]
            stats["harmonic_blocks"] += 1
            stats["pair_vectors"] += len(pairs(bits,s))
            blocks[w,s] = h,d
        assert len(prior) == len(grid)
    den = lcm(*(d for h,d in blocks.values()))
    H,L = {},{}
    for w in range(n+1):
        grid = layer(n,w)
        total = [[0]*len(grid) for _ in grid]
        for s in range(n//2+1):
            if (w,s) in blocks:
                h,d = blocks[w,s]
                H[w,s] = [[a*(den//d) for a in row] for row in h]
                total = [[a+b for a,b in zip(row,hrow)]
                         for row,hrow in zip(total,H[w,s])]
            L[w,s] = total
        assert all(a == (den if r==c else 0)
                   for r,row in enumerate(total) for c,a in enumerate(row))
    return H,L,den


def degree_test(n,L,stats):
    """Project every monomial and recover all Boolean-cube coefficients."""
    size = 1 << n
    for t in range(size):
        for s in range(n//2+1):
            v = [0]*size
            for w in range(t.bit_count(),n+1):
                grid = layer(n,w)
                cols = [k for k,x in enumerate(grid) if (x&t)==t]
                for x,row in zip(grid,L[w,s]):
                    v[x] = sum(row[k] for k in cols)
            for j in range(n):
                step = 1 << j
                for x in range(size):
                    if x&step:
                        v[x] -= v[x-step]
            assert all(not z or x.bit_count()<=t.bit_count() for x,z in enumerate(v))
            stats["monomial_projections"] += 1


def extraction_test(n,L,den,prev,stats):
    """Direct matrix identity L_j = slice L_(j-1) + projection onto D avoiding i."""
    small,base = prev
    bits = tuple(range(n))
    for i in bits:
        other = tuple(t for t in bits if t != i)
        for w in range(n+1):
            grid = layer(n,w)
            pos = []
            for x in grid:
                t = (x >> i)&1
                y = (x & ((1 << i)-1)) | ((x >> (i+1)) << i)
                pos.append((t,layer(n-1,w-t).index(y)))
            # Include the full range j<=floor((n-1)/2), even past that
            # required by the proof when n is odd.
            for j in range((n-1)//2+1):
                A,d,_ = outer_projector(len(grid),columns(grid,other,j))
                for r,(t,a) in enumerate(pos):
                    for c,(u,b) in enumerate(pos):
                        B = small[w-t,j-1][a][b] if j and t==u else 0
                        assert L[w,j][r][c]*base*d == B*den*d + A[r][c]*den*base
                stats["slice_blocks"] += 1
                stats["slice_entries"] += len(grid)**2


def combinations_right(mat, sparse_cols):
    return [[sum(row[i]*x for i,x in col) for col in sparse_cols] for row in mat]


def roots_test(n,H,den,stats):
    """Derivative Gram form on the entire kernel at every supported layer.

    Columns are all monomials of degree <=floor(n/2). At layer w put
    M(w)=scalar * E_w[X^t H_s X]. H_s is an orthogonal projector, so
    M(w) is the Gram matrix of the projected monomials. No alternating
    averages enter this test.
    """
    q = n//2
    mon = [t for k in range(q+1) for t in layer(n,k)]
    size = len(mon)
    layers = list(range(n+1))
    common = lcm(*(comb(n,w) for w in layers))
    scale = lcm(*range(1,n+1))
    for s in range(q+1):
        M = []
        for w in layers:
            if (w,s) not in H:
                M.append([[0]*size for _ in mon])
                continue
            grid = layer(n,w)
            rows = [[k for k,x in enumerate(grid) if (x&t)==t] for t in mon]
            h = H[w,s]
            u = [[sum(row[i] for i in ids) for ids in rows] for row in h]
            c = common//len(grid)
            M.append([[c*sum(u[i][j] for i in ids) for j in range(size)] for ids in rows])
        # Each entry has degree no greater than the sum of the input degrees.
        # Test via an orbit representative, checking all entries against it.
        orbits = {}
        for i,t in enumerate(mon):
            for k,v in enumerate(mon):
                key = (t.bit_count(),v.bit_count(),(t&v).bit_count())
                z = tuple(B[i][k] for B in M)
                if key in orbits:
                    assert z == orbits[key]
                else:
                    orbits[key] = z
                    for _ in range(key[0]+key[1]+1):
                        z = tuple(b-a for a,b in zip(z,z[1:]))
                    assert not any(z)
        stats["degree_orbits"] += len(orbits)
        ix = [i for i,t in enumerate(mon) if t.bit_count()==s]
        rank = comb(n,s)-(comb(n,s-1) if s else 0)
        for a in range(s,n-s+1):
            A = M[a]
            tr = sum(A[i][i] for i in ix)
            assert tr>0
            # R=tr I-rank I_s I_s^t M(a). It is tr I on ker M(a).
            # M(a)R=0 certifies that these columns span that kernel exactly.
            R = []
            for j in range(size):
                col = {i:-rank*A[i][j] for i in ix}
                col[j] = col.get(j,0)+tr
                R.append([(i,x) for i,x in col.items() if x])
            assert not any(map(any,combinations_right(A,R)))
            # Integer-scaled Lagrange differentiation on nodes 0,...,n.
            coeff = [(1-2*((w-a)%2))*comb(n,w)*(scale//(a-w)) if w!=a else 0
                     for w in layers]
            coeff[a] = -sum(coeff)
            for t in layers:
                rhs = scale*comb(n,a)*t*a**(t-1) if t else 0
                assert sum(z*w**t for w,z in enumerate(coeff)) == rhs
            B = [[sum(z*M[w][r][c] for w,z in enumerate(coeff))
                  for c in range(size)] for r in range(size)]
            BR = combinations_right(B,R)
            assert not any(map(any,combinations_right(zip(*BR),R)))
            stats["double_root_blocks"] += 1
            stats["derivative_entries"] += size*size


def run():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    stats = Counter()
    prev = ({},1)
    for n in range(1,MAX_N+1):
        H,L,den = projectors(n,stats)
        degree_test(n,L,stats)
        extraction_test(n,L,den,prev,stats)
        roots_test(n,H,den,stats)
        prev = (L,den)
    return dict(verified=True,min_n=1,max_n=MAX_N,checks=dict(stats))


if __name__ == "__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
