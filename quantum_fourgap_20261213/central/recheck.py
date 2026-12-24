"""Cross-check the four-gap certificates with exact arithmetic.

Usage: python -B recheck.py
The split roots and residual geometries use the original case selection.
At each leaf the second calculation differentiates the product weights
directly, then interpolates the cleared polynomial by finite differences.
Only the final comparisons at each leaf call the original verifier.
"""

from collections import Counter, defaultdict
from fractions import Fraction as R
from functools import cache
from math import factorial, lcm, prod
from pathlib import Path
import json
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))


HERE = Path(__file__).resolve().parent
START, N = 13, 26


def unique(pairs):
    obj = dict(pairs)
    assert len(obj) == len(pairs), "duplicate object key"
    return obj


def radius(x):
    return abs(x)


def sign(x):
    return -1 if x & 1 else 1


@cache
def scale(h, t):
    """Absolute binomial weight on the grid [-h, h]."""
    assert -h <= t <= h
    return R(factorial(h)**2, factorial(h+t)*factorial(h-t))


@cache
def outside_derivative(h, i):
    """Signed binomial weight at i times the derivative of W_h at i.

    With G_h(X) = product(X-j, -h <= j <= h+1), the normalized W_h is
    (-1)^(m-h) (h!)^2 G_m(X) / [(m!)^2 G_h(X)].
    At an outside node only G'_m(i) contributes.
    """
    assert radius(i) > h
    return R(sign(h)*factorial(h)**2,
             prod(i-j for j in range(-h, h+1)))


def tail(w):
    assert sum(w.values()) == 0
    # The truncated grid is [-N, N]. Both omitted tails have |x| >= N+1.
    extent = max(map(abs, w))
    assert extent < N
    bound = R()
    for k in range(1, 5):
        moment = sum(a * i**k for i, a in w.items())
        bound += abs(moment) * R(2, k*N**k)
    geometric = R(N+1, N+1-extent)
    return bound + R(2, 5*N**5) * geometric * sum(abs(a*i**5) for i, a in w.items())


def basis_data(labels, K, cut):
    """Enumerate inequality descriptors in the file format's index order."""
    rows = [('bound', x) for x in range(-N, N+1) if x not in labels]
    bases = {}
    for z in (0, 1):
        touched = set()
        for h in range(2, min(K,cut)):
            roots = tuple(i for i in labels if labels[i] == z and radius(i) <= h)
            count = 2*(h-len(roots))-3
            if count < 1:
                continue
            # Equal radii use the smaller integer first.
            grid = [x for s in range(h+1) for x in ((0,) if s==0 else (-s,s)) if x not in roots]
            assert count <= len(grid)
            touched.update(grid)
            bases[z, h] = roots, tuple(grid[:count])
            rows.extend(('positive', z, h, x, scale(h, x)) for x in grid[count:])
            if count > 1:
                for s in range(h+1, K+1):
                    rows.extend(('positive', z, h, x, 1) for x in (-s, s))
                rows.extend(('positive', z, h, R(2*s+1, 2), 1) for s in range(-K, K))
        rows.extend(('balance', z, x) for x in sorted(touched))
    return bases, rows


def independent_form(labels, cert):
    assert set(cert) == {'coeff', 'add', 'cut'}
    K = max(map(radius, labels))
    assert 1 <= K <= START
    cut=cert['cut']
    assert 2<=cut<=START
    nodes=[]
    for i,z in labels.items():
        if abs(i)>cut and any(sum(c==z and abs(t)<=h for t,c in labels.items())<h-1
                              for h in range(2,abs(i))):
            continue
        nodes.append(i)
    w = dict(zip(nodes, map(R, cert['coeff']), strict=True))
    bases, rows = basis_data(labels, K, cut)
    fixed, free = defaultdict(R), defaultdict(R)

    def probability(x, value):
        if x in labels:
            fixed['L', radius(x)] += labels[x]*value
        else:
            free['P', x] += value

    def sos(z, h, x, factor):
        # Interpolate S_{z,h}(x) after dividing by the forced double roots.
        roots, pts = bases[z, h]
        if not factor or x in roots:
            return
        for t in pts:
            if x in pts and x != t:
                continue
            numerator = prod(x-j for j in roots)**2 * prod(x-j for j in pts if j != t)
            denominator = prod(t-j for j in roots)**2 * prod(t-j for j in pts if j != t)
            free['V', z, h, t] += factor * R(numerator, denominator) / scale(h, t)

    # Group the off-diagonal terms by evaluation point x, not by derivative i.
    for x in range(-N, N+1):
        c = sum(a/(x-i) for i, a in w.items() if i != x)
        probability(x, sign(x)*c)
    for i, a in w.items():
        if labels[i] and i:
            r = radius(i)
            fixed['D', r] -= sign(r)*a*(1 if i>0 else -1)
        for h in range(2, radius(i)):
            z = labels[i]
            if (z, h) in bases:
                sos(z, h, i, sign(z)*a*outside_derivative(h, i))
    for idx, weight in cert['add']:
        assert type(idx) is int and 0 <= idx < len(rows)
        factor = R(weight)
        assert factor >= 0
        kind, *args = rows[idx]
        if kind == 'bound':
            x, = args
            fixed['L', radius(x)] += factor
            probability(x, -factor)
        elif kind == 'positive':
            z, h, x, multiplier = args
            sos(z, h, x, factor*multiplier)
        else:
            assert kind == 'balance'
            z, x = args
            fixed['L', radius(x)] += z*factor
            probability(x, sign(z)*factor)
            for h in range(max(2, radius(x)), K):
                if (z, h) in bases:
                    sos(z, h, x, -factor*scale(h, x))
    for key, c in free.items():
        if c > 0:
            fixed['L', radius(key[-1])] += c
    fixed['L', 0] += tail(w)
    return {k: v for k, v in fixed.items() if v}


@cache
def cleared(m, k, tag, r):
    """Integer value after multiplying by (m+26)!(m+k)! / (m!)²."""
    assert tag in ('L', 'D') and 0 <= r <= N
    if r > m:
        assert tag == 'L'
        return 0
    a, b = divmod(factorial(m+N)*factorial(m+k),
                  factorial(m-r)*factorial(m+r))
    assert b == 0
    if tag == 'L':
        return a
    assert 1<=r<=k
    # Compute the Lagrange diagonal at x=r on the actual full grid.
    value = sum(R(a, r-t) for t in range(-m, m+1) if t != r)
    assert value.denominator == 1
    return value.numerator


def independent_coefficients(form, start):
    k = max([0]+[r for tag, r in form if tag == 'D'])
    degree = N + k
    unit = lcm(*(v.denominator for v in form.values()))
    ints = [(v.numerator * (unit // v.denominator), tag, r)
            for (tag, r), v in form.items()]
    # Use one extra sample to check that the next difference vanishes.
    seq = [sum(a*cleared(m, k, tag, r) for a, tag, r in ints)
           for m in range(start, start+degree+2)]
    coeff = [0]*(degree+1)
    basis = [1]
    for j in range(degree+1):
        q, rem = divmod(seq[0], factorial(j))
        assert not rem
        for i, t in enumerate(basis):
            coeff[i] += q*t
        # The next basis is multiplied by z-j, with z=m-start.
        basis = [a-j*b for a, b in zip([0]+basis, basis+[0])]
        seq = [b-a for a, b in zip(seq, seq[1:])]
    assert seq == [0]
    return [R(x, unit) for x in coeff]


def parse(key):
    root,ext=key.split('/')
    if root.startswith('S'):
        start=-2
        word=root[1:]
    else:
        d,*H,a=map(int,root.split('.'))
        start=a-d
        word='1'+''.join('?' if i in H else '0' for i in range(d-1,0,-1))+'1'
    ext=ext.removesuffix('@16')
    order=sorted([x for x in range(-9,10) if x not in range(start,start+len(word))],
                 key=lambda x:(abs(x),x))
    assert len(ext)<=len(order)
    v={**dict(enumerate(word,start)),**dict(zip(order,ext))}
    return {x:int(c) for x,c in v.items() if c!='?'}

def main():
    from liteverify import check_form, polynomial
    certs=json.loads((HERE/'proof.json').read_bytes(),object_pairs_hook=unique)
    count=Counter()
    for key,cert in certs.items():
        labels=parse(key)
        start=16 if key.endswith('@16') else START
        f=independent_form(labels,cert)
        p=independent_coefficients(f,start)
        assert max(p)<0,key
        assert f==check_form(labels,cert),key
        assert p==polynomial(f,start),key
        count['identical forms']+=1
        count['identical negative coefficients']+=len(p)
    far=json.loads((HERE.parent/'length'/'far_separators.json').read_bytes(),object_pairs_hook=unique)
    for key,cert in far.items():
        labels={i:int(y) for i,y in enumerate(key.replace('/',''),-9) if y!='?'}
        f=independent_form(labels,cert)
        p=independent_coefficients(f,13)
        assert max(p)<0 and f==check_form(labels,cert) and p==polynomial(f,13),key
        count['identical forms']+=1
        count['identical negative coefficients']+=len(p)
    return count

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(json.dumps(main(),indent=2))
