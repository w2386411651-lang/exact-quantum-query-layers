"""Strictly alternating balanced promises. Exact checks below the analytic cutoff."""
from fractions import Fraction as F
from math import prod
from collections import Counter
import json
from pathlib import Path

PI = F(22,7)  # Strict upper bound for pi.


def h(k):
    return k*(k+3)//2


def bound(x):
    # atanh(1/x) <= 1/x + 1/[3x(x^2-1)]
    assert x>1
    return F(1,x)+F(1,3*x*(x*x-1))


def comparison(M,r,J):
    assert M>=h(r) and J>=2
    pos = bound(M)+bound(2*M)+sum(bound(h(i))+bound(2*M-h(i))
                                      for i in range(1,r))
    neg = sum(F(1,j)-F(1,2*M+j) for j in range(2,J))
    return pos>neg


def possible(M,r,J):
    if not comparison(M,r,J):
        return False
    if r>=4:
        return M*PI**3>=6*r*(r*r-PI**2)
    return True


def generate(M,r,J):
    T,m = r+J-1,M+J-1
    # H(y_i)=i*pi and H'(0)>=max(2r/M,2TM/m^2).
    factor = PI/2*min(F(M,r),F(m*m,T*M))
    def rec(points,g):
        i = len(points)
        if i==r:
            if 2<=M-points[-1]<g:
                yield points+[M+j for j in range(J)]
            return
        # There remain r-i strictly smaller gaps, the last at least 2.
        lo = points[-1]+(r-i)+2
        hi = min(M-h(r-i),points[-1]+g-1,int(i*factor))
        for x in range(lo,hi+1):
            k = x-points[-1]
            if M-x > (r-i)*k-(r-i)*(r-i+1)//2:
                continue
            if i==2 and x**3<6*(M*M-x*x):continue
            yield from rec(points+[x],k)
    return rec([0],M+1)

def eval_cardinal(xs,k):
    return sum(F((-1)**i*prod(k-y for y in xs if y!=x),
                          prod(x-y for y in xs if y!=x))
               for i,x in enumerate(xs))


def deriv(xs,index):
    # Derivative at xs[index] of the cardinal interpolant to (-1)^i.
    t = xs[index]
    return sum(F(((-1)**i-(-1)**index)*prod(t-y for y in xs if y!=t and y!=x),
                 prod(x-y for y in xs if y!=x)) for i,x in enumerate(xs) if x!=t)


def test(points,r):
    xs = [x*x for x in points]
    if any(deriv(xs,i) for i in range(1,r)):
        return 'derivative'
    if any(abs(eval_cardinal(xs,k*k))>1 for k in range(1,points[-1]) if k not in points):
        return 'grid'
    if deriv(xs,r)*(-1)**r<0:
        return 'edge'
    return 'survivor'


def run():
    for r in range(1,8):
        assert not comparison(h(r),r,8)
    assert F(5,9)+F(73,72)*F(13,18)+F(8,43)+F(1,87) < sum(F(1,j)-F(1,90) for j in range(2,8))
    assert 6*13*(13**2-PI**2) > (13+6)**2*PI**3
    stats = Counter()
    archive = []
    final=[]
    for r in range(1,13):
        for J in range(2,8):
            for M in range(h(r),(r+J-1)**2-J+2):
                stats['parameters'] += 1
                if not possible(M,r,J):
                    continue
                stats['after_bounds'] += 1
                for xs in generate(M,r,J):
                    stats['shapes'] += 1
                    outcome = test(xs,r)
                    stats[outcome] += 1
                    archive.append(dict(r=r,positive_with_zero=xs,result=outcome))
                    if outcome=='survivor':
                        final.append(xs)
    if final != [[0,2,3]]:
        raise ArithmeticError(('unexpected survivor list', final))
    return dict(stats=stats, final=final, archive=archive)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    report = run()
    expected = json.loads(Path(__file__).with_name('checks.json').read_bytes())
    assert report == expected
    del report['archive']
    print(json.dumps(dict(verified=True,**report)))
