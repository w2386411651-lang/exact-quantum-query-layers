"""Exact finite-difference and query-construction checks. No external modules."""
from itertools import combinations
from math import comb, prod
from fractions import Fraction
from functools import cache

def difference(values, order):
    return sum((-1)**(order-i)*comb(order,i)*values[i] for i in range(order+1))

def test_coefficients():
    # Work in the free-weight coordinate y=w-j, which removes the translation j.
    # After matching the leading coefficient, the channel mean is normalized
    # so E=m D_B. Compute the two reversed slices directly from their means.
    stats=dict(tables=0, zero_difference=0, odd_tables=0, odd_zero=0, boundary=0)
    for m in range(2,14):
        grid=range(1,m)
        @cache
        def samples(roots):
            return tuple(prod(k-r for r in roots) for k in range(m+1))
        for v in range(1,m//2+1):
            for A in combinations(grid,v):
                rest=tuple(r for r in grid if r not in A)
                F=samples(A)
                for B in combinations(rest,v-1):
                    E=samples(B)
                    h0=[F[y]-y*E[y] for y in range(m)]
                    h1=[-F[y+1]-(m-1-y)*E[y+1] for y in range(m)]
                    assert difference(h0,v)==difference(h1,v)==0
                    val=difference([a-b for a,b in zip(h0,h1)],v-1)
                    expected=m-2*(sum(A)-sum(B))
                    assert val==prod(range(1,v))*expected
                    stats['tables']+=1
                    stats['zero_difference']+=val==0
                    stats['odd_tables']+=m%2
                    stats['odd_zero']+=(m%2 and val==0)
                    stats['boundary']+=m==2*v
    assert stats['odd_zero']==0 and stats['zero_difference']>0
    assert stats['tables']==sum(comb(m-1,v)*comb(m-1-v,v-1)
        for m in range(2,14) for v in range(1,m//2+1))
    return stats

@cache
def balanced_probability(p,t,w):
    # At a phase query there are w(p-w) unequal pairs. Each such outcome
    # has probability 4/p^2. Only a pair outcome continues the test.
    if t==0: return Fraction(1)
    if not 0<w<p: return Fraction(0)
    return Fraction(4*w*(p-w),p*p)*balanced_probability(p-2,t-1,w-1)

def test_upper():
    count=layers=odd=0
    for n in range(1,101):
        p=n+n%2
        for N in range(2,n+2):
            t=N//2+(N%2)*(n%2)
            assert 1<=t<=p//2
            outer=list(range(t))+list(range(p-t+1,n+1))
            assert len(set(outer))==len(outer)>=N-1 and p//2 not in outer
            assert balanced_probability(p,t,p//2)==1
            for w in outer:
                assert 0<=w<=n and balanced_probability(p,t,w)==0
            layers+=len(outer)+1
            count+=1
            odd+=n%2 and N%2
    # Check the counterexample to sufficiency separately.
    assert abs(Fraction((4-1)*(4-7),7))==Fraction(9,7)>1
    return dict(parameter_pairs=count,all_outer_and_central_layers=layers,both_odd=odd)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Assertions required")
    import json
    print(json.dumps({'finite_differences':test_coefficients(),'construction':test_upper()},sort_keys=True))
