"""Regression checks for the input-register finite-difference bound (standard library)."""
from fractions import Fraction
from itertools import combinations
from functools import cache
from math import comb, factorial as fac, prod
import json

def subs(mask,k):
    bits=[1<<j for j in range(mask.bit_length()) if mask & (1<<j)]
    for row in combinations(bits,k):
        yield sum(row)

def chain(a,b,k):
    for t in subs(a^b,k-a.bit_count()):
        yield a|t

def matrices(n):
    # Diagonal +/-1 phase-query circuits on every subset of the n addresses.
    # A matrix entry of an unnormalized shift S^q is q! for comparable masks.
    # In the normalized identities multiply both sides by the common product
    # of all normalization factors for the whole i-to-u interval.
    count=0
    norm_tests=0
    full=(1<<n)-1
    for i in range(n):
        for u in range(i+1,n+1):
            for k in range(i,u+1):
                direct=prod(j*(n-j+1) for j in range(i+1,u+1))
                assert direct==fac(u)*fac(n-i)//(fac(i)*fac(n-u))
                assert fac(k-i)**2*comb(k,i)**2*comb(n,k)==(
                    prod(j*(n-j+1) for j in range(i+1,k+1))*comb(n,i))
                norm_tests+=1
    for queried in range(1<<n):
        T=queried.bit_count()
        @cache
        def block(a,b):
            # Entry b,a of ad_S^{|b|-|a|} F computed by the commutator recurrence.
            if a==b:
                return (-1)**((a & queried).bit_count())
            val=sum(block(a,b^j)-block(a|j,b) for j in subs(a^b,1))
            if b.bit_count()-a.bit_count()>T:
                assert val==0
            return val
        for a in range(1<<n):
            i=a.bit_count()
            for u in range(i+1,n+1):
                for b in chain(a,full,u):
                    H=[fac(u-k)*fac(k-i)*sum(block(z,z) for z in chain(a,b,k))
                       for k in range(i,u+1)]
                    for r in range(1,u-i+1):
                        H=[y-x for x,y in zip(H,H[1:])]
                        for k,val in enumerate(H,i):
                            rhs=sum(block(z,w) for z in chain(a,b,k) for w in chain(z,b,k+r))
                            assert val==(-1)**r*fac(u-k-r)*fac(k-i)*rhs
                            count+=1
        block.cache_clear()
    return count,norm_tests

def bary(nodes,x):
    if x not in nodes:
        return Fraction()
    return Fraction(1,prod(x-y for y in nodes if y!=x))

def divided(L):
    tests=0
    for r in range(1,L+1):
        for row in combinations(range(L+1),r+1):
            a,b=row[0],row[-1]
            source=[bary(row,x) for x in range(a,b+1)]
            if b-a==r:
                assert all(c*fac(r)==(-1)**(b-x)*comb(r,x-a) for x,c in enumerate(source,a))
                tests+=1
            for y in range(a+1,b):
                if y in row:
                    continue
                z=tuple(sorted(row+(y,)))
                mix=[Fraction((y-a)*bary(z[:-1],x)+(b-y)*bary(z[1:],x),b-a)
                     for x in range(a,b+1)]
                assert mix==source
                tests+=1
    return tests

def strips():
    tests=0
    for h in range(1,10):
        for needed in (h+1,h):
            r=(needed+1)//2
            assert comb(2*r-1,r)<4**r
            for size in range(r,h+1):
                for subset in combinations(range(h),size):
                    if needed==h+1:
                        anchor=-1
                    else:
                        if subset[0]==0:
                            continue
                        anchor=0
                    distances=[x-anchor for x in subset[:r]]
                    assert 0<distances[0]<=distances[-1]<=2*r-1
                    assert prod(distances)<=comb(2*r-1,r)*fac(r)
                    tests+=1
    return tests

def main():
    counts=[matrices(n) for n in range(1,7)]
    return {'phase_circuits':sum(1<<n for n in range(1,7)),
            'finite_difference_entries':sum(c[0] for c in counts),
            'normalization_tests':sum(c[1] for c in counts),
            'barycentric_identities':divided(10),'strip_subsets':strips()}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions')
    print(json.dumps(main(),indent=2))
