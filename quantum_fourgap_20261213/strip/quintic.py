"""Verify four univariate multiplier certificates using integer arithmetic."""
from fractions import Fraction as F
from math import comb, factorial
import json


DATA = [
    (3, 3, 4, [1, '-340.433724', '-2568.287812', -5000, '298.846667', 5000]),
    (4, 4, 5, [1, '-105.298886', '-1049.043517', '-3553.067631', -5000, '-2500.456571']),
    (5, 7, 11, [1, '-184.721063', '-1565.504631', '-4384.655535', -5000, '-1997.877899']),
    (6, 13, 21, [1, '-15.52397', '-134.425976', -340, '-334.065832', '-112.622205']),
]


def positive_pivots(mat):
    A=[r[:] for r in mat]
    pivots=[]
    for i in range(len(A)):
        pivot=A[i][i]
        assert pivot>0
        pivots.append(pivot)
        for j in range(i+1,len(A)):
            coeff=A[j][i]/pivot
            A[j]=[x-coeff*y for x,y in zip(A[j],A[i])]
    return pivots


def check_one(a,lo,hi,decimals):
    q=list(map(F, decimals))
    Q=lambda x:sum(z*F(x-a,8)**i for i,z in enumerate(q))
    K=lambda x:Q(x)/((x-a)*(x-a+1))
    assert len(q)<=6 and Q(a)==1 and Q(a-1)>0
    pivots=[]
    for y in (a,a-1):
        for l in range(a-1,1,-2):
            if l>=y:continue
            xs=[x for x in range(-l,l+1) if (x-y)%2==0 and x not in (a,a-1)]
            def entry(i,j):
                return (sum(comb(2*l,x+l)*max(F(0),K(x))*x**(i+j) for x in xs) -
                        Q(y)*F(factorial(2*l)*factorial(y-l-1),factorial(y+l))*y**(i+j))
            M=[[entry(i,j) for j in range(l-1)] for i in range(l-1)]
            pivots.extend(positive_pivots(M))
    gaps=[]
    for m in range(lo,hi+1):
        B=lambda x:comb(2*m,m-x)
        D=sum(F(1,j) for j in range(m-a+1,m+a+1))
        S=sum(max(F(0),(-1 if (x-a)%2 else 1)*B(x)*K(x))
              for x in range(-m,m+1) if x not in (a,a-1))
        gap=1+D-q[1]/8-S/B(a)
        assert gap>0
        gaps.append(gap)
    return dict(radius=a,interval=[lo,hi],min_pivot=str(min(pivots)),
                min_gap=str(min(gaps)),pivot_count=len(pivots))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(json.dumps([check_one(*row) for row in DATA],indent=2))
