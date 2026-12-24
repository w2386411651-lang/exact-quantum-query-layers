from math import prod,comb,factorial
from fractions import Fraction as F

def steps(g,s):
    r=2*g+3
    return ((s+2*r)*(s+r)*(s+r-g)**2, (s+1)*(s+r+1)*(s+r+g+1)**2)
def bound(g):
    r=2*g+3
    P,Q=zip(*(steps(g,s) for s in range(5)))
    h=lambda s:prod(P[s:])*prod(Q[:s])
    return 2*h(0)-2*h(1)-2*h(3)-(r+7)*h(5)
def coeffs(f,d):
    c=[F()]*(d+1)
    a=[f(i) for i in range(d+1)]
    b=[F(1)]
    for j in range(d+1):
        for i,x in enumerate(b): c[i]+=x*a[0]/factorial(j)
        a=[y-x for x,y in zip(a,a[1:])]
        b=[x-j*y for x,y in zip([F(0)]+b,b+[F(0)])]
    assert all(t.denominator==1 for t in c)
    return list(map(int,c))
def compare(g,s):
    r=2*g+3
    p,q=steps(g,s)
    return (s+r)*p-(s+r+2)*q

def ratio(g,s,r):
    return (F(s+1,s+2*r)*F(s+r+1,s+r)*F(s+r+g+1,s+r-g)**2)

def kernel(g,r,x):
    return F(x*x*prod(x*x-j*j for j in range(1,g+1)),
             prod(x*x-j*j for j in range(g+1,r)))

def main():
    # Exact polynomial identities reconstructed by forward differences.
    # compare() has total degree at most 5, bound() degree at most 20.
    matrix=[coeffs(lambda u:coeffs(lambda t:compare(u+1,t),5)[i],5)
            for i in range(6)]
    assert matrix==[[1942,3762,2904,1114,212,16],
                    [717,1104,642,166,16,0],
                    [72,78,30,4,0,0],[1,0,0,0,0,0],[0]*6,[0]*6]
    c=coeffs(lambda t:bound(t+1),20)
    assert min(c)>0
    # Independent interpolation points and the split-return identity.
    for g in range(1,40):
        r=2*g+3
        assert bound(g)==sum(x*(g-1)**i for i,x in enumerate(c))
        for s in range(36):
            assert ((s+2*r)*(s+r-g)**2-(s+3)*(s+r+g+1)**2
                    ==s*s+5*s+4*g**3+3*g*g+6)
            assert compare(g,s)==sum(x*(g-1)**j*s**i for i,row in
                                     enumerate(matrix) for j,x in enumerate(row))
    # Direct kernel, product formula and consecutive ratios at several radii.
    checks=0
    for g in range(1,23):
        for r in range(2*g+3,2*g+9):
            a=F(1)
            for s in range(30):
                b=prod((1+F(s,r+j))**2 for j in range(-g,g+1))/comb(2*r+s-1,s)
                assert a==kernel(g,r,r+s)/kernel(g,r,r)==b*(1+F(s,r))
                a*=ratio(g,s,r)
                checks+=1
    return dict(shift="u = g - 1", comparison_by_s_then_u=matrix,
                cleared_gap_by_u=c, kernel_checks=checks, status="passed")

if __name__=="__main__":
    import json
    print(json.dumps(main(),indent=2))
