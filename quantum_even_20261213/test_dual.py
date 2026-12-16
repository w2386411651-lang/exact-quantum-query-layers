"""Exact positive-series and truncated-polynomial checks. Standard library."""
from fractions import Fraction as F
from math import prod, comb
import json


def R(i,x):
    return prod(x-a for a in range(1-i,i,2))


def H(i,x):
    return F(R(i-1,x),R(i,x))


def W(i,k):
    return k*H(i,k)/(k*k-i*i)


def exact_sum(i):
    # W has only simple poles at the nonzero roots and at +/-i.
    # Pair +/-a. The sum on even offsets telescopes for each pair.
    poles = [*range(1-i,i,2),-i,i]
    total = F(0)
    for a in poles:
        if a<=0:
            continue
        residue = F(a*R(i-1,a),prod(a-r for r in poles if r!=a))
        total += residue*sum(F(1,i+2*m-a) for m in range(1,a+1))
    return total/W(i,i+1)


def P(i,T,x):
    zeros = R(i-1,x)*(x*x-(i+1)**2)*(x*x-(i+2)**2)
    d = T-i-3
    return (zeros*(x**d+3*x+2))**2


def sample(i,T):
    # P has double zeros at all required points. No evenness assumed.
    assert T-i>=4
    c0 = P(i,T,i)+P(i,T,-i)
    assert c0>0 and P(i,T,i)!=P(i,T,-i)
    D = (2*i+1)*(4*i+4)
    rhs = F(0)
    check = 0
    for s in range(3,T-i+1):
        k=i+s
        v = F(k*D,i*(k*k-(i+1)**2)*(k*k-(i+2)**2))*H(i,i)/H(i,k)
        if s==3:
            assert v>F(9,4)
        if s%2==0:
            assert v*W(i,i+1)<8*W(i,k)
            check+=1
        rhs+=(-1)**(s+1)*comb(2*T,T+k)*(P(i,T,k)+P(i,T,-k))*v
    assert rhs==comb(2*T,T+i)*c0
    return check


def run(lo,hi):
    n=t=0
    for i in range(lo,hi+1):
        actual = exact_sum(i)
        formula = F(16**i*(2*i+1),4*i*(i+1)*comb(2*i,i)**2)*sum(F(1,k) for k in range(i+1,2*i+1))
        assert actual==formula and actual<F(11,10)
        if i<=6:
            assert actual<1
        else:
            assert actual>1
            assert W(i,i+3)*5>=W(i,i+1)
            for T in [i+4, i+11, i+23, i+56]:
                t+=sample(i,T)
                n+=1
    return dict(i=[lo,hi],series_checks=hi-lo+1,polynomials=n,even_ratios=t)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    print(json.dumps(dict(control=run(1,6),development=run(7,20),validation=run(21,100)),indent=2))
