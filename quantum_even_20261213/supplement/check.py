"""Exact, independent checks of the short estimates in the one-gap draft."""
from fractions import Fraction as F
from math import comb, factorial, prod
import json


def sum_from_one(d, p, degree):
    """Partial fractions in s with residues at -1,...,-(d-1).

    Since p(s)/binom(s+d-1,s) is O(s^-2), the sum of residues is zero.
    In the partial sum the divergent harmonic part then cancels.
    """
    assert degree <= d - 3
    residues = [(-1)**(j-1)*(d-1)*comb(d-2,j-1)*p(-j)
                for j in range(1,d)]
    assert sum(residues) == 0
    H = total = F()
    for j, r in enumerate(residues,1):
        H += F(1,j)
        total -= r*H
    return total


def unbalanced(d,h):
    r = 2 if h == 2 else 1
    eta = F(comb(27,13-(d-1-r)),comb(27,13-r))
    def upper(a, odd):
        p = lambda s:(s+a)**2
        w = lambda s:F(p(s),comb(d-1+s,s))
        rest = sum_from_one(d,p,2)-sum(w(s) for s in range(1,7))
        return sum(w(s) for s in range(1,7) if s%2==odd)+(rest+odd*w(7))/2
    L = (d-h)**2-upper(d-h,1)
    R = h*h+upper(h,0)
    assert eta*L>R
    return [d,h,*map(str,(eta,L,R,eta*L-R))]


def short():
    cases = 0
    maximum = F(0)
    for T in range(1,13):
        for a in range(1,T+1):
            for b in range(1,T+1):
                d = a+b+1
                if d<4 or (d==4 and T>3):continue
                for h in range(1,d//2+1):
                    if a==1 and h!=1 or b==1:continue
                    c = F(d-1) if h==1 else F(d,2)
                    for t,g,w in [(a,h,c),(b,d-h,d-c)]:
                        val=sum((1+F(s,g))**2*(1+s/w)*F(comb(2*T+1,T-t-s),
                                comb(d-1+s,s)*comb(2*T+1,T-t))
                                for s in range(1,T-t+1,2))
                        assert val <= (F(4,9) if d==4 else F(277761403,290990700))
                        maximum = max(maximum,val)
                        cases += 1
    assert maximum == F(277761403,290990700)
    return dict(tails=cases,maximum=str(maximum))


def boundary():
    # Verify both degree <=3 numerators in the variable z=T-4.
    p, q = [], []
    for z in range(4):
        t = 4+z
        B = F(t,t+2)
        C = B*F(t-1,t+3)
        D = F(5,t+1)
        p.append(12*(t+1)*(t+2)*(t+3)*(C*(1+D)-B/12-F(1,3)-5*C/12))
        q.append(45*(t+1)*(t+3)*(C/B*(F(44,15)+4*D)-F(25,9)))
        assert p[-1] == 2*t**3+32*t**2-114*t-24
        assert q[-1] == 7*t*t+400*t-1407
    def diffs(vals):
        out=[]
        while vals:
            out.append(str(vals[0]))
            assert vals[0]>=0 and (len(out)>1 or vals[0]>0)
            vals=[b-a for a,b in zip(vals,vals[1:])]
        return out
    return [diffs(p),diffs(q)]


def run():
    outside=sum_from_one(5,lambda s:1+F(2*s,5),1)
    long=sum_from_one(7,lambda s:(1+s)**2,2)
    d8=long-sum(F((1+s)**2,comb(6+s,s)) for s in [2,4,6,8])
    f=lambda s:(1+F(s,2))**2*(1+F(2*s,7))
    d7=sum_from_one(7,f,3)-f(2)/comb(8,2)
    s6=sum_from_one(6,lambda s:(1+F(s,3))**3,3)
    d6=(s6+F(32,81))/2
    assert (outside,long,s6)==(F(3,5),F(3,2),F(119,81))
    assert (d8,d7,d6)==(F(1961,2002),F(381,392),F(151,162))
    rows=[unbalanced(*pair) for pair in [(7,1),(6,1),(6,2),(5,1)]]
    assert [z[-1] for z in rows]==['331043/170544','364391/141372',
                                    '207241/188496','169/1020']
    return dict(method='partial fractions and harmonic cancellation',
                outside=str(outside), short=short(),balanced=list(map(str,(d8,d7,d6))),
                columns=['d','h','eta0','L','R','eta0*L-R'],rows=rows,
                boundary_differences=boundary())


if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    print(json.dumps(run(),indent=2))
