"""Second implementation for d=2..500. No input from the original sieve."""
from fractions import Fraction as R
from math import comb, floor, ceil, isqrt, lcm
import json


def rational_model(d):
    # Parameterize both critical points by a median dyadic g/(d+1)
    # instead of rounding to the first program's fixed mesh.
    unit = (1 << 62)*(d+1)
    def eval_at(k, as_ratios=False):
        f = (d+3)*(unit-(d+1)*k)
        a = unit*(3*unit-(d+3)*k)
        b = (d+3)*k*(3*unit-(d+3)*k)
        c = k*f
        scale = unit*f
        if as_ratios:
            assert 0 < c < b < a < scale
            return [R(u,scale) for u in [c,b,a]]
        if b>=scale:
            return -1
        assert 0 < c < b < a < scale
        return a*(a-b)**2*pow(scale-a,d)-c*(b-c)**2*pow(scale-c,d)
    lo,hi=0,1 << 62
    while hi-lo>1:
        k=(lo+hi)//2
        if eval_at(k)>0:
            lo=k
        else:
            hi=k
    assert eval_at(lo)>0 and eval_at(hi)<=0
    return eval_at(lo, True),eval_at(hi, True)


def prove_tail(d,lo,hi):
    def bounds(h):
        delta=R((d-1)**2,4*h*h)
        low=[x*(1-R((d-1)*(d+9),h*h)) for x in lo]
        c,b,a=low
        C,B,A=hi
        assert 0<c<=C<b<=B<a<=A<R(10,d+9)
        def j(z,bottom):
            den = (1-z)**2 if bottom else (1-z)**2 - 2*(1+z)*delta
            assert den>0
            return R(d*(d-1)*(d+1),12)*(3+z-(delta if bottom else 0))/den
        l=(c*(b-C)*j(c,True)+a*(a-B)*j(a,True))/(A-c)
        u=(C*(B-c)*j(C,False)+A*(A-b)*j(A,False))/(a-C)
        assert l<=u
        # 4 times the lattice quantity is 0 or 3 modulo 4.
        offset = 3*(1-d%2)
        first = ceil(4*l)
        return first+(offset-first)%4>4*u
    H=20*d
    for step in range(32):
        if bounds(H):
            return H
        H = (3*H+1)//2
    raise ArithmeticError(d)


L=[1]
def LC(t):
    while len(L)<=t:
        L.append(lcm(len(L),L[-1]))
    return L[t]


def retained(d,last):
    keep=set()
    for a in range(3,(d+1)//2):
        t=2*a
        # Both conditions monotone in opposite directions, no grouping.
        low=d+a
        high=min(last,d-1+isqrt(a*a*(d+3)//3))
        cap=LC(t)*LC(isqrt(d+t))
        for m in range(low,high+1):
            z=comb(m+a,t)
            if z>cap:
                break
            if z<=LC(t)*comb(m-d+a,t):
                keep.add(m)
    r=(d+1)//2
    # Bisect a failing interval until every retained length individually
    # passes the necessary bound with the maximum possible outer peak.
    def rec(x,y):
        if x>y:
            return
        a=min(y-d,isqrt((9*y*y-1)//(d+9)))
        if a<r or comb(x+r,d)>LC(d)*LC(isqrt(d+2*a))*a**3:
            return
        if x==y:
            keep.add(x)
            return
        mid=(x+y)//2
        rec(x,mid)
        rec(mid+1,y)
    rec(d+max(r,3),last)
    return sorted(keep)


def main():
    rows=[]
    for d in range(2,501):
        lo,hi=rational_model(d)
        H=prove_tail(d,lo,hi)
        cases=retained(d,H+d//2)
        tests=0
        for m in cases:
            mn=1
            mx=min(m-d-2,isqrt((m*m-1)//(d+1)))
            h=R(2*m-d+1,2)
            if h>=20*d:
                mn=isqrt(floor(lo[0]*(h*h-(d-1)*(d+9))))
                mn=max(1,mn)
                mx=min(mx,isqrt(ceil(hi[0]*h*h)))
            for c in range(mn,mx+1):
                t=c*c
                # Directly solve the inner logarithmic derivative for b^2.
                slope=R(1,t)-sum(R(1,i*i-t) for i in range(m-d+1,m+1))
                tests+=1
                if slope<=0:
                    continue
                b2=t+2/slope
                if b2.denominator==1 and isqrt(b2.numerator)**2==b2 and b2<(m-d)**2:
                    raise ArithmeticError((d,m,c,b2))
        rows.append([d,H,len(cases),tests])
    return dict(blocks=len(rows),max_cutoff=max(rows,key=lambda x:x[1])[:2],
                pairs=sum(a[2] for a in rows),inner_tests=sum(a[3] for a in rows),rows=rows)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required.')
    print(json.dumps(main(),indent=2))
