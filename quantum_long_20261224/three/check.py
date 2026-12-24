"""Check the elementary inequalities and the remaining bounded cases for v=3."""
from math import prod, factorial, lcm
from pathlib import Path
import json
from fractions import Fraction as F

def excluded(d,m):
    # H/(d-1)! >= (m-d+1)^d/(d-1)!
    f=factorial(d-1)
    L=lcm(*range(1,2*d-1))
    r=(d-1)//2
    return ((m-d+1)**(2*d)*(d+2)**3*(d+4)**r*factorial(r)**2
            > f**2*L**2*(2*m*m)**3*2*(4*m*m)**r)

def sign(h,H,a):
    P=1; S=0
    for x in h:
        w=x*x-a*a
        S=w*S+P
        P*=w
    B=a*a*S-2*P
    if B<=0:
        return 1
    v=4*P**3-(B*H)**2
    return int(v>0)-int(v<0)

def exclude_grid(d,m):
    h=range(m-d+1,m+1)
    H=prod(h)
    low,high=1,m-d
    count=0
    while low<=high:
        a=(low+high)//2
        s=sign(h,H,a)
        if s==0:raise ArithmeticError((d,m,a))
        count+=1
        if s>0:low=a+1
        else:high=a-1
    return count

def interval(d,M):
    L=lcm(*range(1,d))
    eps=F(d-1,2*M-d+1)
    s=eps**2
    assert (1+eps)**2*F(4,d+4)<F(2,3)
    assert 40*s<1
    def Y(x):return 2*(1-x)/d
    def P(x):return (1-x)**d
    def lower(x):
        y=Y(x)*(1-40*s)
        return x<y or (x-y)**2<y*y*P(x)*(1-36*s)**d
    def upper(x):
        y=Y(x)
        return x>y and (x-y)**2>y*y*P(x)/(1-s)**d
    def search(check,lo,hi):
        for i in range(48):
            x=(lo+hi)/2
            if check(x):lo=x
            else:hi=x
        assert check(lo)
        return lo
    lo=search(lower,F(0),F(2,3))
    hi=search(upper,F(2,3),F(0))
    assert 0<s<lo<hi<F(2,3)
    Qlo=L**2*Y(hi)*(1-40*s)*(4*lo-4*s)**(d-1)/P(lo)
    Qhi=L**2*Y(lo)*(4*hi)**(d-1)/(P(hi)*(1-36*s)**d)
    return Qlo,Qhi

def run():
    d=512
    assert d**(3*d)> (2*d*3072**d*(5*d**2)**6)**2
    results={}
    total=tests=0
    trivial=[]
    for d,M in [(3,1000),(4,1000),(5,8000)]:
        x,y=interval(d,M)
        u,v=int(x*10000),-((-y*10000)//1)
        assert (u//10000)*10000<u<v<(1+u//10000)*10000
        m=(d+2)**2
        calls=sum(exclude_grid(d,i) for i in range(m,M))
        results[d]={"m_start":m,"m_last":M-1,"cases":M-m,"comparisons":calls,
                    "Q_bounds_scaled_by_10000":[u,v]}
        total+=M-m
        tests+=calls
    for d in range(6,512):
        m=(d+2)**2
        if excluded(d,m):
            trivial.append(d)
            continue
        end=m
        while not excluded(d,end):end*=2
        lo=m; hi=end
        while lo+1<hi:
            mid=(lo+hi)//2
            if excluded(d,mid):hi=mid
            else:lo=mid
        assert excluded(d,hi) and not excluded(d,lo)
        calls=sum(exclude_grid(d,i) for i in range(m,hi))
        results[d]={"m_start":m,"m_last":lo,"cases":hi-m,"comparisons":calls}
        total+=hi-m
        tests+=calls
    return dict(bounds_only=trivial,finite=results,checked_grid_pairs=total,exact_comparisons=tests)

if __name__=="__main__":
    if not __debug__:raise SystemExit("Assertions required.")
    print(json.dumps(run(),indent=2))
