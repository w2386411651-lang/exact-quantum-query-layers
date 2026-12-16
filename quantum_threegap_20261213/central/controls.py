"""Check feasible polynomial data for an adjacent four-gap family."""
from fractions import Fraction as F
from math import prod,comb
from oddverify import rows,N,rad,L
import json

def sample(m):
    # Normalized order m-1 weight on 2m+2 bits at k=m+x.
    w=lambda x:prod((m+x-j)*(m+2-x-j) for j in range(m-1))
    P={i:F(w(i),w(1)) for i in range(-m,m+2)}
    c=F(6*m+24,15*(m+1))
    a=F(m-1,15*(m+1))
    def V(h,i):
        if h==1:return c*L(h,rad(i))
        if h==2:return a*(i+2)**2*L(h,rad(i))
        return F()
    for i,p in P.items():
        assert 0<=p<=1 and L(m,rad(i))*p==V(1,i)+V(2,i)
        assert (p in (0,1))==(i not in (-1,0,2,3))
    counts=[0,0]
    for constant in (False,True):
        for rev in (0,1):
            def prob(x):
                return F(rev) if constant else rev+(1-2*rev)*P.get(x,0)
            vals={i:int(prob(i)) for i in P if rad(i)<=7 and prob(i) in (0,1)}
            eq,ineq=rows(vals,N,True)
            def term(k):
                kind,i,*extra=k
                if kind=='unit':return 0
                if kind=='p':return prob(i)*L(m,rad(i))
                if kind=='L':return L(m,i)
                if kind=='D':return L(m,i)*sum(F(1,j) for j in range(m+1-i,m+2+i))
                assert kind=='v'
                return V(*extra) if not constant and i==rev else F()
            evalrow=lambda row:sum(v*term(k) for k,v in row.items())
            for i,r in eq.items():
                assert evalrow(r)==0,(m,rev,i)
            for i,r in ineq.items():
                assert evalrow(r)>=0,(m,rev,i)
            counts[0]+=len(eq)
            counts[1]+=len(ineq)
    return counts

def main():
    totals=[sample(m) for m in range(4,N+1)]
    for T in range(6,101):
        b=lambda j:F(comb(2*T,T+j),comb(2*T,T))
        assert 2*b(2)-1-b(4)==F(4*(T-6)*(2*T+1),(T+2)*(T+3)*(T+4))
    count=0
    for n in range(1,61):
        for num in range(2,n+2):
            length=n+(n%2)
            cost=num//2+(n%2)*(num%2)
            assert 1<=cost<=length//2
            zero=[k for k in range(n+1) if k<cost or k>length-cost]
            yes=length//2
            assert yes<=n and yes not in zero and len(zero) in (num-1,num)
            count+=1
    return dict(four_gap_sizes=len(totals),orientations_and_constants=4,
                equations=sum(t[0] for t in totals),inequalities=sum(t[1] for t in totals),
                sandwich_identities=95,constructions=count)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions required")
    print(json.dumps(main(),indent=2))
