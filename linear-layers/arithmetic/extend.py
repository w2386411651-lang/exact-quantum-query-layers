"""Integer certificates for v=5,6 with arbitrary m."""
import math
import sys
from pathlib import Path
from decimal import Decimal as D, getcontext
from fractions import Fraction as F

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import lcm, spans

def require(cond, *args):
    if not cond:
        raise ArithmeticError(args)

def estimate(d,e):
    # Proposal only. Verify by integer arithmetic in certify().
    getcontext().prec=50
    roots=[D(2)/(d+4),D(5)/(d+5)]
    for _ in range(15):
        r,s=roots
        nodes=[]
        for j,(l,h) in enumerate([(D(0),r),(r,s),(s,D(1))]):
            if not e and not j:
                nodes.append(l)
                continue
            for _ in range(145):
                z=(l+h)/2
                f=(e-(e+d)*z)*(z-r)*(z-s)+2*z*(1-z)*(2*z-r-s)
                if (f>0)==(j!=1):
                    l=z
                else:
                    h=z
            nodes.append(z)
        v=[((-1)**i)/( (z if e else D(1))*(1-z)**d ).sqrt() for i,z in enumerate(nodes)]
        den=[math.prod(z-t for t in nodes if z!=t) for z in nodes]
        N=1/sum(x/y for x,y in zip(v,den))
        S=sum(N*x/y*sum(nodes[j] for j in range(3) if j!=i) for i,(x,y) in enumerate(zip(v,den)))
        P=sum(N*x/y*math.prod(nodes[j] for j in range(3) if j!=i) for i,(x,y) in enumerate(zip(v,den)))
        disc=(S*S-4*P).sqrt()
        roots=[(S-disc)/2,(S+disc)/2]
        if max(abs(roots[0]-r),abs(roots[1]-s))<D('1e-37'):
            break
    return nodes,roots

def certify(d,e):
    M=1<<112
    nodes,roots=estimate(d,e)
    a=[int(z*M) for z in nodes]
    r,s=[int(z*M) for z in roots]
    require(0<=a[0]<r<a[1]<s<a[2]<M and (a[0]>0)==bool(e),d,e)
    def station(x,b,c):
        return (e*M-(e+d)*x)*(x-b)*(x-c)+2*x*(M-x)*(2*x-b-c)
    def test(z,i,t,b):
        if not z:
            return
        require(0<z-t<z+t<M,d,e,z)
        for x,h in [(z-t,1),(z+t,-1)]:
            for u in {r-b,r+b}:
                for v in {s-b,s+b}:
                    require(((-1)**i)*h*station(x,u,v)>0,d,e,i,x)
    # At fixed r,s, actual lobe maxima are within 4 units of trial nodes.
    for i,z in enumerate(a):
        test(z,i,4,0)
    def G(z):
        return (z-r)*(z-s)
    lower=min(z**e*(M-z)**d*G(z)**2 for z in a)
    upper=max((z+4)**e*(M-z+4)**d*(abs(z-r)+4)**2*(abs(z-s)+4)**2 for z in a)
    eta=1<<85
    require(upper*eta<=lower*(eta+1),d,e)
    # error bound on normalized monic G via endpoint interpolation.
    weights=[abs(math.prod(z-t for t in a if z!=t)) for z in a]
    err=max(weights)*sum(F(abs(G(z)),w*eta) for z,w in zip(a,weights))
    b=1<<48
    t=1<<54
    require(a[0]+t<r-b<r+b<a[1]-t<a[1]+t<s-b<s+b<a[2]-t<a[2]+t<M,d,e)
    for x in (r-b,r+b,s-b,s+b):
        require(abs(G(x))>err,d,e)
    for i,z in enumerate(a):
        test(z,i,t,b)
    return [((F(z-t,M) if z else 0), (F(z+t,M) if z else 0)) for z in a],[(F(r-b,M),F(r+b,M)),(F(s-b,M),F(s+b,M))]

def lattice(d,n,H,model):
    V=F(d*(d*d-1),12)
    R=F(d-1,d+n*n)
    delta=F((d-1)**2,4*H*H)
    factor=1-4*delta/R
    A,B=[[(factor*x,y) for x,y in a] for a in model]
    low,high=0,0
    for i,(x,y) in enumerate(A):
        if y==0:
            continue
        bot=(1-y)**2-2*(1+y)*delta
        require(x>0 and y<=1-R and bot>0,d,n)
        p=x*V*(3+x-delta)/(1-x)**2
        q=y*V*(3+y)/bot
        for u,v in B:
            if not (x>v or u>y):
                return False
            p*=max(x-v,u-y)
            q*=max(y-u,v-x)
        for j,(u,v) in enumerate(A):
            if i==j:
                continue
            if not (x>v or u>y):
                return False
            p/=max(y-u,v-x)
            q/=max(x-v,u-y)
        low+=p
        high+=q
    offset=0 if d%2 else F(n,4)
    return math.ceil(low-offset)>math.floor(high-offset)

def cutoff(d,n):
    model=certify(d,n%2)
    H=100*d
    while not lattice(d,n,H,model):
        H*=2
        require(H<10**13,d,n)
    return H,model

def sieve(d,n,end):
    cases=set()
    for t in range(2*n,d,2):
        a=t//2
        start=max(d+a,math.isqrt(a*a*(d+n*n)//(n*n))+1)
        finish=min(end,d-1+math.isqrt(a*a*(d+n)//n))
        bound=lcm(t)*lcm(math.isqrt(d+t))
        if ((start+a)//t)**t>bound:
            continue
        for x,y in spans(start,finish):
            if math.comb(x+a,t)>bound:
                break
            if math.comb(y+a,t)<=lcm(t)*math.comb(y-d+a,t):
                cases.update(range(x,y+1))
    least=(d+1)//2
    start=max(d+n,d+least,math.isqrt(least*least*(d+n*n)//(n*n))+1)
    for x,y in spans(start,end):
        most=min(y-d,math.isqrt((n*n*y*y-1)//(d+n*n)))
        bound=lcm(d)*lcm(math.isqrt(d+2*most))*most**n
        if ((x+least)//d)**d > bound:
            continue
        if math.comb(x+least,d)<=bound:
            cases.update(range(x,y+1))
    return sorted(cases)

def candidates(d,n,m,model):
    L=m-d
    peaks=[]
    for i,(l,h) in enumerate(model[0]):
        if h==0:
            peaks.append([0])
            continue
        lo=(L+1)**2*l
        hi=m*m*h
        if 2*m-d+1>=200*d:
            h2=(2*m-d+1)**2
            lo=max(lo,(h2-4*(d-1)*(d+n*n))*l/4)
            hi=min(hi,h2*h/4)
        first=max(2*i+(n%2),math.isqrt(math.ceil(lo)-1)+1)
        last=min(L-2*(2-i),math.isqrt(math.floor(hi)))
        if last<first:
            return False
        peaks.append(list(range(first,last+1)))
    for i,vals in enumerate(peaks):
        peaks[i]=[(a,math.comb(m+a,d)*math.comb(m-a,d)) for a in vals]
    def sq(x):
        return math.isqrt(x)**2==x
    for c,U in peaks[0]:
        for a,V in peaks[2]:
            if a>=c+4 and sq(U*V):
                for b,W in peaks[1]:
                    if c+2<=b<=a-2 and sq(U*W):
                        raise ArithmeticError(("survivor",n,d,m,c,b,a))
    return True

def run(n,first,last):
    stats=[0,0]
    maxH=(0,0)
    for d in range(first,last+1):
        H,model=cutoff(d,n)
        maxH=max(maxH,(H,d))
        cases=sieve(d,n,H+(d-1)//2)
        stats[0]+=len(cases)
        stats[1]+=sum(candidates(d,n,m,model) for m in cases)
    print("v",n+1,"range",first,last,"max (H,d)",maxH,"finite",stats[0],"square checks",stats[1],"unresolved 0",flush=True)

if __name__=="__main__":
    for n in (4,5):
        run(n,*(map(int,sys.argv[1:]) if len(sys.argv)>1 else (2,2000)))
