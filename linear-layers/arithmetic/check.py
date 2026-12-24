"""Exact interval and integer sieve for v=4, no bound on m."""
import math
import sys
from fractions import Fraction as F

def params(u, M, d):
    Y = (d + 3) * (M - (d + 1) * u)
    Z = 3 * M - (d + 3) * u
    return M * Z, (d + 3) * u * Z, u * Y, M * Y

def below(u, M, d):
    a, b, c, h = params(u, M, d)
    if b >= h:
        return False
    if not 0 < c < b < a < h:
        raise ArithmeticError((u, M, d))
    return a * (a-b)**2 * (h-a)**d > c * (b-c)**2 * (h-c)**d

def bracket(d):
    M = 1 << 56
    lo, hi = 0, (M-1)//(d+1)
    while hi-lo > 1:
        u = (lo+hi)//2
        if below(u,M,d):
            lo = u
        else:
            hi = u
    if not (0 < lo < hi and hi*(d+1) < M and below(lo,M,d) and not below(hi,M,d)):
        raise ArithmeticError(d)
    res = []
    for k in (lo,hi):
        a,b,c,h = params(k,M,d)
        if not 0 < c < b < a < h:
            raise ArithmeticError(d)
        res.append(tuple(F(z,h) for z in (a,b,c)))
    return res

def lattice(d, H, model):
    A,B,C = model[1]
    V = F(d*(d*d-1), 12)
    R = F(d-1,d+9)
    delta = F((d-1)**2,4*H*H)
    factor = 1 - 4*delta/R
    a,b,c = (factor*x for x in model[0])
    if not 0 < c <= C < b <= B < a <= A <= 1-R:
        raise ArithmeticError(d)
    def lower(z):
        return V*(3+z-delta)/(1-z)**2
    def upper(z):
        den = (1-z)**2-2*(1+z)*delta
        if den <= 0:
            raise ArithmeticError(d)
        return V*(3+z)/den
    low = (a*(a-B)*lower(a) + c*(b-C)*lower(c))/(A-c)
    high = (A*(A-b)*upper(A) + C*(B-c)*upper(C))/(a-C)
    offset = F(3,4) if d%2==0 else 0
    return math.ceil(low-offset) > math.floor(high-offset)

def cutoff(d):
    model = bracket(d)
    H = 20*d
    while not lattice(d,H,model):
        H *= 2
        if H > 10**12:
            raise ArithmeticError(d)
    return H, model

LCM = [1]
def lcm(n):
    while n >= len(LCM):
        LCM.append(math.lcm(LCM[-1],len(LCM)))
    return LCM[n]

def spans(x, end):
    while x <= end:
        y = min(end, x + x//4)
        yield x,y
        x = y + 1

def exact(d,m,model):
    tested = 0
    first = 1
    last = min(m-d-2,math.isqrt((m*m-1)//(d+1)))
    h2 = 2*m-d+1
    if h2 >= 40*d:
        lo = model[0][2]*(h2*h2-4*(d-1)*(d+9))/4
        hi = model[1][2]*(h2*h2)/4
        first = max(first,math.isqrt(math.ceil(lo)-1)+1)
        last = min(last,math.isqrt(math.floor(hi)))
    for c in range(first,last+1):
        tested += 1
        C = c*c
        Y,Z = 1,0
        for h in range(m-d+1,m+1):
            w = h*h - C
            Y,Z = w*Y,w*Z+Y
        Q = Y - C*Z
        if Q > 0:
            B,r = divmod(C*(3*Y-C*Z),Q)
            if r == 0 and C < B < (m-d)**2 and math.isqrt(B)**2 == B:
                raise ArithmeticError(("check further",d,m,c,B))
    return tested

def sieve(d,end,model):
    cases = set()
    for t in range(6,d,2):
        a = t//2
        start = max(d+a, math.isqrt(a*a*(d+9)//9)+1)
        finish = min(end, d-1+math.isqrt(a*a*(d+3)//3))
        for x,y in spans(start,finish):
            if math.comb(x+a,t) > lcm(t)*lcm(math.isqrt(d+t)):
                break
            if math.comb(y+a,t) <= lcm(t)*math.comb(y-d+a,t):
                cases.update(range(x,y+1))
    least = (d+1)//2
    start = max(d+3,d+least,math.isqrt(least*least*(d+9)//9)+1)
    for x,y in spans(start,end):
        most = min(y-d,math.isqrt((9*y*y-1)//(d+9)))
        if math.comb(x+least,d) <= lcm(d)*lcm(math.isqrt(d+2*most))*most**3:
            cases.update(range(x,y+1))
    return len(cases),sum(exact(d,m,model) for m in sorted(cases))

def check(first,last):
    rows=[]
    for d in range(first,last+1):
        H,model = cutoff(d)
        end = H + (d-1)//2
        count,tests = sieve(d,end,model)
        rows.append((d,H,count,tests))
    print("d", first,last, "blocks",len(rows))
    print("largest H",max(rows,key=lambda row:row[1])[:2])
    print("finite pairs",sum(row[2] for row in rows))
    print("integer c tests",sum(row[3] for row in rows))
    print("unresolved 0")

if __name__ == "__main__":
    check(*map(int,sys.argv[1:])) if len(sys.argv)>1 else check(2,500)
