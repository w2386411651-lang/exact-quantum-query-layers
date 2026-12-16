"""Standalone finite arithmetic audit. Python 3.10+, no -O."""
from functools import cache
from math import comb, factorial, prod
from fractions import Fraction as F
from pathlib import Path
import json


def det(matrix):
    M = [list(map(F, row)) for row in matrix]
    n = len(M)
    result = F(1)
    for i in range(n):
        if not M[i][i]:
            u = next((j for j in range(i+1,n) if M[j][i]), None)
            if u is None:
                return F(0)
            M[i], M[u] = M[u], M[i]
            result = -result
        result *= M[i][i]
        for j in range(i+1,n):
            scale = M[j][i]/M[i][i]
            for k in range(i,n):
                M[j][k] -= M[i][k]*scale
    return result


def R(k,x):
    return prod(x-a for a in range(1-k,k,2))


def W(t,j,x):
    return prod(i*i-x*x for i in range(j+1,t+1))


@cache
def terminal(t,v):
    # Recover the terminal coefficients from the normalization polynomial.
    E = [F(0)]*(t+1)
    for x in range(t,-1,-1):
        g = [W(t,j,x)*R(min(j,v),x)**2 for j in range(t+1)]
        assert not any(g[:x]) and g[x]>0
        E[x]=(1-sum(a*b for a,b in zip(g,E)))/g[x]
        assert E[x]>0
    return tuple(E)


def pair(E):
    out = []
    for c in E[:-1]:
        out.append(c-(out[-1] if out else 0))
    assert min(out)>0 and out[-1]==E[-1]
    return out


@cache
def polynomials(v,n,full,t):
    support=range(-n,n+1) if full else range(1-v,v,2)
    nodes=range(-t,t+1)
    values=[{x:F(1) for x in nodes}]
    norm=[]
    for k in range(n+1 if full else v):
        h=sum(values[-1][x]**2/F(factorial(n+x)*factorial(n-x)) for x in support)
        assert h>0
        norm.append(h)
        beta=h/norm[-2] if k else F(0)
        values.append({x:x*values[-1][x]-(beta*values[-2][x] if k else 0)
                       for x in nodes})
    if not full:
        norm.append(F(0))
        assert all(values[v][x]==R(v,x) for x in nodes)
    return values,norm


def query(t,v):
    E = list(terminal(t,v))
    nodes = range(-t,t+1)
    P=[{x:F(R(min(j,v),x)) for x in nodes} for j in range(t+1)]
    checks=edges=0
    for x in nodes:
        a=[E[j]*W(t,j,x)*P[j][x]**2 for j in range(t+1)]
        assert sum(a)==1
        assert sum(a[:v][::-2])==int(x in range(1-v,v,2))
    for h in range(t):
        m=min(v,t-h)
        X=pair(E[:m+1])
        tail=E[m+1:]
        new=[F(0)]*m
        polys=[None]*m
        for k in range(m):
            n=h+k
            j=n+1
            full=n<v-1
            left,hl=polynomials(v,n,full,t)
            right,hr=polynomials(v,j,full,t)
            assert P[k]==left[k] and P[k+1]==right[k+1]
            numerator=hl[k]+hr[k+1]
            a=numerator/hl[k-1] if k else F(0)
            b=numerator/hr[k]
            assert a>=0 and b>0 and a+b==j*j
            if polys[k] is not None: assert polys[k]==right[k]
            polys[k]=right[k]
            if k:
                assert polys[k-1]==left[k-1]
            new[k]+=X[k]*(b/j)**2
            if k:new[k-1]+=X[k]*(a/j)**2
            for x in nodes:
                u,w=P[k+1][x],P[k][x]
                y=(x*u+(j*j-x*x)*w)/j
                z=(u-x*w)/j
                assert y==(b/j)*right[k][x]
                assert z==(-(a/j)*left[k-1][x] if k else 0)
                assert u*u+(j*j-x*x)*w*w==y*y+(j*j-x*x)*z*z
                checks+=1
            edges+=1
        E=new+tail
        P=polys+P[m+1:]
        for x in nodes:
            assert sum(E[k]*W(t,k+h+1,x)*P[k][x]**2 for k in range(len(E)))==1
    assert E==[1] and all(p==1 for p in P[0].values())
    return edges,checks


def leading(limit):
    total=0
    for v in range(1,limit+1):
        cols=[]
        for t in range(1,limit+1):
            m=min(t,v)
            X=pair(terminal(t,v)[:m+1])+[0]*(v-m)
            cols.append(X)
        for d in range(1,v+1):
            for k in range(limit-d+1):
                assert det([x[:d] for x in cols[k:k+d]])>0
                total+=1
    return total


def hankel(limit):
    total=empty=0
    for t in range(1,limit+1):
        for d in range(1,t+1):
            for parity in (0,1):
                # Laurent series from products of linear factors in 1/z.
                C={x*x for x in range(parity,t+1,2)}
                D={x*x for x in range(t+1)}-C
                B=C&{x*x for x in range(1,d+1)}
                O={x*x for x in range(1,d+1)}-C
                eps=(-1)**(t-parity)
                delta=(-1)**(d-parity)
                q=(eps+delta)//2
                N=len(C)-len(O)
                assert N==(t-d+1+q)//2
                assert len(C)+len(B)-len(D)-len(O)==q
                if not N:
                    empty+=1
                    continue
                z=[1]+[0]*(2*N+1)
                for a in [*O,*D]:
                    for k in range(len(z)-1,0,-1):
                        z[k]-=a*z[k-1]
                for a in [*C,*B]:
                    for k in range(1,len(z)):
                        z[k]+=a*z[k-1]
                c=[F(1)]
                for i in range(1,len(z)):
                    c.append(c[-1]*F(eps+2*i-2,2*i))
                for l in range(1,N+1):
                    def matrix(arr):
                        return [[arr[i+j+1-q] for i in range(l)] for j in range(l)]
                    K=det(matrix(z))
                    lead=det(matrix(c))
                    product=lead
                    for a in range(-2*l,2*l+1):
                        if (1 if a%2==0 else -1)!=-eps*delta:continue
                        r=(abs(a)+q)//2
                        if r<l:product*=((t-d-a)*(t+d+a+1))**(l-r)
                    assert K==product and (eps**l)*K>0
                    total+=1
    return total,empty


def main():
    limit=16
    cases=edges=values=0
    for t in range(1,limit+1):
        for v in sorted({1,min(2,t),t}):
            a,b=query(t,v)
            cases+=1
            edges+=a
            values+=b
    minors=leading(limit)
    products,empty=hankel(limit)
    stats=dict(max_budget=limit,edge_cases=cases,pairings=edges,
               polynomial_checks=values,leading_minors=minors,
               nonempty_hankel_products=products,empty_hankel_cases=empty)
    print(stats)
    Path(__file__).with_name('audit_results.json').write_text(json.dumps(stats,indent=2)+'\n')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions are required')
    main()
