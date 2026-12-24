"""Exact Gram and derivative comparisons on integer windows."""
from math import comb, factorial
from fractions import Fraction as F
from functools import lru_cache


@lru_cache(None)
def B(m, c, x):
    return comb(2*m-2*c,m-x) if abs(x-c) <= m-c else 0


def ratio(m,c,x):
    return F(B(m,c,x),B(m,0,x))


def coeff(a,x,t):
    return F(1+t*(x-a),(x-a)*(x-a+1))


def slack(m,c,a,t=F(0)):
    D=sum(F(1,m-c+i) for i in range(1-a+c,a-c+1))
    S=sum(B(m,c,x)*max(0,coeff(a,x,t)*(-1 if (x-a)%2 else 1))
          for x in range(2*c-m,m+1) if x!=a and x!=a-1)
    return 1+D-t-S/B(m,c,a)


def eval_inverse(G):
    H=[row+[F(i==0)] for i,row in enumerate(G)]
    for i in range(len(H)):
        if H[i][i]<=0:
            return None
        piv=H[i][i]
        H[i]=[x/piv for x in H[i]]
        for j in range(len(H)):
            if j!=i:
                H[j]=[x-H[j][i]*y for x,y in zip(H[j],H[i])]
    return H[0][-1]


def cost(m,c,a,y,l,t=F(0)):
    order=l-2
    xs=[x for x in range(-l,l+1) if (x-y)%2==0 and x not in (a,a-1)]
    wx=[ratio(m,c,x)*comb(2*l,l+x)*max(0,coeff(a,x,t)) for x in xs]
    mat=[[sum(w*(x-y)**(i+j) for x,w in zip(xs,wx)) for j in range(order+1)]
         for i in range(order+1)]
    rho=eval_inverse(mat)
    return rho*ratio(m,c,y)*F(factorial(2*l)*factorial(y-l-1),factorial(y+l)) if rho is not None else None


def allcost(m,c,a,t=F(0)):
    return {(y,l):cost(m,c,a,y,l,t) for y in (a,a-1) for l in range(a-1,1,-2) if l<y}


def verify():
    table=[]
    for a,lo,t in [(3,5,F(0)),(4,6,F(1,8)),(5,12,F(1,16)),(6,22,F(1,32))]:
        limit=2*a*a-2
        checks=[(slack(m,1,a,t),allcost(m,1,a,t)) for m in range(lo,limit)]
        for gap,group in checks:
            assert gap>0 and all(z is not None and 0<z<=1 for z in group.values())
        # c=t=0 gives an m-independent Gram estimate.
        large=allcost(limit,0,a)
        assert all(z is not None and 0<z<=1 for z in large.values())
        table.append({'radius':a, 'interval':[lo,limit-1], 'finite_cases':len(checks),
                      'min_slack':str(min(gap for gap,_ in checks)),
                      'max_cost':str(max(max(group.values()) for _,group in checks)),
                      'large_costs':{str(key):str(z) for key,z in large.items()}})
    f=lambda x:F((x*x-1)*(x*x-4),(x*x-9)*(x*x-16)*(x*x-25))
    values=[(abs(f(0))*B(m,0,0)+2*sum(f(i)*B(m,0,i) for i in range(7,m+1,2))) /
            (f(6)*B(m,0,6)) for m in range(8,22)]
    assert max(values)<1
    return {'window_bounds':table,'first_return_range':[8,21],
            'first_return_max':str(max(values))}


if __name__=='__main__':
    import json
    if not __debug__:raise RuntimeError('enable assertions')
    print(json.dumps(verify(),indent=2))
