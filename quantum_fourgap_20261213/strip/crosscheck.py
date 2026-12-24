"""Cross-check interpolation on monomials and PSD on the original SOS weights."""
from fractions import Fraction as F
from itertools import permutations
from math import prod
import json


def determinant(M):
    n=len(M)
    def term(p):
        inversions=sum(p[i]>p[j] for j in range(n) for i in range(j))
        return (-1 if inversions%2 else 1)*prod(M[i][p[i]] for i in range(n))
    return sum(term(p) for p in permutations(range(n)))


def check(m,c,a,coeff):
    I=range(2*c-m,m+1)
    wt=lambda x:prod(x-y for y in I if y!=x)
    wa=wt(a)
    L={x:F(wa,wt(x)) for x in I}
    poles=(a,a-1)
    Q=lambda x:sum(z*(x-a)**j for j,z in enumerate(coeff))
    dQ=lambda x:sum((j*coeff[j]*(x-a)**(j-1) for j in range(1,len(coeff))),F(0))
    assert Q(a)==1 and Q(a-1)>0
    K={x:Q(x)/prod(x-j for j in poles) for x in I if x not in poles}
    base={x:L[x]*K[x] for x in K}
    residues={}
    regular={}
    for x in poles:
        y=2*a-1-x
        residues[x]=Q(x)/(x-y)
        regular[x]=dQ(x)/(x-y)-Q(x)
    D={x:sum(F(1,x-i) for i in I if i!=x) for x in poles}
    value={x:L[x]*(residues[x]*D[x]-regular[x]) for x in poles}
    slopes={x:-L[x]*residues[x] for x in poles}
    assert value[a]>sum(max(F(0),w) for w in base.values())
    assert all(v<0 for v in slopes.values())
    for j in range(2*m-3):
        actual=sum(base[x]*x**j for x in base)
        expected=sum(value[x]*x**j+slopes[x]*(j*x**(j-1) if j else 0) for x in poles)
        assert actual==expected,(m,c,a,coeff,j,actual,expected)
    count=0
    for y in poles:
        for ell in range(2,y):
            dw=-2*y*prod(i*i-y*y for i in range(ell+1,m+1) if i!=y)
            cost=(-1 if y==a else 1)*dw
            if cost<0:continue
            def coefficient(j):
                loss=F(0)
                for x in base:
                    if (base[x]>0)!=(y==a):
                        continue
                    W=prod(i*i-x*x for i in range(ell+1,m+1))
                    loss+=abs(base[x])*W*x**j
                return loss-abs(slopes[y])*cost*y**j
            moments=[coefficient(j) for j in range(2*ell-3)]
            for n in range(1,ell):
                assert determinant([[moments[i+j] for i in range(n)] for j in range(n)])>0
                count+=1
    return 2*m-3,count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    # Only the list of rational polynomials is read from the primary check.
    import ast
    from pathlib import Path
    parsed=ast.parse(Path(__file__).with_name('quintic.py').read_text(encoding='utf-8'))
    data=ast.literal_eval(next(t.value for t in parsed.body if isinstance(t,ast.Assign)
                               and t.targets[0].id=='DATA'))
    cases=[]
    for a,lo,hi,q in data:
        cases.extend((m,0,a,[F(t)/8**j for j,t in enumerate(q)]) for m in range(lo,hi+1))
    for a,start,t in [(3,5,F(0)),(4,6,F(1,8)),(5,12,F(1,16)),(6,22,F(1,32))]:
        limit=2*a*a-2
        cases.extend((m,1,a,[F(1),t]) for m in range(start,limit))
        cases.append((limit,0,a,[F(1)]))
    totals=[check(*case) for case in cases]
    print(json.dumps(dict(cases=len(cases),monomials=sum(x for x,y in totals),
                          principal_minors=sum(y for x,y in totals))))
