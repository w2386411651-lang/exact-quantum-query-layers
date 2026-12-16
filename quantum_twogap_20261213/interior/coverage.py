"""Exhaust the two-hole central intervals and check the rational separators."""
from certify import F, comb, prod, check_form, polynomial, ev, pattern, N
from itertools import combinations
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
START=14

def total(d,p):
    # sum_{s=1}^infty p(s)/C(d+s-1,s) by harmonic cancellation.
    # All uses have deg p <= d-3.
    H=v=F()
    for j in range(1,d):
        H+=F(1,j)
        v+=(-1)**j*(d-1)*comb(d-2,j-1)*p(-j)*H
    return v


def extremes():
    p=lambda s:(1+s)**2*(1+F(s,2))**2*(1+F(2*s,15))
    large=total(15,p)-sum(F(p(s),comb(14+s,s)) for s in range(2,13,2))
    q=lambda s:(1+F(s,6))**3*((1+F(s,5))*(1+F(s,7)))**2
    late=total(12,q)
    assert large<1 and late==F(111631,231525)<F(1,2)
    return [str(large),str(late)]


@lru_cache(None)
def envelope(d,h,k,a,finite):
    # Remaining terms at one endpoint. For a finite upper limit m=30
    # retain its weight ratios, otherwise replace those ratios by one.
    def p(s):return (s+h)**2*(s+k)**2
    def bound(t,parity):
        if finite:
            return sum(F(t(s)*comb(60,30+a+s),comb(d-1+s,s)*comb(60,30+a))
                       for s in range(2-parity,31-a,2))
        return total(d,t)-sum(F(t(s),comb(d-1+s,s)) for s in range(1+parity,61,2))
    return (p(0)-bound(p,1),p(0)+bound(p,0),bound(lambda s:s*p(s),1))


def interval(d,h,k,a):
    b=d-a
    eta=lambda m:F(comb(2*m,m+b),comb(2*m,m+a))
    for finite,ratios in [(True,(eta(14),eta(30))),(False,(eta(31),F(1)))]:
        p,q,u=envelope(d,h,k,a,finite)
        l,r,v=envelope(d,d-k,d-h,b,finite)
        if all(p>t*r for t in ratios) or all(t*l>q for t in ratios):continue
        if any(all(c*p-u+t*((d-c)*l-v)>0 for t in ratios)
               for c in [F(j,2) for j in range(2*d+1)]):continue
        return False
    return True


def cases(d):
    for a in range(2,d-1):
        for h,k in combinations(range(1,d),2):
            if h+k>d or (h+k==d and a>d-a):continue
            if (a==2 and h!=1) or (d-a==2 and k!=d-1):continue
            yield d,h,k,a


def verify(make=None):
    data={} if make else json.loads((HERE/'certificates.json').read_text(encoding="utf8"))
    visited=set()
    counters=Counter()
    table=[]
    def prove(v,key,remaining):
        assert max(map(abs,v))<=START<N and set(v.values())=={0,1}
        assert 0 not in remaining
        assert not (set(v)&set(remaining))
        if make:
            assert key not in data
            c=make(v,[START,2*START,None])
            form=check_form(v,c)
            if ev(form,None)<0 and max(polynomial(form,START))<0:data[key]=c
        if key in data:
            assert key not in visited
            visited.add(key)
            form=check_form(v,data[key])
            pol=polynomial(form,START)
            assert all(x<0 for x in pol),key
            counters['negative_coefficients']+=len(pol)
            counters['split' if key.startswith('split') else 'central']+=1
            counters['largest_radius']=max(counters['largest_radius'],max(map(abs,v)))
            return
        if all(v.get(x)==1 for x in [-5,-4,-3,-2,2,3,4,5]) and v.get(0)==0 and key.startswith('4.1.3.2/'):
            counters['late_return']+=1
            return
        assert remaining,('unresolved',key,v)
        for bit in [0,1]:
            prove({**v,remaining[0]:bit},key+'/'+str(bit),remaining[1:])

    # Split center. For u>=7 the second hole is outside all assigned nodes.
    for u in range(2,8):
        vals={-1:0,1:1,-2:0}
        if u!=2:vals[2]=1
        positions=[x for t in range(3,7) for x in (-t,t) if x!=u]
        prove(vals,'split'+str(u),positions)

    for d in range(4,15):
        easy=other=hard=0
        for z in cases(d):
            _,h,k,a=z
            if z==(6,2,4,3):
                other+=1
                continue
            if d>=8 and interval(*z):
                easy+=1
                continue
            hard+=1
            v=pattern(*z)
            extra=[]
            i,j=min(v),max(v)
            for _ in range(6):
                if j<=-i:
                    j+=1
                    extra.append(j)
                else:
                    i-=1
                    extra.append(i)
            assert all(abs(x)<=START and not (a-d<=x<=a) for x in extra)
            prove(v,'.'.join(map(str,z)),extra)
        table.append(dict(distance=d,interval=easy,balanced=other,derivatives=hard))
    assert counters['late_return']==1 and set(data)==visited
    if make:
        (HERE/'certificates.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    return dict(bounds=extremes(),table=table,counts=dict(counters),certificates=len(visited))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(json.dumps(verify(),indent=2))
