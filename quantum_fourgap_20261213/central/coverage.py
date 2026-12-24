"""Exact proof tree for four omitted weights. No optimizer is called."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import liteverify as verify
import median

def return_bounds(g):
    # Positive-offset sums by partial fractions for the nearest return test.
    assert g in (2, 3)
    r = 2*g+3
    def p(s):
        return prod((1+F(s,k))**2 for k in range(r-g, r+g+1))
    H = odd = total = F()
    for j in range(1, 2*r):
        H += F(1,j)
        residue = (-1)**j*(2*r-1)*comb(2*r-2,j-1)*p(-j)
        total += residue*H
        odd += residue*H*(1-F(j,r))
    odd -= p(2)*(1+F(2,r))/comb(2*r+1,2)
    assert 0 < total < 1 and 0 < odd < 1
    return [str(total), str(odd)]

def split_roots():
    flip = str.maketrans('01','10')
    for word in product('01?',repeat=5):
        s = ''.join(word)
        if '0' not in s or '1' not in s or '01' in s or '10' in s:
            continue
        if s == min(s, s[::-1], s.translate(flip), s[::-1].translate(flip)):
            yield 'S'+s+'/', {j:int(c) for j,c in enumerate(s,-2) if c!='?'}, -2, 2

def geometry_roots(table, summary):
    for row in table:
        d,*H,a = row
        b = d-a
        assert 3<=a<=b and 0<=len(H)<=4 and sorted(set(H))==H
        if (a<=6 and 1 not in H) or (b<=6 and d-1 not in H):
            summary['adjacency'] += 1
            continue
        if d>=15 or b>9:
            summary['far'] += 1
            continue
        if row == [6,1,2,4,5,3]:
            summary['GDJ'] += 1
            continue
        v = {x:int(x in (-b,a)) for x in range(-b,a+1) if a-x not in H}
        yield '.'.join(map(str,row))+'/', v, -b, a

def branches(table, data, stats):
    def visit(key,v,L,R,split):
        holes = 4 - (R-L+1-len(v))
        assert -9<=L<R<=9 and 0<=holes<=4
        assert set(v.values())=={0,1} and min(v)>=L and max(v)<=R
        k = 5 if split else 6
        assert all(v[x]==v[x+1] for x in range(-k,k) if x in v and x+1 in v)
        if key in data:
            yield key,v,13
            return
        x = R+1 if abs(R)<abs(L) else L-1
        if split and abs(x)>9:
            stats[median.classify(v)] += 1
            return
        if not split and abs(x)>8:
            assert holes==0 and L==-8 and R==8
            if key=='6.1.2.5.3/?101010101':
                for bit in (0,1):
                    yield key+str(bit),{**v,-9:bit},13
                return
            if key=='12.1.2.3.11.4/1111':
                assert median.tail['finite'](12,4,(1,2,3,11),(1,9,10,11),13,15)
                stats['finite_13_to_15'] += 1
                yield key+'@16',v,16
                return
            if key=='7.1.2.5.6.3/111111111':
                assert v=={i:int(i not in (0,-1)) for i in range(-8,9) if i not in (-3,-2,1,2)}
                stats['two consecutive zeros'] += 1
                return
            j=(int(key.split('.')[0])-6)//2
            assert 1<=j<=4
            assert v=={i:int(abs(i)>j) for i in range(-8,9) if abs(i) not in (j+1,j+2)}
            stats['symmetric block '+str(j)] += 1
            return
        for bit in ('0','1','?'):
            if bit=='?':
                if not holes:continue
                w=v
            else:
                t=int(bit)
                if abs(x)<=k and v.get(x+(1 if x<0 else -1),t)!=t:continue
                w={**v,x:t}
            yield from visit(key+bit,w,min(L,x),max(R,x),split)
    for split, roots in ((True,split_roots()),(False,geometry_roots(table,stats))):
        for key,v,L,R in roots:
            stats['split roots' if split else 'geometry roots'] += 1
            yield from visit(key,v,L,R,split)

def read():
    table = json.loads((HERE.parent/'length'/'tails.json').read_bytes())['residual']
    assert len(table)==len(set(map(tuple,table)))
    data = json.loads((HERE/'proof.json').read_bytes())
    return table,data

def main():
    if not __debug__:raise RuntimeError('enable assertions')
    table,data=read()
    stats=Counter()
    seen=set()
    for key,v,start in branches(table,data,stats):
        assert key not in seen
        seen.add(key)
        cert=data[key]
        assert 2<=cert['cut']<=9
        f=verify.check_form(v,cert)
        coeff=verify.polynomial(f,start)
        assert all(c<0 for c in coeff),key
        stats['split certificates' if key.startswith('S') else 'geometry certificates']+=1
        stats['negative coefficients']+=len(coeff)
    assert set(data)==seen
    assert stats['GDJ']==1 and all(stats['symmetric block '+str(j)]==1 for j in range(1,5))
    assert sum(stats[t] for t in ('adjacency','far','GDJ','geometry roots'))==len(table)
    return dict(stats=stats,return_bounds={g:return_bounds(g) for g in [2,3]})

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
