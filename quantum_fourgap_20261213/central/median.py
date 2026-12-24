"""Terminal tests for the split central words. Standard-library exact checks."""
from functools import cache
from fractions import Fraction as F
from pathlib import Path
import runpy
from collections import Counter

here=Path(__file__).resolve().parent
tail=runpy.run_path(str(here.parent/'length'/'tails.py'))

@cache
def distance(a,H,first,stop=None):
    assert (a,H) in {(1,(1,2)), (2,(1,2)),(2,(1,2,3)),(2,(1,2,4))}
    k=len(H)
    cutoff=tail['CUTOFF'][k]
    assert tail['universal'](k)<1
    end = cutoff-a if stop is None else min(stop+1,cutoff-a)
    for b in range(first,end):
        d=a+b
        assert d>=2*k+4 and a<=b
        rev=tuple(d-h for h in reversed(H))
        q=tail['endpoint'](d,H)
        r=tail['endpoint'](d,rev)
        low=max(13,b)
        if tail['excludes'](d,a,q,r,low,None):continue
        assert tail['excludes'](d,a,q,r,121,None)
        assert tail['finite'](d,a,H,rev,low,120),(a,H,b)

def special(v):
    # R(0)=0, R(+/-2)=1 and R(+/-4..8)=0.
    if not (v.get(0)==1 and all(v.get(i)==0 for i in [-2,2])):return False
    if not all(v.get(i)==1 for i in range(-8,9) if 4<=abs(i)<=8):return False
    if any(t in v for t in (-3,-1,1,3)):return False
    slope=lambda m:1-sum(F(4,j*j-4) for j in range(4,m+1))
    assert slope(13)==F(41,2730) and slope(14)==-F(127,21840)
    return True

def classify(v):
    assert len(v)==15 and min(v)==-9 and max(v)==9
    if special(v):return 'two inner zeros'
    median=sorted(v)[7]
    assert abs(median)<=2
    if median>0:
        v={-x:z for x,z in v.items()}
        median=-median
    z=v[median]
    a=min(x for x in v if x>median and v[x]!=z)
    b=next((j for j in range(1-median,10) if -j in v and v[-j]!=z),None)
    assert b is None or b==9
    assert -9 in v and 9 in v
    H=tuple(i for i in range(1,a+9) if a-i not in v)
    if b is None:distance(a,H,10)
    else:distance(a,H,b,b)
    return 'median interval'
