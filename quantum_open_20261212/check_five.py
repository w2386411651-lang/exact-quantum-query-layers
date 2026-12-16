"""Exact regression tests for the five-layer proof, Python >= 3.9, standard library."""
from itertools import combinations, product
from math import comb
from fractions import Fraction as F
from collections import Counter
import json

def classify(n, minority, majority):
    # Necessary conditions from the SOS decomposition only, for both output orientations.
    if len(minority)==1:
        a,=minority
        return set(majority)=={0,1,n-1,n} and a*2==n
    if 0 not in majority or n not in majority:
        return False
    b,=set(majority)-{0,n}
    a,c=minority
    if a*c!=(n-a)*(n-c):
        return False
    A=a*(n-a)
    # R=G in the interior case, so P must vanish at b.
    if a>1 and 2*A!=b*(n-b):
        return False
    if 1<b<n-1:
        return (a-b)**2==(c-b)**2 and n*n<=8*A
    # P(1)=P(n-1)=1 when a=1. Other boundary cases have been excluded.
    return False

def predicted(n):
    cases=[]
    if n%2==0:
        cases.append(((n//2,), (0,1,n-1,n)))
    if n in (4,6):
        cases.append(((1,n-1), (0,n//2,n)))
    return sorted(cases)

def enumerate_tables(lo,hi):
    total=0
    passed={}
    for n in range(lo,hi+1):
        keep=[]
        for S in combinations(range(n+1),5):
            for v in (1,2):
                for A in combinations(S,v):
                    B=tuple(b for b in S if b not in A)
                    total+=2
                    if classify(n,A,B):
                        keep.append((A,B))
        assert sorted(keep)==predicted(n), (n,keep)
        passed[n]=len(keep)*2
    assert total==30*comb(hi+2,6)-30*comb(lo+1,6)
    return dict(lengths=[lo,hi],labelled_tables=total,passing_tables=sum(passed.values()),counts=passed)

def certificate():
    # The replicated integer rows avoid square roots in this regression test.
    n=6
    V=list(product((1,-1),repeat=n))
    # z^T (40 M_j) w = [2*(5 z_j-3 S_z)*(5 w_j-3 S_w)
    #                 + 3*sum_{i<k, i,k != j}(zi-zk)(wi-wk)] /5.
    def rows(z,j):
        rest=[i for i in range(n) if i!=j]
        a=5*z[j]-3*sum(z[i] for i in rest)
        ds=[z[i]-z[k] for i,k in combinations(rest,2)]
        return [a]*2+ds*3
    def state(z,phase):
        return [c*(z[j] if phase else 1) for j in range(n) for c in rows(z,j)]
    def dot(v,w):
        return sum(a*b for a,b in zip(v,w))
    basis=[tuple(int(i==j) for j in range(n)) for i in range(n)]
    W=[state(z,False) for z in basis]
    assert all(dot(u,v)==200*(i==j) for i,u in enumerate(W) for j,v in enumerate(W))
    out={z:state(z,True) for z in V}
    assert all(dot(u,u)==1200 for u in out.values())
    pairs=Counter()
    for z,w in product(V,V):
        s,t=sum(z),sum(w)
        h=dot(z,w)
        gram=F(dot(out[z],out[w]),1200)
        assert gram==F(6*22-9*(s*s+t*t)+3*s*t*h+3*h*h,240)
        if abs(s)==4 and abs(t) in (0,6):
            assert not gram
            pairs[str((z.count(-1),w.count(-1)))]+=1
    return dict(isometry_shape=[len(W[0]),n],norms=len(V),all_ordered_pairs=len(V)**2,
                opposite_pairs_one_orientation=sum(pairs.values()),by_layer=dict(pairs))

if __name__=="__main__":
    print(json.dumps(dict(development=enumerate_tables(4,12),
                          holdout=enumerate_tables(13,24),six_bit=certificate()),indent=2))
