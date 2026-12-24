"""Use exact integer and rational data to check the two new lemmas."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import prod
import json


def inner_products(count):
    for N in range(2, 20, 2):
        # Every pair of binary strings occurs up to a common permutation.
        for a in range(N+1):
            for b in range(N+1):
                for common in range(max(0,a+b-N),min(a,b)+1):
                    z = [int(i<a) for i in range(N)]
                    y = [int(i<common or a<=i<a+b-common) for i in range(N)]
                    h = [N*t-a for t in z]
                    k = [N*t-b for t in y]
                    assert sum(h)==sum(k)==0
                    left = sum(x*xp for x,xp in zip(h,k))
                    right = sum((z[i]-z[j])*(y[i]-y[j])
                                for i in range(N) for j in range(N))
                    assert 2*left==N*right
                    count['gram_pairs'] += 1
        for x in range(-N//2,N//2+1):
            M=N//2
            for t in (0,1):
                h=N*t-M-x
                assert (1-2*t)*M==-x-h
                assert (1-2*t)*M*h==x*h-M*M+x*x
                count['address_phase_pairs'] += 1


def roots(xs,zero):
    return tuple(sorted([-x for x in xs]+list(xs)+([0] if zero else [])))


def examine(m,d,A,B,count):
    L=m-d
    D=lambda x: prod(x-a for a in A)
    E=lambda x: prod(x-b for b in B)
    W=lambda p,x: prod((m-i)**2-x*x for i in range(p))
    t=[(m-i)**2 for i in range(d+1)]
    s=d+(L not in A)
    vals=[F(1,D(m-i)**2) for i in range(s)]
    C=[]
    for k in range(s):
        C.append(vals[0])
        assert vals[0]>0
        vals=[(b-a)/(t[i]-t[i+k+1])
              for i,(a,b) in enumerate(zip(vals,vals[1:]))]
    K=lambda p,x: sum(C[i]*W(i,x) for i in range(p+1))
    for p in range(s):
        assert K(p,m-p)*D(m-p)**2==1
        count['interpolation_nodes']+=1
    u=[F(E(a),prod(a-y for y in A if y!=a)) for a in A]
    assert sum(u)==1
    kappa=[sum(z*prod(t[j]-a*a for j in range(p+1,d))
               for z,a in zip(u,A)) for p in range(d)]
    if d>1:
        assert kappa[-2]==t[d-1]-(sum(x*x for x in A)-sum(x*x for x in B))//2
    # Compare residue recursion to unnormalised polynomial values at
    # more points than the degree. Neither side divides by kappa.
    for x in range(len(A)+2):
        prior=E(x)
        for p in range(d-2,-1,-1):
            prior=(t[p+1]-x*x)*prior+x*D(x)*kappa[p+1]
            residues=sum(z*prod(t[j]-a*a for j in range(p+1,d))
                         *prod(x-y for y in A if y!=a)
                         for z,a in zip(u,A))
            assert prior==residues
            count['residue_evaluations']+=1
    if L not in A:
        assert 1-K(d-1,L)*D(L)**2==C[d]*D(L)**2*W(d,L)
    good = all(kappa) and all(C[p]*kappa[p-1]**2 >=
                           t[p]*C[p-1]*kappa[p]**2 for p in range(1,d))
    lhs=1-K(d-1,L)*D(L)**2
    rhs=C[d-1]*W(d,L)*E(L)**2
    edge = lhs>=rhs and (L in A or lhs==rhs)
    if good and edge:
        beta=lhs/(W(d,L)*E(L)**2)
        for x in range(m+1):
            ep,b=F(E(x)),beta
            for p in range(d-1,-1,-1):
                mass=K(p,x)*D(x)**2+b*W(p+1,x)*ep**2
                if x>=m-p-1:
                    assert mass==1
                    count['saturated_nodes']+=1
                if mass>1:
                    return good,edge,False
                if p:
                    c=-kappa[p-1]/kappa[p]
                    ep=((x*x-t[p])*ep-x*D(x))/c
                    b=C[p]*c*c/t[p]
        return good,edge,True
    return good,edge,False


def main():
    stats=Counter()
    inner_products(stats)
    for m in range(1,9):
        for d in range(1,m+1):
            L=m-d
            for v in range(1,L+2):
                for a in combinations(range(1,L+1),v//2):
                    for b in combinations([i for i in range(1,max(a,default=0))
                                           if i not in a],(v-1)//2):
                        A=roots(a,v%2)
                        B=roots(b,1-v%2)
                        good,edge,grid=examine(m,d,A,B,stats)
                        stats['root_sets']+=1
                        stats['pass_ladder']+=int(good)
                        stats['pass_edge']+=int(edge)
                        stats['pass_both']+=int(good and edge)
                        stats['pass_both_and_grid']+=int(grid)
                        if (v==1 or (d==1 and v==m and
                                      all((x+m)%2 for x in A))
                                or (m==3 and d==1 and A==(-2,2))):
                            assert good and edge and grid,(m,d,A,B)
                            stats['known_examples']+=1
    return dict(stats)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    print(json.dumps(main(),indent=2,sort_keys=True))
