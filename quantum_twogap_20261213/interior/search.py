from certify import *
import sys
sys.path.append('.research-deps')
import numpy as np
from scipy.optimize import linprog

def find(vals,samples):
    eq,ineq=rows(vals,N,True)
    K=max(map(abs,vals))
    allrows=list(eq.values())+list(ineq.values())
    keys=sorted(set(k for row in allrows for k in row))
    mat=np.array([[float(row.get(k,0)) for row in allrows] for k in keys])
    n=len(allrows)
    m=len(eq)
    pad=Q-1+m+1
    A=[np.pad(row,(0,pad)) for row,k in zip(mat,keys) if k[0] in ('p','v')]
    for s in range(1,Q):
        for sign in [1,-1]:
            row=np.zeros(n+pad)
            row[:m]=[sign*i**s for i in vals]
            row[n+s-1]=-1
            A.append(row)
    for j in range(m):
        for sign in [1,-1]:
            row=np.zeros(n+pad)
            row[j]=sign
            row[n+Q-1+j]=-1
            A.append(row)
    for size in samples:
        const=[ev({k:F(1)},size) if k[0] in ('L','D') else 0 for k in keys]
        row=np.zeros(n+pad)
        row[:n]=np.array(const,dtype=float)@mat
        row[n:n+Q-1]=[2/(s*N**s) for s in range(1,Q)]
        row[n+Q-1:-1]=[abs(i)**Q*2*(N+1)/(Q*N**Q*(N+1-K)) for i in vals]
        row[-1]=-1
        A.append(row)
    opt=linprog([0]*(n+pad-1)+[1],A_ub=np.array(A),b_ub=np.zeros(len(A)),
                A_eq=[np.pad(mat[keys.index(('unit',1))],(0,pad))],b_eq=[0],
                bounds=[(-1,1)]*m+[(0,None)]*(n-m+pad-1)+[(None,None)],method='highs')
    if not opt.success:raise ValueError(opt)
    def frac(v):
        return F(round(float(v)*10**12),10**12)
    coeff=list(map(frac,opt.x[:m]))
    coeff[-1]=-sum(coeff[:-1])
    cert=dict(coeff=list(map(str,coeff)),add=[[i,str(frac(v))] for i,v in enumerate(opt.x[m:n]) if v>1e-12 and list(ineq)[i][0]!='prob'])
    return cert

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from coverage import verify
    print(json.dumps(verify(make=find),indent=2))
