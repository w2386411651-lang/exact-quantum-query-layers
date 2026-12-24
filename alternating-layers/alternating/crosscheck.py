"""Independent, deliberately looser check of the finite alternating cases.

Use only the bound for the first gap with pi < 16/5, and an upper bound
for y2 to test (7). Neither (8) nor (10) is used for the finite shapes.
Interpolate the entire signed grid by Newton differences, not at squares.
"""
from itertools import combinations
from fractions import Fraction as R
from collections import Counter
from pathlib import Path
import json


def shapes():
    for r in range(1,13):
        for j in range(1,7):  # j=J-1
            t = r+j
            for m in range(t+1,t*t+1):
                M = m-j
                if M < sum(range(2,r+2)):
                    continue
                g = min(8*M//(5*r),8*m*m//(5*t*M))
                y = 2*g-1
                if r>=3 and y**3<6*(M**2-y**2):
                    continue
                for gaps in combinations(range(2,g),r-1):
                    first = M-sum(gaps)
                    if not max(gaps,default=1)<first<=g:
                        continue
                    points = list(range(M,m+1))
                    for d in gaps:
                        points.insert(0,points[0]-d)
                    yield r,tuple([0]+points)


def interpolate(nodes,signs):
    # Recursively replace each consecutive pair by its divided difference.
    a = [R(x) for x in signs]
    lead = [a[0]]
    for s in range(1,len(nodes)):
        a = [(a[j+1]-a[j])/(nodes[j+s]-nodes[j])
             for j in range(len(a)-1)]
        lead.append(a[0])
    def pair(x):
        value,derivative = lead[-1],R()
        for k in range(len(nodes)-2,-1,-1):
            derivative = value+(x-nodes[k])*derivative
            value = lead[k]+(x-nodes[k])*value
        return value,derivative
    return pair


def verdict(r,points):
    nodes = [-x for x in reversed(points[1:])]+list(points)
    signs = [(-1)**abs(k-len(points)+1) for k in range(len(nodes))]
    f = interpolate(nodes,signs)
    if any(f(x)[0]!=s for x,s in zip(nodes,signs,strict=True)):
        raise ArithmeticError('interpolation')
    if any(f(x)[1] for x in nodes if abs(x)<points[r]):
        return 'derivative'
    if any(abs(f(x)[0])>1 for x in range(nodes[0],nodes[-1]+1)):
        return 'grid'
    if f(points[r])[1]*(-1)**r<0:
        return 'edge'
    return 'survivor'


def run():
    result = {(r,points):verdict(r,points) for r,points in shapes()}
    if [p for (r,p),v in result.items() if v=='survivor'] != [(0,2,3)]:
        raise ArithmeticError('unexpected survivors')
    original = json.loads(Path(__file__).with_name('checks.json').read_bytes())
    for row in original['archive']:
        k = row['r'],tuple(row['positive_with_zero'])
        if row['result'] != result[k]:
            raise ArithmeticError(('disagreement',k))
    return dict(verified=True,checked=len(result),
                outcomes=Counter(result.values()),matched=len(original['archive']))


if __name__=='__main__':
    print(json.dumps(run()))
