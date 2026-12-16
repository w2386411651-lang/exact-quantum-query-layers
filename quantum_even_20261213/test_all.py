"""All labels, fixing the center's output only. No reflection assumption."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import comb, prod, lcm
import json


def run(T):
    grid = list(range(-T,T+1))
    # A fixed scale times the interpolation weights.
    weights = {k:(-1 if k%2 else 1)*comb(2*T,T+k) for k in grid}

    @cache
    def vector(h, z, p):
        Z = [a for a in range(-h,h+1) if (z>>(T+a))&1]
        Y = set(range(-h,h+1))-set(Z)
        assert 0<=p<len(Z)-len(Y)
        vals = [(k,F(weights[k]*k**p*prod(k-a for a in Y),prod(k-a for a in Z)))
                for k in grid if abs(k)>h]
        scale = lcm(*(c.denominator for k,c in vals))
        return [(1<<(T+k),int(c*scale)) for k,c in vals]

    def reject(bits):
        for h in range(T):
            mask = ((1<<(2*h+1))-1)<<(T-h)
            z = bits&mask
            if z.bit_count()>h:
                active = ~bits
            else:
                active = bits
                z = mask^z
            for p in range(2*z.bit_count()-2*h-1):
                if sum(c for b,c in vector(h,z,p) if b&active):
                    return 'cut_p'+str(p)
        return 'survived'

    # The central lists with center output fixed to zero.
    expected = set()
    for v in range(1,T+1):
        bits = sum(1<<(T+a) for a in range(1-v,v,2))
        if bits&(1<<T):
            bits = ((1<<(2*T+1))-1)^bits
        expected.add(bits)
    stats = Counter()
    actual = set()
    for raw in range(1,1<<(2*T)):
        bits = (raw&((1<<T)-1))|((raw>>T)<<(T+1))
        status = reject(bits)
        stats[status]+=1
        if status=='survived':
            actual.add(bits)
    assert actual==expected and len(actual)==T and sum(stats.values())==4**T-1
    return dict(T=T,patterns=sum(stats.values()),counts=stats)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    rows = [run(T) for T in range(1,10)]
    print(json.dumps(dict(development=rows[:6],validation=rows[6:],
                          patterns=sum(row['patterns'] for row in rows)),indent=2))
