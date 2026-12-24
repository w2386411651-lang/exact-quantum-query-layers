"""Check the partition by counting full assignments instead of walking the tree."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from recheck import parse, unique
import median

def completions(fixed,width):
    @cache
    def fill(i,last,free):
        if free<0:return 0
        if i==10:return 1
        choices=[fixed[i]] if i in fixed else '01?'
        return sum(fill(i+1,y,free-int(y=='?')) for y in choices
                   if not (-width<i<=width and last+y in ('01','10')))
    return fill(-9,'?',4)

def roots():
    # Choose every subset of known positions and every labelling, then quotient.
    names=set()
    for occupied in range(1,32):
        for values in range(32):
            if values & ~occupied:continue
            s=''.join(str((values>>i)&1) if occupied>>i&1 else '?' for i in range(5))
            if '0' not in s or '1' not in s or '01' in s or '10' in s:continue
            inv=''.join(dict(zip('01?','10?'))[t] for t in s)
            names.add(min(s,inv,s[::-1],inv[::-1]))
    for s in sorted(names):
        yield 'S'+s,dict(enumerate(s,-2)),5
    res=json.loads((HERE.parent/'length'/'tails.json').read_bytes())['residual']
    for z in res:
        d,*hh,a=z
        b=d-a
        if b>9 or d>=15:continue
        w={x:'?' if a-x in hh else '0' for x in range(-b,a+1)}
        w[-b]=w[a]='1'
        if not completions(w,6):continue
        if w==dict(enumerate('1??0??1',-3)):continue
        yield '.'.join(map(str,z)),w,6

def main():
    data=json.loads((HERE/'proof.json').read_bytes(),object_pairs_hook=unique)
    labels={key.removesuffix('@16'):parse(key) for key in data}
    assert len(labels)==len(data)
    for key,v in json.loads((HERE/'split_leaves.json').read_bytes()):
        assert key not in labels
        labels[key]={int(t):y for t,y in v.items()}
        median.classify(labels[key])
    for root in ('7.1.2.5.6.3','8.1.2.6.7.4','10.1.2.8.9.5','12.1.2.10.11.6','14.1.2.12.13.7'):
        key=root+'/'+'1'*(16-int(root.split('.')[0]))
        assert key not in labels
        labels[key]=parse(key)
    pool=defaultdict(set)
    for key in labels:
        root,tag=key.split('/')
        pool[root].add(tag)
    count=Counter()
    for root,initial,k in roots():
        tags=pool.pop(root)
        pts=sorted(set(range(-9,10))-set(initial),key=lambda i:(abs(i),i))
        # Prefix-free and same total cardinality give an exact partition.
        total=completions(initial,k)
        sum_parts=0
        for tag in tags:
            assert all(tag[:l] not in tags for l in range(len(tag)))
            assert len(tag)<=len(pts) and set(tag)<=set('01?')
            word=initial|dict(zip(pts,tag))
            assert {i:int(y) for i,y in word.items() if y!='?'}==labels[root+'/'+tag]
            size=completions(word,k)
            assert size>0
            sum_parts+=size
        assert total==sum_parts,(root,total,sum_parts)
        count['roots']+=1
        count['terminal patterns']+=len(tags)
        count['local completions with fixed root']+=total
    assert not pool
    return count

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(json.dumps(main(),indent=2))
