"""Exhaust three-gap neighborhoods not covered by direct tail estimates."""
from collections import Counter
from itertools import product
from pathlib import Path
import runpy
import json
from oddverify import rad,check_form,polynomial,ev
here=Path(__file__).resolve().parent

def initial():
    swap=str.maketrans("01","10")
    for word in product("01?",repeat=4):
        s="".join(word)
        if '0' not in s or '1' not in s or '01' in s or '10' in s:continue
        if s==min(s,s[::-1],s.translate(swap),s[::-1].translate(swap)):
            yield s

def geo(z):
    d,*H,a=z
    return {x:int(x in (a-d,a)) for x in range(a-d,a+1) if a-x not in H}

def run(make=None):
    data={} if make else json.loads((here/'separators.json').read_bytes())
    used=set()
    counts=Counter()
    unresolved=[]
    def visit(v,left,right,holes,key,kind):
        assert max(map(rad,v))<=13 and holes>=0 and len(v)+3-holes==right-left+1
        assert set(v.values())=={0,1} and min(v)>=left and max(v)<=right
        # Three-point argument. In the two stated prefixes there are
        # enough roots to kill the h=1,2,3 terms of P.
        if key in ('6.1.2.4.3/00','8.2.4.6.4/0'):
            u=-3 if key.startswith('6.') else 4
            assert v[u]==1 and v[u-1]==v[u+1]==0 and max(rad(u-1),rad(u+1))<=4
            assert all(sum(v.get(i)==0 for i in range(-h,h+2))>=h for h in [1,2,3])
            counts['triples']+=1
            return
        if make:
            try:
                c=make(v,[13,26,None])
                f=check_form(v,c)
                if ev(f,None)<0 and max(polynomial(f,13))<0:
                    data[key]=c
            except (ArithmeticError,ValueError) as e:
                print('search failure',key,str(e)[:110],flush=True)
        if key in data:
            assert key not in used
            used.add(key)
            f=check_form(v,data[key])
            p=polynomial(f,13)
            assert all(y<0 for y in p),key
            counts[kind]+=1
            counts['coefficients']+=len(p)
            counts['radius']=max(counts['radius'],max(map(rad,v)))
            return
        j=right+1 if rad(right)<rad(left) else left-1
        if rad(j)>7:
            unresolved.append([key,v])
            return
        for value in ('0','1','?'):
            if value=='?' and not holes:continue
            if value!='?' and rad(j)==2 and v.get(j+(1 if j<0 else -1),int(value))!=int(value):continue
            visit(v if value=='?' else {**v,j:int(value)},min(j,left),max(j,right),
                  holes-int(value=='?'),key+value,kind)
    for s in initial():
        visit({j:int(c) for j,c in enumerate(s,-1) if c!='?'},-1,2,3-s.count('?'),'S'+s+'/','split')
    if make:print('split',counts,len(unresolved),flush=True)
    output={}
    for folder in ('inner','length'):
        obj=runpy.run_path(str(here.parent/folder/'tails.py'))['result']()
        output[folder]={'total':sum(a for a,b in obj['counts'].values()),'pending':len(obj['residual']),'bound':obj['large']}
        last=0
        for z in obj['residual']:
            d,*H,a=z
            if d!=last and make:print(folder,d,counts,len(unresolved),flush=True)
            last=d
            visit(geo(z),a-d,a,3-len(H),'.'.join(map(str,z))+'/',folder)
    if make:
        print('end',counts,len(unresolved))
        assert not unresolved,unresolved
        (here/'separators.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    else:
        assert not unresolved and used==set(data),unresolved
    assert counts['triples']==2
    return dict(tails=output,counts=counts,separators=len(data))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    print(json.dumps(run(),indent=2))
