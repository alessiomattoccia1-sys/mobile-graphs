#!/usr/bin/env python3
"""Finite checks of the general alphabet theorem and code-weight consequences.
Exact library solver enumerates per-word requirements; no common-design assumption.
Finite combinatorial test, not a proof or independent peer review.
"""
from collections import Counter
from functools import lru_cache
from itertools import product, combinations
from pathlib import Path
import json

def subsets(a):
    a=tuple(a)
    for r in range(len(a)+1):
        yield from combinations(a,r)

def uniform(C):
    return all(len(set(Counter(tuple(x[j] for j in J) for x in C).values()))==1 for J in subsets(range(len(C[0]))))

def fixed(C,k,b,B,eta):
    n=len(C[0]); best=n*len(C)
    for cuts in subsets(range(1,n)):
        if len(cuts)+1>k: continue
        endpoints=(0,)+cuts+(n,); opts=[]
        for i,j in zip(endpoints,endpoints[1:]):
            l=j-i
            o=[(l,0,0)]
            if eta and l==1:o.append((0,0,0))
            o.extend((0,l-len(J),l*len({tuple(x[t] for t in J) for x in C})) for J in subsets(range(i,j)))
            opts.append(o)
        for modes in product(*opts):
            if sum(v[0] for v in modes)<=b and sum(v[1] for v in modes)<=B:
                best=min(best,sum(v[2] for v in modes))
    return best

def exact(C,k,b,B,eta):
    n=len(C[0]); ids={}; costs=[]
    def bit(i,j,p):
        key=(i,j,p)
        if key not in ids:ids[key]=len(costs);costs.append(j-i)
        return 1<<ids[key]
    requirements=[]
    for x in C:
        @lru_cache(None)
        def go(i,h,d,w):
            if i==n:return {0}
            if h==0:return set()
            out=set()
            for j in range(i+1,n+1):
                l=j-i
                if d>=l:out.update(go(j,h-1,d-l,w))
                if eta and l==1:out.update(go(j,h-1,d,w))
                for W in subsets(range(i,j)):
                    if len(W)>w:continue
                    m=bit(i,j,tuple(None if t in W else x[t] for t in range(i,j)))
                    out.update(m|q for q in go(j,h-1,d,w-len(W)))
            return out
        keep=[]
        for m in sorted(go(0,k,b,B),key=lambda z:(z.bit_count(),z)):
            if not any(m&q==q for q in keep):keep.append(m)
        assert keep
        requirements.append(keep)
    @lru_cache(None)
    def cost(m):
        total=0
        while m:
            a=m&-m; total+=costs[a.bit_length()-1];m^=a
        return total
    best=n*len(C); visited=set()
    def search(m):
        nonlocal best
        if m in visited:return
        visited.add(m);base=cost(m)
        if base>=best:return
        chosen=None
        for req in requirements:
            if any(m&r==r for r in req):continue
            additions={r&~m for r in req}
            options=[a for a in additions if base+cost(a)<best]
            if not options:return
            if chosen is None or len(options)<len(chosen):chosen=options
        if chosen is None:best=base;return
        for a in sorted(chosen,key=lambda z:(cost(z),z)):search(m|a)
    search(0)
    return best

def ternary():
    words=list(product(range(3),repeat=2)); rows=[]; uniform_families=0; gaps=0
    for mask in range(1,1<<len(words)):
        C=tuple(w for i,w in enumerate(words) if mask>>i&1)
        U=uniform(C);uniform_families+=U
        for k,b,B,eta in product((1,2),range(3),range(3),(0,1)):
            if not U and (k,b,B,eta)!=(2,0,1,0):continue
            a=fixed(C,k,b,B,eta);e=exact(C,k,b,B,eta)
            assert e<=a
            if U: assert e==a,(C,k,b,B,eta,e,a)
            gaps+=e<a
            rows.append(dict(mask=mask,uniform=U,k=k,b=b,B=B,eta=eta,fixed=a,exact=e))
    return dict(families=511,uniform_families=uniform_families,uniform_checks=sum(r['uniform'] for r in rows),nonuniform_checks=sum(not r['uniform'] for r in rows),nonuniform_gaps=gaps,rows=rows)

def code_weights():
    spaces={frozenset({0})}
    for x in range(1,16):spaces.update(S|frozenset(y^x for y in S) for S in tuple(spaces))
    info=[]
    for S in spaces:
        union=0
        for y in S:union|=y
        info.append((S,len(S).bit_length()-1,union.bit_count()))
    checks=0; interval_checks=0
    for cols in product(range(8),repeat=4):
        def image(x):
            v=0
            for i,c in enumerate(cols):
                if x>>i&1:v^=c
            return v
        K={x for x in range(16) if image(x)==0}
        d={0:0}
        for S,r,w in info:
            if S<=K:d[r]=min(w,d.get(r,5))
        C={sum(((a&c).bit_count()%2)<<j for j,c in enumerate(cols)) for a in range(8)}
        for i in range(4):
            for j in range(i+1,5):
                I=((1<<j)-1)^((1<<i)-1)
                K_I={x for x in K if x&~I==0}
                dI={0:0}
                for S,r,w in info:
                    if S<=K_I:dI[r]=min(w,dI.get(r,5))
                for s in range(j-i+1):
                    opt=min(len({x&J for x in C}) for J in range(16) if J&~I==0 and J.bit_count()==s)
                    h=max(r for r,w in dI.items() if w<=s)
                    assert opt==2**(s-h),(cols,i,j,s,dI,opt)
                    interval_checks+=1
                    checks+=i==0 and j==4
    return dict(matrices=4096,subspaces_of_ambient_space=len(spaces),checks=checks,interval_checks_including_full=interval_checks)

def cyclic_example():
    C=tuple((a,b,(a+b)%4) for a,b in product(range(4),repeat=2)); assert uniform(C)
    # (1,0,1)+(0,1,1) under the field F4 gives (1,1,0), absent from C.
    assert (1,1,0) not in C
    rows=[]
    # With one segment and no dynamic budget, templates are equal-cost sets
    # of matching words. Solve set cover by exact DP over covered words.
    for B in range(4):
        masks=set()
        for J in subsets(range(3)):
            if 3-len(J)>B:continue
            groups={}
            for i,x in enumerate(C):
                z=tuple(x[j] for j in J);groups[z]=groups.get(z,0)|(1<<i)
            masks.update(groups.values())
        full=(1<<len(C))-1
        @lru_cache(None)
        def cover(done):
            if done==full:return 0
            bit=(full^done)&-(full^done)
            return 1+min(cover(done|m) for m in masks if m&bit)
        e=3*cover(0);a=fixed(C,1,0,B,0);assert a==e
        rows.append(dict(k=1,b=0,B=B,eta=0,exact=e))

    return dict(words=len(C),checks=len(rows),rows=rows)

if __name__=='__main__':
    out=dict(ternary=ternary(),code_weights=code_weights(),cyclic_quaternary=cyclic_example())
    Path(__file__).with_name('MG11_E01_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:{a:b for a,b in v.items() if a!='rows'} for k,v in out.items()},indent=2))
