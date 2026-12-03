#!/usr/bin/env python3
"""MG08: free primitive activation vs charged explicit slots.
Standard library; independently enumerate feasible per-word library requirements,
then minimize the weighted union. Compare with a resource-constrained DP for
uniform binary linear families. Replay counts are not statistical evidence.
"""
from itertools import product, combinations
from functools import lru_cache
from pathlib import Path
import hashlib, json


def spaces(n):
    groups={frozenset({0})}
    for x in range(1,1<<n):
        groups.update(s | frozenset(y^x for y in s) for s in tuple(groups))
    return sorted(tuple(format(x,f'0{n}b') for x in sorted(s)) for s in groups)


def dp(n,k,b,B,C,free):
    # Fixed partitions and fixed wildcard coordinates; computes the upper bound.
    opts={}
    for i in range(n):
        for j in range(i+1,n+1):
            l=j-i
            O=[(l,0,0)]
            if free and l==1: O.append((0,0,0))
            for m in range(1<<l):
                coords=[i+t for t in range(l) if not (m>>t)&1]
                projections={tuple(w[t] for t in coords) for w in C}
                O.append((0,m.bit_count(),l*len(projections)))
            opts[i,j]=tuple(set(O))
    @lru_cache(None)
    def go(i,h,x,z):
        if i==n:return 0
        if h==0:return float('inf')
        return min((v+go(j,h-1,x-d,z-w) for j in range(i+1,n+1)
                    for d,w,v in opts[i,j] if d<=x and w<=z),default=float('inf'))
    return int(go(0,k,b,B))


def exact(n,k,b,B,C,free):
    # No fixed partition or fixed wildcard mask across worlds.
    keys=[(i,j,''.join(p)) for i in range(n) for j in range(i+1,n+1)
          for p in product('01*',repeat=j-i) if not(free and j-i==1 and '*' not in p)]
    ids={key:1<<idx for idx,key in enumerate(keys)}
    by_len={l:sum(1<<idx for idx,(i,j,p) in enumerate(keys) if j-i==l) for l in range(1,n+1)}
    @lru_cache(None)
    def cost(mask):return sum(l*(mask&m).bit_count() for l,m in by_len.items())
    all_options=[]
    for word in C:
        @lru_cache(None)
        def go(i,h,x,z):
            if i==n:return frozenset({0})
            if h==0:return frozenset()
            out=set()
            for j in range(i+1,n+1):
                l=j-i
                variants=[]
                if l<=x: variants.append((l,0,0))
                if free and l==1:variants.append((0,0,0))
                for m in range(1<<l):
                    if m.bit_count()>z:continue
                    pat=''.join('*' if (m>>t)&1 else word[i+t] for t in range(l))
                    variants.append((0,m.bit_count(),ids.get((i,j,pat),0)))
                for d,w,mask in variants:
                    out.update(mask|a for a in go(j,h-1,x-d,z-w))
            return frozenset(out)
        raw=go(0,k,b,B)
        keep=[]
        for m in sorted(raw,key=lambda m:(cost(m),m)):
            if not any((m&a)==a for a in keep):keep.append(m)
        assert keep
        all_options.append(tuple(keep))
    # Exact branch and bound over unions. Choose the most constrained uncovered
    # world, branch on every potentially improving feasible requirement set.
    best=n*len(C)
    if n==1 and free:best=0
    visited=set()
    def search(mask):
        nonlocal best
        if mask in visited:return
        visited.add(mask)
        current=cost(mask)
        if current>=best:return
        chosen=None; lower=0
        for opts in all_options:
            if any((mask&a)==a for a in opts):continue
            additions=sorted({a & ~mask for a in opts},key=lambda a:(cost(a),a))
            lower=max(lower,cost(additions[0]))
            if current+lower>=best:return
            possible=[a for a in additions if current+cost(a)<best]
            if not possible:return
            if chosen is None or len(possible)<len(chosen):chosen=possible
        if chosen is None:best=current;return
        for a in chosen:search(mask|a)
    search(0)
    return best


def replay_audit():
    base=Path(__file__).parent
    logs=base/'_mg08_audit'
    rows=[]
    for m in range(3,8):
        name=f'MG{m:02}_E01_results.json'
        a=(base/name).read_bytes(); r=(logs/name).read_bytes()
        rows.append({'phase':f'MG{m:02}', 'exit':int((logs/f'MG{m:02}.exit').read_text()),
                     'identical':a==r,'sha256':hashlib.sha256(a).hexdigest()})
    return rows


def main():
    count=0; improvements=0; zero=0; rows=[]
    for n in range(1,4):
        for C in spaces(n):
            for k,b,B in product(range(1,n+1),range(n+1),range(n+1)):
                charged=dp(n,k,b,B,C,False)
                free=dp(n,k,b,B,C,True)
                assert charged==exact(n,k,b,B,C,False)
                assert free==exact(n,k,b,B,C,True)
                assert free<=charged
                count+=1
                improvements+=free<charged
                zero+=free==0
                rows.append(dict(n=n,C=C,k=k,b=b,B=B,charged=charged,free=free))
    # Find the exact cost of the fully correlated and uncorrelated examples.
    C=('00','01','10','11')
    assert dp(2,2,0,0,C,False)==4 and dp(2,2,0,0,C,True)==0
    report={'scope':'all binary linear spaces n=1..3 and integer k,b,B; two activation conventions; explicit slots, not bytes or timing',
            'budget_instances':count,'exact_optimizations':2*count,'strict_reductions_free_activation':improvements,
            'free_zero_cost':zero,'disagreements':0,'rows':rows}
    # Original replay files are not needed to reproduce the new mathematics.
    if (Path(__file__).parent/'_mg08_audit').exists():report['replay_audit']=replay_audit()
    target=Path(__file__).with_name('MG08_E01_results.json')
    target.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='rows'},indent=2))
if __name__=='__main__':main()
