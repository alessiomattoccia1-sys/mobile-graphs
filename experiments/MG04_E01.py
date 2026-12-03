#!/usr/bin/env python3
"""Finite exhaustive checks of MG04. Python 3 standard library only.
Library costs count flat primitive references. These checks are synthetic, not benchmarks.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import json


def cuts(n,k):
    for r in range(min(n,k)):
        for c in combinations(range(1,n),r):
            yield (0,*c,n)


def parts(path,c):
    return tuple(path[i:j] for i,j in zip(c,c[1:]))


def bounds(paths,k):
    """Uniform distribution on full paths; exact rational lower bound."""
    n=len(paths[0]); N=len(paths)
    assert N and all(len(p)==n and len(set(p))==n for p in paths)
    # Edges carry globally distinct identities including their layer, hence so do segments.
    cnt={}
    for i in range(n):
        for j in range(i+1,n+1):
            cnt[i,j]=Counter(p[i:j] for p in paths)
    balanced=all(len(set(c.values()))==1 for c in cnt.values())
    C=list(cuts(n,k))
    lo=sum(min(sum(Fraction((j-i)*N,cnt[i,j][p[i:j]])
                   for i,j in zip(c,c[1:])) for c in C) for p in paths)/N
    hi=min(sum((j-i)*len(cnt[i,j]) for i,j in zip(c,c[1:])) for c in C)
    assert lo<=hi
    if balanced: assert lo==hi
    return lo,hi,balanced


def exact_all_families(paths,k):
    """Exhaustive factorization assignment: absent or one admissible factorization per path.
    Taking their union is sufficient for an optimal explicit library (any unused macro can be deleted).
    """
    C=list(cuts(len(paths[0]),k))
    macros=sorted({m for p in paths for c in C for m in parts(p,c)})
    idx={m:i for i,m in enumerate(macros)}
    len_masks=Counter()
    for m,i in idx.items(): len_masks[len(m)] |= 1<<i
    opts=[tuple(sum(1<<idx[m] for m in parts(p,c)) for c in C) for p in paths]
    minima=[10**9]*(1<<len(paths)); leaves=0
    def visit(i,f,lib):
        nonlocal leaves
        if i==len(paths):
            cost=sum(l*(lib&mask).bit_count() for l,mask in len_masks.items())
            minima[f]=min(minima[f],cost); leaves+=1; return
        visit(i+1,f,lib)
        for m in opts[i]: visit(i+1,f|(1<<i),lib|m)
    visit(0,0,0)
    assert leaves==(1+len(C))**len(paths)
    return minima,leaves


def family_suite(paths,name):
    n=len(paths[0]); rows=[]
    for k in range(1,n+1):
        minima,leaves=exact_all_families(paths,k)
        counts=Counter(); example=None
        for f in range(1,1<<len(paths)):
            F=[p for i,p in enumerate(paths) if f>>i&1]
            lo,hi,balanced=bounds(F,k); opt=minima[f]
            assert lo<=opt<=hi,(F,k,lo,opt,hi)
            if balanced:
                assert lo==opt==hi
                counts['balanced_exact']+=1
            if lo==opt: counts['lower_bound_tight']+=1
            if opt<hi:
                counts['fixed_partition_strictly_suboptimal']+=1
                if example is None: example={'family_mask':f,'optimum':opt,'fixed_cost':hi,'lower_bound':str(lo)}
            counts['families']+=1
        lo,hi,balanced=bounds(paths,k)
        rows.append({'k':k,'factorization_assignments':leaves,**dict(counts),
                     'full_family':{'optimum':minima[-1],'fixed_cost':hi,'lower_bound':str(lo),'balanced':balanced},
                     'first_fixed_partition_counterexample':example})
    return {'name':name,'full_family_paths':len(paths),'rows':rows}


def linear_spaces(n):
    # Generate every subspace by adjoining every possible vector until closure.
    seen={frozenset({0})}; pending=list(seen)
    while pending:
        U=pending.pop()
        for v in range(1<<n):
            if v in U: continue
            W=U|frozenset(x^v for x in U)
            if W not in seen: seen.add(W); pending.append(W)
    return sorted(seen,key=lambda s:(len(s),sorted(s)))


def gf2rank(rows):
    basis={}
    for x in rows:
        while x:
            i=x.bit_length()-1
            if i in basis: x^=basis[i]
            else: basis[i]=x; break
    return len(basis)


def rank_suite(n):
    spaces=linear_spaces(n); count=0; by_dimension=Counter()
    for U in spaces:
        by_dimension[gf2rank(U)]+=1
        paths=[tuple(f'{i}:{x>>i&1}' for i in range(n)) for x in sorted(U)]
        for i in range(n):
            for j in range(i+1,n+1):
                values=[(x>>i)&((1<<(j-i))-1) for x in U]
                counts=Counter(values); rank=gf2rank(values)
                assert len(counts)==1<<rank and len(set(counts.values()))==1
        for k in range(1,n+1):
            expected=min(sum((j-i)*(1<<gf2rank((x>>i)&((1<<(j-i))-1) for x in U))
                             for i,j in zip(c,c[1:])) for c in cuts(n,k))
            lo,hi,balanced=bounds(paths,k)
            assert balanced and lo==hi==expected
            count+=1
    assert len(spaces)==67
    return {'n':n,'subspaces':len(spaces),'by_dimension':dict(by_dimension),'rank_formula_checks':count,
            'note':'Projection/rank and bound checks, not independent exhaustive library optimization.'}


def main():
    binary=[tuple(f'{i}:{b}' for i,b in enumerate(bits)) for bits in product(range(2),repeat=3)]
    branching=[(f's-a{x}',f'a{x}-b{y}',f'b{y}-t') for x,y in product(range(2),repeat=2)]
    # Two branches with distinct internal vertices; parallel choices (2,2,1) and (1,2,2).
    asymmetric=[tuple(f'{br}:{i}:{b}' for i,b in enumerate(bits))
                for br,widths in [('A',(2,2,1)),('B',(1,2,2))]
                for bits in product(*(range(w) for w in widths))]
    suites=[family_suite(binary,'binary chain n=3'),family_suite(branching,'complete layered DAG 1-2-2-1'),
            family_suite(asymmetric,'asymmetric internally disjoint branches')]
    assert suites[2]['rows'][1]['full_family']['optimum']==12
    assert suites[2]['rows'][1]['full_family']['fixed_cost']==15
    rank=rank_suite(4)
    result={'scope':'Finite synthetic MG04 checks; no general empirical performance or novelty claim',
            'exact_optimization_suites':suites,'linear_code_suite':rank,
            'totals':{key:sum(row.get(key,0) for suite in suites for row in suite['rows'])
                      for key in ['families','factorization_assignments','balanced_exact','lower_bound_tight','fixed_partition_strictly_suboptimal']}}
    out=Path(__file__).with_name('MG04_E01_results.json')
    out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()
