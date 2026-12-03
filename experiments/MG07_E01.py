#!/usr/bin/env python3
"""MG07-E01: exact finite checks of the explicit-slot template trade-off.
Standard library only.  Binary layered graph; one surviving edge per level.
For each admissible word, enumerate all feasible factorizations, including
fresh segments and templates. Optimize the union of required stored templates
by exact branch and bound, independently of the fixed-partition formula.
"""
from itertools import product, combinations
from functools import lru_cache
from pathlib import Path
import json


def intervals(n, k):
    for m in range(1, min(n,k)+1):
        for cuts in combinations(range(1,n),m-1):
            v=(0,)+cuts+(n,)
            yield tuple(zip(v,v[1:]))


def formula(n,k,b,B,worlds):
    """Fixed partition, choice of dynamic blocks and wildcard coordinates.
    Count distinct fixed-coordinate projections directly. On uniform
    projections the theorem asserts equality, otherwise only an upper bound.
    """
    best=n*len(worlds)
    for parts in intervals(n,k):
        choices=[]
        for i,j in parts:
            ell=j-i
            opts=[(ell,0,0)] # freshly materialized
            for flags in product((False,True),repeat=ell):
                fixed=[i+d for d,flag in enumerate(flags) if not flag]
                variants=len({tuple(x[t] for t in fixed) for x in worlds})
                opts.append((0,sum(flags),ell*variants))
            choices.append(opts)
        for c in product(*choices):
            if sum(v[0] for v in c)<=b and sum(v[1] for v in c)<=B:
                best=min(best,sum(v[2] for v in c))
    return best


def exact(n,k,b,B,worlds):
    # Separate solver: explicit library selection, different partitions and
    # wildcard positions allowed for every world. No uniformity assumption.
    templates=[]
    for i in range(n):
        for j in range(i+1,n+1):
            for pat in product('01*',repeat=j-i):
                templates.append((i,j,''.join(pat)))
    ids={p:i for i,p in enumerate(templates)}
    costs=[j-i for i,j,_ in templates]
    all_options=[]
    enumerated=0
    for word in worlds:
        opts=set()
        for parts in intervals(n,k):
            candidates=[]
            for i,j in parts:
                ell=j-i
                variants=[(ell,0,0)]
                for flags in product((False,True),repeat=ell):
                    pat=''.join('*' if f else word[i+t] for t,f in enumerate(flags))
                    variants.append((0,sum(flags),1<<ids[i,j,pat]))
                candidates.append(variants)
            for seq in product(*candidates):
                enumerated+=1
                if sum(x[0] for x in seq)<=b and sum(x[1] for x in seq)<=B:
                    opts.add(sum(x[2] for x in seq)) # disjoint intervals
        # Any superset of an already sufficient set is unnecessary.
        minimal=[]
        for mask in sorted(opts,key=lambda x:(x.bit_count(),x)):
            if not any(mask & m == m for m in minimal):
                minimal.append(mask)
        assert minimal
        all_options.append(tuple(minimal))

    @lru_cache(None)
    def cost(mask):
        total=0
        while mask:
            bit=mask & -mask
            total+=costs[bit.bit_length()-1]
            mask^=bit
        return total
    # Always feasible initial library: full concrete words.
    best_mask=sum(1<<ids[0,n,w] for w in worlds)
    best=cost(best_mask)
    seen=set()
    states=0
    def search(mask):
        nonlocal best,best_mask,states
        if mask in seen:return
        seen.add(mask);states+=1
        current=cost(mask)
        if current>=best:return
        chosen=None
        lb=0
        for opts in all_options:
            if any(mask & p == p for p in opts):continue
            additions=sorted({p & ~mask for p in opts},key=lambda p:(cost(p),p))
            lb=max(lb,cost(additions[0]))
            feasible=[p for p in additions if current+cost(p)<best]
            if not feasible:return
            if chosen is None or len(feasible)<len(chosen):chosen=feasible
        if chosen is None:
            best=current;best_mask=mask;return
        if current+lb>=best:return
        for p in chosen:search(mask|p)
    search(0)
    assert cost(best_mask)==best
    assert all(any(best_mask & p == p for p in opts) for opts in all_options)
    return best,states,enumerated


def binary(n):return tuple(''.join(x) for x in product('01',repeat=n))
def linear_spaces(n):
    spaces={frozenset({0})}
    for x in range(1,1<<n):
        spaces |= {s | frozenset(y^x for y in s) for s in tuple(spaces)}
    return sorted(tuple(format(x,f'0{n}b') for x in sorted(s)) for s in spaces)


def main():
    report={'scope':'n=1..3; k=1..n; b,B=0..n; all binary linear subspaces; exact branch and bound',
            'independent_cases':0,'linear_subspace_cases':0,'spaces':0,'states':0,
            'candidate_factorizations':0,'disagreements':0,'cases':[]}
    for n in range(1,4):
        for worlds in linear_spaces(n):
            report['spaces']+=1
            for k,b,B in product(range(1,n+1),range(n+1),range(n+1)):
                expected=formula(n,k,b,B,worlds)
                observed,states,enum=exact(n,k,b,B,worlds)
                report['states']+=states;report['candidate_factorizations']+=enum
                report['linear_subspace_cases']+=1
                if worlds==binary(n):report['independent_cases']+=1
                report['cases'].append(dict(n=n,k=k,b=b,B=B,worlds=worlds,expected=expected,observed=observed))
                assert expected==observed,(n,k,b,B,worlds,expected,observed)
    # Verify an asymmetric family separately, without assuming equality.
    # All nonempty families of binary words on three levels, b=B=0, k=2.
    words=binary(3);count=0;gap=0;example=None
    for mask in range(1,1<<len(words)):
        worlds=tuple(w for j,w in enumerate(words) if mask>>j&1)
        expected=formula(3,2,0,0,worlds)
        observed,_,_=exact(3,2,0,0,worlds)
        assert observed<=expected
        count+=1
        if observed<expected:
            gap+=1
            if example is None:example={'worlds':worlds,'fixed_partition':expected,'optimum':observed}
    report['asymmetric_check']={'families':count,'strict_gaps':gap,'example':example}
    output=Path(__file__).with_name('MG07_E01_results.json')
    output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='cases'},indent=2))

if __name__=='__main__':main()
