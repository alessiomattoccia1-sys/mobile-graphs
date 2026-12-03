#!/usr/bin/env python3
"""Finite checks for MG03. Requires Python 3 and NumPy (exhaustive workspace enumeration).
The experiments are synthetic exhaustive checks, not independent samples or speed benchmarks.
"""
import itertools
import json
from pathlib import Path
import numpy as np


def test_antichains():
    universe = tuple(range(8))  # dependency subsets on 3 identifiers
    families = [tuple(s for s in universe if mask & (1 << s)) for mask in range(256)]
    minima = [tuple(s for s in fam if not any(t != s and t & s == t for t in fam)) for fam in families]
    signatures = [tuple(any(s & d == 0 for s in fam) for d in universe) for fam in families]
    checks = 0
    for i, j in itertools.product(range(len(families)), repeat=2):
        assert (minima[i] == minima[j]) == (signatures[i] == signatures[j])
        checks += 1
    return {'families': len(families), 'ordered_pairs': checks,
            'distinct_survival_signatures': len(set(signatures))}


def test_set_cover():
    subsets = [frozenset(i for i in range(3) if mask & (1 << i)) for mask in range(8)]
    U = frozenset(range(3))
    selected = [tuple(i for i in range(4) if mask & (1 << i)) for mask in range(16)]
    instances = checks = 0
    for fam in itertools.product(subsets, repeat=4):
        if frozenset().union(*fam) != U:
            continue
        instances += 1
        valid_cover, valid_graph = [], []
        # Edge truth tables: success yields the constant 1, missing gives no successful value.
        edge_tables = [{q: 1 for q in s} for s in fam]
        baseline = [{1} for q in U]
        for indices in selected:
            cover = frozenset().union(*(fam[i] for i in indices)) == U
            graph = [{edge_tables[i][q] for i in indices if q in edge_tables[i]} for q in U] == baseline
            assert cover == graph
            if cover:
                valid_cover.append(len(indices))
            if graph:
                valid_graph.append(len(indices))
            checks += 1
        assert min(valid_cover) == min(valid_graph)
    return {'feasible_ordered_instances': instances, 'workspace_checks': checks}


def optimum(n,k):
    a,r = divmod(n,k)
    return (k-r)*a*(1<<a) + r*(a+1)*(1<<(a+1))


def macros(n):
    # (start, end, dependency mask, bit-pattern compatibility mask)
    out = []
    for i in range(n):
        for j in range(i+1,n+1):
            for b in range(1<<(j-i)):
                deps = sum(1 << (2*t+((b>>(t-i))&1)) for t in range(i,j))
                compat = sum(1<<p for p in range(1<<n) if (p>>i)&((1<<(j-i))-1)==b)
                out.append((i,j,deps,compat))
    return out


def exhaustive_libraries(n):
    M = macros(n)
    total = 1 << len(M)
    all_worlds = (1 << (1<<n))-1
    best = [10**9]*(n+1)
    count_feasible = [0]*(n+1)
    for start in range(0,total,1<<16):
        ids = np.arange(start,min(start+(1<<16),total),dtype=np.uint32)
        z = np.zeros(len(ids),dtype=np.uint8)
        intervals = {(i,j):z.copy() for i in range(n) for j in range(i+1,n+1)}
        costs = np.zeros(len(ids),dtype=np.uint16)
        for m,(i,j,dep,compat) in enumerate(M):
            active = (ids & (1<<m)) != 0
            intervals[i,j] |= np.where(active,compat,0).astype(np.uint8)
            costs += active.astype(np.uint16)*(j-i)
        reachable = [np.full(len(ids),all_worlds,dtype=np.uint8)]+[z.copy() for _ in range(n)]
        for k in range(1,n+1):
            nxt = [x.copy() for x in reachable]
            for j in range(1,n+1):
                for i in range(j):
                    nxt[j] |= reachable[i] & intervals[i,j]
            reachable = nxt
            feasible = reachable[n] == all_worlds
            count_feasible[k] += int(np.count_nonzero(feasible))
            if np.any(feasible):
                best[k] = min(best[k],int(np.min(costs[feasible])))
    for k in range(1,n+1):
        assert best[k] == optimum(n,k),(n,k,best[k],optimum(n,k))
    return {'n':n,'candidate_macros':len(M),'libraries':total,
            'optima':[{'k':k,'observed':best[k],'formula':optimum(n,k),
                       'feasible_libraries':count_feasible[k]} for k in range(1,n+1)]}


def balanced(n,k):
    a,r = divmod(n,k)
    sizes = [a]*(k-r)+[a+1]*r
    library = []
    i = 0
    for size in sizes:
        j = i+size
        for bits in range(1<<size):
            mask = sum(1 << (2*t+((bits>>(t-i))&1)) for t in range(i,j))
            library.append((i,j,mask))
        i = j
    return library


def test_all_revisions(max_n=7):
    checks = 0
    table = []
    for n in range(1,max_n+1):
        for k in range(1,n+1):
            L = balanced(n,k)
            cost = sum(j-i for i,j,dep in L)
            assert cost == optimum(n,k)
            positive = 0
            # Includes deletions of neither, one, or both primitive edges per layer.
            for deleted in range(1<<(2*n)):
                expected = all((deleted>>(2*i))&3 != 3 for i in range(n))
                distances = [0]+[n+1]*n
                for i,j,dep in L: # topologically ordered, all edges advance
                    if not dep & deleted:
                        distances[j] = min(distances[j],distances[i]+1)
                actual = distances[n] <= k
                assert actual == expected,(n,k,deleted)
                checks += 1
                positive += actual
            table.append({'n':n,'k':k,'cost':cost,'revisions':1<<(2*n),'successes':positive})
    return {'checks':checks,'cases':table}


def main():
    result = {'scope':'MG03 finite exhaustive checks; successful values only; synthetic domains',
              'numpy':np.__version__,
              'antichains':test_antichains(),
              'set_cover':test_set_cover(),
              'exhaustive_libraries':[exhaustive_libraries(n) for n in range(1,4)],
              'balanced_construction':test_all_revisions()}
    target = Path(__file__).with_name('MG03_E01_results.json')
    target.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({**result,'balanced_construction':{'checks':result['balanced_construction']['checks'],'cases':len(result['balanced_construction']['cases'])}},indent=2))

if __name__ == '__main__':
    main()
