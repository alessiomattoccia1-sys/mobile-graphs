#!/usr/bin/env python3
"""MG06: exhaustive finite verification of occupancy, compositional transfer,
and the memory/coverage bound for the binary layered explicit-path model.
Requires Python 3 and NumPy. No external data or random samples.
Run: python MG06_E01.py [output.json]
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
import json, sys
from pathlib import Path
import numpy as np


def partitions(n, k=None):
    for j in range(1, (n if k is None else min(n,k))+1):
        for cuts in combinations(range(1,n),j-1):
            v=(0,*cuts,n)
            yield tuple(zip(v,v[1:]))


def flat_min(m,s):
    if m == 0: return 0
    if s == 0: return None
    s=min(m,s)
    a,r=divmod(m,s)
    return (s-r)*a*2**a+r*(a+1)*2**(a+1)


def threshold(n,k,b):
    if b==n:return 0
    options=[flat_min(n,k)]
    if k>1: options.append(flat_min(n-b,k-1))
    return min(options)


def history_checks():
    # Each word is the unique surviving concrete path; interval identity is part of each record.
    configs=histories=next_checks=0
    for n,maxT in [(1,5),(2,5),(3,4),(4,3),(5,2)]:
        words=tuple(product((0,1),repeat=n))
        for part in partitions(n):
            lens=[j-i for i,j in part]
            blocks={w:tuple(w[i:j] for i,j in part) for w in words}
            for T in range(maxT+1):
                total_cost=hits=transfer=0
                H=len(words)**T
                for hist in product(words,repeat=T):
                    seen=[set() for _ in part]
                    past=set()
                    cost=0
                    for w in hist:
                        past.add(w)
                        for ix,block in enumerate(blocks[w]):
                            if block not in seen[ix]:
                                cost+=lens[ix]
                                seen[ix].add(block)
                    assert cost<=min(n*T,sum(l*2**l for l in lens))
                    total_cost+=cost
                    for w in words:
                        hit=all(x in seen[ix] for ix,x in enumerate(blocks[w]))
                        hits+=hit
                        transfer+=hit and w not in past
                expected=sum(l*2**l*(1-(1-Q(1,2**l))**T) for l in lens)
                hit_prob=prod(1-(1-Q(1,2**l))**T for l in lens)
                transfer_prob=hit_prob-(1-(1-Q(1,2**n))**T)
                assert Q(total_cost,H)==expected, (n,part,T,'cost')
                assert Q(hits,H*len(words))==hit_prob, (n,part,T,'hit')
                assert Q(transfer,H*len(words))==transfer_prob, (n,part,T,'transfer')
                configs+=1;histories+=H;next_checks+=H*len(words)
    return {'partition_horizon_cases':configs,'history_evaluations':histories,
            'history_next_word_evaluations':next_checks,'exact_rational_equalities':3*configs}


def required_masks(word,parts,b,indices):
    masks=set()
    for part in parts:
        l=[j-i for i,j in part]
        bit=[1<<indices[i,j,word[i:j]] for i,j in part]
        for fresh in range(1<<len(part)):
            if sum(x for h,x in enumerate(l) if fresh>>h&1)<=b:
                masks.add(sum(x for h,x in enumerate(bit) if not(fresh>>h&1)))
    # Remove masks whose required cache sets strictly contain another one.
    minimal=[]
    for mask in sorted(masks,key=lambda x:(x.bit_count(),x)):
        if not any((old&mask)==old for old in minimal): minimal.append(mask)
    return minimal


def coverage_checks():
    totals={'distinct_libraries':0,'library_budget_cases':0,'full_coverage_optima':0,'sharp_memory_points':0,'details':[]}
    for n in range(1,4):
        words=tuple(product((0,1),repeat=n))
        keys=[(i,j,w) for i in range(n) for j in range(i+1,n+1) for w in product((0,1),repeat=j-i)]
        indices={key:idx for idx,key in enumerate(keys)}
        N=1<<len(keys)
        libraries=np.arange(N,dtype=np.uint32)
        weight=np.zeros(N,dtype=np.uint16)
        for idx,(i,j,w) in enumerate(keys):
            weight+=(((libraries>>idx)&1)*(j-i)).astype(np.uint16)
        totals['distinct_libraries']+=N
        for k in range(1,n+1):
            parts=list(partitions(n,k))
            for b in range(n):
                A=threshold(n,k,b)
                counts=np.zeros(N,dtype=np.uint8)
                for w in words:
                    can=np.zeros(N,dtype=bool)
                    for mask in required_masks(w,parts,b,indices):
                        can|=(libraries&mask)==mask
                    counts+=can
                assert np.all(counts.astype(np.uint32)*A <= weight.astype(np.uint32)*len(words)),(n,k,b,'coverage')
                observed=int(weight[counts==len(words)].min())
                assert observed==A,(n,k,b,observed,A)
                totals['library_budget_cases']+=N
                totals['full_coverage_optima']+=1
                sharp=0
                if k==1 or (k==2 and A==flat_min(n-b,1)):
                    ell=n if k==1 else n-b
                    best=np.zeros(int(weight.max())+1,dtype=np.uint8)
                    np.maximum.at(best,weight,counts)
                    best=np.maximum.accumulate(best)
                    for u in range(2**ell+1):
                        assert int(best[u*ell])==u*2**(n-ell),(n,k,b,u,'sharpness')
                        sharp+=1
                totals['sharp_memory_points']+=sharp
                totals['details'].append({'n':n,'k':k,'b':b,'libraries':N,'threshold':A,'observed_full_coverage_min':observed,'sharp_memory_points':sharp})
    return totals


def main():
    h=history_checks(); c=coverage_checks()
    n,k,T=24,4,256;l=n//k
    full=1-(1-2.0**(-n))**T
    composed=(1-(1-2.0**(-l))**T)**k
    example={'n':n,'k':k,'T':T,'prob_all_blocks_seen':composed,'prob_full_path_seen':full,
             'prob_new_path_all_blocks_seen':composed-full,
             'prob_all_blocks_seen_given_new_path':(composed-full)/(1-full),
             'expected_cumulative_block_references':n*2**l*(1-(1-2.0**(-l))**T),
             'expected_cumulative_full_path_references':n*2**n*full}
    result={'status':'PASS','history_checks':h,'coverage_checks':c,'analytic_example_not_simulation':example,
            'scope':'Explicit nonempty contiguous segments, recurrent masks with unchanged primitive semantics, no side effects; memory counts primitive references; no wall-time claims.'}
    output=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('MG06_E01_results.json')
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({**result,'coverage_checks':{k:v for k,v in c.items() if k!='details'}},indent=2))

if __name__=='__main__': main()
