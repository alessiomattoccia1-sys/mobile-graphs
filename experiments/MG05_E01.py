#!/usr/bin/env python3
"""MG05-E01: exhaustive subset check for flat procedural libraries.
Requires Python 3 and NumPy. No timing or field-performance claims.
For each nonempty family of 3-bit paths (and full families at n=1,2),
all candidate libraries are represented by a bitset. A separate enumerator
of cut positions and online/stored labels constructs exact feasibility.
"""
import itertools as it
import json
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import numpy as np

@lru_cache(None)
def partitions(n,k):
    return [tuple(zip(cuts,cuts[1:]))
            for m in range(1,k+1)
            for inner in it.combinations(range(1,n),m-1)
            for cuts in [(0,)+inner+(n,)]]

@lru_cache(None)
def patterns(n,k,b):
    return [(parts,tuple(part for part, fresh in zip(parts, labels) if not fresh))
            for parts in partitions(n,k)
            for labels in it.product((False,True),repeat=len(parts))
            if sum(j-i for (i,j),fresh in zip(parts,labels) if fresh)<=b]

def balanced(m,s):
    if m==0:return 0
    if s==0:return float('inf')
    s=min(m,s)
    a,r=divmod(m,s)
    return (s-r)*a*2**a+r*(a+1)*2**(a+1)

def formula(n,k,b):
    if b==n:return 0
    return min(balanced(n,k),balanced(n-b,k-1)) if b>0 else balanced(n,k)

def check_family(words):
    n=len(words[0]); nword=len(words)
    freqs={(i,j):Counter(w[i:j] for w in words) for i in range(n) for j in range(i+1,n+1)}
    uniform=all(len(set(f.values()))==1 for f in freqs.values())
    universe=sorted((i,j,w) for (i,j),f in freqs.items() for w in f)
    index={p:i for i,p in enumerate(universe)}
    N=1<<len(universe)  # number of possible libraries
    bytecount=(N+7)//8
    full=(1<<N)-1
    # The i-th bit of the bitset means that library i is feasible.
    # present[j] contains exactly the libraries including candidate j.
    present=[]
    costs=np.array([0],dtype=np.int16)
    for z,(i,j,w) in enumerate(universe):
        if z<3:
            pat=(0xAA,0xCC,0xF0)[z]
            mask=int.from_bytes(bytes([pat])*bytecount,'little') & full
        else:
            size=1<<(z-3)
            mask=int.from_bytes((bytes(size)+b'\xff'*size)*(bytecount//(2*size)),'little')
        present.append(mask)
        costs=np.concatenate((costs,costs+(j-i)))
    @lru_cache(None)
    def contains(mask):
        if not mask:return full
        bit=mask&-mask
        return present[bit.bit_length()-1] & contains(mask^bit)
    out=[]
    fullfamily=nword==2**n
    for k in range(1,n+1):
        for b in range(n+1):
            pat=patterns(n,k,b)
            possible=full
            lower=Fraction(0)
            for w in words:
                required=set(sum(1<<index[i,j,w[i:j]] for i,j in stored) for _,stored in pat)
                valid=0
                for mask in required:valid |= contains(mask)
                possible &= valid
                lower += min(sum(Fraction(j-i,freqs[i,j][w[i:j]]) for i,j in stored) for _,stored in pat)
            # lower is sum across words; the 1/nword factor cancels with nword in 1/alpha.
            assert possible
            feasible=np.unpackbits(np.frombuffer(possible.to_bytes(bytecount,'little'),dtype=np.uint8),bitorder='little',count=N).astype(bool)
            exact=int(costs[feasible].min())
            upper=min(sum((j-i)*len(freqs[i,j]) for i,j in stored) for _,stored in pat)
            assert lower<=exact<=upper,(words,k,b,lower,exact,upper)
            if uniform: assert lower==exact==upper,(words,k,b,lower,exact,upper)
            if fullfamily: assert exact==formula(n,k,b),(n,k,b,exact,formula(n,k,b))
            out.append({'k':k,'b':b,'exact':exact,'lower':str(lower),'fixed_partition_upper':upper})
    return {'words':list(words),'n':n,'uniform':uniform,'candidate_procedures':len(universe),'candidate_libraries':N,'cases':out}

def main():
    families=[]
    for n in (1,2):
        families.append(tuple(format(i,f'0{n}b') for i in range(2**n)))
    ws=tuple(format(i,'03b') for i in range(8))
    families.extend(tuple(w for i,w in enumerate(ws) if mask>>i&1) for mask in range(1,1<<8))
    results=[check_family(words) for words in families]
    fulls=[r for r in results if len(r['words'])==2**r['n']]
    summary={'status':'PASS','families':len(results),
             'parameter_cases':sum(len(r['cases']) for r in results),
             'uniform_families':sum(r['uniform'] for r in results),
             'uniform_formula_cases':sum(len(r['cases']) for r in results if r['uniform']),
             'binary_formula_cases':sum(len(r['cases']) for r in fulls),
             'library_subsets_across_families':sum(r['candidate_libraries'] for r in results),
             'library_parameter_pairs':sum(r['candidate_libraries']*len(r['cases']) for r in results),
             'strict_fixed_partition_gaps':sum(c['exact']<c['fixed_partition_upper'] for r in results for c in r['cases']),
             'strict_lower_bound_gaps':sum(Fraction(c['lower'])<c['exact'] for r in results for c in r['cases'])}
    data={'summary':summary,'full_binary_families':fulls,'all_families':results,
          'scope':'All 255 nonempty families of binary length 3, plus full length 1 and 2 families. Each subset tested via exact bitset feasibility, not independent samples.'}
    out=Path(__file__).with_name('MG05_E01_results.json')
    out.write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
