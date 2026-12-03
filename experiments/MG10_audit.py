"""Independent finite checks of two MG10 proof claims; no prior MG solvers used."""
from itertools import product,combinations
from collections import Counter
from pathlib import Path
import json

def rank(cols):
    piv={}
    for x in cols:
        while x:
            i=x.bit_length()-1
            if i in piv:x^=piv[i]
            else:piv[i]=x;break
    return len(piv)

uniform_count=family_count=0
by_n=[]
for n in range(1,5):
    unif=aff=0
    for mask in range(1,1<<(1<<n)):
        C=[x for x in range(1<<n) if (mask>>x)&1]
        # uniform projections tested directly; no rank assumption
        uniform=all(len(set(Counter(x&J for x in C).values()))==1 for J in range(1<<n))
        shifted={x^C[0] for x in C}
        affine=all(x^y in shifted for x in shifted for y in shifted)
        assert uniform==affine,(n,C)
        unif+=uniform;aff+=affine;family_count+=1
    uniform_count+=unif
    by_n.append(dict(n=n,families=(1<<(1<<n))-1,uniform=unif,affine=aff))
# independently check rank-vs-kernel decision equivalence for all 3 x 4 binary matrices.
matrices=0;decisions=0
for cols in product(range(8),repeat=4):
    d=5
    for word in range(1,16):
        syn=0
        for i in range(4):
            if word>>i&1:syn^=cols[i]
        if syn==0:d=min(d,word.bit_count())
    for s in range(1,5):
        r=min(rank([cols[i] for i in J]) for J in combinations(range(4),s))
        assert (d<=s)==(r<s),(cols,s,d,r)
        decisions+=1
    matrices+=1
# Explicit nonuniform family from archived MG05: independent exhaustive set enumeration.
C=('001','010','100');n=3
opts=[(i,j,w[i:j]) for i in range(n) for j in range(i+1,n+1) for w in C]
opts=sorted(set(opts))
# each feasible path uses <=3 segments and <=1 newly constructed slot.
req=[]
for w in C:
    rows=[]
    for cuts in range(1<<(n-1)):
        ends=[0]+[i+1 for i in range(n-1) if cuts>>i&1]+[n]
        blocks=list(zip(ends,ends[1:]))
        for dy in range(1<<len(blocks)):
            if sum(j-i for a,(i,j) in enumerate(blocks) if dy>>a&1)>1:continue
            rows.append(sum(1<<opts.index((i,j,w[i:j])) for a,(i,j) in enumerate(blocks) if not dy>>a&1))
    req.append(rows)
exact=min(sum(j-i for z,(i,j,p) in enumerate(opts) if mask>>z&1) for mask in range(1<<len(opts)) if all(any(mask&r==r for r in rows) for rows in req))
assert exact==3
# fixed partition lower checked independently
fixed=[]
for cuts in range(1<<(n-1)):
    ends=[0]+[i+1 for i in range(n-1) if cuts>>i&1]+[n];blocks=list(zip(ends,ends[1:]))
    for dy in range(1<<len(blocks)):
        if sum(j-i for a,(i,j) in enumerate(blocks) if dy>>a&1)>1:continue
        fixed.append(sum((j-i)*len({w[i:j] for w in C}) for a,(i,j) in enumerate(blocks) if not dy>>a&1))
assert min(fixed)==4
report=dict(uniform_affine_checks=family_count,uniform_affine_by_n=by_n,uniform_affine_matches=uniform_count,rank_matrices=matrices,rank_decisions=decisions,nonuniform_counterexample=dict(C=C,k=3,b=1,exact=exact,fixed=min(fixed),candidate_libraries=1<<len(opts)))
Path(__file__).with_name('MG10_audit_results.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
