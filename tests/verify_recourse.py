"""Fresh MG22 finite checks, separate from the archived MG campaign programs."""
from fractions import Fraction
from itertools import combinations, product
import json

def nonempty_subsets(values):
    for size in range(1, len(values) + 1):
        yield from combinations(values, size)

def matching_size(edges):
    def search(u, seen):
        for v in neighbours[u]:
            if v in seen:
                continue
            seen.add(v)
            if v not in mates or search(mates[v], seen):
                mates[v]=u
                return True
        return False
    neighbours={}
    for u,v in edges:
        neighbours.setdefault(u,[]).append(v)
    mates={}
    return sum(search(u,set()) for u in neighbours)

def extrema(alphabet, n, budget):
    words=list(product(range(alphabet),repeat=n))
    m=n-budget
    edges=sorted({(w[:m],w[-m:]) for w in words})
    maxima=[Fraction(0)]*(len(edges)+1)
    for selected in nonempty_subsets(edges):
        p,s=(len(set(side)) for side in zip(*selected))
        ratio=Fraction(min(p,s),matching_size(selected))
        maxima[len(selected)]=max(maxima[len(selected)],ratio)
    overlap=n==2*budget+1
    d=alphabet**budget if overlap else alphabet**m-1
    for cap in range(1,len(maxima)):
        observed=max(maxima[:cap+1])
        assert observed==max(1,Fraction(1+min(d,cap//2),2)), (alphabet,n,budget,cap,observed)
    return {"graph_cases":2**len(edges)-1,"scenario_caps":len(edges),"case":[alphabet,n,budget]}

def exact_library(family, budget):
    n=len(family[0])
    states={frozenset()}
    for word in family:
        choices=[frozenset(((0,word),))]
        for at in range(1,n):
            a,b=(0,word[:at]),(at,word[at:])
            choices.append(frozenset((a,b)))
            if at<=budget:
                choices.append(frozenset((b,)))
            if n-at<=budget:
                choices.append(frozenset((a,)))
        expanded={state|candidate for state in states for candidate in choices}
        minimal=[]
        for state in sorted(expanded,key=len):
            if not any(prev <= state for prev in minimal):
                minimal.append(state)
        states=set(minimal)
    return min(sum(len(chars) for _,chars in state) for state in states)

def check_endpoint():
    trials=0
    for n,budget in [(2,1),(3,1),(3,2)]:
        m=n-budget
        for family in nonempty_subsets(list(product(range(2),repeat=n))):
            endpoints={(w[:m],w[-m:]) for w in family}
            assert exact_library(family,budget)==m*matching_size(endpoints)
            trials+=1
    assert exact_library([(a,a,c,c) for a,c in product(range(2),repeat=2)],1)==8
    return trials

def concentration(family, masses):
    value=Fraction(1)
    for mask in nonempty_subsets(list(range(len(family[0])))):
        buckets={}
        for word,mass in zip(family,masses,strict=True):
            token=tuple(word[i] for i in mask)
            buckets[token]=buckets.get(token,0)+mass
        value=max(value,len(buckets)*max(buckets.values()))
    return value

def check_partitioned_lp():
    # The reviewed complete family exhibits primal and dual certificates.
    instances=0
    for r in range(1,5):
        for n in range(r,9):
            sets=list(combinations(range(n),r))
            counts=[sum(u in candidate for candidate in sets) for u in range(n)]
            cover=next(size for size in range(1,n+1)
                       if any(all(set(s)&set(c) for s in sets) for c in combinations(range(n),size)))
            y=Fraction(1,counts[0])
            assert all(y*c<=1 for c in counts) and y<=1
            assert y*len(sets)==Fraction(n,r)
            assert cover==n-r+1
            instances+=1
    return instances

def main():
    family=["000","001","010"]
    assert concentration(family,[Fraction(1,3)]*3)==Fraction(4,3)
    assert concentration(family,list(map(Fraction,["1/5","2/5","2/5"])))==Fraction(6,5)
    print(json.dumps({"scope":"New MG22 checks, not MG14-MG21 archive replay",
                      "endpoint_original_objective_cases":check_endpoint(),
                      "extremal": [extrema(*case) for case in [(2,2,1),(2,3,1),(3,2,1),(3,3,2)]],
                      "polyhedral_certificate_families":check_partitioned_lp(),
                      "below_threshold_binary_diamonds":8,
                      "concentration_example":{"uniform":"4/3","attained_minimum":"6/5"}}, indent=2))
if __name__=="__main__":
    main()
