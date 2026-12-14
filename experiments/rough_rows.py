"""Finite checks for the fifth-root row identity in Goldbach PR #11014.

Each entry of examples contains N, the cutoff, the row prime and the hits.
"""
from math import isqrt,gcd
from collections import defaultdict,Counter
from itertools import combinations
from random import Random
from functools import lru_cache
import json
mx=150000
sp=list(range(mx+1))
for p in range(2,isqrt(mx)+1):
    if sp[p]==p:
        for k in range(p*p,mx+1,p):
            if sp[k]==k:sp[k]=p
@lru_cache(None)
def fac(m):
    return () if m<=1 else (sp[m],)+fac(m//sp[m])
@lru_cache(None)
def squarefree(m):
    return len(fac(m))==len(set(fac(m)))
def rowset(n):
    return [m for m in range(max(2,n//3+1),(2*n-1)//3+1) if sp[m]**5>n and sp[n-m]==n-m]
def audit(n,Q,Y):
    assert Q*Q>=n
    D=sum(not squarefree(m) for m in Y)
    groups=defaultdict(list)
    B=set()
    for m in Y:
        f=fac(m)
        for q in set(f):
            if q>Q:
                groups[q].append(m)
        if len(f)==3 and squarefree(m):
            u,v,w=f
            a=u*v
            if u<v<w<=n and Q<w and w**5<n**3 and u**5>n and u**4<=n and a*a<=n and gcd(a,n)==1:
                B.add(f)
    lhs=rhs=0
    for q,row in groups.items():
        s=sum((-1)**len(fac(m)) for m in row)
        lhs+=len(row)-abs(s)
        a=Counter(len(fac(m)) for m in row)
        if q**5<n**3:
            rhs+=2*min(a[2],a[3])
        if len(row)>abs(s):
            for m in row:
                if len(fac(m))==3:
                    key='squarefree' if squarefree(m) else 'square'
                    if key not in ex:ex[key]=[n,Q,q,row]
        if q**5>=n**3:
            assert abs(s)==len(row)
    assert lhs==rhs<=2*(D+len(B))
    totals['tests']+=1
    totals['positive']+=int(lhs>0)
    totals['positive_equality']+=int(lhs>0 and lhs==2*(D+len(B)))
    totals['empty']+=int(not Y)
    totals['empty_q_range']+=int(Q>=n)
    return lhs
if __name__=='__main__':
    assert __debug__
    totals=Counter()
    ex={}
    rng=Random(150039)
    for n in range(4,302,2):
        y=rowset(n)
        cuts=[isqrt(n-1)+1,n,n+1]+[q for q in range(isqrt(n-1)+1,n) if sp[q]==q]
        if len(y)<=9:
            for t in range(len(y)+1):
                for e in combinations(y,t):
                    for q in cuts:audit(n,q,e)
        else:
            for q in cuts:audit(n,q,y)
    for n in [*range(302,6001,2),*range(6002,mx,358)]:
        y=rowset(n)
        z=isqrt(n-1)+1
        audit(n,z,y)
        for i in range(3):
            q=z if not i else rng.randrange(z,2*z+1)
            audit(n,q,[m for m in y if rng.getrandbits(1)])
    assert ex.keys()=={'squarefree','square'}
    assert (totals['tests'], totals['positive'], totals['positive_equality']) == (560139,1340,4)
    print(json.dumps(dict(totals=totals,examples=ex),indent=2))
