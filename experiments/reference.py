"""Projective triples over small finite fields and exact reflected counts."""
from itertools import combinations, product
from math import isqrt
import random


def rank(M, p):
    if not M:
        return 0
    m = [list(r) for r in M]
    j = 0
    for i in range(len(m[0])):
        first = next((h for h in range(j,len(m)) if m[h][i] % p),None)
        if first is None:
            continue
        m[j],m[first] = m[first],m[j]
        v = pow(m[j][i],-1,p)
        m[j] = [x*v % p for x in m[j]]
        for h in range(j+1,len(m)):
            t = m[h][i]
            if t % p:
                m[h] = [(x-y*t) % p for x,y in zip(m[h],m[j])]
        j += 1
    return j


def projective(x,p):
    a = next(u for u in x if u % p)
    return tuple(u*pow(a,-1,p) % p for u in x)


def coupled():
    rng = random.Random(15002)
    recovered = 0
    transformations = {}
    for d,p in product((1,2,3),(2,3,5)):
        b = d+1
        for _ in range(4):
            mat = [[rng.randrange(p) for j in range(b)] for i in range(b)]
            while rank(mat,p) < b:
                mat = [[rng.randrange(p) for j in range(b)] for i in range(b)]
            forms = [mat[0]]
            for i in range(d):
                forms.extend((mat[i+1], [x+y for x,y in zip(mat[i+1],mat[0])]))
            forms = list(map(lambda x:projective(x,p),forms))
            assert len(set(forms)) == 2*d+1
            groups = [frozenset(row) for row in combinations(forms,3) if rank(row,p) < 3]
            assert len(groups) == d
            order = list(forms)
            rng.shuffle(order)
            if d >= 2:
                common = set.intersection(*(set(g) for g in groups))
                assert common == {forms[0]}
            transformations[d,p] = (order,forms,groups)
        order,forms,groups = transformations[d,p]
        for profile in product(range(4), repeat=2*d):
            weights = [1]+[1+x for x in profile]
            mult = dict(zip(forms,weights))
            target = sorted(tuple(sorted(profile[i:i+2])) for i in range(0,2*d,2))
            if d == 1:
                vals = [mult[x] for x in order]
                vals.remove(1)
                result = [tuple(sorted(a-1 for a in vals))]
            else:
                result = sorted(tuple(sorted(mult[x]-1 for x in g-common)) for g in groups)
            assert target == result
            recovered += 1
    return recovered

def arithmetic(n,y):
    # Every integer in the test range is handled by a least-factor sieve.
    sp=list(range(n+1))
    for a in range(2,isqrt(n)+1):
        if sp[a]==a:
            if a<=y:
                assert n%a==0
            for b in range(a*a,n+1,a):
                if sp[b]==b:
                    sp[b]=a
    rows={}
    raw=prime=hits=0
    for r in range(n//3+1,n//2+1):
        if sp[n-r]!=n-r:
            continue
        m=r
        sign=1
        while m>1:
            q=sp[m]
            m//=q
            sign*=-1
        key=q if q*q>n else 1
        rows.setdefault(key,[]).append(sign)
        assert sp[r]>y
        raw+=sign
        prime+=sp[r]==r
        hits+=1
    unpaired=pairs=forced=mixed=0
    for q,g in rows.items():
        k=len(g)
        unpaired+=abs(sum(g))
        pairs+=min(g.count(1),g.count(-1))
        if q>1 and k>=2:
            mixed+=abs(sum(g))<k
            if 2*q*y*y>n:
                assert sum(g)==k
                forced+=1
    assert 2*pairs+unpaired==hits and unpaired>=2*prime-abs(raw)
    return hits,raw,prime,pairs,unpaired,forced,mixed


if __name__=='__main__':
    assert __debug__
    total=coupled()
    assert total==13104
    print('Profiles and fields:',total)
    for n,y in [(30030,13),(510510,17),(510516,3)]:
        print(n,arithmetic(n,y))
