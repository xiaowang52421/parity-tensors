"""Check triangular projections, label collisions and dyadic bounds."""
from itertools import product, combinations_with_replacement, permutations
from collections import Counter
from fractions import Fraction as Q
from math import prod, comb, gcd
import json


def coordinates(blocks):
    # Each edge carries one binary label, powers repeat edges.
    scores=[{} for _ in range(3)]
    terms=[]
    margin=10**(2*len(blocks)+4*sum(map(len,blocks))+3)
    dim=[Counter() for _ in range(3)]
    counter=0
    for i,edges in enumerate(blocks):
        degree=[sum(x in e for e in edges) for x in range(3)]
        hd=sum(degree)
        offs=[10**counter,10**counter,-2*10**counter]
        counter+=1
        delta=[]
        for edge in edges:
            v=10**counter
            counter+=1
            b=[0,0,0]
            for x in edge[:-1]:
                b[x]=v
            b[edge[-1]]=-(len(edge)-1)*v
            delta.append(b)
        for bits in product(range(2),repeat=len(edges)):
            t=[]
            for x in range(3):
                j=(i,tuple(q for q,e in zip(bits,edges) if x in e))
                val=margin*(3*degree[x]-hd)+offs[x]+sum(d[x]*p for d,p in zip(delta,bits))
                assert j not in scores[x] or scores[x][j]==val
                scores[x][j]=val
                dim[x][j]=3*degree[x]-hd
                t.append(j)
            assert sum(scores[x][u] for x,u in enumerate(t))==0
            terms.append(t)
    ranks=[]
    for x,values in enumerate(scores):
        order=sorted(values,key=values.get)
        assert len(set(values.values()))==len(order)
        assert [dim[x][u] for u in order]==sorted(dim[x].values())
        ranks.append({u:i for i,u in enumerate(order)})
    support=tuple(tuple(ranks[x][u] for x,u in enumerate(t)) for t in terms)
    return support,[len(s) for s in ranks]


def type_check(blocks,depth):
    support,dims=coordinates(blocks)
    # A dense upper triangular operation at all three points.
    def coeff(x,a,b):
        return (1+(x+1)*3+a+2*b)*(-1)**(a+x+b) if a<=b else 0
    T={}
    allowed=set(support)
    offdiag=0
    for out in product(*(range(d) for d in dims)):
        v=sum(prod(coeff(x,a,b) for x,(a,b) in enumerate(zip(out,s))) for s in support)
        T[out]=v
        if out not in allowed:
            offdiag+=int(v!=0)
    tests=exact=zero=0
    for input_seq in combinations_with_replacement(support,depth):
        first,second,third=zip(*input_seq)
        for y,z in product(set(permutations(second)),set(permutations(third))):
            word=list(zip(first,y,z))
            raw=prod(T[u] for u in word)
            predicted=prod(int(u in allowed)*prod(coeff(x,a,a) for x,a in enumerate(u)) for u in word)
            assert raw==predicted
            tests+=1
            zero+=int(raw==0)
            exact+=int(raw!=0)
    return dict(dimensions=dims,depth=depth,nonzero_unprojected_off_support=offdiag,
                output_words=tests,killed=zero,surviving=exact)


def dyadic():
    ntests=weighted=0
    for n in range(1,9):
        words=list(product(range(2),repeat=n))
        for s in words:
            j=sum(s)
            surviving=0
            for t in words:
                if sum(t)!=j:
                    continue
                v=prod((1 if not b else 2*a) for a,b in zip(s,t))
                assert v==(2**j if s==t else 0)
                surviving+=int(v!=0)
                ntests+=1
            assert surviving==1
        for a,b in product(range(1,5),repeat=2):
            assert sum(comb(n,j)*a**(n-j)*b**j for j in range(n+1))==(a+b)**n
            weighted+=1
    return dict(equal_weight_terms=ntests,diagonal_multiplicities=weighted)


def heights():
    # D=a^2+b^2. Verify unit pivots at the primes dividing the determinant
    # of two orthogonal primitive integer columns.
    cases=checks=0
    for u,v in product(range(1,15),repeat=2):
        if gcd(u,v)>1:
            continue
        D=u*u+v*v
        assert u*(-v)+v*u==0
        t=D
        for p in range(2,D+1):
            if t%p:
                continue
            assert gcd(p,u)==gcd(p,v)==1
            assert (-v*pow(u,-1,p))%p!=0
            while t%p==0:
                t//=p
            checks+=1
        assert t==1
        cases+=1
    # alpha=2/3 and rho=2^(-3/(3/2))=1/4.
    # Bound cube root from both sides without using floating point.
    def pow23(n):
        l,h=0,n+1
        S=1<<32
        h*=S
        while l+1<h:
            m=(h+l)//2
            if m**3<=n*n*S**3:
                l=m
            else:
                h=m
        return Q(l,S),Q(h,S)
    a=[pow23(n) for n in range(132)]
    pairs=0
    for n in range(1,66):
        for m in range(1,n+1):
            lo=a[n][0]+a[m][0]
            hi=a[n+m][1]+a[m][1]/4
            assert hi<lo
            assert lo-a[n+m][1]>Q(2,5)*a[m][1]
            pairs+=1
    return dict(coprime_label_pairs=cases,prime_pivots=checks,strict_dyadic_gaps=pairs)


if __name__=='__main__':
    assert __debug__
    assert __debug__
    x,y,z,t=[(0,1),(0,2),(1,2),(0,1,2)]
    tests=[type_check(*args) for args in [
        ([(),(x,)],4), ([(x,y),(t,),(z,)],3), ([(x,y,z),(t,)],3),
        ([(x,x),(y,y),(z,z)],3), ([(t,x),(),(z,)],3)]]
    assert all(s['nonzero_unprojected_off_support'] and s['killed'] for s in tests)
    output=dict(types=tests,dyadic=dyadic(),bounds=heights())
    print(json.dumps(output,indent=2))
