"""Finite checks of determinant coordinates and related congruences."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, prod
import json


def core(q):
    return [j for j in range(2,q+1) if q%j == 0 and all(j%i for i in range(2,j))]


def matrix(P, N):
    u,v = P
    c = (-N * pow(v,-1,u)) % u
    assert (N+c*v) % u == 0
    return u,c,v,(N+c*v)//u


def det(P,R):
    return P[0]*R[1]-P[1]*R[0]


def unit(z):
    return gcd(*z) == 1


def apply(g,z):
    u,c,v,d = g
    return u*z[0]+c*z[1], v*z[0]+d*z[1]


def normalized_chart():
    cnt = Counter()
    example = None
    for N in (2,3,6,10,12,18,30,49,64,105):
        for u,v in product(range(1,25),repeat=2):
            P = u,v
            if not unit(P):
                continue
            u,c,v,d = g = matrix(P,N)
            assert u*d-v*c == N
            if u*v >= N:
                x,a,y,b = matrix((v,u),N)
                k = (d+v-1)//v
                assert 1 <= k <= 2 and (a,b) == (k*v-d,k*u-c)
                assert Q(a,v) == (-Q(c,u)-Q(N,u*v)) % 1
                cnt["swapped"] += 1
            cnt["channels"] += 1
            cnt["nonunit_u"] += int(gcd(N,u)>1)
            for z in product(range(-3,4),repeat=2):
                if not unit(z):
                    continue
                R = apply(g,z)
                assert det(P,R)==N*z[1]
                if min(R) <= 0:
                    continue
                tau = z[0]+Q(c,u)*z[1]
                assert R[0]==u*tau and R[1]==v*tau+Q(N,u)*z[1]
                cnt["vertical_identity"] += 1
                if not unit(R):
                    cnt["primitive_only_in_lattice"] += 1
                    if example is None and u>1 and v>1:
                        example = dict(N=N,P=P,matrix=g,z=z,R=R)
                else:
                    G = matrix(R,N)
                    assert all(det(P,apply(G,w)) % N == 0 for w in ((1,0),(0,1)))
                    cnt["same_tag"] += 1
    cnt["nonprimitive_example"]=example
    return dict(cnt)


def congruence_roots():
    total = imprimitive = 0
    for N,S in ((6,5),(10,3),(7,6),(11,6),(12,5),(15,2),(8,3)):
        for u in range(1,26):
            freq = Counter()
            for v in range(u*S):
                if gcd(u,v) != 1:
                    continue
                for c in range((-N*pow(v,-1,u))%u,u*S,u):
                    d = (N+v*c)//u
                    freq[(c%S,v%S,d%S)] += 1
            expected = u
            for p in core(u):
                if S%p:
                    expected = expected//p*(p-1)
            for c0,v0,d0 in product(range(S),repeat=3):
                if (u*d0-v0*c0-N)%S == 0:
                    assert freq[c0,v0,d0] == expected
                    imprimitive += int(gcd(u,N)>1)
                    total += 1
                else:
                    assert freq[c0,v0,d0] == 0
    return dict(cases=total,nonunit_u=imprimitive)


def residues():
    count = nontrivial = 0
    for N in (6,8,10,12,15,18,30):
        for q in range(1,19):
            q1 = 1
            d = q
            while gcd(d,N)>1:
                b=gcd(d,N)
                q1 *= b
                d //= b
            q2 = d
            for u in range(1,80):
                if gcd(u,q*N)>1:
                    continue
                for j in range(-9,10):
                    v = u-N*j
                    if gcd(v,q*N)>1:
                        continue
                    choices = [w for w in range(q1) if (v-u*(1+N*w)) % (N*q1) == 0]
                    assert len(choices)==1
                    w, = choices
                    assert (j+u*w)%q1 == 0
                    assert (j-(u-v)*pow(N,-1,q2))%q2 == 0
                    # equality of phases modulo 1 for numerator g=1 suffices
                    z = Q(-u*w*pow(q2,-1,q1),q1) + Q((u-v)*pow(N*q1,-1,q2),q2)
                    assert (Q(j,q)-z).denominator == 1
                    count += 1
                    nontrivial += int(q1>1 and q2>1)
    return dict(cases=count,mixed_moduli=nontrivial)


def endpoints():
    raw=paired=omitted=0
    for N in (32,60,98,125):
        for a,b in [(3,5),(5,7),(7,11),(11,13)]:
            if gcd(a*b,N)>1:
                continue
            for m,k,r,s in product(range(1,16),repeat=4):
                u,v=b*m*k,a*r*s
                exact=(N-m*k)%a==0 and (N-r*s)%b==0 and (N-m*k)//a==(N-r*s)//b
                assert exact == (u-v == N*(b-a))
                raw+=1
                paired+=int(exact)
                omitted+=int((u-v)%N==0 and not exact)
    return dict(all_tuples=raw,exact_pairs=paired,congruence_without_equality=omitted)


def band_partition():
    bands=((2,3),(5,7),(11,13),(17,19))
    count=squareful=0
    for r in range(1,35000):
        cnt=[sum(r%p==0 for p in P) for P in bands]
        sq=any(r%(p*p)==0 for P in bands for p in P)
        for k in (1,2,3):
            z=Q(0)
            for T in combinations(range(4),k):
                if any(cnt[i] for i in range(max(T)) if i not in T):
                    continue
                if any(cnt[i]==0 for i in T):
                    continue
                for choice in product(*(bands[i] for i in T)):
                    a=prod(choice)
                    if r%a==0:
                        z+=Q(1,prod(1+sum((r//a)%p==0 for p in bands[i]) for i in T))
            assert 0<=z<=int(sum(t>0 for t in cnt)>=k)
            if not sq:
                assert z==int(sum(t>0 for t in cnt)>=k)
            squareful+=sq
            count+=1
    return dict(cases=count,squareful=squareful)


def line(z,p):
    a,b = z
    return (a*pow(b,-1,p))%p if b%p else p


def trace_model():
    # An exact small register model. It tests the path expectation identity,
    # not the asymptotic good-point or norm estimates.
    primes=(2,3,5,7)
    positions=[(1,0),(1,2),(1,3),(2,1),(3,2),(4,3)]
    states=[(z,G) for z in positions for G in combinations(primes,2)]
    edges={}
    n=len(states)
    for i,(z,G) in enumerate(states):
        edges[i]={}
        for j,(t,F) in enumerate(states):
            common=set(G)&set(F)
            if len(common)!=1 or det(z,t)%prod(common):
                continue
            # A signed assignment ensures off-diagonal cancellation matters.
            edges[i][j]=(-1)**(i+j+abs(det(z,t))//prod(common))*(1+(i*j)%3)
    def roots(allowed):
        result=0
        for i in range(6):
            if i not in allowed:
                continue
            for k in allowed:
                v=sum(c*edges[k].get(j,0) for j,c in edges[i].items() if j in allowed)
                result+=v*v
        return result
    actual=0
    for lines in product(*(range(p+1) for p in primes)):
        labels=dict(zip(primes,lines))
        allowed={i for i,(z,G) in enumerate(states) if all(line(z,p)==labels[p] for p in G)}
        actual+=roots(allowed)
    observed=Q(actual,prod(p+1 for p in primes))
    expectation=Q()
    coherent=incoherent=0
    for i in range(6):
        for k in range(n):
            shared=edges[i].keys() & edges[k].keys()
            for j,l in product(shared,repeat=2):
                used=[(p,line(states[h][0],p)) for h in (i,j,k,l) for p in states[h][1]]
                if len(set(used))==len(dict(used)):
                    expectation += Q(edges[i][j]*edges[k][j]*edges[k][l]*edges[i][l],
                                     prod(p+1 for p in dict(used)))
                    coherent+=1
                else:
                    incoherent+=1
    assert observed==expectation and coherent and incoherent
    return dict(trace=str(observed),coherent=coherent,incoherent=incoherent,assignments=prod(p+1 for p in primes))


if __name__=='__main__':
    assert __debug__
    data = {f.__name__:f() for f in [normalized_chart,congruence_roots,residues,endpoints,band_partition,trace_model]}
    print(json.dumps(data,indent=2))
