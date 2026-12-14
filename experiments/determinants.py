"""Finite checks for the determinant paper. No empirical inference of semistability."""
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, isqrt, prod
from reference import rank
import json

def primes(n):
    return [a for a in range(2,n+1) if all(a % i for i in range(2,isqrt(a)+1))]


def sign(P):
    return (-1)**sum(x>y for x,y in combinations(P,2))


def phi2(C):
    # e=4 slots (0,1,2,3), first two leg partitions (01,23),
    # third partition (02,13): an invariant, not the unsigned count.
    total = 0
    for bits in product((0,1), repeat=6):
        a,b,c,d,e,f = bits
        term = zip((a,1-a,b,1-b),(c,1-c,d,1-d),(e,f,1-e,1-f))
        total += (-1)**sum(bits)*prod(C[4*i+2*j+k] for i,j,k in term)
    return total


def val(n,p):
    assert n
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return e


def inv_test():
    counts = Counter()
    for C in product((-1,0,1),repeat=8):
        inv = phi2(C)
        if not inv:
            continue
        counts["nonzero_degree4"] += 1
        mats = [ [[C[i] for i in range(8) if (i>>j)&1 == bit] for bit in (0,1)]
                for j in range(3)]
        for p in (2,3,5):
            # In 2 by 2 by 2 a single slice is precisely a rank-one flattening.
            sr = min(rank(A,p) for A in mats)
            assert val(inv,p) >= 4-2*sr
            counts[f"F{p}_rank_{sr}"] += 1
    # e=16, d=4. Row, row, column determinant partitions on a diagonal
    # tensor of format 4^3. Nonvanishing terms are the Latin squares.
    sqs = sigsum = 0
    for grid in product(list(permutations(range(4))),repeat=4):
        columns = list(zip(*grid))
        if all(len(set(col))==4 for col in columns):
            sqs += 1
            sigsum += prod(map(sign,columns))
    assert sigsum
    witnesses = []
    for a,b in [(6,35),(12,175),(36,385)]:
        ds = [a*a,a*b,a*b,b*b]
        invariant = sigsum*prod(ds)**4
        for p,n,h in ((2,1,1),(3,2,2),(5,1,1),(7,2,1)):
            diagonal = [a,b] if n==1 else ds
            s = sum(d % (p**h) != 0 for d in diagonal)
            bound = h*16*(2//n)*(len(diagonal)-s)//len(diagonal)
            assert val(invariant,p) >= bound
            witnesses.append([a,b,p,n,h,s,bound,val(invariant,p)])
    return dict(cube_counts=dict(counts),order4_latin=sqs,signed_sum=sigsum,
                columns=["a","b","prime","copies","precision","slice_upper","valuation_lower","valuation_actual"],
                common_copy_examples=witnesses)


def units(q):
    return [x for x in range(1,q) if gcd(x,q)==1]


def local_chars(q,p):
    # All characters constructed by extending generated subgroups one by one.
    U = units(q)
    chars = [{1:1}]
    for g in U:
        if g in chars[0]:
            continue
        h = 1
        while pow(g,h,q) not in chars[0]:
            h += 1
        more = []
        for chi in chars:
            roots = [x for x in range(1,p) if pow(x,h,p)==chi[pow(g,h,q)]]
            assert len(roots) == h
            for z in roots:
                more.append({v*pow(g,j,q)%q : w*pow(z,j,p)%p
                             for j in range(h) for v,w in chi.items()})
        chars = more
    assert len(chars)==len(U) and all(len(c)==len(U) for c in chars)
    return chars


def character_test():
    answers = []
    for q in [2,3,4,5,7,8,9,11,12,15,16,21,25,27]:
        U = units(q)
        phi = len(U)
        p = next(a for a in primes(500) if a > 2 and (a-1)%phi == 0)
        chars = local_chars(q,p)
        k = 0
        for N in range(q):
            allowed = [[int(gcd(N-u*v,q)==1) for v in U] for u in U]
            for a,rho in enumerate(chars):
                local_sum = sum(rho[u] for u in U if gcd(N-u,q)==1) % p
                if phi==q-1:
                    assert local_sum == (phi*int(a==0)-rho.get(N,0)) % p
                by_product = [sum(z*rho[v] for z,v in zip(line,U)) % p for line in allowed]
                arr = [[by_product[U.index(i*j%q)] for j in U] for i in U]
                left = [[sum(chi[u]*v for u,v in zip(U,col)) for col in zip(*arr)] for chi in chars]
                for i,row in enumerate(left):
                    for j,psi in enumerate(chars):
                        val0 = sum(psi[v]*x for v,x in zip(U,row)) % p
                        assert val0 == (local_sum*phi**2 if a==i==j else 0) % p
                        k += 1
        answers.append(dict(modulus=q,prime_field=p,characters=phi,cases=k))
    return answers


if __name__=='__main__':
    assert __debug__
    data=dict(invariants=inv_test(),unit_model=character_test())
    print(json.dumps(data,indent=2))
