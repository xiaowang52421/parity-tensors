"""Integer and finite-field checks of the stacked matrix argument."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod
import json


def basis(rows, p):
    """RREF as a tuple of row vectors over F_p."""
    rows = [list(r) for r in rows if any(x % p for x in r)]
    if not rows:
        return ()
    r = 0
    for j in range(len(rows[0])):
        i = next((i for i in range(r, len(rows)) if rows[i][j] % p), None)
        if i is None:
            continue
        rows[r], rows[i] = rows[i], rows[r]
        scale = pow(rows[r][j], -1, p)
        rows[r] = [x*scale % p for x in rows[r]]
        for h, row in enumerate(rows):
            if h != r and row[j] % p:
                rows[h] = [(x-row[j]*y) % p for x, y in zip(row, rows[r])]
        r += 1
    return tuple(tuple(row) for row in rows[:r])


def spaces(n, p):
    """Each nonzero subspace of F_p^n once, in RREF coordinates."""
    for dim in range(1, n+1):
        for pivots in combinations(range(n), dim):
            slots = [(i,j) for i,k in enumerate(pivots) for j in range(k+1,n) if j not in pivots]
            for values in product(range(p), repeat=len(slots)):
                rows = [[0]*n for _ in range(dim)]
                for i,k in enumerate(pivots):
                    rows[i][k] = 1
                for (i,j),v in zip(slots,values):
                    rows[i][j] = v
                yield tuple(tuple(row) for row in rows)


def span_points(S, p):
    for c in product(range(p), repeat=len(S)):
        yield tuple(sum(x*y for x,y in zip(c, col)) % p for col in zip(*S))


def mv(M, v, p):
    return tuple(sum(a*b for a,b in zip(row,v)) % p for row in M)


def transpose(M):
    return tuple(zip(*M))


def kernel(X, n, p):
    B = basis(X,p)
    piv = [next(i for i,x in enumerate(row) if x) for row in B]
    K = []
    for j in range(n):
        if j in piv:
            continue
        v = [0]*n
        v[j] = 1
        for row,h in zip(B,piv):
            v[h] = -row[j] % p
        K.append(tuple(v))
    assert all(not any(mv(X,v,p)) for v in K)
    return K


def cover(S, all_mats, k, p):
    n = len(S[0][0])
    # Only the row span matters to the kernel. The reachable subspaces
    # under stacking are calculated recursively with one actual witness.
    spans = {basis(M,p): M for M in all_mats}
    if k >= n:
        chosen = []
        V = ()
        for M in S:
            W = basis(V+M,p)
            if len(W)>len(V):
                chosen.append(M)
                V = W
        assert len(chosen)<=k
        X = sum(chosen, ())
    else:
        current = {(): ()}
        for _ in range(k):
            current = {basis(Y+Z,p): a+b for Y,a in current.items() for Z,b in spans.items()}
        V = max(current,key=len)
        X = current[V]
    D = kernel(X,n,p)
    U = basis([mv(M,v,p) for v in D for M in S],p)
    assert k*len(U)<=len(V)
    assert all(len(basis(U+(mv(M,v,p),),p))==len(U) for v in D for M in S)
    return len(V),U,V


def census(a,b,p):
    assert p>max(a,b)
    J = 1+(max(a,b,2)-1).bit_length()
    spaces_count = layered = rank_deficient = 0
    for flat in spaces(a*b,p):
        assert flat==basis(flat,p)
        S = [tuple(m[i:i+b] for i in range(0,len(m),b)) for m in flat]
        mats = [tuple(m[i:i+b] for i in range(0,len(m),b)) for m in span_points(flat,p)]
        ST = [transpose(M) for M in S]
        trans = [transpose(M) for M in mats]
        data = {}
        for j in range(-J,J+1):
            if j<0:
                r,V,U = cover(ST,trans,2**(-j),p)
            else:
                r,U,V = cover(S,mats,2**j,p)
            data[j] = r,U,V
        assert not data[-J][2] and not data[J][1]
        rank_deficient += data[0][0]<min(a,b)
        # All inequalities are raised to the fourth power. The three
        # fractions theta=i/4 let the dyadic exponents be exact integers.
        for i in (1,2,3):
            M4 = max(Fraction(r**4,2**(abs(j)*(i if j>=0 else 4-i)))
                     for j,(r,U,V) in data.items())
            F = ()
            for j in range(-J+1,J+1):
                W = basis(F+data[j][2],p)
                u = len(data[j-1][1])
                v = len(W)-len(F)
                # (u^theta v^(1-theta))^16 <= M^16 2^(i(4-i))
                assert u**(4*i)*v**(4*(4-i)) <= M4**4*2**(i*(4-i))
                F = W
                layered += 1
        spaces_count += 1
    assert spaces_count == sum(prod(p**(a*b)-p**j for j in range(i))//
                               prod(p**i-p**j for j in range(i))
                               for i in range(1,a*b+1))
    return dict(shape=[a,b],field=p,nonzero_spaces=spaces_count,
                deficient=rank_deficient,layer_inequalities=layered)


def skew():
    S = [((0,1,0),(-1,0,0),(0,0,0)),
         ((0,0,1),(0,0,0),(-1,0,0)),
         ((0,0,0),(0,0,1),(0,-1,0))]
    W = [[sum(M[i][j]*M[a][b] for M in S) for j,b in product(range(3),repeat=2)]
         for i,a in product(range(3),repeat=2)]
    assert all(W[3*i+a][3*j+b] == int(i==a and j==b)-int(i==b and a==j)
               for i,j,a,b in product(range(3),repeat=4))
    assert len(basis(W,5))==9
    return dict(one=2,two=9,operator="X -> tr(X)I - transpose(X)")


def differences():
    count = 0
    for d in range(1,9):
        exps = [(i,j,d-i-j) for i in range(d+1) for j in range(d-i+1)]
        co = {a:(-1)**i*(2*i+1) for i,a in enumerate(exps)}
        for a in exps:
            total = 0
            for b in product(*(range(i+1) for i in a)):
                value = sum(c*prod(x**t for x,t in zip(b,e)) for e,c in co.items())
                total += (-1)**(d-sum(b))*prod(comb(i,j) for i,j in zip(a,b))*value
            assert total == co[a]*prod(factorial(i) for i in a)
            count += 1
    return count


if __name__=='__main__':
    assert __debug__
    assert __debug__
    data = dict(census=[census(a,b,5) for a,b in ((2,2),(1,3),(3,1))],
                skew=skew(),extracted_coefficients=differences())
    print(json.dumps(data,indent=2))
