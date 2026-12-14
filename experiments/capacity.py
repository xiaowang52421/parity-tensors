"""Exact Gram equalities and rational enclosures for capacity gaps."""
from fractions import Fraction as Q
import json


def log_unit(v):
    """Prove lower and upper bounds on log(v) for 1 <= v <= 2."""
    assert 1 <= v <= 2
    # Round the two endpoints outwards before powering large fractions.
    scale=1<<55
    n=(v-1)*scale//(v+1)
    x,y=Q(n,scale),Q(n+1,scale)
    def partial(t):
        return 2*sum(t**(2*i+1)/(2*i+1) for i in range(14))
    return partial(x),partial(y)+2*y**29/(29*(1-y*y))


def log_ratio(v):
    assert v>=1
    if v==1:
        return Q(0),Q(0)
    k=v.numerator.bit_length()-v.denominator.bit_length()
    if 2**k > v:
        k-=1
    s,t=log_unit(v/(2**k))
    return s+k*log2[0],t+k*log2[1]


log2=log_unit(Q(2))


def energy(d,U,s):
    p,q=2*U+s,2*U-s
    b=d+1
    c=Q((4*d+3)*U,b)
    gap=4*U-c
    r=(q-gap)/(c-gap)
    ell2=c*r*(1-r)/gap
    v=ell2+r*r
    w=ell2+(1-r)**2
    assert min(p,q)>gap and max(p,q)<c
    assert p*r/v == q*(1-r)/w
    assert p*ell2/v+q*ell2/w==c
    assert p*r**2/v+q*(1-r)**2/w==gap
    assert 3*U+d*gap==c
    # exp((d+1) * the per-row term of the capacity formula).
    direct=(v**p*w**q)**b/ell2**int(b*c)
    rhs=Q(1)
    for sign,x in ((1,p),(1,q),(-1,p-gap),(-1,q-gap),
                   (1,c-gap),(-1,c),(-1,gap)):
        assert (b*x)%1==0
        rhs*=Q(x)**(sign*int(b*x))
    assert direct==rhs
    return direct


def det(M):
    if len(M)==1:
        return M[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in M[1:]])
               for j,x in enumerate(M[0]) if x)


def gram_checks():
    bases=columns=gaps=0
    for d in (1,2,3,4,8,12,31):
        std=[[int(i==j) for j in range(d+1)] for i in range(d+1)]
        z=[x+y for x,y in zip(std[0],std[1])]
        e=[[int(i==j and j!=1)-int(i==1) for i in range(d+1)]
           for j in range(1,d+1)]
        assert det([z]+e)==-1
        for i,y in enumerate(e):
            assert sum(v*v for v in y)==sum((v+w)**2 for v,w in zip(y,z))==1+int(i>0)
        bases+=1
        for U in range(1,13):
            E={s:energy(d,U,s) for s in range(-U,U+1)}
            columns+=len(E)
            assert all(E[s]==E[-s] for s in E)
            for k in range(1,U+1):
                for s in range(k):
                    assert E[s]>E[k]
                    lo,hi=log_ratio(E[s]/E[k])
                    # log(E[s]/E[k]) is (d+1) times the per-row gap in the capacity formula.
                    assert Q(k*k-s*s,9*U)<=lo<=hi<=Q(2*(k*k-s*s),U)
                    gaps+=1
    return dict(changes_of_basis=bases,exact_balanced_rows=columns,
                rational_log_enclosures=gaps)


def directed_checks():
    cases=0
    for J in range(1,25):
        U=J*(J+1)
        for pos in range(J+1):
            for neg in range(J-pos+1):
                v=pos*(J+1)+neg
                m=[2*U+v,2*U-v,3*U]
                m.remove(3*U)
                x=max(m)-2*U
                assert x<=U and divmod(x,J+1)==(pos,neg)
                cases+=1
    return cases


if __name__=='__main__':
    assert __debug__
    data=dict(gram=gram_checks(),directed_counts=directed_checks())
    print(json.dumps(data,indent=2))
