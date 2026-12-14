"""Finite weighted incidence graphs. All flows and inequalities are exact."""
import json
from math import prod, lcm
from fractions import Fraction as R
from itertools import product
from random import Random
from collections import deque, defaultdict


def defect(masses):
    # Scale to integral capacities, optimize by augmenting paths, check a cut.
    scale=lcm(*(v.denominator for v in masses.values()))
    m={s:int(scale*v) for s,v in masses.items()}
    total=sum(m.values())
    src, sink=-1,-2
    net=defaultdict(dict)

    def link(a,b,w):
        net[a][b]=w
        net[b][a]=0

    for s,v in m.items():
        if s.bit_count()%2:
            link(s,sink,v)
        else:
            link(src,s,v)
            for i in range(max(m).bit_length()):
                t=s^(1<<i)
                if t in m:
                    link(s,t,total+1)
    sent=0
    while True:
        prev={src:None}
        q=deque([src])
        while q and sink not in prev:
            a=q.popleft()
            for b,w in net[a].items():
                if w>0 and b not in prev:
                    prev[b]=a
                    q.append(b)
        if sink not in prev:
            break
        v=total
        b=sink
        while b!=src:
            a=prev[b]
            v=min(v,net[a][b])
            b=a
        b=sink
        while b!=src:
            a=prev[b]
            net[a][b]-=v
            net[b][a]+=v
            b=a
        sent+=v
    cover={s for s in m if (s in prev)==bool(s.bit_count()%2)}
    assert sum(m[s] for s in cover)==sent
    assert all(s in cover or t in cover for s in m if not s.bit_count()%2
               for t in net[s] if t>=0)
    return R(total-2*sent,scale)


def cube(weights,blocks,caps):
    return {s:prod((v for i,v in enumerate(weights) if (s>>i)&1),start=R(1))
            for s in range(1<<len(weights))
            if all((s&I).bit_count()<=h for I,h in zip(blocks,caps))}


def level_tests():
    tested=links=perturb=0
    rng=Random(12014)
    for n in range(1,8):
        for _ in range(35):
            b=[0,0,0]
            for i in range(n):
                b[rng.randrange(3)]|=1<<i
            weights=[R(rng.randint(1,7),rng.randint(1,11)) for _ in range(n)]
            caps=[rng.randint(0,u.bit_count()) for u in b]
            w=cube(weights,b,caps)
            lev=defaultdict(dict)
            for s,v in w.items():
                lev[s.bit_count()][s]=v
            mass=[sum(d.values()) for _,d in sorted(lev.items())]
            assert all(y*y>=x*z for x,y,z in zip(mass,mass[1:],mass[2:]))
            for j in range(len(mass)-1):
                # Full Hall certificates for normalized adjacent layers.
                w2={s:v/mass[i] for i in (j,j+1) for s,v in lev[i].items()}
                assert defect(w2)==0
                links+=1
            u=defect(w)
            assert u==abs(sum((-1)**i*m for i,m in enumerate(mass)))
            tested+=1
            w2={s:v*R(rng.randrange(8),5) for s,v in w.items()}
            u2=defect(w2)
            assert abs(u2-u)<=sum(abs(w2[s]-v) for s,v in w.items())
            assert defect({s:v+w2[s] for s,v in w.items()})<=u+u2
            perturb+=1
    return dict(product_measures=tested,unit_mass_adjacent_flows=links,
                perturbation_and_subadditivity=perturb)


def tilted_tests():
    # Synthetic log coordinates; the finite lemma only needs positive weights.
    c=2
    t=3
    v=[16**i for i in range(t)]
    top=16**t
    left,right=top,top*2
    I=[3,12,48]
    positions=[u*d for u in v for d in (R(5,4),R(7,4))]
    weights=[R(1,2),R(1,3),R(1,5),R(2,3),R(1,4),R(3,5)]
    cases=active=nonconstant=0
    for cap in (1,2):
        w=cube(weights,I,[cap]*t)
        partial=[R(1)]
        for group in I:
            m={s:v for s,v in w.items() if s&group==s}
            partial.append(partial[-1]*abs(sum(val*(-1)**s.bit_count() for s,val in m.items()))
                           /sum(m.values()))
        shift={s:sum(p for i,p in enumerate(positions) if s>>i&1) for s in w}
        points={edge+offset+eps for edge,offset,eps in
                product([left,right],shift.values(),[R(-1,4),R(0),R(1,4)])}
        for y in sorted(points):
            q={s:y-a for s,a in shift.items()}
            g={s:R(1,z) if left<z<=right else R(0) for s,z in q.items()}
            b={s:w[s]*g[s] for s in w}
            total=sum(b.values())
            bound=partial[t]*total
            vals=[g]
            for j,step in enumerate(v):
                mask=sum(I[:j+1])
                m={}
                for s in g:
                    u=s&~mask
                    m[u]=min(m.get(u,g[s]),g[s])
                vals.append({s:m[s&~mask] for s in g})
                rho=R(2*c*cap*step,top)
                edge_mass=R(0)
                for s in g:
                    e=min(abs(q[s]-left),abs(q[s]-right))<=rho*top
                    if e:
                        edge_mass+=b[s]
                    assert 0<=vals[j][s]-vals[j+1][s]<=(1 if e else rho)*g[s]
                bound+=partial[j]*(rho*total+edge_mass)
            assert defect(b)<=bound
            cases+=1
            active+=int(total>0)
            nonconstant+=int(min(g.values())==0<max(g.values()))
    return dict(exact_tilts=cases,positive_mass=active,cutting_through_support=nonconstant)


def test_flow_against_brute_force():
    # Exhaust every 0/1 capacity on the 3-cube and every vertex cover.
    edges=[(s,s^(1<<i)) for s in range(8) for i in range(3) if not (s>>i&1)]
    covers=[x for x in range(256) if all((x>>a&1) or (x>>b&1) for a,b in edges)]
    for x in range(256):
        cost=min((x&c).bit_count() for c in covers)
        assert defect({s:(x>>s&1) for s in range(8)})==x.bit_count()-2*cost
    return 256


if __name__=='__main__':
    assert __debug__
    data=dict(brute_force_cubes=test_flow_against_brute_force(),
              adjacent=level_tests(),tilts=tilted_tests())
    print(json.dumps(data,indent=2))
