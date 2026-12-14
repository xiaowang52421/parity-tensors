"""Finite one-prime versus two-prime graphs on reflected primes.
Bicliques share a common gcd and observation cell.  The cover is a
separately verified upper certificate for each maximum matching.
"""
from collections import Counter, defaultdict, deque
from itertools import combinations
from math import gcd, prod, isqrt
from array import array
import json


def sieve(limit):
    p=array('I',range(limit+1))
    for a in range(2,isqrt(limit)+1):
        if p[a]==a:
            for j in range(a*a,limit+1,a):
                if p[j]==j:
                    p[j]=a
    return p


def table(N,sp):
    rrange=range(N//3+1,N//2+1)
    ans=[]
    for r in rrange:
        p=N-r
        if sp[p]!=p:
            continue
        factors=[]
        n=r
        while n>1:
            factors.append(sp[n])
            n//=sp[n]
        assert prod(factors)==r
        ans.append((r,factors))
    return ans


def matching(N, records, high, modulus, bins):
    # Each edit vertex belongs to several complete bipartite subgraphs.
    channels = defaultdict(lambda: [[], []])
    parts = {}
    cells = Counter()
    bias = no_edit = prime_r = 0
    for r, factors in records:
        editable = [p for p in factors if 5<=p<=high]
        outside = r//prod(editable)
        single = [p for p,c in Counter(editable).items() if c==1]
        side = len(factors)%2
        cell = ((3*N-6*r)*bins//N, r%modulus)
        parts[r] = (side,cell,frozenset(single))
        cells[(outside,cell)] += (-1)**side
        bias += (-1)**side
        prime_r += len(factors)==1
        no_edit += not editable
        for p in single:
            channels[(r//p,cell)][0].append(r)
        for p,q in combinations(single,2):
            channels[(r//(p*q),cell)][1].append(r)

    # Search compressed adjacency by breadth-first paths.  Enter each
    # channel at most once per search.  Reversed matched edges have a
    # unique destination, so only right-to-left links need to be stored.
    left = defaultdict(list)
    right = {}
    edges = set()
    for key,(one,two) in channels.items():
        if not one or not two:
            continue
        a,b = (one,two) if parts[one[0]][0]==0 else (two,one)
        assert all(parts[r][0]==0 for r in a)
        assert all(parts[r][0]==1 for r in b)
        for r in a:
            left[r].append(key)
        right[key] = b
        edges.update(a)
        edges.update(b)
    del channels

    def reachable(starts, stop):
        Q = deque(starts)
        seen_left = set(starts)
        seen_channel = set()
        predecessor = {}
        while Q:
            r = Q.popleft()
            for key in left[r]:
                if key in seen_channel:
                    continue
                seen_channel.add(key)
                for s in right[key]:
                    if s in predecessor:
                        continue
                    predecessor[s] = r
                    if s not in partner:
                        assert stop, "augmenting path survived the last search"
                        return predecessor,s
                    if partner[s] not in seen_left:
                        seen_left.add(partner[s])
                        Q.append(partner[s])
        if stop:
            return predecessor,None
        return seen_left,set(predecessor)

    partner = {}
    # Use free neighbours in bulk before looking for longer paths.
    pending = []
    stacks = {key:list(val) for key,val in right.items()}
    for r in left:
        for key in left[r]:
            arr = stacks[key]
            while arr and arr[-1] in partner:
                arr.pop()
            if arr:
                s = arr.pop()
                partner[r],partner[s] = s,r
                break
        else:
            pending.append(r)
    for u in pending:
        pred,s = reachable([u],True)
        while s is not None:
            r = pred[s]
            old = partner.get(r)
            partner[s],partner[r] = r,s
            s = old

    # The final alternating reachable set gives a Konig cover.
    lv,rv = reachable([u for u in left if u not in partner],False)
    cover = (set(left)-lv)|rv
    size = len(partner)//2
    assert len(cover)==size
    unprotected = {key for r in left if r not in cover for key in left[r]}
    assert all(s in cover for key in unprotected for s in right[key])
    example = None
    for r,s in partner.items():
        assert partner[s]==r and parts[r][0]!=parts[s][0] and parts[r][1]==parts[s][1]
        if r>s:
            continue
        g = gcd(r,s)
        U = [p for p in parts[r][2] if (r//g)%p==0]
        V = [p for p in parts[s][2] if (s//g)%p==0]
        assert prod(U)*g==r and prod(V)*g==s and sorted([len(U),len(V)])==[1,2]
        assert (r-s)%modulus==0 and gcd(g,prod(U)*prod(V))==1
        if example is None:
            example = [r,s,g,sorted(U),sorted(V),N-r,N-s]
    K = len(records)
    fixed = sum(abs(v) for v in cells.values())
    assert K-2*size>=fixed>=max(no_edit,abs(bias))
    return dict(N=N,high=high,modulus=modulus,bins=bins,hits=K,prime_r=prime_r,
                raw_bias=abs(bias),no_editable_factors=no_edit,
                conditional_bias=fixed,isolated=K-len(edges),
                maximum_pairs=size,cover_size=len(cover),unpaired=K-2*size,
                total_edges=sum(len(right[k]) for a in left.values() for k in a),
                example=example)


if __name__=='__main__':
    assert __debug__
    samples=[]
    sp=sieve(2**22+2)
    for n in (2**18,2**20,3*2**20,2**22,2**22+2):
        data=table(n,sp)
        row=[matching(n,data,top,l,b) for top,l,b in
             ((47,1,1),(isqrt(n),1,1),(isqrt(n),7,1),(isqrt(n),7,4))]
        assert row[0]['maximum_pairs']<=row[1]['maximum_pairs']
        assert row[1]['maximum_pairs']>=row[2]['maximum_pairs']>=row[3]['maximum_pairs']
        samples.extend(row)
    result = dict(mask='5 <= p <= high, prime, finite scale only',
                  cell='floor((3N-6r)*bins/N), r mod modulus',
                  example_fields=['r','s','gcd','left','right','N-r','N-s'],
                  samples=samples)
    print(json.dumps(result,indent=2))
