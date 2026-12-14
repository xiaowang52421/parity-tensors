"""Second-order diagnostics for the repeated large prime classes.
No simulated signs and no assumed prime-pair distribution.
"""
import json
import os
import subprocess
import tempfile
from fractions import Fraction as F
from math import comb, log
from pathlib import Path
from array import array
from math import isqrt
from collections import Counter
import csv
import sys

base=Path(__file__).resolve().parent


def sieve(limit):
    p=array('I',range(limit+1))
    for a in range(2,isqrt(limit)+1):
        if p[a]==a:
            for j in range(a*a,limit+1,a):
                if p[j]==j:
                    p[j]=a
    return p


def independent(n,sp):
    rows=Counter()
    signed=Counter()
    prime_r=0
    for r in range(n//3+1,n//2+1):
        if sp[n-r]!=n-r:
            continue
        prime_r+=int(sp[r]==r)
        q=1
        v=r
        sign=1
        while v>1:
            p=sp[v]
            if p*p>n:
                q=p
            v//=p
            sign=-sign
        rows[q]+=1
        signed[q]+=sign
    return [n,sum(rows.values()),sum(signed.values()),prime_r,rows[1],signed[1],
            sum(k==1 for q,k in rows.items() if q!=1),sum(map(abs,signed.values())),
            sum(k>=2 for q,k in rows.items() if q!=1),sum(k>8 for q,k in rows.items() if q!=1)]


def constants():
    # Independent recurrence and exact binomial-law summation.
    total=F()
    e=F()
    for k in range(1,513):
        if k%2==1:
            e+=F(comb(k-1,(k-1)//2),2**(k-1))
        exact=F(sum(abs(2*j-k)*comb(k,j) for j in range(k+1)),2**k)
        assert e==exact
        if k>=2:
            total+=e/(k*(k-1))
    assert 0<1+log(2)-float(total)<3/(512**0.5)
    # The signed law only needs odd primes here. Directly average the
    # two-group local factor at fixed n, using independent m values.
    cases=0
    for p in (3,5,7,11):
        for n in range(p):
            for k in (1,2,3,4):
                per_group=sum(sum((2*n-m*q)%p!=0 for m in range(p))**k for q in range(1,p))
                assert per_group==(p-1)**(k+1)
                assert F(per_group**2,p**(2*k+2))*F(p,p-1)**(2*k+2)==1
                cases+=1
    return dict(binomial_cutoff=512,sum_absolute=round(float(total),12),
                expected_limit=round(1+log(2),12),local_pairs=cases)


def parse(line,sp,neg):
    z=line.split()
    n,K,raw,rprime,base_k,base_s,I,U,reps,other=map(int,z[:10])
    v,cal,extra=map(float,z[10:13])
    hist={}
    pos=13
    for k in range(2,9):
        hist[k]=list(map(int,z[pos:pos+k+1]))
        pos+=k+1
    assert pos==len(z) and other+sum(map(sum,hist.values()))==reps
    assert rprime<=I<=U<=K and I+sum(k*sum(ls) for k,ls in hist.items())+9*other<=K-base_k
    L=log(n)
    c=neg
    m=n
    for p in range(2,int(n**0.5)+1):
        if m%p==0:
            assert sp[p]==p
            c+=log(p)*(1/(p-1)+1/(p-1)**2)
            while m%p==0:
                m//=p
    if m>1:
        c+=log(m)*(1/(m-1)+1/(m-1)**2)
    f=6*L*L/n
    return dict(N=n,hits=K,raw=raw,prime_r=rprime,base=base_k,base_signed=base_s,
                unique=I,unpaired=U,repeated=reps,histogram=hist,over_eight=other,
                normalized_repeated=round(f*reps,9),normalized_gap=round(f*(U-I),9),
                normalized_gap_without_base=round(f*(U-I-abs(base_s)),9),
                normalized_unpaired=round(f*U,9),second_term_prediction=round(log(L)+c+log(27/2),9),
                singleton_only_prediction=round(log(L)+c+log(27/4)-1,9),
                raw_geometric_gap=round(v,10),calibrated_geometric_gap=round(cal,10),
                normalized_raw_numerator=round(f*extra,9))


if __name__=='__main__':
    assert __debug__
    targets=[2**j+d for j in (18,22,23,25,27,29) for d in (0,2)]
    targets.extend((2**30,3*2**28,2**31))
    if sys.argv[1:]==["--small"]:
        targets=targets[:2]
    elif sys.argv[1:]:
        raise SystemExit("Use --small for the two smallest samples, or no argument for all 15.")
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/('counts.exe' if os.name=='nt' else 'counts')
        subprocess.run(['g++','-O3','-std=c++17',str(base/'profile.cpp'),'-o',str(exe)],check=True)
        p=subprocess.run([str(exe)],input='\n'.join(map(str,targets))+'\n',
                         text=True,stdout=subprocess.PIPE,check=True)
    limit=2**20
    sp=sieve(limit)
    neg=-sum(log(z)/(z-1)**2 for z in range(2,limit+1) if sp[z]==z)
    data=[parse(line,sp,neg) for line in p.stdout.splitlines()]
    assert [row['N'] for row in data]==targets
    with (base/'profile-counts.csv').open(encoding='utf8',newline='') as f:
        table=csv.DictReader(f)
        expected=[[int(v) for v in row.values()] for row in table]
        keys=table.fieldnames
    assert len(expected)==15 and len(keys)==10
    for num,sample in enumerate(data):
        assert [sample[k] for k in keys]==expected[num]
        if sample['N']<=limit:
            assert independent(sample['N'],sp)==expected[num]
    print(json.dumps(dict(samples=data,constants=constants(),prime_sum_cutoff=limit),indent=2))
