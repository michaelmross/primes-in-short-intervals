"""Check common-level witnesses without using the C++ switch ordering.
All coefficients are integers. Fraction is used only for interval endpoints.
"""
from fractions import Fraction as Q
from collections import Counter
if not __debug__: raise RuntimeError("Run without -O")

def counterexample(lines,bonus):
    # The maximum of the lines fails strict positivity exactly when they
    # are all nonpositive at the same point of [1,2].
    lo,hi=Q(1),Q(2)
    for a,b in lines:
        b+=bonus
        if b>0:hi=min(hi,Q(-a,b))
        elif b<0:lo=max(lo,Q(-a,b))
        elif a>0:return None
        if lo>hi:return None
    return lo,hi

def witness(line):
    tag,m,n,d,*v=line.split()
    m,n,d=map(int,(m,n,d))
    assert tag=='witness' and m==936 and 3<=n<=5 and 0<=d<=6
    p=iter(map(int,v))
    a=[next(p) for _ in range(n)]
    assert sorted(a)==a and min(a)>=28 and sum(a)+d==m
    R=97*m
    H=200*d
    total=[0]*n
    corr=[0]*n
    envelope=[(0,0)]
    for i in range(n):
        r=next(p)
        k=[next(p) for _ in range(n)]
        assert 0<=r<=11_000_000
        if not r:continue
        assert min(k)>=0 and 1<=max(k)<=32
        L=200*sum(x*y for x,y in zip(a,k))
        for j in range(n):total[j]+=r*k[j]
        # q=L/R and h/tau=H/R. Multiply every line by 60 R.
        if 2*L<R:continue
        if L>=R:
            envelope=[(u+60*R*r,v) for u,v in envelope]
            continue
        if H:
            t=min(r,r*(R-L)//(H*max(k)))
            for j in range(n):corr[j]+=t*k[j]
        first=(60*R,60*(L-R))
        if 8*L<5*R:second=(20*R,20*(2*L-R))
        else:second=(30*R,min(48*L-30*R,30*L-15*R))
        envelope=[(u+r*x,v+r*y) for u,v in envelope for x,y in (first,second)]
    assert list(p)==[] and max(total)>0
    adjusted=[(u-120*R*max(total),v) for u,v in envelope]
    assert counterexample(adjusted,30*H*min(corr)) is None,line
    return tuple([n,d]+a),counterexample(adjusted,0) is not None

def verify(label,records):
    unique={}
    occurrences=Counter()
    for line in records:
        key,needs=witness(line)
        if key in unique:assert unique[key]==(line,needs)
        unique[key]=(line,needs)
        occurrences[key[0]]+=1
    assert len(unique)>0
    counts=(len(records),len(unique),sum(v[1] for v in unique.values()))
    print(label,'accepted records, distinct inputs, distinct inputs needing the correction with these weights',*counts)
    print('Record counts by number of factors',dict(sorted(occurrences.items())))
    return counts
