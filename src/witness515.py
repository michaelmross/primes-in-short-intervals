"""Validate logged section 4 witnesses with fractions, directly at every corner.
The examples are reproducible samples of LP inputs, not a full proof trace.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from sys import argv
if not __debug__:raise RuntimeError('assertions required')
half=F(1,2)
tau=F(97,200)
theta=1-tau
delta=1-2*tau
def check_witness(line):
    vals=iter(map(int,line.split()[1:]))
    m,n,d=next(vals),next(vals),next(vals)
    b=[F(next(vals),m) for _ in range(n)]
    h=F(d,m)
    assert 3<=n<=5 and min(b)>=F(int(delta*m),m) and sum(b)==1-h
    assert 0<=d<=6
    turns={F(1),F(2)}
    values=[]
    loads=[0]*n
    bonus=[0]*n
    for _ in range(n):
        r=next(vals)
        K=[next(vals) for j in range(n)]
        if r==0:continue
        assert 0<r<11000001 and min(K)>=0 and 0<max(K)<=32
        L=sum(k*a for k,a in zip(K,b))
        q=L/tau
        for j,k in enumerate(K):loads[j]+=r*k
        if q<half:continue
        if q>=1:
            values.append((r,None))
            continue
        if h>0:
            c=int(r*min(F(1),(tau-L)/(h*max(K))))
            for j,k in enumerate(K):bonus[j]+=c*k
        # Write 1 + (q-1)s and c0+c1*s. Find their crossing directly.
        if q<F(5,8):
            c0=F(1,3)
            c1=(2*q-1)/3
        else:
            c0=half
            c1=min(4*q/5-half,q/2-F(1,4))
        crossing=(1-c0)/(1-q+c1)
        assert 1<=crossing<=2
        turns.add(crossing)
        values.append((r,(q,c0,c1)))
    assert list(vals)==[] and max(loads)>0
    def excess(s,use_bonus):
        z=h*s*min(bonus)/(2*tau) if use_bonus else F(0)
        for r,lines in values:
            if lines is None:
                z+=r
            else:
                q,c0,c1=lines
                z+=r*max(1-(1-q)*s,c0+c1*s)
        return z/max(loads)-2
    margin=min(excess(s,True) for s in turns)
    assert margin>0
    needs_bonus=min(excess(s,False) for s in turns)<=0
    return m,n,margin,needs_bonus
def audit(path):
    margins=defaultdict(list)
    counts=defaultdict(int)
    bonus=defaultdict(int)
    expected={}
    for line in Path(path).read_text(encoding='utf-8-sig').splitlines():
        if line.startswith('witness '):
            m,n,margin,needs_bonus=check_witness(line)
            margins[m].append(margin)
            counts[m,n]+=1
            bonus[m]+=needs_bonus
        elif line.startswith('sample '):
            p=line.split()
            expected[int(p[1])]=list(map(int,p[-3:]))
    assert set(expected)==set(margins) and margins
    for m,ls in sorted(margins.items()):
        assert expected[m]==[counts[m,k] for k in (3,4,5)]
        print(m,'exact checks',len(ls),'minimum surplus',min(ls),
              'same witness needs length bonus',bonus[m])
    assert 'All trilinear region checks passed.' in Path(path).read_text()
    return set(expected)
if __name__=='__main__':
    for path in argv[1:] or ['audit515.log']:audit(path)
