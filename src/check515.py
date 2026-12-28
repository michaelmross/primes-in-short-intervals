"""Exact finite checks for theta = 103/200. Use Python 3.9+ without -O."""
import contextlib
import hashlib
import io
import json
import re
import sys
import tempfile
import zipfile
from pathlib import Path
from fractions import Fraction as F
from tail515 import ONE, integral, remove_tail
import witness515

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
theta=F(103,200)
tau=1-theta
delta=2*theta-1

def u(k):return delta+tau/(2*k-1)
def p(k):return 5*((8*k-1)*theta-4*k)/(4*k-5)
def q(k):return (4*k-1)*delta/(2*k-1)
def gamma(k):return min(u(k),p(k),q(k))
# At theta=103/200 the maximum of the minima is q(7).
# All k >= 8 have gamma(k) <= q(k) <= q(8). The improved cap is u(8).
assert max(map(gamma,range(2,7)))==p(6)==F(41,760)
assert p(6)<q(8)==F(31,500)<gamma(7)==q(7)==F(81,1300)
assert q(7)<u(8)==F(187,3000)<u(7)==F(7,104)<p(7)==F(13,184)
assert 1+(theta-q(7))//(2*delta)==8
assert u(8)-q(7)==F(1,39000)
# Direct check on the balanced region for z<tau using V>k*D and V>tau-k*delta.
def band(k):return tau-(2*k-1)*delta,u(k)
assert band(9)==(F(-1,40),F(199,3400))
assert band(8)==(F(7,200),F(187,3000))
assert band(9)[0]<0<band(8)[0]<band(9)[1]<band(8)[1]
for k in (8,9):
    lo,hi=band(k)
    assert (k-1)*hi<tau
    assert (tau+lo-delta)/2==tau-k*delta
    assert (tau+hi-delta)/2==k*(hi-delta)
assert tau-u(8)/2>5*tau/6
assert (1+3*theta)/8==F(509,1600)
assert F(1,2)-(1+3*theta)/8-delta==F(243,1600)

def fmt(i):
    return ('-' if i<0 else '')+str(abs(i)//ONE)+'.'+str(abs(i)%ONE).zfill(10)

def params(m):
    if m<268 or m>936 or m%2:raise ValueError("Use an even grid between 268 and 936.")
    w=int(delta*m)
    if w<8 or m>34*w:raise ValueError("This grid violates M <= 34 W. Try 804, 870 or 936.")
    guards=[delta*m,theta*m,(3*theta-1)*m,tau*m/2,5*tau*m/8]
    if any(g.denominator==1 for g in guards):
        raise ValueError("An endpoint lies on a bin boundary. Try 804, 870 or 936.")
    assert tau*m//w==16 and F(103*m//400,m)>F(1,4)
    x=1000*m
    assert theta*x==515*m
    g0=int(x*max(map(gamma,range(5,11))))
    k=max(2,1+(theta*x-g0)//(2*delta*x))
    assert k==8 and g0==int(x*q(7)) and g0<int(x*u(k))
    g0=max(g0,int(x*u(k)))
    assert g0==187*m//3
    header=f'theta {515*m} X {x} W {w} mode 2 gammaLower {g0} kUpper 8'
    return w,header

def memory(m):
    w,_=params(m)
    parts=[1]+[0]*m
    entries=0
    for n in range(1,8):
        for s in range(n,m+1):parts[s]+=parts[s-n]
        if n>=3:
            entries+=sum(parts[m-d-n*w] for d in range(7) if n<=5 or (n==6 and d>=4))
    return (entries+3)//4

def files(m):
    return [f'theta515_{m}.log','audit515.log','tail515.log']

def series(m):
    # Independent positive series for the same integral as tail515.integral.
    b=F(103*m//400,m)
    r=(1-3*b)/(1-b)
    assert 0<r<F(1,3)
    lower=odd=F(0)
    for j in range(1,41):
        if j%2:odd+=F(1,j)
        lower+=4*odd*r**(j+1)/(j+1)
    return lower,lower+4*r**42/(1-r)

def auxiliary(root,m):
    w,header=params(m)
    _,aname,tname=files(m)
    s=(root/aname).read_text(encoding='utf-8-sig').splitlines()
    assert s[0]==header and s[-1]=='All trilinear region checks passed.'
    match=re.fullmatch(r'M (\d+) squares (\d+) triangle entries (\d+) \(fail (\d+) first (\d+) second_or_both (\d+)\) group samples 40000 OK',s[1])
    assert match is not None
    mesh,squares,tri,n0,n1,n2=map(int,match.groups())
    assert mesh==m and n0+n1+n2==tri and squares>0
    assert tri==7*sum((m-i)//2-i+1 for i in range(w,m//3+1))
    assert len(s)>=5 and s[-2].startswith(f'sample {m} trials 180000 joint_successes ')
    assert all(l.startswith(f'witness {m} ') for l in s[2:-2])
    output=io.StringIO()
    with contextlib.redirect_stdout(output):
        assert witness515.audit(root/aname)=={m}
    print(f"Trilinear check: {squares:,} squares, {tri:,} table entries, 40,000 lookups.")
    print(output.getvalue().strip())
    t=(root/tname).read_text(encoding='utf-8-sig').splitlines()
    assert t[0]==header
    removed=remove_tail(m)
    assert t[1:-1]==[f'deduct {m} {a} {b}' for a,b in sorted(removed.items())]
    b0=103*m//400
    pairs=sum(max(0,min(a,(m-a-1)//2)+1-b0) for a in range(b0,m//2))
    old=sum(removed.values())
    assert t[-1]==f'mesh {m} pairs {pairs} deduction {old}'
    new=integral(m)
    lo,hi=series(m)
    assert lo<hi<F(new,ONE)<lo+F(1,10**8)
    print(f"Tail check: {pairs:,} pairs, B = {b0}, deduction = {old}, recharged = {new}.")
    print(f"Adjustment reduces the loss by {fmt(old-new)}.")
    print(f"Refined numerator must be below {ONE+old-new:,} to pass after adjustment.")
    return removed,new

def check(root,m,aux=None):
    w,header=params(m)
    print(f"Target theta = 0.515   M = {m}   W = {w}")
    if aux is None:aux=auxiliary(root,m)
    removed,new=aux
    s=(root/files(m)[0]).read_text(encoding='utf-8-sig').splitlines()
    n=m//2-w
    assert s[0]==header and len(s)==2*n+2, "Wrong parameters or incomplete log."
    done=[]
    for l in s[1:n+1]:
        match=re.fullmatch(r'done (\d+) (\d+) (\d+) \d+\.\d+',l)
        assert match is not None
        done.append(tuple(map(int,match.groups())))
    rr=sorted(done)
    assert s[n+1:-1]==[f'row {a} {b} {c}' for a,b,c in rr]
    assert [a for a,b,c in rr]==list(range(w,m//2))
    assert all(b>=c>=removed.get(a,0) for a,b,c in rr)
    basic=sum(b for a,b,c in rr)
    refined=sum(c for a,b,c in rr)
    assert re.fullmatch(fr'millionths 515000 M {m} W {w} basic {basic} refined {refined} joint \d+ runtime \d+\.\d+',s[-1])
    adjusted=refined-sum(removed.values())+new
    assert 0<adjusted<=refined<=basic
    print(f"All {n} paired rows checked. Section 4 reduced {sum(b>c for a,b,c in rr)} rows.")
    print(f"Basic loss             {fmt(basic)}")
    print(f"Section 4 loss         {fmt(refined)}")
    print(f"Basic plus integral    {fmt(basic-sum(removed.values())+new)}")
    print(f"Adjusted loss          {fmt(adjusted)}")
    print(f"Adjusted numerator     {adjusted:,} / {ONE:,}")
    print(f"Margin 1 - loss        {fmt(ONE-adjusted)}")
    print("Numerical threshold    "+("PASS" if adjusted<ONE else "NOT REACHED"))
    print("Finite checks passed. The analytic argument still requires independent review.")
    return (basic,refined,adjusted)

SOURCES=('sieve515.cpp','audit515.cpp','check_tail515.cpp','build_msvc.cmd',
         'run_515.py','check515.py','tail515.py','witness515.py')
def digest(b):return hashlib.sha256(b).hexdigest()
def check_zip(path,expected_m=None,expected_source=None):
    with zipfile.ZipFile(path) as z,tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        names=z.namelist()
        if len(names)!=len(set(names)) or sum(t.file_size for t in z.infolist())>8_000_000:
            raise ValueError("Invalid result archive size or duplicate member")
        matches=[re.fullmatch(r'theta515_(\d+)\.log',s) for s in z.namelist()]
        m,=[int(v[1]) for v in matches if v]
        w,_=params(m)
        if expected_m is not None and m!=expected_m:
            raise ValueError("The saved result belongs to another grid. Use a new --out folder.")
        allowed=set(files(m)+['summary.txt','run.json','SHA256SUMS.txt']+['source/'+p for p in SOURCES])
        if set(names)!=allowed or z.testzip() is not None:
            raise ValueError("Missing, unexpected or corrupt result files")
        data={n:z.read(n) for n in names}
        manifest=data.pop('SHA256SUMS.txt').decode('ascii').splitlines()
        assert sorted(manifest)==sorted(digest(b)+'  '+n for n,b in data.items()),"Result digest mismatch"
        info=json.loads(data['run.json'])
        src=digest(b''.join(data['source/'+n].replace(b'\r\n',b'\n') for n in SOURCES))
        if expected_source is not None and src!=expected_source:
            raise ValueError("The saved result used different source. Use a new --out folder.")
        assert info['source_id']==src and info['theta']=='103/200'
        assert info['build']['build_key']==digest(b''.join(data['source/'+n] for n in SOURCES[:4]))
        assert (info['M'],info['W'],info['unit'],info['cache_bytes'])==(m,w,ONE,memory(m))
        assert 0<=info['resumed_rows']<=m//2-w
        for name in files(m):
            (root/name).write_bytes(data[name])
        capture=io.StringIO()
        with contextlib.redirect_stdout(capture):
            totals=check(root,m)
        assert totals==tuple(info[k] for k in ('basic','refined','adjusted'))
        assert info['margin']==ONE-totals[-1]
        assert data['summary.txt'].decode('ascii').splitlines()==capture.getvalue().splitlines()
        print(capture.getvalue(),end='')
        return totals

if __name__=="__main__":
    if len(sys.argv)!=2:raise SystemExit("Usage: python check515.py results/Results_515_M870.zip")
    check_zip(Path(sys.argv[1]))
