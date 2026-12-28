"""Exact finite unequal-power tests from sections 3 and 9.

Run from the repository root (the inputs are ratios to a common denominator).
    python checks/optimize.py 106 188 226 480 --den 1000
    python checks/optimize.py 68 451 481 --den 1000 --show
The default height exponent is 97/200.  This demonstration solver uses only
rational arithmetic and is intended for individual small configurations.
"""
import argparse
from fractions import Fraction as Q
from math import ceil, comb
from itertools import product
if __package__:
    from .example import f, g
else:
    from example import f, g


def degrees(n, d):
    """All n-tuples of nonnegative integers with sum at most d."""
    if n == 1:
        for k in range(d+1):
            yield (k,)
        return
    for k in range(d+1):
        for tail in degrees(n-1, d-k):
            yield (k,) + tail


def columns(beta, tau, grouped=False):
    if grouped:
        # In the restricted problem deleting a factor need not preserve
        # equality of positive powers. Instead cap each subset separately.
        for bits in product((0,1), repeat=len(beta)):
            if not any(bits):
                continue
            q = sum(b for b,on in zip(beta,bits) if on)/tau
            for k in range(1,ceil(1/q)+1):
                yield tuple(k*bit for bit in bits), k*q
        return
    bound = ceil(tau / min(beta))
    for K in degrees(len(beta), bound):
        positive = [j for j,k in enumerate(K) if k]
        if not positive:
            continue
        q = sum(k*b for k,b in zip(K, beta))/tau
        # A column that remains saturated after deleting one factor
        # is dominated.
        if q >= 1 and any(q-beta[j]/tau >= 1 for j in positive):
            continue
        yield K,q


def lines(q):
    return [(Q(0), Q(0)), (Q(1), Q(0)), (Q(1),q-1),
            (Q(1,3),(2*q-1)/3), (Q(1,2),min(4*q/5-Q(1,2),q/2-Q(1,4)))]


def knots(q):
    """Filter pairwise crossings by the slope of the actual clipped envelope."""
    if q >= 1:
        return []
    L = lines(q)
    xs = {Q(1)}
    for i, (a,b) in enumerate(L):
        for c,d in L[:i]:
            if b != d:
                x = (c-a)/(b-d)
                if x > 1:
                    xs.add(x)
    xs = sorted(xs)
    xs.append(xs[-1]+1)
    slopes = [(g(q,y)-g(q,x))/(y-x) for x,y in zip(xs,xs[1:])]
    assert slopes[-1] == 0
    return [xs[i] for i in range(1,len(slopes)) if slopes[i] != slopes[i-1]]


def solve(A, b, c):
    """Maximize c*x subject to A*x<=b, x>=0, b>=0; exact primal simplex.

    Use Bland's rule for both entering and leaving variables. Check the
    resulting primal and dual solutions independently against the input.
    """
    m, n = len(b), len(c)
    assert all(t >= 0 for t in b)
    tab = [[Q(v) for v in row]+[Q(int(i==j)) for j in range(m)]+[Q(b[i])]
           for i,row in enumerate(A)]
    tab.append([-Q(v) for v in c]+[Q(0)]*(m+1))
    basis = list(range(n,n+m))
    while True:
        j = next((j for j,v in enumerate(tab[-1][:-1]) if v<0), None)
        if j is None:
            break
        _,_,i = min((row[-1]/row[j],basis[i],i)
                    for i,row in enumerate(tab[:-1]) if row[j]>0)
        basis[i] = j
        R = tab[i] = [v/tab[i][j] for v in tab[i]]
        for k,row in enumerate(tab):
            if k!=i and row[j]:
                tab[k] = [u-row[j]*v for u,v in zip(row,R)]
    x = [Q(0)]*n
    for i,j in enumerate(basis):
        if j<n:
            x[j] = tab[i][-1]
    y = tab[-1][n:n+m]
    value = tab[-1][-1]
    dot = lambda u,v: sum(a*b for a,b in zip(u,v))
    assert min(x+y)>=0 and all(dot(row,x)<=rhs for row,rhs in zip(A,b))
    assert all(dot(col,y)>=v for col,v in zip(zip(*A),c))
    assert dot(c,x)==dot(b,y)==value
    return value, x, y


def sharp(q):
    """Exact infimum of the per-monomial score over s>=1."""
    return 2*q/(5-4*q) if Q(1,2)<=q<Q(5,8) else f(q)


def optimize(beta, tau, grouped=False, sharpen=False):
    cols = list(columns(beta, tau, grouped))
    n, m = len(beta), len(cols)
    load = [[K[j] for K,q in cols] for j in range(n)]
    price = sharp if sharpen else f
    uniform = solve(load,[1]*n,[price(q) for K,q in cols])
    xs = sorted({Q(1)} | {x for _,q in cols for x in knots(q)})
    pieces = []
    for a,b in zip(xs,xs[1:]+xs[-1:]):
        # A repeated last endpoint represents the whole constant ray.
        rows = [row+[0] for row in load]
        rows += [[-g(q,s) for _,q in cols]+[1] for s in (a,b)]
        value, x, y = solve(rows,[1]*n+[0,0],[0]*m+[1])
        assert sum(y[n:])>=1
        s = (a*y[n]+b*y[n+1])/sum(y[n:])
        # The dual level s and the two endpoint inequalities certify equality.
        assert all(sum(k*u for k,u in zip(K,y))>=g(q,s) for K,q in cols)
        pieces.append((value,a,b,x[:-1],s,y[:n]))
    assert min(p[0] for p in pieces) >= uniform[0]
    return cols, uniform, pieces


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("lengths", type=int, nargs="+")
    p.add_argument("--den", type=int, required=True)
    p.add_argument("--tau",type=Q,default=Q(97,200))
    p.add_argument("--grouped",action="store_true",
                   help="allow only ordinary equal powers of subsets")
    p.add_argument("--show",action="store_true",help="print primal and dual witnesses")
    p.add_argument("--sharp", action="store_true",
                   help="use the exact separate infimum, with the same optimal value")
    args = p.parse_args()
    if not __debug__:
        p.error("Run without -O so all certificates are checked.")
    if args.den<=0 or min(args.lengths)<=0 or sum(args.lengths)>args.den or not 0<args.tau<1:
        p.error("Need positive lengths of total <= denominator, and 0 < tau < 1.")
    beta = [Q(x,args.den) for x in args.lengths]
    d = ceil(args.tau/min(beta))
    n = len(beta)
    if args.grouped:
        print("ordinary grouped powers up to the cap on each subset",flush=True)
    else:
        print("degree bound",d,"raw column bound",comb(n+d,n)-1,flush=True)
    cols, (v,weights,dual), pieces = optimize(beta,args.tau,args.grouped,args.sharp)
    picked = lambda w: [(K,str(r)) for (K,_),r in zip(cols,w) if r]
    print("retained columns",len(cols),"affine intervals including ray",len(pieces))
    print("uniform optimum",v,float(v),"passes" if v>2 else "insufficient")
    if args.show:
        print("weights",picked(weights),"dual",list(map(str,dual)))
    value,_,_,_,level,_ = min(pieces,key=lambda piece:piece[0])
    print("common-level minimum",value,float(value),"at",level,
          "passes" if value>2 else "insufficient")
    if args.show:
        for u,a,b,w,s,y in pieces:
            print("[",a,b if b!=a else "infinity","]",u,"weights",picked(w),
                  "dual level",s,"dual",list(map(str,y)))
    print("Primal and dual checks passed for every solved program.")


if __name__ == "__main__":
    main()

