"""Rational checks for the improved pointwise price and the older large-value input."""
from fractions import Fraction as Q
from itertools import combinations
if __package__:
    from .optimize import f, sharp, g, lines, solve, columns
else:
    from optimize import f, sharp, g, lines, solve, columns


def infimum(q, gm=False):
    # Evaluate the clipped maximum at every possible change of slope.
    pieces = lines(q)
    if gm:
        pieces[-1]=(Q(1,2),min(4*q/5-Q(1,2),q/5))
    xs={Q(1)}
    for (a,b),(c,d) in combinations(pieces,2):
        if b!=d and (c-a)/(b-d)>1:
            xs.add((c-a)/(b-d))
    return min(min(1,max(a+b*x for a,b in pieces[2:]+pieces[:1])) for x in xs)


def check():
    if not __debug__: raise ValueError("Run without -O.")
    for q in [Q(25*t,11349) for t in range(455)]+[Q(1,2),Q(3,5),Q(5,8),Q(5,6),Q(1)]:
        assert infimum(q)==sharp(q)>=f(q)
        if Q(1,2)<=q<=Q(5,8):
            assert g(q,5/(5-4*q))==sharp(q)<=f(2*q)/2
    assert sharp(Q(3,5))==Q(6,13) and f(Q(3,5))==Q(3,7)
    print("Exact pointwise infimum and doubling inequality passed.")
    for lengths in [(106,188,226,480),(68,451,481),(280,310,410),(260,270,470)]:
        for grouped in (False,True):
            cols=list(columns([Q(a,1000) for a in lengths],Q(97,200),grouped))
            A=[[k[j] for k,q in cols] for j in range(len(lengths))]
            opt=[solve(A,[1]*len(lengths),[price(q) for k,q in cols])[0]
                 for price in (f,sharp)]
            assert opt[0]==opt[1]
    vals=[infimum(Q(i,485),gm=True) for i in (482,424,452,480)]
    assert vals==[Q(241,244),Q(1153,1458),Q(226,259),Q(48,49)]
    score=sum(v*w for v,w in zip(vals,(4,1,4,8)))/8
    assert score==Q(2590992811,1289956752)>2
    print('Four-monomial score without the Chen-Gupta-Li term:',score)


if __name__ == "__main__":
    check()

