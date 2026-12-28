"""Exact checks for the two worked examples and the balanced trilinear test."""
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, comb

tau = Q(97, 200)
delta = 1 - 2*tau
beta = (106, 188, 226, 480)
lam = (207, 343, 452, 991)


def f(q):
    if q < Q(1, 2):
        return Q(0)
    if q < Q(5, 8):
        return q/(2-q)
    if q < Q(5, 6):
        return 3*q/(5-2*q)
    if q < 1:
        return 1/(3-2*q)
    return Q(1)


def g(q, s):
    return min(Q(1), max(Q(0), 1-(1-q)*s,
               (1+(2*q-1)*s)/3, Q(1, 2)+s*min(4*q/5-Q(1,2), q/2-Q(1,4))))


def check():
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    assert sum(beta) == 1000 and sum(lam) == 1993
    scores = []
    for size in range(1, 5):
        for subset in combinations(range(4), size):
            q = Q(sum(beta[j] for j in subset), 1000)/tau
            p = Q(sum(lam[j] for j in subset), 1000)
            for k in range(1, ceil(1/q)+1):
                value = g(k*q, Q(3, 2))
                assert f(k*q) <= value <= k*p
                scores.append(k*p-value)
    rows = [(4, (1, 2, 0, 0)), (1, (4, 0, 0, 0)),
            (4, (0, 0, 2, 0)), (8, (0, 0, 0, 1))]
    assert all(sum(r*K[i] for r, K in rows) == 8 for i in range(4))
    val = sum(r*f(Q(sum(x*y for x,y in zip(beta,K)),1000)/tau)
              for r,K in rows)/8
    assert val == Q(261900292067,130060962504) > 2
    assert len(scores) == 27 and min(scores) == Q(1,500)
    print('ordinary powers:',len(scores),'checks, minimum slack',min(scores))
    print('mixed score:',val, float(val))
    # Basic G on the production grid.
    d = ceil(tau/Q(28,936))
    assert d == 17 and comb(d+5,5)-1 == 26333
    # The two possible strict cutoffs accept identical mesh endpoints.
    scale = 936000
    assert scale*Q(81,1300)==58320 and scale*Q(187,3000)==58344
    x = Q(58200,scale)
    assert x == Q(97,1560) and 6*x < tau
    D = x-delta
    V = (tau+D)/2
    assert (V-7*D, V-tau-7*(2*D-8*x/5), V-tau/2-7*(2*D-x)) == (
        Q(1,30), Q(19,975), Q(1,1200))
    print('degree bound and seventh-power margins verified')

    # Exact primal and dual witnesses for the three-factor example of section 9.
    b = [Q(a,1000) for a in (68,451,481)]
    k0 = [7,1,1]
    s0 = Q(970,553)
    for value, dual, target in (
        (f, (Q(485,3521),Q(485,553),Q(485,493)), Q(274066225,137132387)),
        (lambda q: g(q,s0), (Q(535,3871),Q(485,553),Q(545,553)), Q(7745,3871))):
        assert all(u+v>1 for u,v in combinations(dual,2))
        assert sum(dual)==target
        for x,k,dv in zip(b,k0,dual):
            assert value(k*x/tau) == k*dv
            assert all(value(j*x/tau) <= j*dv for j in range(1,ceil(tau/x)+1))
    assert (3*tau/2-b[1])*g(7*b[0]/tau,s0) == Q(107,400) > 7*(b[0]-delta)
    print('Three-factor dual certificates verified.')


if __name__ == '__main__':
    check()

