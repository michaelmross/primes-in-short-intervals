"""Rational endpoint checks and cache capacities for the fixed 936 grid."""
from fractions import Fraction as Q
from math import comb, factorial


def capacity(m, w):
    # A sorted tuple uses gaps a_n-a_(n-1), ..., a_2-a_1, a_1-W
    # of weights 1,...,n. Count its weighted partitions in two orders.
    # The solver ranks a choice g by skipping all preceding children.
    # The identity below guarantees adjacent rank intervals with no holes.
    count = 0
    for n in range(3, 7):
        top = m-n*w
        p = [1] + [0]*top
        for i in range(n, 0, -1):
            old = p.copy()
            for s in range(i, top+1):
                p[s] += p[s-i]
            for s in range(top+1):
                # First child (gap 0) has length old[s]; the remaining
                # children have exactly the ranks of the problem at s-i.
                assert p[s] - (p[s-i] if s >= i else 0) == old[s]
        # Count instead by removing a row of each possible width.
        q = [1] + [0]*top
        for i in range(1, n+1):
            for s in range(i, top+1):
                q[s] += q[s-i]
        assert p == q
        count += sum(p[top-d] for d in range(7) if n <= 5 or d >= 4)
    return (count+3)//4


def check_bounds(cache_bytes):
    m, w = 936, 28
    theta = Q(103, 200)
    tau, delta = 1-theta, 2*theta-1
    assert w == int(delta*m) and Q(w, m) < delta
    assert all((a*m).denominator > 1 for a in (delta, theta, 3*theta-1, tau/2, 5*tau/8))
    assert (1+3*theta)/8 == Q(509, 1600)
    assert Q(1, 2) - Q(509, 1600) - delta == Q(243, 1600)
    grid = 1000*m
    q7 = 27*delta/13
    u8 = delta + tau/15
    g7, g8 = int(q7*grid), int(u8*grid)
    assert (g7, g8) == (58320, 58344) and (g7-1)//200 == (g8-1)//200 == 291
    x = Q(58200, grid)
    assert x == Q(97, 1560) and q7-x == Q(1, 7800) and 6*x < tau and tau-x/2 > 5*tau/6
    d = x-delta
    v = (tau+d)/2
    margins = v-7*d, v-tau-7*(2*d-8*x/5), v-tau/2-7*(2*d-x)
    assert margins == (Q(1, 30), Q(19, 975), Q(1, 1200))
    # At positive c the truncated exponential is a lower bound.
    # Thus c*exp(c)>1, or c+log(c)>0, without floating point.
    c = Q(71, 125)
    assert c * sum(c**j/factorial(j) for j in range(7)) > 1
    assert all((100*i+47)**2 <= 100**2*i*(i+1) for i in range(w, m+1))
    degree = -(-tau*m//w)
    assert degree == 17 and comb(5+degree, 5)-1 == 26333
    assert capacity(m, w) == cache_bytes == 2659714995
    assert 10**10 * m**3 < 2**63
    assert 2*10**7 * 5 * 11*10**6 * 32 < 2**63
    print("Endpoint checks passed. Seventh-power margins:", *margins)
    print("Maximum uniform degree:", degree, "  Cache capacity in bytes:", cache_bytes)
