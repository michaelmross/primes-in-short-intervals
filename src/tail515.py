"""Refine the fully charged three-prime region by a one-dimensional integral.
All sums and log upper bounds below are rational. No floating point acceptance.
"""
from fractions import Fraction as F
from functools import lru_cache
ONE=10**10
def up(a,b):return -(-a//b)
def ceilf(x):return up(x.numerator,x.denominator)
def remove_tail(m):
    # First index b whose upper grid endpoint exceeds theta/2.
    B=103*m//400
    assert 4*B>m
    def prime(i,v,equal=False):return up(100*v,(100*i+47)*(2 if equal else 1))
    removed={}
    for a in range(B,m//2):
        s=0
        for b in range(B,min(a,(m-a-1)//2)+1):
            v=m-a-b-2
            density=max(up(ONE*m,max(v,b)),up(568*ONE*m,1000*b))
            s+=prime(b,density,a==b)
        if s:removed[a]=(100*s)//(100*a+47)
    return removed

@lru_cache(None)
def integral(m,k=4096):
    lower=F(103*m//400,m)
    assert F(1,4)<lower<F(1,3)
    h=(F(1,3)-lower)/k
    total=0
    # The integrand is convex, so trapezoids give a rigorous upper bound.
    # Avoid large running denominators by upward rounding each ordinate.
    scale=10**14
    for i in range(k+1):
        b=lower+h*i
        z=(1-3*b)/(1-b)
        assert 0<=z<F(1,3)
        v=z*z
        # log((1-2*b)/b) = 2 atanh(z).
        s=F(1,25)/(1-v)
        for j in reversed(range(12)):
            s=F(1,2*j+1)+v*s
        ordinate=4*z*s/(b*(1-b))
        total+=(1 if i in (0,k) else 2)*ceilf(ordinate*scale)
    return ceilf(ONE*h*total/(2*scale))
if __name__=='__main__':
    import sys
    for m in map(int,sys.argv[1:]):
        old=sum(remove_tail(m).values())
        new=integral(m)
        print(m,'removed',old,'recharged',new,'net',old-new)
