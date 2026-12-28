#pragma once
#include <cstdio>

// Signed Buchstab sums, sections 5-8, theta = 103/200.
// The caller supplies the whole-list test, including its W clamp and sort.
namespace independent {
bool covered(int n, const int* lower);
inline thread_local unsigned long long reversals = 0, late_reversals = 0;

namespace buchstab {
using Charge = long long;
inline constexpr int M = 936, W = 28;
inline constexpr Charge F = 10000000000LL;

// In grid units lo is a lower bound and hi is a *strict* upper bound.
// The original total tends to 1 from below. Subtraction of a bin uses
// opposite endpoints. A new prime must leave at least its own size.
struct Span {
    int lo, hi;
    constexpr Span remove(int i) const { return {lo - (i+1), hi - i}; }
    constexpr int last(int previous) const {
        const int h = (hi - 1) / 2;
        return previous < h ? previous : h;
    }
};

template<class... Indices>
inline bool transfers(Indices... entries) {
    const int lower[] = {entries...};
    return covered(static_cast<int>(sizeof...(entries)), lower);
}

// Test D on upper endpoints. The last three constraints reduce exactly
// to 2n+b <= 482, b <= 127, 2n+3b <= 709. In particular 4(n+b) <= 1191.
inline bool fits(int n, int b) {
    return b <= 127 && 2*n+b <= 482 && 2*n+3*b <= 709;
}

// 'left' is the sum of the still unassigned entries. Positivity makes
// a violated partial assignment impossible to repair. Try large bins first.
inline bool assign(const int* u, int left, int m, int n, int b) {
    if (m + left <= 468 || fits(n + left, b)) return true;
    const int x = *u;
    if (x == left) return fits(n, b + x);
    return (m+x <= 468 && assign(u+1, left-x, m+x, n, b))
        || (fits(n+x, b) && assign(u+1, left-x, m, n+x, b))
        || (fits(n, b+x) && assign(u+1, left-x, m, n, b+x));
}

template<class... Indices>
inline bool testD(Indices... upper) {
    const int total = (upper + ...);
    if (total <= 468) return true;
    if (total > 468 + 1191/4) return false;
    int u[] = {upper...};
    for (int j = 1; j < static_cast<int>(sizeof...(upper)); ++j) {
        const int x = u[j];
        int k = j;
        while (k && u[k-1] < x) {
            u[k] = u[k-1];
            --k;
        }
        u[k] = x;
    }
    if (u[0] > 468 || u[1] > 241) return false;
    return assign(u, total, 0, 0, 0);
}

constexpr Charge up(Charge num, Charge den) {
    return (num + den - 1) / den;
}

struct Bounds {
    Charge inverse[M+1]{}, tail[M+1]{}, terminal[M+1]{};
    constexpr Bounds() {
        for (int i = W; i <= M; ++i) {
            inverse[i] = up(F*M, i);
            tail[i] = up(F*M*71, 125*i); // 0.568 = 71/125
            // Here i is the UPPER bin endpoint of the last cutoff.
            terminal[i] = up(F*M*(i-W)*(i-W), 2*i*W*W);
        }
    }
};
inline constexpr Bounds bounds{};

inline Charge density(Span v, int z) {
    const Charge initial = bounds.inverse[v.lo > z ? v.lo : z];
    const Charge tail = bounds.tail[z];
    return initial > tail ? initial : tail;
}

// Integrate a single prime bin with its ordering half, rounding once.
// A missing predecessor starts a new descending chain.
inline Charge integrate(Charge x, int i, int previous = -1) {
    return up(100*x, (100*i+47) * (1 + (i == previous)));
}
inline Charge product(Charge x, Charge y) {
    return up(x, 100000) * up(y, 100000);
}
inline Charge jacobian(Charge x, int a) {
    return up(x*(a+1), M);
}

struct Fixed { int p, q, r, s; };

// Two extractions from a positive term, entered only after D(P,z).
// For a direct expansion all four entries are primes, so that adding
// one gives their upper endpoints in the optional last test D(P,f,g,g).
template<bool direct>
inline Charge refine(Fixed P, Span v, int z, Charge cap) {
    Charge sum = 0;
    const int end = v.last(z);
    for (int f = W; f <= end; ++f) {
        const Span q = v.remove(f);
        if (transfers(P.p,P.q,P.r,P.s,f,q.lo)) continue;
        Charge inner = 0;
        bool try_last = direct;
        const int last = q.last(f);
        for (int g = W; g <= last; ++g) {
            const Span r = q.remove(g);
            if (transfers(P.p,P.q,P.r,P.s,f,g,r.lo)) continue;
            Charge cost = density(r, g);
            if constexpr (direct) {
                if (try_last && bounds.terminal[g+1] < cost) {
                    // Once D fails, increasing g cannot restore it.
                    try_last = testD(P.p+1,P.q+1,P.r+1,P.s+1,f+1,g+1,g+1);
                    if (try_last) cost = bounds.terminal[g+1];
                }
            }
            inner += integrate(cost, g, f);
        }
        sum += integrate(inner, f, z);
        if (sum >= cap) return cap;
    }
    return sum;
}

// The late reversal is legal because f+q=e on the restricted region.
// Keep the q density outside the g sum. Round the product, then the f
// integral, then the change from da/a to da, separately for each f.
inline Charge expand_then_flip(int a, int b, int c, int d, Span e, Charge cap) {
    Charge sum = 0;
    const int end = e.last(d);
    for (int f = W; f <= end; ++f) {
        const Span q = e.remove(f);
        if (transfers(a,b,c,d,f,q.lo)) continue;
        ++late_reversals;
        Charge inner = 0;
        for (int g = W; g <= a/2; ++g) {
            const Span rest = Span{a,a+1}.remove(g);
            if (!transfers(b,c,d,f,q.lo,g,rest.lo))
                inner += integrate(density(rest,g), g);
        }
        sum += jacobian(integrate(product(inner,density(q,f)), f, d), a);
        if (sum >= cap) return cap;
    }
    return sum;
}

inline Charge direct_sum(int a, int b, int c, Span y) {
    Charge sum = 0;
    const int end = y.last(c);
    // Both predicates in these flags are downward closed in d.
    bool two_steps = true, one_step = true;
    for (int d = W; d <= end; ++d) {
        const Span e = y.remove(d);
        if (transfers(a,b,c,d,e.lo)) continue;
        Charge cost = density(e,d);
        if (two_steps) two_steps = testD(a+1,b+1,c+1,d+1,d+1);
        if (two_steps) {
            cost = refine<true>({a,b,c,d}, e, d, cost);
        } else {
            if (one_step) one_step = testD(a+1,b+1,c+1,d+1);
            if (one_step && testD(b+1,c+1,d+1,e.hi))
                cost = expand_then_flip(a,b,c,d,e,cost);
        }
        sum += integrate(cost, d, c);
    }
    return sum;
}

// First reversal, using the paper's d for the prime extracted from a.
// Here both densities are inside the d sum. The d bin starts a fresh
// chain. Round the Jacobian on each integrated product before summing.
inline Charge flip_sum(int a, int b, int c, Span y, Charge cap) {
    ++reversals;
    Charge sum = 0;
    bool try_e = true;
    for (int d = W; d <= a/2; ++d) {
        const Span e = Span{a,a+1}.remove(d);
        if (transfers(y.lo,b,c,d,e.lo)) continue;
        Charge y_cost = density(y,c), e_cost = density(e,d);
        if (try_e) try_e = testD(y.hi,b+1,c+1,d+1,d+1);
        if (try_e)
            e_cost = refine<false>({y.lo,b,c,d},e,d,e_cost);
        else if (testD(b+1,c+1,d+1,e.hi,c+1))
            y_cost = refine<false>({b,c,d,e.lo},y,c,y_cost);
        sum += jacobian(integrate(product(y_cost,e_cost), d), a);
        if (sum >= cap) return cap;
    }
    return sum;
}

inline Charge negative_triple(int a, int b, int c, Span y) {
    if (transfers(a,b,c,y.lo)) return 0;
    constexpr Charge uncapped = 1LL << 60; // above 6000 F
    const bool entire_direct = testD(a+1,b+1,c+1);
    const bool entire_reverse = a+b >= M/2;
    if (entire_reverse && !entire_direct) return flip_sum(a,b,c,y,uncapped);
    const Charge first = direct_sum(a,b,c,y);
    if (entire_reverse) return first ? flip_sum(a,b,c,y,first) : 0;
    if (entire_direct) return first;
    // Split at a+b=1/2. The two full-box bounds pay for different
    // restricted terms and must be ADDED, even when the first is zero.
    return first + flip_sum(a,b,c,y,uncapped);
}

inline Charge positive_pair(int a, int b, Span v) {
    if (transfers(a,b,v.lo)) return 0;
    const Charge cap = density(v,b);
    if (2*(b+1) > 482) return cap;
    Charge sum = 0;
    const int end = v.last(b);
    for (int c = W; c <= end; ++c) {
        sum += integrate(negative_triple(a,b,c,v.remove(c)), c, b);
        if (sum >= cap) return cap;
    }
    return sum;
}
} // namespace buchstab

inline long long row(int index, bool progress=false) {
    namespace bs = buchstab;
    const bs::Span remainder = bs::Span{bs::M,bs::M}.remove(index);
    bs::Charge sum = 0;
    const int end = remainder.last(index);
    for (int b = bs::W; b <= end; ++b) {
        const bs::Charge pair = bs::positive_pair(index,b,remainder.remove(b));
        // Round b (including the b=a ordering half), then a, for EACH pair.
        sum += bs::integrate(bs::integrate(pair,b,index),index);
        if(progress && ((b-bs::W+1)%10==0 || b==end)) {
            std::fprintf(stderr,"Row %d, second index %d/%d, partial %lld\n",index,b,end,sum);
            std::fflush(stderr);
        }
    }
    return sum;
}
} // namespace independent
