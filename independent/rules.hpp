#pragma once

#include <cstdio>
#include <cstdlib>
#include <vector>

namespace independent {

// The search is only a source of candidate rows and weights.
bool propose(int n, const int* a, int K[5][5], int weights[5]);
inline thread_local unsigned long long g_checked = 0, tri_checked = 0;

namespace rules_detail {

constexpr int grid = 936, lower = 28, max_d = 6;
constexpr int last_x = grid / 3, last_y = (grid - lower) / 2;
constexpr int smaller(int x, int y) { return x < y ? x : y; }
constexpr int larger(int x, int y) { return x > y ? x : y; }

// Section 4. A square starts at (u,v)/(5M). Use 1000M as denominator
// throughout, so all endpoints, halves and fifths below are exact.
inline bool square(int u, int v) {
    constexpr int unit = 1000 * grid;
    constexpr int tau = (unit / 200) * 97;
    constexpr int delta = unit - 2 * tau;
    constexpr int step = unit / (5 * grid);
    const int l = step * u, m = step * v;
    const int H = l + step, J = m + step;
    if (l > J || l + 2*m > unit) return true; // No ordered triple.
    if (m > tau) return true;
    if (H < (unit / 3000) * 187 && unit - l - 2*m < delta) return true;
    if (8*m <= 5*tau || J >= tau) return false;

    const int R = tau - m;
    const int D = larger(H - delta, R);
    const int V = smaller(tau - 2*J/5, 3*tau/2 - J);
    const int a = larger(H - 3*delta, 3*R - 2*l);
    const int b = larger(-delta, R - l);
    const int c = larger(2*H/5 - 2*delta, 2*R - 8*l/5);
    const int e = larger(H - 2*delta, 2*R - l);
    // H >= 28*1000, so k <= 17. D is positive in this branch.
    for (int k = 1; (k-1)*H < tau && k*D < V; ++k) {
        if (tau + k*a < V || tau + k*b < V ||
            (tau + k*c < V && tau/2 + k*e < V)) return true;
    }
    return false;
}

// For each sorted corner (x,y), store the number of consecutive passing
// deficits starting at zero. The third lower sum is determined by x,y,d.
inline unsigned char passing[last_x+1][last_y+1] = {};

inline void build_triangles() {
    constexpr int radius = 5 * max_d;
    constexpr int rows = 5*(last_x - lower) + radius + 1;
    constexpr int pitch = 5*(last_y - lower) + radius + 1;
    std::vector<signed char> seen(rows * pitch, 0);
    int squares = 0, entries = 0;
    for (int x = lower; x <= last_x; ++x) {
        for (int y = x; x + 2*y <= grid; ++y) {
            int first_bad = radius + 1;
            for (int i = 0; i <= radius; ++i) {
                const int base = (5*(x - lower) + i)*pitch + 5*(y - lower);
                for (int j = 0; j <= radius - i; ++j) {
                    signed char& result = seen[base + j];
                    if (!result) {
                        result = square(5*x + i, 5*y + j) ? 1 : -1;
                        ++squares;
                    }
                    if (result < 0) first_bad = smaller(first_bad, i + j);
                }
            }
            // All squares including the far edge must pass, i.e. 5d < first_bad.
            passing[x][y] = static_cast<unsigned char>((first_bad + 4) / 5);
            entries += max_d + 1;
        }
    }
    if (squares != 1591606 || entries != 426433) {
        std::fprintf(stderr, "Unexpected trilinear coverage: %d squares, %d entries\n",
                     squares, entries);
        std::abort();
    }
}

// Sort the three group sums using the fact that p <= q.
inline bool triangle(int p, int q, int r, int d) {
    const int x = smaller(p, r), y = smaller(q, larger(p, r));
    return d < passing[x][y];
}

inline bool trilinear(int n, const int* a, int d) {
    if (d > max_d) return false;
    if (n == 3) return d < passing[a[0]][a[1]];
    const int total = grid - d;
    // Two singletons and their complement (6 or 10 partitions).
    for (int j = n-1; j >= 1; --j) {
        for (int i = 0; i < j; ++i) {
            if (triangle(a[i], a[j], total - a[i] - a[j], d)) return true;
        }
    }
    if (n == 4) return false;
    // Fix a singleton s. Pair the first remaining index i with each
    // possible partner j, leaving the other pair determined (5*3 choices).
    for (int s = 0; s < 5; ++s) {
        const int i = s == 0 ? 1 : 0;
        for (int j = i+1; j < 5; ++j) {
            if (j == s) continue;
            const int pair = a[i] + a[j], other = total - a[s] - pair;
            if (triangle(smaller(pair, other), larger(pair, other), a[s], d))
                return true;
        }
    }
    return false;
}

// Sections 2 and 8. For t = K.a, the argument of f is 25t/11349.
// At t >= ceil(11349/25) the score is identically one.
constexpr int Q = 10000000, denominator = 11349;
constexpr int saturation = (denominator + 24) / 25;
inline int price[saturation + 1] = {};

inline void build_prices() {
    for (int t = 0; t <= saturation; ++t) {
        const int p = 25*t, q = denominator;
        int num, den;
        if (2*p < q) {
            num = 0;
            den = 1;
        } else if (8*p < 5*q) {
            num = p;
            den = 2*q - p;
        } else if (6*p < 5*q) {
            num = 3*p;
            den = 5*q - 2*p;
        } else if (p < q) {
            num = q;
            den = 3*q - 2*p;
        } else {
            num = den = 1;
        }
        if (den <= 0 || num < 0 || num > den) std::abort();
        const long long scaled = 1LL * Q * num;
        const long long floor = scaled / den;
        if (floor*den > scaled || (floor+1)*den <= scaled) std::abort();
        price[t] = static_cast<int>(floor);
    }
}

[[noreturn]] inline void bad_witness(int n, const int* a, const int K[5][5],
                                     const int* w, const char* reason) {
    std::fprintf(stderr, "Rejected G proposal (%s) for", reason);
    for (int j = 0; j < n; ++j) std::fprintf(stderr, " %d", a[j]);
    for (int i = 0; i < n; ++i) {
        std::fprintf(stderr, "\n  weight %d, powers", w[i]);
        for (int j = 0; j < n; ++j) std::fprintf(stderr, " %d", K[i][j]);
    }
    std::fputc('\n', stderr);
    std::abort();
}

inline void verify_g(int n, const int* a, const int K[5][5], const int* w) {
    long long loads[5] = {}, score = 0;
    for (int i = 0; i < n; ++i) {
        if (w[i] < 0 || w[i] > 11000000)
            bad_witness(n, a, K, w, "weight out of bounds");
        int t = 0;
        for (int j = 0; j < n; ++j) {
            const int power = K[i][j];
            if (power < 0 || power > 32)
                bad_witness(n, a, K, w, "power out of bounds");
            t += power * a[j];
            loads[j] += 1LL * w[i] * power;
        }
        if (w[i] && !t) bad_witness(n, a, K, w, "empty monomial");
        score += 1LL * w[i] * price[smaller(t, saturation)];
    }
    long long peak = 0;
    for (int j = 0; j < n; ++j) if (loads[j] > peak) peak = loads[j];
    // 2Q * peak <= 2 * 10^7 * 5 * 32 * 11 * 10^6 < 2^63.
    if (score <= 2LL * Q * peak)
        bad_witness(n, a, K, w, "strict integer inequality failed");
}

} // namespace rules_detail

// Initialize once before parallel classification.
inline void init_rules() {
    rules_detail::build_triangles();
    rules_detail::build_prices();
}

// Caller supplies 3..5 sorted lower indices >= 28, sum = 936-deficit,
// after excluding an empty region (negative deficit).
inline bool accepted(int n, const int* a, int deficit) {
    if (rules_detail::trilinear(n, a, deficit)) {
        ++tri_checked;
        return true;
    }
    int K[5][5] = {}, weights[5] = {};
    if (!propose(n, a, K, weights)) return false;
    rules_detail::verify_g(n, a, K, weights);
    ++g_checked;
    return true;
}

} // namespace independent
