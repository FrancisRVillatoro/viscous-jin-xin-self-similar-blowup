#ifndef EVANS_CENTER_HPP
#define EVANS_CENTER_HPP

// Regular columns at x = 2r = 1. The recurrence eliminates H and q.
// Euclidean disks include the residual of each rounded quotient.
#include <array>
#include <cstdlib>
#include <limits>

namespace center {
using I = __int128;
static_assert(std::numeric_limits<I>::digits == 127);
static_assert(std::numeric_limits<long long>::digits >= 63);
constexpr int N = 105;
constexpr I Q = I(1) << 54;
constexpr I T = I(1) << 24;
constexpr I base10 = 100000000000000000LL;

inline void require(bool condition) { if (!condition) std::abort(); }
inline I mag(I x) { return x < 0 ? -x : x; }
inline I ceil_ratio(I a, I b) {
    require(a >= 0 && b > 0);
    return (a + b - 1) / b;
}
inline I nearest(I a, I b) {
    require(b > 0);
    const I n = (mag(a) + b/2) / b;
    return a < 0 ? -n : n;
}

// Floor of the square root by extraction of bit pairs.
inline I floor_sqrt(I n) {
    require(n >= 0);
    I r = 0, bit = I(1) << 126;
    while (bit > n) bit >>= 2;
    while (bit) {
        if (n >= r + bit) {
            n -= r + bit;
            r = (r >> 1) + bit;
        } else {
            r >>= 1;
        }
        bit >>= 2;
    }
    return r;
}
inline I modulus(I x, I y) {
    if (!x || !y) return mag(x) + mag(y);
    return 1 + floor_sqrt(x*x + y*y - 1);
}
struct D {
    I x, y, e;
};
inline D disk(I x, I y, I e) {
    require(e >= 0 && mag(x) + mag(y) + e < (I(1) << 62));
    return {x, y, e};
}
inline D add(D a, D b) {
    return disk(a.x + b.x, a.y + b.y, a.e + b.e);
}
// Exact positive denominator. The numerator may use another scale.
inline D divide(I x, I y, I e, I d) {
    const I u = nearest(x, d), v = nearest(y, d);
    const I residual = mag(x - d*u) + mag(y - d*v);
    return disk(u, v, ceil_ratio(e + residual, d));
}
using Series = std::array<D, N+1>;

// The first center is real. Use the 1-norm to bound the
// error contribution due to the profile radius.
inline D product(const Series& f, const Series& p, int n, I divisor) {
    I x = 0, y = 0, e = 0;
    for (int k = 0; k <= n; ++k) {
        const D a = f[k], b = p[n-k];
        require(a.y == 0 && mag(a.x) + a.e < Q);
        x += a.x*b.x;
        y += a.x*b.y;
        e += mag(a.x)*b.e + a.e*(mag(b.x) + mag(b.y) + b.e);
    }
    return divide(x, y, e, Q*divisor);
}

// region.py checks the decimal centers within a radius of 10^-17.
inline Series profile(int which) {
    const int sign = which == 1 ? -1 : 1;
    const I a = sign*I(9816808366471416LL);
    const I b = which == 2 ? -21814006800071274LL : -10939073260086917LL;
    Series f{};
    f[0] = which == 2 ? D{} : divide(a*Q, 0, Q, base10);
    f[1] = divide(b*Q, 0, Q, 2*base10);
    for (int n = 1; n < N; ++n) {
        const D p = product(f, f, n, n+4), h = f[n-1];
        f[n+1] = divide(4*n*p.x + (n+2)*h.x, 0,
                         4*n*p.e + (n+2)*h.e, 8*n*(n+1));
    }
    return f;
}

// j_n = 64 (f psi)_n / (a + ib + delta), |delta| <= 2.
// For a rounded center z, the error numerator includes the residual
// |64 p - (a+ib)z|_1 and 2 |z|. Round the denominator down.
inline D flux(D p, I a, I b) {
    const I d = a*a + b*b;
    const I x = nearest(64*(a*p.x + b*p.y), d);
    const I y = nearest(64*(a*p.y - b*p.x), d);
    const I defect = mag(64*p.x - a*x + b*y) + mag(64*p.y - b*x - a*y);
    const I lower = floor_sqrt(d*T*T) - 2*T;
    return disk(x, y, ceil_ratio((64*p.e + defect + 2*modulus(x, y))*T, lower));
}

// (h*u + (a + ib + epsilon)*v) / d, with |epsilon| <= 1.
inline D combine(I h, D u, I a, I b, D v, I d) {
    const I coef = modulus(a*T, b*T);
    const I e = mag(h)*u.e + ceil_ratio(coef*v.e, T) + modulus(v.x, v.y) + v.e;
    return divide(h*u.x + a*v.x - b*v.y, h*u.y + b*v.x + a*v.y, e, d);
}

inline void column(const Series& f, int sign, int c, I re, I im, long long out[3][3]) {
    Series p{};
    p[0] = disk((1-c)*Q, 0, 0);
    p[1] = disk(sign*c*(Q/2), 0, 0);
    D total[3]{};
    for (int n = 0; n <= N; ++n) {
        const D j = flux(product(f, p, n, 1), 32*(n+4) + 2*re, 2*im);
        const D q = n == 0 ? add(j, disk(-sign*c*Q, 0, 0))
                           : combine(0, D{}, -32-re, -im, p[n-1], 64*n);
        if (n > 0 && n < N) {
            p[n+1] = combine(64*n, j, 16*(n+2)+re, im, p[n-1], 128*n*(n+1));
        }
        total[0] = add(total[0], p[n]);
        total[1] = add(total[1], q);
        total[2] = add(total[2], j);
    }
    // Cauchy tail per entry: 8*1300*(5/8)^106/(3/8) < 1/Q.
    for (int i = 0; i < 3; ++i) {
        const D s = total[i];
        const D t = divide(s.x, s.y, s.e+1, 64);
        out[i][0] = static_cast<long long>(t.x);
        out[i][1] = static_cast<long long>(t.y);
        out[i][2] = static_cast<long long>(t.e);
    }
}
} // namespace center

// Cases 0,1,2: reference right, reference left, odd profile right.
// |32 lambda - (re+i im)| <= 1. Output [column][psi,q,j][re,im,radius]
// in units of 2^-48. The second column has physical slope +1.
inline void regular_columns(int which, int re, int im, long long out[2][3][3]) {
    center::require(0 <= which && which <= 2 && -2 <= re && re <= 144
                       && 0 <= im && im <= 1712);
    static const center::Series profiles[3] = {
        center::profile(0), center::profile(1), center::profile(2)
    };
    for (int c = 0; c < 2; ++c)
        center::column(profiles[which], which == 1 ? -1 : 1, c, re, im, out[c]);
}
#endif
