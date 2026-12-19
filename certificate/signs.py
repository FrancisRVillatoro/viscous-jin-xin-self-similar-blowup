"""Real-interval sign checks on the right half-line of the odd profile.

All interval endpoints use arbitrary-length integers in units of 2^-200.
The adjoint row has no rescaling. Check the full residual in x on each panel.
"""

import csv
import math
from itertools import zip_longest

from stationary import BASE, U, Q, ceil_div, approximate, bound, require

nodes = [list(map(Q, line.split()))
         for line in (BASE/'odd/nodes.txt').read_text().splitlines()]


def mesh():
    # Build fresh profile models on the right, with a reset every quarter unit.
    for i in range(88, 2, -1):
        d = next(k for k in (16, 32, 64, 128, 256) if k*i > 512)
        vals = [int(v*U) for v in nodes[i][:3]]
        e = ceil_div(U, 10**24)+1
        for m in range(i*d//4, (i-1)*d//4, -1):
            y = approximate(vals, m, d)
            e = bound(y, m, d, e)
            yield m, d, y[0], e
            vals = list(map(sum, y))


def add(*w):
    return sum(u[0] for u in w), sum(u[1] for u in w)


def scale(x, n, d=1):
    a, b = x if n >= 0 else x[::-1]
    return a*n//d, ceil_div(b*n, d)


def prod(x, y):
    v = [s*t for s in x for t in y]
    return min(v)//U, ceil_div(max(v), U)


def conv(x, y, n):
    return add(*(prod(z, y[n-j]) for j, z in enumerate(x[:n+1])))


def central(l, k, c):
    """Regular column c at r=1/2 for the exact rational parameter l/k."""
    err = ceil_div(U, 10**26)+1
    b = int(nodes[0][1]*U)
    F = [(0, 0), scale((b-err, b+err), 1, 2)]
    p = [(U*(1-c),)*2, (U*c//2,)*2]
    j = [(0, 0)]
    q = [(-c*U,)*2]
    degree = 150
    for n in range(1, degree+1):
        j.append(scale(conv(F, p, n), 2*k, k*(4+n)+2*l))
        q.append(scale(p[n-1], -k-l, 2*k*n))
        if n < degree:
            P = scale(conv(F, F, n), 1, n+4)
            F.append(scale(add(scale(P, 4*n), scale(F[n-1], n+2)), 1, 8*n*(n+1)))
            p.append(scale(add(scale(j[n], 4*n*k), scale(p[n-1], (n+2)*k+2*l)),
                           1, 8*n*(n+1)*k))
    T = ceil_div(8*1300*5**(degree+1)*8*U, 3*8**(degree+1))
    return [add(*s, (-T, T)) for s in (p, q, j)]


def polynomial(z, m, d, f, l, k, order=29):
    a, b, c = [[i] for i in z]
    for n in range(order):
        w = sum(f[i]*c[n-i] for i in range(min(n+1, len(f))))
        am, bm, cm = [v[n-1] if n else 0 for v in (a, b, c)]
        a.append((n*a[n]+2*w//U-((l+k)*(m*b[n]-bm))//(d*k))//(m*(n+1)))
        b.append((bm-m*b[n]-2*d*a[n])//(2*d*d*(n+1)))
        c.append((2*d*(m*a[n]-am)+(2*d*d*n-m*m)*c[n]+2*m*cm-(c[n-2] if n > 1 else 0)
                  -(2*d*d*(4*k+2*l)*c[n])//k)//(2*d*d*m*(n+1)))
    return a, b, c


def step(z, E, m, d, f, e, V, l, k):
    a, b, c = polynomial(z, m, d, f, l, k)

    def term(x, factor, j=0, deriv=False):
        if deriv:
            return [0]*j+[x[i]*factor*i for i in range(1, len(x))]
        return [0]*j+[factor*i for i in x]

    def norm(*terms):
        return sum(abs(sum(g)) for g in zip_longest(*terms, fillvalue=0))

    # Integer residuals after clearing all denominators.
    h = 2*d*d
    da = norm(term(a, d*k*m*U, 0, True), term(a, -d*k*U, 1, True), term(b, U*m*(l+k)),
              term(b, -U*(l+k), 1), *(term(c, -2*d*k*y, i) for i, y in enumerate(f)))
    db = norm(term(b, h, 0, True), term(a, 2*d), term(b, m), term(b, -1, 1))
    dc = norm(term(c, m*h*k, 0, True), term(c, -h*k, 1, True), term(a, -2*d*m*k),
              term(a, 2*d*k, 1), term(c, m*m*k+(4*k+2*l)*h), term(c, -2*m*k, 1),
              term(c, k, 2))
    E += (2*ceil_div(da+2*e*d*k*sum(map(abs, c)), d*k*U*(m-1))
          + 2*ceil_div(db, h)+V*ceil_div(dc, k*h*(m-1)))

    # Logarithmic norm bound on this panel.
    p = ceil_div((2*k+l)*U, k)
    q = (ceil_div(abs(V*V*U*m+8*d*f[0]), 2*m*V)
         + ceil_div(4*d*(m*(e+sum(map(abs, f[1:])))+abs(f[0])), m*V*(m-1)))
    r = (m-1)*U//d
    u = math.isqrt(r*r+4*(p*p+q*q))+1-r
    v = 4*d*U
    require(0 <= u < v, 'exponential bound')
    E = ceil_div(E*(2*(v+u)*(3*v-u)+3*u*u), 2*v*(3*v-u))
    return list(map(sum, (a, b, c))), E


def value(x, col, panels):
    t = Q(x)
    l, k = t.numerator, t.denominator
    require(0 < t < 1, 'real endpoint')
    y = central(l, k, col)
    z, E, V = [U, 0, 0], 0, 2
    for m, d, f, e in panels:
        v = 5 if 2*d < m <= 6*d else 2
        if v > V:
            E = ceil_div(E*v, V)
        V = v
        if m == 14*d:
            E += ceil_div((2+V)*(abs(z[0])+E), 2*10**19)
        z, E = step(z, E, m, d, f, e, V, l, k)
    return add(*(prod((a-ceil_div(E, w), a+ceil_div(E, w)), b)
                 for a, b, w in zip(z, y, (2, 2, V))))


def main():
    panels = list(mesh())
    require(len(panels) == 736, 'mesh')
    lines = []
    for col, lo, hi in ((1, '0.49941611519664', '0.49941611519665'),
                        (0, '0.99995189923960', '0.99995189923961')):
        require(Q(hi)-Q(lo) == Q(1, 10**14), 'interval width')
        for x, sign in [(lo, 1 if col else -1), (hi, -1 if col else 1)]:
            a, b = value(x, col, panels)
            require(a <= b and min(a*sign, b*sign) > 0, 'sign')
            lines.append([col, x, a, b, sign])
            require(2*abs(a+b) > 4*(b-a) > 0, 'insufficient sign margin')
            print('Right half-line, column', col, x, 'sign', sign,
                  'floor of |midpoint|/radius', abs(a+b)//(b-a))
    with open('signs.csv', 'w', newline='') as file:
        writer = csv.writer(file, lineterminator='\n')
        writer.writerow(['col', 'lambda', 'lower_U', 'upper_U', 'sign'])
        writer.writerows(lines)
    print('SIGNS_OK')


if __name__ == '__main__':
    main()
