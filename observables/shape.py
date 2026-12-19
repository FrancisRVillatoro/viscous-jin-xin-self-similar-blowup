#!/usr/bin/env python3
"""Enclose full-line profile and current diagnostics. See README.md for proof."""
import csv
import sys
from fractions import Fraction as Q
from math import isqrt, lcm
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "certificate" / "data"
R, d, N, S = 24, 16, 24, 10**50
rho = Q(1, 10**24)
B = 4*d*d*S                  # common scale for f, K and K'
A = lcm(*range(1, 2*N+6))    # denominator for integrated squares
TOL = B//10**8               # tolerance for maxima


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def up(a, b):
    return -((-a)//b)


def step(m, start, error):
    """Polynomial model on x = d*r - m in [0,1], with a supremum error."""
    f, h, p = ([v] for v in start)
    square = [0]*(2*N+1)
    for i in range(N+1):
        square[2*i] += f[i]**2
        for j in range(i):
            square[i+j] += 2*f[i]*f[j]
        if not m:
            p[i] = square[i]//(S*(4+i))
        if i < N:
            f.append((m*f[i]+(f[i-1] if i else 0)+2*d*(p[i]-h[i]))//(2*d*d*(i+1)))
            h.append(-f[i]//(d*(i+1)))
            p.append((square[i]-S*(4+i)*p[i])//(S*m*(i+1)) if m else 0)

    # Full residuals, including every coefficient above degree N.
    # Padding makes the coefficient at index -1 zero in all shifted terms.
    for a in f, h, p:
        a.extend([0, 0])
    df = dh = 0
    for i in range(N+2):
        df += abs(2*d*d*(i+1)*f[i+1]-m*f[i]-f[i-1]+2*d*(h[i]-p[i]))
        dh += abs(d*(i+1)*h[i+1]+f[i])
        square[i] -= S*((4+i)*p[i]+m*(i+1)*p[i+1])
    delta = max(up(df, 2*d*d), up(dh, d), up(sum(map(abs, square)), S*(m or 4)))
    size = sum(map(abs, f))
    if not m:
        check(2*size <= S, "central contraction")
        error = 2*(error+delta)
    else:
        L = max(up(m+1+4*d, 2*d*d), up(5*S+2*size, m*S))
        check(L <= 6, "local Lipschitz constant")
        error = 3**L*(error+delta)
    check(error*10**12 < S, "continuation tube")

    k = [2*d*h[i]-m*f[i]-f[i-1] for i in range(N+3)]
    fp = [2*d*v-u for v, u in zip(p, k)]
    z = [-6*d*d*f[i]-m*fp[i]-fp[i-1] for i in range(N+3)]
    models = ([4*d*d*v for v in f], [2*d*v for v in k], z)
    return list(map(sum, (f, h, p))), error, models


def peak(poly, e, lower):
    """Maximize |poly| using the linear interpolation error on dyadic cells."""
    curvature = sum(i*(i-1)*abs(v) for i, v in enumerate(poly))
    e += len(poly)            # Horner floors at a single point
    stack = [(0, 1, abs(poly[0]), abs(sum(poly)))]
    while stack:
        i, n, left, right = stack.pop()
        value = max(left, right)
        lower = max(lower, value-e)
        if value+e+up(curvature, 8*n*n) <= lower+TOL:
            continue
        check(n < 2**30, "peak subdivision")
        mid = 0
        for c in reversed(poly):
            mid = c + mid*(2*i+1)//(2*n)
        stack.extend([(2*i, 2*n, left, abs(mid)), (2*i+1, 2*n, abs(mid), right)])
    return lower


def interior(nodes):
    totals, errors, maxima = [0]*3, [0]*3, [0]*2
    for ray in (0, 3):
        for m in range(d*R):
            if m % (d//4) == 0:
                if not m:
                    a, b = nodes[0]
                    check(abs(a) <= 1, "central data")
                    start = (a if ray == 0 else -a, a*a/4-b, 0)
                else:
                    start = nodes[4*m//d][ray:ray+3]
                start = [int(v*S) for v in start]
                error = int(2*rho*S)+1
            start, error, models = step(m, start, error)
            for k, poly in enumerate(models):
                e = (1, 13, 170)[k]*4*d*d*error
                if k < 2:
                    maxima[k] = peak(poly, e, maxima[k])
                totals[k] += sum(a*b*(A//(i+j+1)) for i, a in enumerate(poly)
                                 for j, b in enumerate(poly))
                errors[k] += e*(2*sum(map(abs, poly))+e)
    intervals = [(Q(s-A*e, A*d*B*B), Q(s+A*e, A*d*B*B))
                 for s, e in zip(totals, errors)]
    return intervals + [(Q(v, B), Q(v+TOL, B)) for v in maxima]


def tail(h, p):
    """Affine comparison in y = (R/r)^2, followed by two energy bounds."""
    C = Q(9, 4)
    h0, h1, p0, p1 = h-rho, h+rho, p-rho, p+rho
    check(min(h0, p0) > 0, "positive terminal nodes")
    b_hi = (2*(h1+C)**2+20*C)/R**2
    c_hi = (R**2*p1+6*h1+4*b_hi)/(R**2+14)
    check(0 < c_hi <= c_hi+b_hi <= C, "upper barrier")
    c_lo = b_lo = Q(0)
    if h0 > C and 2*(h0-C)**2 > 6*C:
        b_lo = (2*(h0-C)**2-6*C)/(R**2+22)
        c_lo = (R**2*p0+6*h0+4*b_lo)/(R**2+14)

    def integral(c, slope):
        return Q(R, 7)*(c*c+4*c*slope/9+8*slope*slope/99)

    low, high = max(Q(0), h0-c_hi-b_hi), h1+c_hi+b_hi
    curr = (integral(c_lo, b_lo), integral(c_hi, b_hi))
    return [(4*low**2/(5*R), 4*high**2/(5*R)), curr,
            (c_lo**4/(4*curr[1]), (2*c_hi*c_hi+2*high**4/(11*R**3))/(R-2)),
            (Q(0), 2*high/R), (Q(0), c_hi+b_hi)]


def bounds(name):
    lines = (DATA/name/"nodes.txt").read_text().splitlines()
    nodes = [list(map(Q, line.split())) for line in lines]
    check(list(map(len, nodes)) == [2]+[6]*96, "node dimensions")
    result = interior(nodes)
    for j in (1, 4):
        extra = tail(*nodes[-1][j:j+2])
        for i in range(3):
            result[i] = tuple(x+y for x, y in zip(result[i], extra[i]))
        for i in (3, 4):
            check(extra[i][1] < result[i][0], "peak lies inside")
    check(all(0 < a <= b for a, b in result), "positive ordered bounds")
    _, (k0, k1), (z0, z1), _, (m0, m1) = result
    D2 = (k0*z0/m1**4, k1*z1/m0**4)
    power = (4*z0/(4*z0+7*k1), 4*z1/(4*z1+7*k0))
    return result + [D2, power]


def display(x, upper, root):
    scale = 10**9
    y = x*scale**(2 if root else 1)
    n = y.numerator//y.denominator
    if root:
        n = isqrt(n)
    if upper and (n*n if root else n) < y:
        n += 1
    return f"{n//scale}.{n%scale:09d}"


if __name__ == "__main__":
    ref, odd = map(bounds, ("reference", "odd"))
    check(odd[5][0] > 4*ref[5][1], "D(odd) > 2 D(reference)")
    check(odd[6][0] > ref[6][1], "power separation")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["profile", "quantity", "lower", "upper"])
    labels = ["F_L2_squared", "K_L2_squared", "Kprime_L2_squared",
              "F_sup", "K_sup", "D", "power"]
    for name, result in (("reference", ref), ("odd", odd)):
        for label, (a, b) in zip(labels, result):
            out.writerow([name, label, display(a, False, label == "D"),
                          display(b, True, label == "D")])
