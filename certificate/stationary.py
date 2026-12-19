"""Certify the exterior graph, both shooting systems and all profile panels.

Each shooting calculation uses 418 steps, 72 decimal places and columns
scaled by the input radius. Directed Horner evaluation on dyadic intervals
bounds the four norms. The panel test uses nodal radius 10^-24 and fresh
degree-24 models in the distance from the right endpoint. Decimal bounds
are rounded up after the exact comparisons.
"""
import csv
import gzip
from fractions import Fraction as Q
from pathlib import Path

BASE = Path(__file__).resolve().parent / "data"


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def ceil_div(a, b):
    require(b > 0, "denominator")
    return -((-a) // b)


def round_up(value, digits):
    num = ceil_div(value.numerator * 10**digits, value.denominator)
    return f"{num}e-{digits}"


def product(u, v):
    w = {}
    for i, a in u.items():
        for j, b in v.items():
            w[i+j] = w.get(i+j, 0) + a*b
    return w


def exterior():
    # Additive encoding of t^n h^i p^j. Degrees in h and p are at most 17,
    # so even triple products fit in base 64.
    h, p, t = 64, 1, 4096
    g = {}
    with (BASE / "graph.csv").open() as file:
        rows = csv.reader(file)
        require(next(rows) == ["n", "i", "j", "c"], "graph header")
        for row in rows:
            n, i, j, a = map(int, row)
            key = n*t + i*h + j*p
            require(0 <= n <= 32 and min(i, j) >= 0 and 1 <= i+j <= 17
                   and a and key not in g, "graph monomial")
            g[key] = a
    require(g.get(h) == 1 and g.get(p) == -1, "linear part of G")
    # Expand 3F without truncation or a recurrence for g_n.
    # F = h-p-G-2t(2t G_t + G + 4p G_p) - 2t (G^2)_h + (8/3) t^2 (G^3)_p.
    r = {h: 3, p: -3}
    for k, a in g.items():
        r[k] = r.get(k, 0) - 3*a
        r[k+t] = r.get(k+t, 0) - 6*(2*(k//t)+1+4*(k%h))*a
    g2 = product(g, g)
    for k, a in g2.items():
        i = (k//h) % 64
        if i:
            r[k+t-h] = r.get(k+t-h, 0) - 6*i*a
    for k, a in product(g2, g).items():
        j = k % h
        if j:
            r[k+2*t-p] = r.get(k+2*t-p, 0) + 8*j*a

    def norm(v, dh=0, dp=0):
        totals = [0]*99
        for k, a in v.items():
            n, remainder = divmod(k, t)
            i, j = divmod(remainder, h)
            if i >= dh and j >= dp:
                totals[n] += abs(a)*i**dh*j**dp*13**(i-dh)*2**(j-dp)
        return sum(Q(x, 576**n) for n, x in enumerate(totals))

    require(all(k >= 33*t or a == 0 for k, a in r.items()), "order of residual")
    residual = norm(r) / 3
    a, b, c = norm(g), norm(g, dh=1), norm(g, dp=1)
    w = Q(61, 4)
    require(a < 16 and b+c < 3, "graph norms")
    require(10+Q(9, 4) < 13 and 1+w*w/288 < 2 and
           (53+w*w/144)/288 < Q(1, 4), "tail invariance")
    require(max(Q(9, 52), w*w/288, (53+w*w/72)/72) < Q(81, 100),
           "exterior contraction")
    require(3 - 2*(b-1) - (w+a)*c/144 > 2, "integration exponent")
    require(residual < Q(114, 10**27) and residual/12 < Q(1, 10**26),
           "exterior error")
    print("Full graph, norm of F <=", round_up(residual, 32),
          "error in f(24) <=", round_up(residual/12, 33))
    return g


# Affine models in variables |v|<=1 with physical increment rho*v.
# The constant and all linear columns use units of 1/S.
S = 10**72
R = S // 10**16


def check_norms(model, m, d, error, odd):
    # Each threshold is in thousandths.
    limits = ((27811, 58645, 61328, 9640100) if odd else
              (27813, 58650, 61349, 9647000))

    def verify(polynomial, divisor, margin, threshold):
        # x in [a/b, (a+1)/b]. Directed Horner evaluation for nonnegative x.
        intervals = [(0, 1)]
        while intervals:
            a, b = intervals.pop()
            lo = hi = 0
            for coef in reversed(polynomial):
                lo = coef + (lo*(a+(lo < 0)))//b
                hi = coef + ceil_div(hi*(a+(hi > 0)), b)
            if 1000*(max(-lo, hi)+margin) >= threshold*divisor*S:
                require(b < 2**20, f"norm threshold {threshold} at {m}/{d}")
                intervals.extend([(2*a, 2*b), (2*a+1, 2*b)])

    def radial(v):
        return [m*u+w for u, w in zip(v+[0], [0]+v)]

    f, h, p = model
    r = m+1
    rf = radial(f)
    fp = [u+2*d*(w-v) for u, v, w in zip(rf, h+[0], p+[0])]
    verify(f, 1, error, limits[0])
    verify(radial(fp), 4*d*d, r*(r+4*d)*error, limits[1])
    verify(rf, 2*d, r*error, limits[2])
    if m >= 14*d:
        verify(radial(radial(rf)), d**3, r**3*error, limits[3])


def step(data, m, d, e, odd):
    # x = dr - m. The first column holds the constant term.
    n = 70 if m == 0 else 52
    end = []
    rf = rh = rp = V = variation = 0
    for j, (f0, h0, p0) in enumerate(data):
        f, h, p = [f0], [h0], [p0]
        if j == 0:
            base = f
            model = (f, h, p)
        # Full convolution for f^2 or 2 f_base f_j, including terms above n.
        square = [0]*(2*n+1)
        for i in range(n+1):
            if j:
                for k, v in enumerate(base):
                    square[i+k] += 2*v*f[i]
            else:
                square[2*i] += f[i]**2
                for k in range(i):
                    square[i+k] += 2*f[k]*f[i]
            if not m:
                p[i] = square[i] // (S*(i+4))
            if i < n:
                f.append((m*f[i]+(f[i-1] if i else 0)+2*d*(p[i]-h[i]))
                         // (2*d*d*(i+1)))
                h.append(-f[i] // (d*(i+1)))
                p.append((square[i]-S*(4+i)*p[i]) // (S*m*(i+1)) if m else 0)
        if j:
            V += sum(map(abs, f))
            variation += max(sum(map(abs, u)) for u in (f, h, p))
        end.append((sum(f), sum(h), sum(p)))
        # Sum the unrounded defects. V^2 covers the omitted quadratic
        # term in the node increments in the third component.
        f = f + [0, 0]
        h = h + [0, 0]
        p = p + [0, 0]
        for i in range(n+2):
            rf += abs(2*d*d*(i+1)*f[i+1]-m*f[i]-f[i-1]+2*d*(h[i]-p[i]))
            rh += abs(d*(i+1)*h[i+1]+f[i])
            square[i] -= S*((i+4)*p[i]+m*(i+1)*p[i+1])
        rp += sum(map(abs, square))
    F = sum(map(abs, base)) + V
    df, dh = ceil_div(rf, 2*d*d), ceil_div(rh, d)
    dp = ceil_div(rp+V*V, S)
    if m == 0:
        require(d == 4 and 2*F < S, "center")
        # ell <= 9/32 + 2/16 < 1/2.
        E = 2*(e + max(df+ceil_div(dp, 16), dh))
        E = max(E, ceil_div(2*E+dp, 4))
    else:
        L = max(Q(m+1+4*d, 2*d*d), Q(5*S+2*F, S*m))
        a, b = L.numerator, 32*L.denominator
        require(a < b, "flow exponent")
        E = ceil_div((e+max(df, dh, ceil_div(dp, m)))*b**32, (b-a)**32)
    require(2*E < S, "shooting continuation")
    check_norms(model, m, d, E+variation, odd)
    return end, E


def terminal(g, values):
    f, h, p = values
    require(abs(h)+R+1 < 10*S and abs(p)+R+1 < S, "matching domain")
    # The rounded h,p differ from their nodal values by at most 1/S.
    # At radius (R+1)/S the terms of order >=2 contribute at most
    # 16/12 * ((R+1)/S)^2 since |h|/S + 1 <= 13, |p|/S + 1 <= 2.
    den = 12 * 576**32 * S**17
    q, dh, dp = 0, 0, 0
    for key, a in g.items():
        n, remainder = divmod(key, 4096)
        i, j = divmod(remainder, 64)
        c = a * 576**(32-n) * S**(17-i-j)
        q += c*h**i*p**j
        if i:
            dh += c*i*h**(i-1)*p**j
        if j:
            dp += c*j*h**i*p**(j-1)
    # Six units cover f,h,p and rounding of the two slopes.
    e = 6 + ceil_div(abs(f*den-q*S), den) + ceil_div(2*(R+1)**2, S) + S//10**26
    return [R, (-dh*S*R)//den, (-dp*S*R)//den], e


def shoot(g, odd):
    folder = BASE / ("odd" if odd else "reference")
    x = [Q(t) for t in (folder / "nodes.txt").read_text().split()]
    require(len(x) == 578, "dimension")
    y = [int(a*S) for a in x]
    columns = [[] for _ in x]
    errors = []
    steps = 0
    for k in range(96):
        for side in range(2):
            target = 2+6*k+3*side
            if k == 0:
                a, b = x[:2]
                sign = 1-2*side
                data = [(sign*y[0], int(S*(a*a/4-b)), 0),
                         (sign*R, int(R*a/2), 0), (0, -R, 0)]
                e = 2 + ceil_div(R*R, 4*S)
                source, d = 0, 4
            else:
                source, d = target-6, (32 if k <= 3 else 8)
                data = [y[source:source+3], (R,0,0), (0,R,0), (0,0,R)]
                e = 1
            for m in range(k*d//4, (k+1)*d//4):
                data, e = step(data, m, d, e, odd)
                steps += 1
            for i in range(3):
                row = len(errors)
                columns[target+i].append((row, R))
                for j, v in enumerate(data[1:]):
                    columns[source+j].append((row, -v[i]))
                errors.append(e+1+abs(y[target+i]-data[0][i]))
    for start in (572, 575):
        linear, e = terminal(g, y[start:start+3])
        for j, c in enumerate(linear):
            columns[start+j].append((len(errors), c))
        errors.append(e)
    require(len(errors) == 578 and steps == 418, "equations and steps")
    # Column products. Each stored column of J includes a factor R.
    unit = 2**72
    q = radius = 0
    with gzip.open(folder / "inverse.txt.gz", "rt") as file:
        rows = [list(map(int, line.split())) for line in file]
    require(len(rows) == 578 and all(len(a)==578 for a in rows), "inverse")
    for i, a in enumerate(rows):
        defect = sum(abs((unit*R if i == j else 0)-sum(a[k]*v for k, v in col))
                      for j, col in enumerate(columns))
        q = max(q, defect)
        radius = max(radius, defect+sum(abs(w)*e for w, e in zip(a, errors)))
    q, radius = Q(q, unit*R), Q(radius, unit*S)
    require(q < Q(1, 10**12) and radius < Q(995, 10**29), "shooting image")
    require(radius < (Q(1, 10**16)-Q(1, 10**26))/10**10, "Cauchy contraction")
    print("Odd" if odd else "Reference", "578 equations, 418 steps, four norms OK, ||I-AJ|| <=",
          round_up(q, 19), "image radius <=", round_up(radius, 33))


U = 1 << 200
N = 24
EXPORT = 1 << 58


def approximate(initial, m, d):
    # Right endpoint m/d. Use physical y first, then x = d y for the residual.
    f, H, P = ([v] for v in initial)
    for k in range(N):
        square = sum(f[j]*f[k-j] for j in range(k+1))
        prev = f[k-1] if k else 0
        f.append((2*d*(H[k]-P[k])+d*prev-m*f[k]) // (2*d*(k+1)))
        H.append(f[k] // (k+1))
        P.append(d*((k+4)*U*P[k]-square) // (m*(k+1)*U))
    return [[a // d**j for j, a in enumerate(v)] for v in (f, H, P)]


def bound(model, m, d, initial_error):
    # Clear the denominators. Each vector sums full polynomials in x.
    # The derivative flag acts on coefficients before the shift.
    f, H, P = model
    rf, rh, rp = ([0]*(2*N+1) for _ in range(3))

    def accumulate(target, v, factor, shift=0, derivative=False):
        for j in range(int(derivative), len(v)):
            target[j+shift-int(derivative)] += factor*v[j]*(j if derivative else 1)

    accumulate(rf, f, 2*d*d, derivative=True)
    accumulate(rf, f, m)
    accumulate(rf, f, -1, 1)
    accumulate(rf, H, -2*d)
    accumulate(rf, P, 2*d)
    accumulate(rh, H, d, derivative=True)
    accumulate(rh, f, -1)
    accumulate(rp, P, m*U, derivative=True)
    accumulate(rp, P, -U, 1, True)
    accumulate(rp, P, -4*U)
    for j, v in enumerate(f):
        accumulate(rp, f, v, j)
    delta = max(ceil_div(sum(map(abs, rf)), 2*d*d), ceil_div(sum(map(abs, rh)), d),
                ceil_div(sum(map(abs, rp)), U*(m-1)))
    # Use |f_true+f| <= 2|f| + 1 in the difference of squares
    # while the error is below one. exp(L) <= (1-L/32)^(-32).
    L = max(Q(m+4*d, 2*d*d), Q(5*U+2*sum(map(abs, f)), (m-1)*U))
    require(0 <= L < 1, "panel growth")
    a, b = L.numerator, 32*L.denominator
    end_error = ceil_div((initial_error+delta)*b**32, (b-a)**32)
    require(end_error < U, "continuation inside tube")
    return end_error


def panels(odd):
    base = BASE / ("odd" if odd else "reference")
    lines = (base / "nodes.txt").read_text().splitlines()
    nodes = [list(map(Q, line.split())) for line in lines]
    require(list(map(len, nodes)) == [2] + [6]*96, "nodes")
    if odd:
        require(nodes[0][0] == 0 and all(z[:3] == z[3:] for z in nodes[1:]),
               "node symmetry")
    # region.py verifies the center enclosures used by center.hpp.
    lines = (base / "coefficients.txt").read_text().splitlines()
    require(len(lines) == 1472, "number of panels")
    maximum = internal = 0
    for side in range(2):
        r = Q(22)
        for line in lines[side*736:(side+1)*736]:
            radius, step, *data = line.split()
            h = Q(step)
            d = next(k for k in (16, 32, 64, 128, 256) if r*k > 128)
            require(r == Q(radius) and h*d == 1 and (r*d).denominator == 1,
                   "partition or transport direction")
            m = int(r*d)
            if (r*4).denominator == 1:
                triple = nodes[int(r*4)][3*side:3*side+3]
                initial = [int(x*U) for x in triple]
                error = ceil_div(U, 10**24) + 1
            model = approximate(initial, m, d)
            error = bound(model, m, d, error)
            internal = max(internal, error)
            pub = list(map(int, data))
            require(len(pub) == 21 and max(map(abs, pub)) < 2**63, "coefficients")
            distance = sum(abs(v-c*(U//EXPORT))
                            for v, c in zip(model[0], pub + [0]*(N-20)))
            maximum = max(maximum, error+distance)
            initial = list(map(sum, model))
            r -= h
        require(r == Q(1, 2), "inner endpoint")
    threshold = Q(2, 10**17) if odd else Q(1451, 10**20)
    require(Q(maximum, U) < threshold < Q(6, EXPORT), "transport profile")
    print("Odd" if odd else "Reference", "1472 panels, internal error <=",
          round_up(Q(internal, U), 29), "export error <=", round_up(Q(maximum, U), 23))


if __name__ == "__main__":
    graph = exterior()
    for case in (False, True):
        shoot(graph, case)
        panels(case)
    print("STATIONARY_OK")
