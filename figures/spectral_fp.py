"""Floating-point Evans function and eigenfunctions of the odd profile.

Independent double-precision cross-check of the certified spectral data, and source of the
eigenfunction figure. Nothing here enters the proofs.

The regular columns at r = 1/2 come from the Taylor recurrences of the supplement. The adjoint
row is transported inward from r = 22 with terminal value (1, 0, 0), jointly with the profile,
which is restarted from the certified nodes every quarter unit.
"""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp


def load_nodes(data, name):
    rows = (Path(data)/name/'nodes.txt').read_text().splitlines()
    a, b = map(float, rows[0].split())
    y = np.array([list(map(float, x.split())) for x in rows[1:]])
    return a, b, y


def series(a, b, sigma, lam, N=70):
    """Taylor coefficients in x = 2r of the profile f, P and of the two regular columns (p, q, j)."""
    f = np.zeros(N+2, complex); f[0] = sigma*a; f[1] = b/2
    P = np.zeros(N+2, complex)
    for n in range(1, N+1):
        P[n] = np.dot(f[:n+1], f[n::-1])/(n+4)
        f[n+1] = (4*n*P[n] + (n+2)*f[n-1])/(8*n*(n+1))
    P[0] = f[0]**2/4
    cols = []
    for ell in (0, 1):
        p = np.zeros(N+2, complex); j = np.zeros(N+2, complex); q = np.zeros(N+2, complex)
        p[0] = 1-ell; p[1] = sigma*ell/2
        j[0] = 2*f[0]*p[0]/(4+2*lam); q[0] = j[0] - sigma*ell
        for n in range(1, N+1):
            j[n] = 2*np.dot(f[:n+1], p[n::-1])/(n+4+2*lam)
            q[n] = -(1+lam)*p[n-1]/(2*n)
            p[n+1] = (4*n*j[n] + (n+2+2*lam)*p[n-1])/(8*n*(n+1))
        cols.append((p[:N+1], q[:N+1], j[:N+1]))
    return f[:N+1], P[:N+1], cols


def columns(a, b, sigma, lam):
    _, _, cols = series(a, b, sigma, lam)
    return [np.array([c.sum() for c in col]) for col in cols]


def row(nodes, lam, R=22.0):
    """Adjoint row at r = 1/2 from (1, 0, 0) at r = R."""
    def rhs(r, y):
        f, H, P, a, b, c = y
        g = 2*f/r
        return [r*f/2 - H + P, -f, (f*f - 4*P)/r,
                (1+lam)*b - g*c, a + r*b/2, -a + (r/2 + (4+2*lam)/r)*c]
    z = np.array([1, 0, 0], complex)
    for k in range(int(round(4*R)), 2, -1):
        y0 = np.concatenate((nodes[k-1].astype(complex), z))
        sol = solve_ivp(rhs, (0.25*k, 0.25*(k-1)), y0, rtol=1e-12, atol=1e-30, method='DOP853')
        z = sol.y[3:, -1]
    return z


def pairings(data, name, lam):
    """2 x 2 matrix of pairings (rows: right and left ray; columns: even and odd regular data)."""
    a, b, y = load_nodes(data, name)
    out = []
    for side in (0, 1):
        sigma = 1 - 2*side
        cols = columns(a, b, sigma, lam)
        l = row(y[:, 3*side:3*side+3], lam)
        out.append([np.dot(l, cols[0]), np.dot(l, cols[1])])
    return np.array(out)


def secant(fun, x0, x1, n=40):
    f0, f1 = fun(x0), fun(x1)
    for _ in range(n):
        x2 = x1 - f1*(x1-x0)/(f1-f0)
        x0, f0, x1 = x1, f1, x2
        f1 = fun(x1)
        if abs(x1-x0) < 1e-13:
            break
    return x1


def extra_eigenvalues(data):
    """The two additional real eigenvalues of the odd profile (odd and even field)."""
    de = lambda lam: pairings(data, 'odd', lam)[0, 0].real
    do = lambda lam: pairings(data, 'odd', lam)[0, 1].real
    return secant(do, 0.4990, 0.4996), secant(de, 0.99990, 0.99998)


def eigenfunction(data, lam, ell, R=20.0, per_quarter=25):
    """Field component of the eigenfunction of the odd profile on the right ray.

    ell = 1 gives the odd field (psi(0) = 0), ell = 0 the even one. Two solutions in the
    admissible plane at r = R are transported inward, where the Gaussian direction is damped,
    and matched at r = 1/2 with the regular column. Returns r, psi, and the profile f, f'.
    """
    a, b, y = load_nodes(data, 'odd')
    nodes = y[:, :3]
    def rhs(r, v):
        f, H, P = v[:3]
        g = 2*f/r
        out = [r*f/2 - H + P, -f, (f*f - 4*P)/r]
        for i in (3, 6):
            p, q, j = v[i:i+3]
            out += [r*p/2 - q + j, -(1+lam)*p, g*p - (4+2*lam)*j/r]
        return out
    al = R/4 + np.sqrt(R*R/16 + 1 + lam)
    z = np.array([1/al, 1, 0, -1/(al + (4+2*lam)/R), 0, 1], float)
    rs, ys = [], []
    for k in range(int(round(4*R)), 2, -1):
        t = np.linspace(0.25*k, 0.25*(k-1), per_quarter+1)
        sol = solve_ivp(rhs, (t[0], t[-1]), np.concatenate((nodes[k-1], z)), t_eval=t, rtol=1e-12, atol=1e-30, method='DOP853')
        z = sol.y[3:, -1]
        rs.append(t[:-1]); ys.append(sol.y[:, :-1])
    rs.append([0.5]); ys.append(np.concatenate((nodes[1], z))[:, None])
    r = np.concatenate(rs); v = np.hstack(ys)
    f_ser, P_ser, cols = series(a, b, 1, lam)
    Y = np.real([c.sum() for c in cols[ell]])
    S = np.array([v[3:6, -1], v[6:9, -1]]).T
    coef = np.linalg.lstsq(S, Y, rcond=None)[0]
    resid = np.linalg.norm(S @ coef - Y)/np.linalg.norm(Y)
    p_out = coef[0]*v[3] + coef[1]*v[6]
    f_out, H_out, P_out = v[0], v[1], v[2]
    df_out = r*f_out/2 - H_out + P_out
    ri = np.linspace(0, 0.5, 2*per_quarter+1)[:-1]
    n = np.arange(len(f_ser))
    p_in = np.polyval(np.real(cols[ell][0])[::-1], 2*ri)
    f_in = np.polyval(np.real(f_ser)[::-1], 2*ri)
    df_in = 2*np.polyval((n[1:]*np.real(f_ser)[1:])[::-1], 2*ri)
    o = np.argsort(r)
    return (np.concatenate((ri, r[o])), np.concatenate((p_in, p_out[o])),
            np.concatenate((f_in, f_out[o])), np.concatenate((df_in, df_out[o])), resid)
