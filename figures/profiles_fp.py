"""Double-precision samples of the two similarity profiles on the line (for display and cross-checks only).

The nodes of ../certificate/data are used as restart values every quarter unit, which keeps the
growing mode of the outward integration under control. Beyond |eta| = 24 the field and the flux
are continued by their leading algebraic tails.
"""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline


def _rhs(r, y):
    f, H, P = y
    return [r*f/2 - H + P, -f, (f*f - 4*P)/r]


def load_nodes(data, name):
    rows = (Path(data)/name/'nodes.txt').read_text().splitlines()
    a, b = map(float, rows[0].split())
    y = np.array([list(map(float, x.split())) for x in rows[1:]])
    return a, b, y


def ray(data, name, side, per_quarter=50):
    """Samples (r, f, f', H, P) on the ray side=0 (right) or 1 (left), 0 <= r <= 24."""
    a, b, y = load_nodes(data, name)
    sign = 1 - 2*side
    nodes = y[:, 3*side:3*side+3]
    r0 = 1e-3
    start = [sign*a + b*r0, a*a/4 - b - sign*a*r0, a*a/4 + 2*sign*a*b*r0/5]
    segs = [(r0, start, 0.25)] + [(0.25*k, nodes[k-1], 0.25*(k+1)) for k in range(1, 96)]
    rs, ys = [np.array([0.0])], [np.array([[sign*a], [a*a/4 - b], [a*a/4]])]
    for k, (ra, ya, rb) in enumerate(segs):
        t = np.linspace(0.25*k, rb, per_quarter + 1)[1:]
        sol = solve_ivp(_rhs, (ra, rb), ya, t_eval=t, rtol=1e-12, atol=1e-14, method='DOP853')
        yy = sol.y.copy(); yy[:, -1] = nodes[k]
        rs.append(t); ys.append(yy)
    r = np.concatenate(rs); f, H, P = np.hstack(ys)
    return r, f, r*f/2 - H + P, H, P


class Profile:
    """Field F, its derivative, physical flux K, K' and auxiliary flux P as functions of eta."""
    def __init__(self, data, name):
        (rp, fp, dfp, Hp, Pp), (rm, fm, dfm, Hm, Pm) = ray(data, name, 0), ray(data, name, 1)
        self.eta = np.concatenate((-rm[:0:-1], rp))
        self.F = np.concatenate((-fm[:0:-1], fp))
        self.dF = np.concatenate((dfm[:0:-1], dfp))
        Kp, Km = Hp - rp*fp/2, Hm - rm*fm/2
        self.K = np.concatenate((Km[:0:-1], Kp))
        self.P = np.concatenate((Pm[:0:-1], Pp))
        Zp, Zm = -1.5*fp - rp*(Pp - Kp)/2, -1.5*fm - rm*(Pm - Km)/2      # radial derivative of K
        self.dK = np.concatenate((-Zm[:0:-1], Zp))
        self.hp, self.hm = Hp[-1], Hm[-1]
        self.kp, self.km = Kp[-1], Km[-1]
        self._F = CubicHermiteSpline(self.eta, self.F, self.dF)
        self._K = CubicHermiteSpline(self.eta, self.K, self.dK)

    def field(self, eta):
        eta = np.asarray(eta, float)
        out = self._F(np.clip(eta, -24, 24))
        far = np.abs(eta) > 24
        tail = np.where(eta > 0, 2*self.hp, -2*self.hm)*576/np.maximum(np.abs(eta), 24)**3
        return np.where(far, tail, out)

    def flux(self, eta):
        eta = np.asarray(eta, float)
        out = self._K(np.clip(eta, -24, 24))
        far = np.abs(eta) > 24
        tail = np.where(eta > 0, self.kp, self.km)*(24/np.maximum(np.abs(eta), 24))**4
        return np.where(far, tail, out)

    def peak(self):
        """Location and value of the maximum of F, and of the maximum of K."""
        from scipy.optimize import minimize_scalar
        i = np.argmax(self.F)
        a = minimize_scalar(lambda e: -self._F(e), bounds=(self.eta[i-2], self.eta[i+2]), method='bounded', options={'xatol': 1e-12})
        j = np.argmax(self.K)
        b = minimize_scalar(lambda e: -self._K(e), bounds=(self.eta[j-2], self.eta[j+2]), method='bounded', options={'xatol': 1e-12})
        return a.x, -a.fun, b.x, -b.fun
