"""Periodic active ladder and a separate Fourier-Galerkin continuum comparator.

Dimensionless units. The grid parameter is the number of physical sites
(ladder) or the number of quadrature nodes (continuum). In the continuum,
only modes |m| < N/3 are retained, so the quadratic projection has no aliasing.
In the ladder every mode, including Nyquist, belongs to the physical circuit.
"""
import os
for name in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[name] = '1'

import math
from functools import lru_cache

import numpy as np
from numpy.polynomial.polynomial import polyder, polyval, polyfromroots
from scipy.fft import rfft, irfft
from scipy.optimize import brentq

KAPPA = 0.5
AMPLITUDE = 25.0
CASES = ('skew', 'pair')


def launch(case, x):
    """Samples of two unprepared pulses. All launch currents are zero."""
    g = np.exp(-x*x/2)
    if case == 'skew':
        return AMPLITUDE * g * (1 + x**3 * g / 4)
    if case == 'pair':
        return AMPLITUDE * x * np.exp((1 - x*x)/2)
    raise ValueError(case)


def phi(z):
    """exp(-z), phi_1(-z), phi_2(-z), phi_3(-z) for z >= 0."""
    out = [np.exp(-z)]
    small = z < 1
    for j in (1, 2, 3):
        value = np.empty_like(z)
        value[~small] = (1/math.factorial(j-1) - out[-1][~small]) / z[~small]
        value[small] = polyval(-z[small], [1/math.factorial(i+j) for i in range(20)])
        out.append(value)
    return out


class Grid:
    """Constant-coefficient linear part diagonalized mode by mode.

    In Fourier variables use B = i exp(-ikh/2) J_hat for a ladder and
    B = i J_hat in the continuum. With q the effective wavenumber and c
    the link-average multiplier, the equations are
        V_hat' = -q B
        B'     = kappa q V_hat - (1+q^2) B + i c FFT(V^2/2).
    For eigenvalues slow, fast of this linear block, evolve the coordinates
        V_hat = s + r f,    B = kappa r s + f,    r = -q/fast.
    Unlike eliminating J, this retains the mean link current.
    """
    def __init__(self, N, L=16, continuum=False):
        assert N % 2 == 0
        self.N, self.L, self.continuum = N, L, continuum
        self.h = 2*L / N
        self.x = (np.arange(N) - N//2) * self.h
        self.M = (N-1)//3 + 1 if continuum else N//2 + 1
        self.k = k = np.arange(self.M) * (np.pi/L)
        if continuum:
            q, c, self.shift = k, np.ones_like(k), np.ones_like(k, complex)
        else:
            p = k * (self.h/2)
            q, c, self.shift = 2*np.sin(p)/self.h, np.cos(p), np.exp(1j*p)
            c[-1], self.shift[-1] = 0.0, 1j
        self.q = q
        gap = np.sqrt((1+q*q)**2 - 4*KAPPA*q*q)
        fast = -(1 + q*q + gap)/2
        slow = KAPPA*q*q/fast
        self.rate = np.array([slow, fast])
        self.r = -q/fast
        self.inv = np.array([-fast, -q, -KAPPA*q]) / gap
        self.drive = (1j*c) * self.inv[[1, 0]]

    def fft(self, u):
        return rfft(u)[:self.M]

    def encode(self, v, j):
        a = self.fft(v)
        b = 1j * self.shift.conj() * self.fft(j)
        d, e, f = self.inv
        return np.array([d*a + e*b, f*a + d*b])

    def vhat(self, u):
        return u[0] + self.r*u[1]

    def voltage(self, u):
        return irfft(self.vhat(u), self.N)

    def spectrum(self, u):
        b = KAPPA*self.r*u[0] + u[1]
        return self.vhat(u), -1j*self.shift*b, -self.q*b

    def fields(self, u):
        """Return V, J, V_t. Only J is staggered in physical ladders."""
        return tuple(irfft(a, self.N) for a in self.spectrum(u))

    def source(self, u):
        return self.drive * self.fft(0.5*self.voltage(u)**2)

    @lru_cache(maxsize=32)
    def coeff(self, dt):
        z = -dt*self.rate
        E, p1, p2, p3 = phi(z)
        H, t1, _, _ = phi(z/2)
        return (E, H, (dt/2)*t1, dt*(p1-3*p2+4*p3), dt*(2*p2-4*p3),
                dt*(-p2+4*p3))

    def step(self, u, dt):
        """Cox-Matthews exponential RK4, no splitting of the linear coupling."""
        if dt == 0:
            return u
        E, H, Q, A, B, C = self.coeff(dt)
        f0 = self.source(u)
        ha = H*u
        a = ha + Q*f0
        f1 = self.source(a)
        b = ha + Q*f1
        f2 = self.source(b)
        cc = H*a + Q*(2*f2-f0)
        f3 = self.source(cc)
        return E*u + A*f0 + B*(f1+f2) + C*f3

    def sup(self, field):
        if self.continuum:
            return peak(field, self.x, self.h, True)[0]
        return np.max(np.abs(field))

    def observe(self, u, launch_case=None):
        v, j, vt = self.fields(u)
        # Modal reconstruction leaves spurious roundoff in the zero launch
        # current, contaminating ratios with vanishing denominator.
        if launch_case is not None:
            v, j, vt = launch(launch_case, self.x), np.zeros_like(v), np.zeros_like(v)
        w = v + vt/KAPPA
        p = self.continuum
        vmax, xmax = peak(v, self.x, self.h, p, signed=True)
        if launch_case == 'skew':
            neg, xmin = -v[0], self.x[0]
        else:
            neg, xmin = peak(-v, self.x, self.h, p, signed=True)
        jm = self.sup(j)
        amp = max(vmax, neg)
        def l2(a):
            return np.sqrt(self.h*np.dot(a, a))
        vv, jj, vt2, ww = map(l2, (v, j, vt, w))
        src = v*v/2 if p else (v*v + np.roll(v*v, -1))/4
        pin = self.h*np.dot(src, j)
        loss = jj*jj + vt2*vt2
        balance = pin/loss if loss else None
        mult = jj*vt2/jm**2 if jm else None
        if jm:
            q25, q75 = quartiles(j, self)
            ell = jj**2/jm**2
            iqr, ratio = q75-q25, (q75-q25)/ell
        else:
            q25 = q75 = ell = iqr = ratio = None
        top = int(0.85*self.M)
        def tail(hat):
            den = np.linalg.norm(hat)
            return np.linalg.norm(hat[top:])/den if den else 0
        parity_v = np.max(abs(v + np.roll(v[::-1], 1)))/amp
        ref_j = np.roll(j[::-1], 1) if p else j[::-1]
        parity_j = np.max(abs(j - ref_j))/jm if jm else 0
        return dict(Vinf=amp, Vmax=vmax, Vmin=-neg, xplus=xmax, xminus=xmin,
                    Jinf=jm, Vtinf=self.sup(vt), Winf=self.sup(w),
                    V2=vv, J2=jj, Vt2=vt2, W2=ww, D=mult,
                    q25=q25, q75=q75, ell_J=ell, IQR_J=iqr, R=ratio,
                    energy=(KAPPA*vv**2+jj**2)/2, power_in=pin,
                    loss_J=jj**2, loss_Vt=vt2**2, power_ratio=balance,
                    width=width(v, self.x, self.h, vmax, p),
                    mass=self.h*v.sum(), odd_V=parity_v, even_J=parity_j,
                    tail=max(map(tail, map(self.fft, (v, j, vt)))))


# Local cardinal polynomials on integer nodes for continuum observations.
_STENCIL = np.arange(-6, 7)


def basis(i):
    others = _STENCIL[_STENCIL != i]
    return polyfromroots(others) / np.prod(i-others) * 6.**np.arange(13)


_BASIS = np.column_stack([basis(i) for i in _STENCIL])


def polynomial(u, i):
    return _BASIS @ u[(i+_STENCIL) % len(u)]


def quartiles(j, grid):
    """Quantiles of normalized J² dx in the unwrapped box [-L, L).

    For a link, take its J to be constant over the corresponding cell.
    In the continuum, sample the trigonometric J on twice as many points.
    Its square then fits strictly below Nyquist. Integrate every nonconstant
    mode analytically, add the linear mean term, and interpolate the two
    crossings locally. No spatial recentering or reflection is applied.
    """
    if not grid.continuum:
        mass = np.cumsum(j*j)
        def quantile(p):
            level = p * mass[-1]
            i = np.searchsorted(mass, level)
            return grid.x[i]+grid.h*(1-(mass[i]-level)/(j[i]*j[i]))
    else:
        n = 2*grid.N
        dx = grid.h/2
        a = irfft(2*grid.fft(j), n)
        a2 = rfft(a*a)
        zero = a2[0].real
        a2[0] = a2[-1] = 0
        a2[1:] /= (1j*np.pi/grid.L)*np.arange(1, n//2+1)
        F = irfft(a2, n)
        F = (F-F[0])/(zero*dx) + np.arange(n)/n
        def quantile(p):
            i = np.searchsorted(F, p)
            assert 6 <= i < n-6
            c = polynomial(F, i)
            z = brentq(lambda z: polyval(z, c)-p, -0.18, 0.02)
            return -grid.L + dx*(i+6*z)
    return quantile(0.25), quantile(0.75)


def peak(u, x, h, interp, signed=False):
    """Maximum of u or |u|. The ladder uses actual component values."""
    i = np.argmax(u if signed else abs(u))
    sign = 1 if signed else np.sign(u[i])
    if not interp or sign == 0 or np.ptp(u) == 0:
        return sign*u[i], x[i]
    c = sign*polynomial(u, i)
    deriv = polyder(c)
    z = brentq(lambda z: polyval(z, deriv), -1/6, 1/6)
    return polyval(z, c), x[i]+6*z*h


def width(v, x, h, vmax, interp):
    """Positive lobe FWHM. Linear crossing interpolation on ladder sites."""
    i = np.argmax(v)
    def cross(direction):
        m = i
        while v[m] > vmax/2:
            m += direction
            assert 0 < m < len(v)-1
        if not interp:
            return x[m]-direction*h*(vmax/2-v[m])/(v[m-direction]-v[m])
        c = polynomial(v, m)
        z = brentq(lambda z: polyval(-direction*z, c)-vmax/2, -0.02, 0.18)
        return x[m]-direction*6*h*z
    return cross(1)-cross(-1)


def simulate(case, grid, depth=8, dt0=1/256, checkpoints=()):
    """Integrate until the rising |V| peak hits 25*2**depth.

    Use equal steps between successive levels. A crossing or a requested
    checkpoint is evaluated by an extra step from its last left endpoint.
    A checkpoint sample never modifies the advancing solution.
    """
    initial = launch(case, grid.x)
    u = grid.encode(initial, np.zeros_like(initial))
    t = n = 0
    data = []
    states = []
    samples = []
    for level in range(depth+1):
        gain = 2**level
        target = AMPLITUDE*gain
        dt = dt0 * 2**(-2*max(level-1, 0)/3)
        if level:
            while True:
                assert t < 4 and n < 100000
                v = grid.step(u, dt)
                n += 1
                crossed = grid.sup(grid.voltage(v)) >= target
                step = dt
                if crossed:
                    def residual(s):
                        return grid.sup(grid.voltage(grid.step(u, s))) - target
                    step = brentq(residual, 0, dt, xtol=2e-15)
                    v = grid.step(u, step)
                while len(samples) < len(checkpoints) and checkpoints[len(samples)] <= t+step:
                    tau = checkpoints[len(samples)] - t
                    samples.append(grid.step(u, tau))
                u, t = v, t+step
                if crossed:
                    break
        obs = grid.observe(u, launch_case=case if level == 0 else None)
        data.append(dict(case=case, model='continuum' if grid.continuum else 'ladder',
                         N=grid.N, L=grid.L, h=grid.h, dt0=dt0, steps=n,
                         k=level, gain=gain, t=t, **obs))
        states.append(u)
    grid.coeff.cache_clear()
    return data, states, samples
