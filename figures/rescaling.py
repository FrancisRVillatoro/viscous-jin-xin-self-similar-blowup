"""Continuum solutions of the two launches in similarity variables (Section 8.2 of the article).

The continuum solver of ../ladder is run for the skew and the pair launch up to the voltage
gain 2^16. The blow-up time and point of each concentration are estimated at that gain from the
peak of the voltage alone, and the fields at lower gains are then rescaled without further fitting.
"""
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent


def fields():
    """Run the continuum solver for both launches and return the fields recorded at the gains 2^k."""
    sys.path.insert(0, str(ROOT/'ladder'))
    from solver import Grid, simulate, launch, CASES
    out = {}
    for case in CASES:
        grid = Grid(16384, 16, True)
        data, states, _ = simulate(case, grid, 16, 1/512)
        for row, u in zip(data, states):
            k = row['k']
            v, j, _ = grid.fields(u)
            if k == 0:
                v, j = launch(case, grid.x), np.zeros_like(v)
            out[f'{case}_{k}_V'], out[f'{case}_{k}_J'] = v, j
            out[f'{case}_{k}_t'], out[f'{case}_{k}_xplus'], out[f'{case}_{k}_Vmax'] = row['t'], row['xplus'], row['Vmax']
    out['x'] = grid.x
    return out


def trig(v, xs, L=16.0):
    """Trigonometric interpolant of a periodic sample on [-L, L) evaluated at the points xs."""
    n = len(v)
    c = np.fft.rfft(v)/n
    w = np.full(len(c), 2.0); w[0] = 1.0; w[-1] = 1.0
    k = np.arange(len(c))*np.pi/L
    return (np.exp(1j*np.outer(xs + L, k))*(c*w)).real.sum(axis=1)


def frame(d, case, eta_peak, fmax):
    """Blow-up time and point estimated at the gain 2^16 by matching the peak of the stable profile."""
    rho = (fmax/d[f'{case}_16_Vmax'])**(2/3)
    return d[f'{case}_16_t'] + rho, d[f'{case}_16_xplus'] - eta_peak*np.sqrt(rho)


def deviations(d, phi, eta):
    """Frames of the two launches and deviations of the rescaled fields from the stable profile.

    Returns the blow-up times T[case], the blow-up points X[case] and, for each case, the rows
    (k, remaining time, relative deviation of the voltage, relative deviation of the current)
    at the gains 2^k, 2 <= k <= 14, in the supremum norm over the points eta.
    """
    eta_peak, fmax, _, kmax = phi.peak()
    T, X, dev = {}, {}, {}
    for case in ('skew', 'pair'):
        T[case], X[case] = frame(d, case, eta_peak, fmax)
        dev[case] = []
        for k in range(2, 15):
            rho = T[case] - d[f'{case}_{k}_t']
            xs = X[case] + np.sqrt(rho)*eta
            dv = np.max(np.abs(rho**1.5*trig(d[f'{case}_{k}_V'], xs) - phi.field(eta)))/fmax
            dj = np.max(np.abs(rho**2*trig(d[f'{case}_{k}_J'], xs) - phi.flux(eta)))/kmax
            dev[case].append((k, float(rho), float(dv), float(dj)))
    return T, X, dev
