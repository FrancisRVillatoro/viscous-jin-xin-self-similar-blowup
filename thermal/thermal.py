"""Two weak projections of synthetic temperature snapshots.

All quantities are dimensionless. Variables delta, chi4 and MU correspond to
b_2, b_4 and kappa_0 in README.md. Flux coefficients are stored in j.
"""
import csv
import os
from pathlib import Path

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
MU, LENGTH, END = 0.5, 24.0, 4.0
PEAK, WIDTH = 0.1, 0.45
WAVENUMBERS = (1.0, 2.5)
CASES = ((1.0, 0.0), (1.2, 0.1))
SIGMA, REPEATS, SEED = 0.01 * PEAK, 1000, 271828
N, STEPS = 384, 3200
SITES, INTERVALS = 192, 160
FINE_INTERVALS = 640


def propagate(delta, chi4, n, steps, intervals):
    """Evolve (U,I) by exact linear flow and symmetric quadratic kicks."""
    assert steps % intervals == 0
    dt = END / steps
    x = np.arange(n) * LENGTH/n - LENGTH/2
    t = np.linspace(0.0, END, intervals+1)
    keep = (n-1)//3 + 1          # strictly below the N/3 cutoff
    k = 2*np.pi*np.fft.rfftfreq(n, LENGTH/n)[:keep]
    flow = np.zeros((keep, 2, 2), dtype=complex)
    flow[:, 0, 1] = -1j*k
    flow[:, 1, 0] = -1j*k*(MU + chi4*k**2)
    flow[:, 1, 1] = -(1 + delta*k**2)
    p = np.stack([expm(dt * m) for m in flow])
    initial = sum(PEAK*np.exp(-0.5*((x+shift)/WIDTH)**2)
                  for shift in (-LENGTH, 0, LENGTH))
    u = np.fft.rfft(initial)[:keep]
    j = np.zeros_like(u)
    out = np.empty((len(t), n))
    out[0] = np.fft.irfft(u, n)
    j += (dt/4)*np.fft.rfft(out[0]**2)[:keep]
    for s in range(1, steps+1):
        u, j = p[:, 0, 0]*u + p[:, 0, 1]*j, p[:, 1, 0]*u + p[:, 1, 1]*j
        temp = np.fft.irfft(u, n)
        # Merge adjacent half-kicks. A final half-kick cannot change U.
        j += (dt/2 if s < steps else dt/4)*np.fft.rfft(temp**2)[:keep]
        if s % (steps//intervals) == 0:
            out[s//(steps//intervals)] = temp
    return x, t, out


def window(t):
    p = np.pi/END
    z = p*t
    h = np.sin(z)**4
    dh = p*(np.sin(2*z)-0.5*np.sin(4*z))
    ddh = 2*p**2*(np.cos(2*z)-np.cos(4*z))
    for f in (h, dh, ddh):
        f[[0, -1]] = 0.0
    return h, dh, ddh


def sensor(x, q):
    """w and its first, second and fourth derivatives by analytic formulas."""
    values = np.zeros((4, len(x)))
    for shift in (-LENGTH, 0, LENGTH):
        y = x+shift
        g = np.exp(-y**2/8 + 1j*q*y)
        d = -y/4 + 1j*q
        values += np.real([g, d*g, (d**2-0.25)*g,
                           (d**4 - 1.5*d**2 + 3/16)*g])
    return values


def weights(x, t):
    """A,B,F,G give M=(A U, B U) and b=F U + G(U^2) on flattened fields."""
    h, dh, ddh = (z[:, None] for z in window(t))
    rows = []
    for q in WAVENUMBERS:
        w, dw, d2w, d4w = sensor(x, q)
        rows.append([-dh*d2w, -h*d4w, (ddh-dh)*w-MU*h*d2w, -0.5*h*dw])
    area = (x[1]-x[0])*(t[1]-t[0])
    # Periodic spatial trapezoid. All temporal endpoint weights vanish.
    return area*np.array(rows).transpose(1, 0, 2, 3).reshape(4, 2, -1)


def estimate(u, weights):
    a, b, f, g = weights
    v = u.ravel()
    m = np.column_stack((a @ v, b @ v))
    rhs = f @ v + g @ (v*v)
    return np.linalg.solve(m, rhs), m, rhs


def noise_test(theta, u, w, block, rng):
    """Point noise or noise shared by nonoverlapping blocks in time and space."""
    nt, nx = u.shape
    assert (nt-1) % block == 0 and nx % block == 0
    blocks_t, blocks_x = (nt-1)//block, nx//block
    clean, m, _ = estimate(u, w)
    a, b, f, g = w
    # Analytic derivative of the fitted parameters with respect to the data.
    jac = np.linalg.solve(m, f + 2*g*u.ravel() - clean[0]*a - clean[1]*b)
    grouped = jac.reshape(2, nt, nx)[:, :-1].reshape(
        2, blocks_t, block, blocks_x, block).sum(axis=(2, 4))
    predicted_sd = SIGMA*np.sqrt(np.sum(grouped**2, axis=(1, 2)))
    draws = np.empty((REPEATS, 2))
    noisy = u.copy()
    for i in range(REPEATS):
        noise = rng.normal(0.0, SIGMA, (blocks_t, blocks_x))
        if block > 1:
            noise = noise.repeat(block, axis=0).repeat(block, axis=1)
        noisy[:-1] = u[:-1] + noise   # last frame has exactly zero weight
        draws[i] = estimate(noisy, w)[0]
    summary = dict(delta=theta[0], chi4=theta[1], block=block, sigma=SIGMA,
                   replicates=REPEATS)
    for j, name in enumerate(("delta", "chi4")):
        v = draws[:, j]
        summary.update({name+"_mean": v.mean(), name+"_sd": v.std(ddof=1),
                        name+"_sd_linear": predicted_sd[j],
                        name+"_rmse": np.sqrt(np.mean((v-theta[j])**2)),
                        name+"_q025": np.quantile(v, .025),
                        name+"_q975": np.quantile(v, .975)})
    return draws, summary


def refine(theta, x, t, u):
    """Change one discretization at a time, keeping all other settings fixed."""
    rows = []
    def add(test, x, t, z, n=N, steps=STEPS, max_diff=None):
        est, _, _ = estimate(z, weights(x, t))
        rows.append(dict(delta=theta[0], chi4=theta[1], test=test, solver_n=n,
                         steps=steps, sites=len(x), intervals=len(t)-1,
                         max_U_change=max_diff, delta_hat=est[0], chi4_hat=est[1],
                         delta_abs_error=abs(est[0]-theta[0]),
                         chi4_abs_error=abs(est[1]-theta[1])))

    sx, st = N//SITES, FINE_INTERVALS//INTERVALS
    for intervals in (20, 40, 80, 160, 320, 640):
        sl = slice(None, None, (len(t)-1)//intervals)
        add("time_quadrature", x[::sx], t[sl], u[sl, ::sx])
    for sites in (32, 48, 64, 96, 192, 384):
        sl = slice(None, None, N//sites)
        add("space_quadrature", x[sl], t[::st], u[::st, sl])

    # The reference solution shares the baseline observation grid.
    _, _, ref = propagate(*theta, 2*N, 2*STEPS, INTERVALS)
    ref = ref[:, ::2*sx]
    for n, steps in ((96, STEPS), (192, STEPS), (384, STEPS), (768, STEPS),
                     (384, 800), (384, 1600), (384, 6400)):
        if (n, steps) == (N, STEPS):
            tt, z = t[::st], u[::st]
        else:
            _, tt, z = propagate(*theta, n, steps, INTERVALS)
        # Zero-pad the dealiased Fourier series if the mesh has fewer
        # nodes than the common observation grid.
        if n < SITES:
            z = (SITES/n) * np.fft.irfft(np.fft.rfft(z), n=SITES)
        else:
            z = z[:, ::n//SITES]
        diff = abs(z-ref).max()
        add("forward", x[::sx], tt, z, n, steps, diff)
    return rows


def write_csv(name, rows):
    with (HERE/name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run():
    projections, draws, summaries, refinement, signals = [], [], [], [], []
    rng = np.random.default_rng(SEED)
    for theta in CASES:
        x, t, u = propagate(*theta, N, STEPS, FINE_INTERVALS)
        assert np.max(abs(u.sum(axis=1)-u[0].sum())) < 1e-10
        refinement.extend(refine(theta, x, t, u))
        sx, st = N//SITES, FINE_INTERVALS//INTERVALS
        x, t, u = x[::sx], t[::st], u[::st, ::sx]
        w = weights(x, t)
        fit, m, rhs = estimate(u, w)
        assert max(abs(fit-theta)) < 2e-8
        print("truth", theta, "fit", fit, "cond_2", np.linalg.cond(m))
        for i, q in enumerate(WAVENUMBERS):
            projections.append(dict(delta=theta[0], chi4=theta[1], q=q,
                                    A=m[i, 0], B=m[i, 1], b=rhs[i],
                                    slope=-m[i, 0]/m[i, 1], intercept=rhs[i]/m[i, 1],
                                    det=np.linalg.det(m), cond2=np.linalg.cond(m),
                                    delta_hat=fit[0], chi4_hat=fit[1]))
        signal = [u @ sensor(x, q)[0]*(LENGTH/SITES) for q in WAVENUMBERS]
        for j, time in enumerate(t):
            signals.append(dict(delta=theta[0], chi4=theta[1], time=time,
                                U_center=u[j, SITES//2], sensor_1=signal[0][j],
                                sensor_2=signal[1][j]))
        for block in (1, 4):
            samples, summary = noise_test(theta, u, w, block, rng)
            summaries.append(summary)
            draws.extend(dict(delta=theta[0], chi4=theta[1], block=block, draw=i+1,
                              delta_hat=fit[0], chi4_hat=fit[1])
                         for i, fit in enumerate(samples))
    write_csv("thermal_projections.csv", projections)
    write_csv("thermal_noise.csv", summaries)
    write_csv("thermal_draws.csv", draws)
    write_csv("thermal_refinement.csv", refinement)
    write_csv("thermal_signals.csv", signals)


if __name__ == "__main__":
    run()
