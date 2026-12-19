"""Optional checks of weak weights and direct PDE evolution. No file writes."""
from thermal import (np, CASES, END, INTERVALS, LENGTH, MU, N, SITES, STEPS,
                     WAVENUMBERS, propagate, sensor, window)
from scipy.integrate import solve_ivp


def check_weights():
    x = np.arange(N)*LENGTH/N - LENGTH/2
    k = 2*np.pi*np.fft.fftfreq(N, LENGTH/N)
    for q in WAVENUMBERS:
        w = sensor(x, q)
        for order, exact in zip((1, 2, 4), w[1:]):
            approx = np.fft.ifft((1j*k)**order*np.fft.fft(w[0])).real
            err = abs(approx-exact).max()/abs(exact).max()
            assert err < 1e-8, (q, order, err)

    h = window(np.linspace(0, END, INTERVALS+1))
    k = 2*np.pi*np.fft.fftfreq(INTERVALS, END/INTERVALS)
    for order in (1, 2):
        approx = np.fft.ifft((1j*k)**order*np.fft.fft(h[0][:-1])).real
        err = abs(approx-h[order][:-1]).max()
        assert err < 1e-10, (order, err)
    print("All weak-weight derivatives agree with spectral differentiation.")


def check_evolution(delta, chi4):
    # Independently integrate the eliminated system in the variables U, U_t.
    n = SITES
    _, t, u = propagate(delta, chi4, n, STEPS, INTERVALS)
    k = 2*np.pi*np.fft.fftfreq(n, LENGTH/n)
    mask = abs(np.rint(np.fft.fftfreq(n)*n)) < n/3
    dx = 1j*k*mask

    def rhs(time, state):
        temp, rate = state.reshape(2, n)
        acc = (delta*dx**2*np.fft.fft(rate)
               + (MU*dx**2-chi4*dx**4)*np.fft.fft(temp)
               - dx*np.fft.fft(temp**2/2))
        return np.r_[rate, -rate + np.fft.ifft(acc).real]

    sol = solve_ivp(rhs, (0, END), np.r_[u[0], np.zeros(n)], t_eval=t,
                    method="DOP853", rtol=1e-11, atol=1e-13)
    assert sol.success
    err = np.max(abs(u-sol.y[:n].T))
    print("truth", (delta, chi4), "max absolute U disagreement", err)
    assert err < 1.5e-9


if __name__ == "__main__":
    check_weights()
    for pair in CASES:
        check_evolution(*pair)
    print("THERMAL_OK")
