"""Independent time-domain and real-space check of the ladder at h=1/8."""
from solver import CASES, AMPLITUDE, KAPPA, launch, np
from experiment import write, L
from scipy.integrate import solve_ivp

H = 1/8
X = np.arange(-L, L, H)


def rhs(t, y, h=H):
    """Primitive periodic branch equations, no modal transformations."""
    v, j = y.reshape(2, -1)
    right = np.roll(v, -1)
    vt = -(j-np.roll(j, 1))/h
    jt = ((np.roll(j, 1) - 2*j + np.roll(j, -1))/(h*h)
          - j - KAPPA*(right-v)/h + (v*v + right*right)/4)
    return np.concatenate((vt, jt))


def crossing(k):
    def event(t, y):
        return np.max(abs(y[:len(X)])) - AMPLITUDE*2**k
    event.direction = 1
    event.terminal = k == 8
    return event


def direct(case):
    init = np.concatenate((launch(case, X), np.zeros_like(X)))
    sol = solve_ivp(rhs, (0, 4), init, method='DOP853', atol=1e-12, rtol=2e-12,
                    events=[crossing(i) for i in range(1, 9)])
    assert sol.status == 1
    for i, (times, states) in enumerate(zip(sol.t_events, sol.y_events), 1):
        t = times[0]
        v, j = states[0].reshape(2, -1)
        vt = rhs(t, states[0])[:len(X)]
        jm = np.max(abs(j))
        yield dict(case=case, h=H, k=i, gain=2**i, t=t, Jinf=jm,
                   Winf=np.max(abs(v+vt/KAPPA)),
                   D=H*np.linalg.norm(j)*np.linalg.norm(vt)/jm**2)


if __name__ == '__main__':
    write('direct.csv', [row for c in CASES for row in direct(c)])
