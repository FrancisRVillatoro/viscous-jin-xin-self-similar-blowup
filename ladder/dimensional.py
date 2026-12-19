"""Dimensional check of the odd launch on a 128-cell ring.

Run python3 -B dimensional.py with NumPy and SciPy. This script solves the
physical capacitor and link equations directly. No modal solver, tabulated
data or fitted parameters enter the integration. The source is ideal, with
no saturation, delay or parasitic impedance. The values printed at the first
40 mV crossing are simultaneous spatial extrema, not maxima over time.

All internal quantities use SI units. The variable x is position in units
of the spreading length. Voltages u, B and e denote the capacitor, terminal
and controlled series rise. The link current i[n] flows from n to n+1.
"""
import numpy as np
from scipy.integrate import solve_ivp


N = 128
R, r = 100.0, 1600.0                 # link and capacitor resistors, ohms
C, L = 100e-9, 8e-3                  # farads and henries per cell
UC = 0.1e-3                          # voltage unit, V
TARGET = 40e-3                       # trigger on max |u|, V
TAU = L / R                          # relaxation time, s
PITCH = np.sqrt(R / r)               # pitch divided by spreading length
KAPPA = L / (R * r * C)              # nondimensional diffusivity
IC = C * UC / (PITCH * TAU)          # current unit, A
GAIN = PITCH / (4 * KAPPA * UC)      # e = GAIN (u_left^2 + u_right^2), 1/V


def branches(state):
    """Return du/dt [V/s], di/dt [A/s], B and e [V] in cyclic order."""
    u, i = state.reshape(2, N)
    du = (np.roll(i, 1) - i) / C
    terminal = u + r * C * du
    drive = GAIN * (u**2 + np.roll(u, -1)**2)
    di = (terminal - np.roll(terminal, -1) + drive - R * i) / L
    return du, di, terminal, drive


def rhs(t, state):
    du, di, _, _ = branches(state)
    return np.concatenate((du, di))


def trigger(t, state):
    return np.max(np.abs(state[:N])) - TARGET


trigger.direction = 1
trigger.terminal = True


def check():
    """Cross-check dimensions, the crossing, conservation and power balance."""
    np.testing.assert_allclose([PITCH, KAPPA, TAU, IC, GAIN],
                               [0.25, 0.5, 80e-6, 0.5e-6, 1250.0], rtol=1e-13)
    x = (np.arange(N) - N / 2) * PITCH
    initial = 25 * UC * x * np.exp((1 - x**2) / 2)
    np.testing.assert_allclose(np.max(np.abs(initial)), 2.5e-3, rtol=1e-13)
    sol = solve_ivp(rhs, (0, 2 * TAU), np.r_[initial, np.zeros(N)],
                    method="DOP853", events=trigger, rtol=3e-12, atol=5e-16,
                    max_step=TAU / 320)
    if sol.status != 1 or len(sol.t_events[0]) != 1:
        raise RuntimeError("The first 40 mV crossing was not found.")
    time = sol.t_events[0][0]
    state = sol.y_events[0][0]
    u, i = state.reshape(2, N)
    du, di, terminal, drive = branches(state)
    slew = 2 * GAIN * (u * du + np.roll(u * du, -1))  # V/s by chain rule
    pin = np.dot(i, drive)                           # W supplied to all links
    loss = R * np.dot(i, i) + r * np.dot(C * du, C * du)
    stored_rate = C * np.dot(u, du) + L * np.dot(i, di)
    np.testing.assert_allclose(stored_rate, pin - loss, rtol=1e-12)
    np.testing.assert_allclose(sol.y[:N].sum(axis=0), initial.sum(), atol=1e-13)
    np.testing.assert_allclose(np.max(np.abs(u)), TARGET, atol=1e-12, rtol=0)
    bound = 2 * GAIN * TARGET**2
    if np.max(np.abs(drive)) > bound + 1e-9:
        raise ArithmeticError("The source exceeds the quadratic bound.")

    values = [
        ("Crossing time", "us", time * 1e6, 118.21967823),
        ("Max |u|", "mV", np.max(np.abs(u)) * 1e3, 40.0),
        ("Max |B|", "V", np.max(np.abs(terminal)), 1.04972403),
        ("Max |i|", "mA", np.max(np.abs(i)) * 1e3, 1.78472215),
        ("Max |e|", "V", np.max(np.abs(drive)), 3.77252408),
        ("Source bound", "V", bound, 4.0),
        ("Max |de/dt|", "V/us", np.max(np.abs(slew)) * 1e-6, 1.00885028),
        ("Input power", "mW", pin * 1e3, 31.9049485),
        ("Resistive loss", "mW", loss * 1e3, 6.79325116),
        ("Loss / input", "", loss / pin, 0.212921552),
    ]
    # Rounded regression values are used only after integration.
    for name, unit, value, expected in values:
        np.testing.assert_allclose(value, expected, rtol=1e-7, err_msg=name)
        print(f"{name:20s} {value:13.8f} {unit}".rstrip())
    print("DIMENSIONAL_OK")


if __name__ == "__main__":
    check()
