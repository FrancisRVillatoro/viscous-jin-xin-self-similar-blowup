"""Figure panels of the article. Every panel is written to its own PDF file.

Usage: python3 figures.py [--out DIRECTORY] [group ...]
Groups: profiles, modes, launches, collapse, separation, pitch, thermal (default: all).
The panels are written to the folder pdf beside this file unless another one is given.

Inputs are the profile nodes of ../certificate/data, the tables written by the experiments of
../ladder and ../thermal, which must be run first, and one run of the continuum solver for
the launch and collapse panels. The profile curves and the eigenfunctions are double-precision
renderings for display. The circuit diagram of Figure 1 is drawn by cell.py.
"""
import sys
import csv
import logging
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from profiles_fp import Profile
import spectral_fp
import rescaling

trapezoid = getattr(np, 'trapezoid', None) or np.trapz
logging.getLogger('fontTools').setLevel(logging.ERROR)   # notices about the embedded fonts

BASE = HERE.parent
DATA = BASE/'certificate'/'data'
OUT = HERE/'pdf'

# Validated categorical slots (blue, orange, aqua), one-hue ordinal ramp, and text inks.
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
RAMP = ['#84b9f3', '#338ced', '#1b64be', '#0e3d7e']
INK, INK2, GRID, AXIS, ZERO = '#191919', '#666666', '#e7e7e7', '#8a8a8a', '#c2c2c2'
W, H = 3.0, 2.2

plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
    'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False,
    'font.size': 9, 'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'legend.fontsize': 8, 'legend.frameon': False, 'legend.handlelength': 2.4,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.6,
    'axes.edgecolor': AXIS, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK, 'ytick.color': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.direction': 'out', 'ytick.direction': 'out',
    'lines.linewidth': 1.3, 'lines.solid_capstyle': 'round', 'lines.solid_joinstyle': 'round',
    'pdf.fonttype': 42, 'figure.dpi': 150,
})


def panel(height=H, grid='y'):
    fig, ax = plt.subplots(figsize=(W, height), layout='constrained')
    if grid:
        ax.grid(True, axis=grid, color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    return fig, ax


WRITTEN = []


def save(fig, name):
    fig.savefig(OUT/(name + '.pdf'), metadata={'CreationDate': None, 'ModDate': None})
    plt.close(fig)
    WRITTEN.append(name)


def table(name):
    path = BASE/name
    if not path.exists():
        raise SystemExit(f'{name} not found. Run the experiments first (see README.md).')
    with open(path) as f:
        return list(csv.DictReader(f))


def col(rows, key):
    return np.array([float(r[key]) for r in rows])


def reference(ax, y, label, x=0.03, dy=3, va='bottom', ha='left'):
    """Dashed reference line in the secondary ink, named on the plot."""
    ax.axhline(y, color=INK2, lw=1.1, ls=(0, (5, 3.4)), zorder=1.5)
    ax.annotate(label, (x, y), xycoords=('axes fraction', 'data'), xytext=(0, dy),
                textcoords='offset points', color=INK2, fontsize=8, va=va, ha=ha)


def marker(color, m):
    return dict(marker=m, ms=4.6, mfc=color, mec='white', mew=0.8, color=color)


# ---------------------------------------------------------------- profiles
def profiles():
    eta = np.linspace(-16, 16, 3201)
    for name, tag, sym in (('reference', ('a', 'c'), r'\Phi'), ('odd', ('b', 'd'), r'\Psi')):
        prof = Profile(DATA, name)
        fig, ax = panel()
        ax.axhline(0, color=ZERO, lw=0.6); ax.axvline(0, color=ZERO, lw=0.6)
        ax.plot(eta, prof.field(eta), color=BLUE)
        ax.set(xlim=(-16, 16), ylim=(-32, 32), xticks=[-12, -6, 0, 6, 12], yticks=[-25, 0, 25],
               xlabel=r'$\eta$', ylabel=rf'${sym}(\eta)$')
        save(fig, 'profiles_' + tag[0])
        fig, ax = panel()
        ax.axvline(0, color=ZERO, lw=0.6)
        P = np.interp(eta, prof.eta, prof.P)
        ax.plot(eta, prof.flux(eta), color=BLUE, label=rf'$K_{sym}$')
        ax.plot(eta, P, color=ORANGE, ls=(0, (4, 2)), label=rf'$P_{sym}$')
        ax.set(xlim=(-16, 16), ylim=(-3, 124), xticks=[-12, -6, 0, 6, 12], yticks=[0, 50, 100],
               xlabel=r'$\eta$', ylabel='flux profiles')
        ax.legend(loc='upper right' if name == 'reference' else 'center', handlelength=2.0)
        save(fig, 'profiles_' + tag[1])


# ---------------------------------------------------------------- eigenfunctions of the odd profile
def modes():
    lx, lt = spectral_fp.extra_eigenvalues(DATA)
    cases = (('a', lx, 1, r'$\psi_x$', r"$\Psi'$"),
             ('b', lt, 0, r'$\psi_t$', r'$D_{3/2}\Psi$'))
    for tag, lam, ell, name, geo_name in cases:
        r, p, f, df, _ = spectral_fp.eigenfunction(DATA, lam, ell)
        geo = df if ell else 1.5*f + r*df/2
        p = p*trapezoid(p*geo, r)/trapezoid(p*p, r)             # same normalization on the right ray
        parity = -1 if ell else 1                               # parity of the eigenfunction
        eta = np.concatenate((-r[:0:-1], r))
        psi = np.concatenate((parity*p[:0:-1], p))
        geom = np.concatenate((-parity*geo[:0:-1], geo))
        fig, ax = panel()
        ax.axhline(0, color=ZERO, lw=0.6); ax.axvline(0, color=ZERO, lw=0.6)
        ax.plot(eta, geom, color=ORANGE, ls=(0, (4, 2)), label=geo_name)
        ax.plot(eta, psi, color=BLUE, label=name)
        top = 1.12*np.max(np.abs(geom))
        ax.set(xlim=(-12, 12), ylim=(-top, top), xticks=[-12, -6, 0, 6, 12], xlabel=r'$\eta$',
               ylabel='field component')
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncols=2, handlelength=2.0, columnspacing=1.6,
                  borderaxespad=0.2)
        save(fig, 'modes_' + tag)


# ---------------------------------------------------------------- launches and collapse
def launches(d):
    x = d['x']
    for tag, case, xlim in (('a', 'skew', (-4, 8)), ('b', 'pair', (-9, 9))):
        fig, ax = panel()
        ax.axhline(0, color=ZERO, lw=0.6)
        for color, k in zip(RAMP, (0, 4, 8, 16)):
            v = d[f'{case}_{k}_V']
            lab = r'$G=1$' if k == 0 else rf'$G=2^{{{k}}}$'
            ax.plot(x, v/np.max(np.abs(v)), color=color, lw=1.3, label=lab)
        ax.set(xlim=xlim, ylim=(-1.12, 1.12), yticks=[-1, 0, 1], xlabel=r'$X$',
               ylabel=r'$U/\|U\|_\infty$')
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncols=4, handlelength=1.3, columnspacing=1.0,
                  handletextpad=0.5, borderaxespad=0.2)
        save(fig, 'launches_' + tag)


def collapse(d):
    phi = Profile(DATA, 'reference')
    eta = np.linspace(-13, 5, 1801)
    T, Xs, dev = rescaling.deviations(d, phi, eta)
    trig = rescaling.trig
    spec = (('a', 'skew', 'V', 1.5, phi.field, r'$\varrho^{3/2}U$', r'$\Phi$', (-8, 32), [0, 10, 20, 30]),
            ('b', 'skew', 'J', 2.0, phi.flux, r'$\varrho^{2}I$', r'$K_\Phi$', (-6, 112), [0, 50, 100]),
            ('c', 'pair', 'V', 1.5, phi.field, r'$\varrho^{3/2}U$', r'$\Phi$', (-8, 32), [0, 10, 20, 30]))
    for tag, case, fld, power, exact, ylabel, name, ylim, yticks in spec:
        fig, ax = panel()
        ax.axhline(0, color=ZERO, lw=0.6)
        for color, k in zip(RAMP[:3], (2, 4, 8)):
            rho = T[case] - d[f'{case}_{k}_t']
            ax.plot(eta, rho**power*trig(d[f'{case}_{k}_{fld}'], Xs[case] + np.sqrt(rho)*eta),
                    color=color, lw=1.3, label=rf'$G=2^{{{k}}}$')
        rho = T[case] - d[f'{case}_14_t']
        ax.plot(eta, rho**power*trig(d[f'{case}_14_{fld}'], Xs[case] + np.sqrt(rho)*eta),
                color=RAMP[3], lw=1.3, label=r'$G=2^{14}$')
        ax.plot(eta, exact(eta), color=INK, lw=1.0, ls=(0, (2.2, 2.2)), label=name)
        ax.set(xlim=(-13, 5), ylim=ylim, yticks=yticks, xticks=[-12, -8, -4, 0, 4], xlabel=r'$\eta$', ylabel=ylabel)
        ax.legend(loc='upper left', handlelength=1.8)
        save(fig, 'collapse_' + tag)
    fig, ax = panel(grid='both')
    for case, color, m, lab in (('skew', BLUE, 'o', 'skew'), ('pair', ORANGE, 's', 'pair')):
        k, rho, dv, dj = map(np.array, zip(*dev[case]))
        ax.loglog(2.0**k, dv, **marker(color, m), lw=1.2, label=lab + ', voltage')
        ax.loglog(2.0**k, dj, **marker(color, m), lw=1.2, ls=(0, (4, 2)), label=lab + ', current')
    g = np.array([2.0**7, 2.0**14])
    ax.loglog(g, 0.05*(g/g[0])**(-2/3), color=INK2, lw=1.1, ls=(0, (5, 3.4)))
    ax.annotate(r'$\propto G^{-2/3}$', (2.0**10.5, 0.05*(2.0**3.5)**(-2/3)), xytext=(4, 5),
                textcoords='offset points', color=INK2, fontsize=8)
    ax.set_xscale('log', base=2)
    ax.set(xticks=2.0**np.array([2, 6, 10, 14]), xlabel=r'voltage gain $G$', ylabel='relative deviation',
           ylim=(6e-4, 1.2))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.legend(loc='upper right', handlelength=2.6)
    save(fig, 'collapse_d')


# ---------------------------------------------------------------- statistics against gain
def separation():
    rows = [r for r in table('ladder/events.csv') if r['model'] == 'continuum' and int(r['k']) > 0]
    fa, a = panel()
    fb, b = panel()
    for case, div, color, m in (('skew', 1, BLUE, 'o'), ('pair', 2, ORANGE, 's')):
        u = [r for r in rows if r['case'] == case]
        a.plot(col(u, 'k'), col(u, 'D')/div, **marker(color, m), lw=1.2,
               label='skew launch' if div == 1 else 'pair launch, halved')
        b.plot(col(u, 'k'), col(u, 'R'), **marker(color, m), lw=1.2,
               label='skew launch' if div == 1 else 'pair launch')
    reference(a, 1.22583, r'$\mathfrak{D}(K_\Phi)=1.2258$', x=0.985, dy=-8, va='top', ha='right')
    a.set(xticks=[1, 4, 8, 12, 16], xlabel=r'$\log_2 G$', ylabel=r'gradient ratio $\mathfrak{D}$',
          ylim=(1.165, 1.232), yticks=[1.17, 1.19, 1.21, 1.23])
    a.legend(loc='lower right', bbox_to_anchor=(1.0, 0.08))
    reference(b, 14.1, 'exclusion threshold 14.1', x=0.42, dy=-4, va='top')
    b.set(yscale='log', xticks=[1, 4, 8, 12, 16], xlabel=r'$\log_2 G$',
          ylabel=r'separation ratio $\mathfrak{S}$', ylim=(0.4, 170))
    b.set_yticks([1, 10, 100], ['1', '10', '100'])
    b.yaxis.set_minor_locator(NullLocator())
    b.legend(loc='upper left')
    save(fa, 'separation_a'); save(fb, 'separation_b')


# ---------------------------------------------------------------- pitch refinement
def pitch():
    rows = table('ladder/comparisons.csv')
    for tag, gain in (('a', 16), ('b', 256)):
        u = [r for r in rows if r['case'] == 'pair' and int(r['gain']) == gain]
        x = col(u, 'cells_ref')
        fig, ax = panel(grid='both')
        for key, color, m, ls, lab in (('fixed_V', BLUE, 'o', '-', 'capacitor voltage'),
                                       ('fixed_W', ORANGE, '^', '-', 'node voltage'),
                                       ('fixed_J', AQUA, 's', (0, (4, 2)), 'current')):
            ax.loglog(x, col(u, key), **marker(color, m), lw=1.2, ls=ls, label=lab)
        xs = x[-4:]
        ax.loglog(xs, col(u, 'fixed_J')[-1]*0.3*(xs[-1]/xs)**2, color=INK2, lw=1.1, ls=(0, (5, 3.4)))
        ax.annotate('slope $-2$', (xs[0], col(u, 'fixed_J')[-1]*0.3*(xs[-1]/xs[0])**2), xytext=(-5, 2),
                    textcoords='offset points', color=INK2, fontsize=8, ha='right', va='top')
        ax.set(xlabel='cells per half-height width', ylabel=r'relative $\ell^2$ error', ylim=(1.2e-5, 4))
        ax.set_yticks([1e-4, 1e-2, 1])
        ax.yaxis.set_minor_locator(NullLocator())
        ax.legend(loc='lower left')
        save(fig, 'pitch_' + tag)


# ---------------------------------------------------------------- closure identification
def thermal():
    rows = table('thermal/thermal_draws.csv')
    for tag, block in (('a', '1'), ('b', '4')):
        fig, ax = panel(grid='both')
        h = np.array([0.80, 1.52])
        ax.plot(h, 0.5*h - 0.5, color=INK2, lw=1.1, ls=(0, (5, 3.4)), zorder=1.5)
        for truth, b4, color, m, lab in (('1.0', 0.0, BLUE, 'o', r'$(b_2,b_4)=(1,0)$'),
                                         ('1.2', 0.1, ORANGE, '^', r'$(b_2,b_4)=(1.2,0.1)$')):
            u = [r for r in rows if r['delta'] == truth and r['block'] == block]
            assert len(u) == 1000
            ax.scatter(col(u, 'delta_hat'), col(u, 'chi4_hat'), s=5, marker=m, color=color,
                       alpha=0.35, linewidths=0)
            ax.scatter([], [], s=14, marker=m, color=color, label=lab)
            ax.plot(float(truth), b4, marker='+', ms=8, mew=1.2, color=INK, zorder=4)
        ax.annotate('equal long-wave\nexpansion', (1.37, 0.238), xytext=(0, 0), textcoords='offset points',
                    color=INK2, fontsize=8, ha='right', va='top')
        ax.set(xlim=(0.76, 1.65), ylim=(-0.045, 0.245), xticks=[0.8, 1.0, 1.2, 1.4, 1.6],
               yticks=[0, 0.1, 0.2], xlabel=r'estimated $b_2$', ylabel=r'estimated $b_4$')
        ax.legend(loc='lower right', handletextpad=0.2)
        save(fig, 'thermal_' + tag)


def main(argv):
    global OUT
    if argv[:1] == ['--out']:
        OUT = Path(argv[1]).resolve()
        argv = argv[2:]
    names = ['profiles', 'modes', 'launches', 'collapse', 'separation', 'pitch', 'thermal']
    groups = argv or names
    unknown = [g for g in groups if g not in names]
    if unknown:
        raise SystemExit('Unknown group: ' + ', '.join(unknown) + '. ' + __doc__.split('\n')[3])
    OUT.mkdir(parents=True, exist_ok=True)
    solved = rescaling.fields() if {'launches', 'collapse'} & set(groups) else None
    for group in groups:
        draw = globals()[group]
        draw(solved) if group in ('launches', 'collapse') else draw()
    print('FIGURES_OK', len(WRITTEN), 'panels written to', OUT)


if __name__ == '__main__':
    main(sys.argv[1:])
