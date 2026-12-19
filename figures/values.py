"""Double-precision and simulation values quoted in the article.

Usage: python3 values.py

Each line shows a computed value and, in brackets, the figure printed in the article. The script
ends with VALUES_OK when every value agrees with the article at the quoted precision, and stops
with an error otherwise. The experiments of ../ladder and ../thermal must be run first.

None of these values enters the proofs. The certified statements of the article are checked by
the programs of ../certificate and ../observables. The dimensional example of Section 8.3 is
printed by ../ladder/dimensional.py, and the agreement of the two integrators of Section 8.5 by
../thermal/check_thermal.py.
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT/'certificate'/'data'
sys.path.insert(0, str(HERE))
from profiles_fp import Profile
import spectral_fp
import rescaling

trapezoid = getattr(np, 'trapezoid', None) or np.trapz
count, failures = 0, []


def tolerance(quoted):
    """Half a unit of the last digit of a quoted figure such as '0.633' or '6.8e-2'."""
    mantissa, _, exponent = quoted.lower().partition('e')
    decimals = len(mantissa.split('.')[1]) if '.' in mantissa else 0
    return 0.5*10.0**(int(exponent or 0) - decimals)


def show(text, value, quoted, kind='='):
    """Print a value with the figure of the article and record whether they agree.

    kind '=' compares after rounding to the quoted digits, '<' requires |value| <= quoted.
    """
    global count
    value, q = float(value), float(quoted)
    ok = abs(value - q) <= tolerance(quoted)*(1 + 1e-9) if kind == '=' else abs(value) <= q
    count += 1
    if not ok:
        failures.append(text)
    print(f"  {text}: {value:.9g}   [{'' if kind == '=' else 'at most '}{quoted}]{'' if ok else '   <-- DIFFERS'}")


def section(title):
    print('\n' + title)


# ---------------------------------------------------------------- profiles
def functionals(prof):
    """Double-precision norms of the flux K of a profile and its scale-invariant statistics."""
    eta, K, dK = prof.eta, prof.K, prof.dK
    tails = prof.kp**2 + prof.km**2                      # K ~ K(24)(24/r)^4 and K' ~ -4K/r beyond 24
    IK = simpson(K*K, x=eta) + tails*24/7
    IZ = simpson(dK*dK, x=eta) + tails*16/24/9
    MK = np.max(np.abs(prof.flux(np.array([prof.peak()[2], -prof.peak()[2]]))))
    cdf = prof.km**2*24/7 + cumulative_trapezoid(K*K, eta, initial=0)
    q25, q75 = np.interp([0.25*IK, 0.75*IK], cdf, eta)
    w = IK/MK**2
    return dict(w=w, D=np.sqrt(IK*IZ)/MK**2, B=4*IZ/(4*IZ + 7*IK), S=(q75 - q25)/w, q25=q25, q75=q75)


def profiles():
    section('Profiles in double precision (Sections 3.2, 3.5 and 8.2)')
    phi, psi = Profile(DATA, 'reference'), Profile(DATA, 'odd')
    eta_max, fmax, eta_k, kmax = phi.peak()
    show('maximum of Phi', fmax, '27.81')
    show('position of the maximum of Phi', eta_max, '-4.35')
    show('the same position with more digits', eta_max, '-4.3534')
    a, b = functionals(phi), functionals(psi)
    show('gradient ratio D(K_Phi)', a['D'], '1.2258')
    show('loss fraction B(K_Phi)', a['B'], '0.1655')
    show('separation ratio S(K_Phi)', a['S'], '0.633')
    show('separation ratio S(K_Psi)', b['S'], '2.39')
    return phi, psi, a, b


def pair_structure(phi, psi):
    section('Pair structure of the odd profile (Section 3.3)')
    eta = np.linspace(-24, 24, 9601)
    dF = np.max(np.abs(psi.field(eta) - (phi.field(eta) - phi.field(-eta))))/np.max(np.abs(psi.field(eta)))
    dK = np.max(np.abs(psi.flux(eta) - (phi.flux(eta) + phi.flux(-eta))))/np.max(np.abs(psi.flux(eta)))
    show('sup |Psi - (Phi(eta) - Phi(-eta))| / sup |Psi|', dF, '1.2e-3', '<')
    show('sup |K_Psi - (K_Phi(eta) + K_Phi(-eta))| / sup K_Psi', dK, '9e-4', '<')
    lx, lt = spectral_fp.extra_eigenvalues(DATA)
    print(f'  additional eigenvalues of Psi: {lx:.13f} (odd field), {lt:.13f} (even field)')
    show('distance of the first one to the certified interval (3.11)', lx - 0.499416115196645, '1e-12', '<')
    show('distance of the second one to the certified interval (3.11)', lt - 0.999951899239605, '1e-12', '<')
    for lam, ell, name, quoted in ((lx, 1, "sign(eta) Psi'", '4.6e-3'), (lt, 0, 'sign(eta) D_{3/2} Psi', '2.1e-3')):
        r, p, f, df, _ = spectral_fp.eigenfunction(DATA, lam, ell)
        geo = df if ell else 1.5*f + r*df/2
        c = trapezoid(p*geo, r)/trapezoid(geo*geo, r)
        rel = np.sqrt(trapezoid((p - c*geo)**2, r)/trapezoid(p*p, r))
        show(f'relative L2 distance of the eigenfunction to {name}', rel, quoted)


def evans_scan():
    section('Evans function of Phi on the real axis to the left of the contour (Remark 5.3)')
    det = lambda lam: np.linalg.det(spectral_fp.pairings(DATA, 'reference', lam)).real
    grid = np.append(np.arange(-1.2, -0.07, 0.025), -1/16)
    values = [det(lam) for lam in grid]
    changes = [i for i in range(len(grid) - 1) if values[i]*values[i+1] < 0]
    print(f'  sign changes on {len(grid)} points of [-1.2, -1/16]: {len(changes)}')
    if len(changes) != 1:
        failures.append('number of sign changes of the Evans function')
        return
    i = changes[0]
    show('first real zero to the left of the origin', spectral_fp.secant(det, grid[i], grid[i+1]), '-1.047')


# ---------------------------------------------------------------- experiments
TEXT = ('case', 'model', 'control', 'test')


def read(name):
    path = ROOT/name
    if not path.exists():
        raise SystemExit(f'{name} not found. Run the experiments first (see README.md).')
    with open(path) as f:
        return [{k: (v if k in TEXT else (float(v) if v not in ('', None) else None)) for k, v in row.items()}
                for row in csv.DictReader(f)]


def collapse(phi):
    section('Collapse onto the stable profile (Section 8.2)')
    d = rescaling.fields()
    T, X, dev = rescaling.deviations(d, phi, np.linspace(-13, 5, 1801))
    show('blow-up time of the skew launch', T['skew'], '1.49177')
    show('blow-up point of the skew launch', X['skew'], '5.4468')
    show('blow-up time of the pair launch', T['pair'], '1.58488')
    show('blow-up point of the right pulse of the pair launch', X['pair'], '6.2918')
    skew = {k: (rho, dv, dj) for k, rho, dv, dj in dev['skew']}
    show('deviation of the voltage of the skew launch at G = 2^4', skew[4][1], '6.8e-2')
    show('the same at G = 2^8', skew[8][1], '1.6e-2')
    show('the same at G = 2^14', skew[14][1], '1.4e-3')
    show('ratio of the deviations at G = 2^8 and 2^14', skew[8][1]/skew[14][1], '11')
    show('ratio of the remaining times at G = 2^8 and 2^14', skew[8][0]/skew[14][0], '16')
    for case in ('skew', 'pair'):
        print(f'  {case} launch, deviations of voltage and current at G = 2^k, k = 2..14:')
        print('    ' + ' '.join(f'{dv:.2e}/{dj:.2e}' for _, _, dv, dj in dev[case]))


def statistics(a, b):
    section('Flux statistics of the continuum solutions (Section 8.2 and Table 4)')
    events = read('ladder/events.csv')
    cont = {(r['case'], int(r['k'])): r for r in events if r['model'] == 'continuum'}
    table = {('skew', 4): ('1.212435', '0.6154', '0.78612', '0.48382', '0.24792'),
             ('skew', 8): ('1.223634', '0.6306', '0.33386', '0.21052', '0.18005'),
             ('skew', 16): ('1.225773', '0.6331', '0.05344', '0.03383', '0.16590'),
             ('pair', 4): ('2.426867', '5.4304', '1.57065', '8.52925', '0.24831'),
             ('pair', 8): ('2.447309', '16.4232', '0.66752', '10.96280', '0.18012'),
             ('pair', 16): ('2.451545', '115.3379', '0.10688', '12.32768', '0.16590')}
    for (case, k), quoted in table.items():
        r = cont[case, k]
        for name, value, q in zip(('gradient ratio', 'separation ratio', 'effective width', 'distance between quartiles',
                                   'loss fraction'), (r['D'], r['R'], r['ell_J'], r['IQR_J'], 1/r['power_ratio']), quoted):
            show(f'{case} launch, G = 2^{k}, {name}', value, q)
    top = cont['skew', 16], cont['pair', 16]
    show('half the gradient ratio of the pair launch minus that of the skew launch, G = 2^16',
         top[1]['D']/2 - top[0]['D'], '5e-8', '<')
    show('width at half height of the positive pulse, skew launch, G = 2^16', top[0]['width'], '0.04552')
    show('the same for the pair launch', top[1]['width'], '0.04552')
    show('upper quartile of the squared current of the pair launch, G = 2^16', top[1]['q75'], '6.164')
    show('lower quartile', top[1]['q25'], '-6.164')
    show('separation ratio of the pair launch at G = 2', cont['pair', 1]['R'], '1.79')
    show('the same at G = 2^16', top[1]['R'], '115.3')
    show('largest separation ratio of the skew launch', max(cont['skew', k]['R'] for k in range(1, 17)), '0.64', '<')

    section('Trigger laws (Section 8.2)')
    phi, psi = Profile(DATA, 'reference'), Profile(DATA, 'odd')
    for prof, w, name, quoted in ((phi, a['w'], 'Phi', ('0.39724', '84.24', '2.156')),
                                  (psi, b['w'], 'Psi', ('0.39723', '84.22', '4.311'))):
        _, fmax, eta_k, _ = prof.peak()
        kmax = float(np.max(np.abs(prof.flux(np.array([eta_k, -eta_k])))))
        m = fmax/25
        for text, value, q in zip(('time law', 'peak-current law', 'width law'),
                                  ((1 - 2**(-2/3))*m**(2/3), kmax/m**(4/3), m**(1/3)*w), quoted):
            show(f'limit of the {text} for {name}', value, q)
    laws = {('skew', 4): ('0.41725', '79.89', '1.981'), ('skew', 15): ('0.39739', '84.19', '2.154'),
            ('pair', 15): ('0.39739', '84.19', '4.308')}
    for (case, k), quoted in laws.items():
        G, r, r2 = 2.0**k, cont[case, k], cont[case, k + 1]
        for text, value, q in zip(('time law', 'peak-current law', 'width law'),
                                  (G**(2/3)*(r2['t'] - r['t']), r['Jinf']/G**(4/3), G**(1/3)*r['ell_J']), quoted):
            show(f'{case} launch, G = 2^{k}, {text}', value, q)
    return events, cont


def pitch(events, cont):
    section('Effect of a finite pitch, pair launch (Section 8.3)')
    lad = {(r['case'], r['h'], int(r['k'])): r for r in events if r['model'] == 'ladder'}
    comp = {(r['case'], r['h'], int(r['k'])): r for r in read('ladder/comparisons.csv')}
    r = comp['pair', 0.25, 4]
    show('time at which the continuum reaches the gain 16', r['t_ref'], '1.41042')
    show('deficit of the sampled continuum peak, percent', -100*r['sample_V'], '0.13')
    show('deficit of the lattice peak at that time, percent', -100*r['fixed_sup_V'], '35.0')
    show('time at which the lattice with pitch 1/4 reaches the gain 16', r['t_ladder'], '1.47775')
    show('peak current of the continuum at the gain 16', cont['pair', 4]['Jinf'], '3212.5')
    show('peak current of the lattice at the gain 16', lad['pair', 0.25, 4]['Jinf'], '3569.4')
    show('peak node voltage of the continuum at the gain 16', cont['pair', 4]['Winf'], '12188')
    show('peak node voltage of the lattice at the gain 16', lad['pair', 0.25, 4]['Winf'], '10497')
    r = comp['pair', 0.25, 8]
    show('excess of the lattice peak current at the gain 256, percent', 100*r['rel_Jinf'], '36.9')
    show('deficit of the lattice peak node voltage at the gain 256, percent', -100*r['rel_Winf'], '40.3')
    for h, q in ((1/4, '9.98'), (1/8, '12.64'), (1/16, '15.56'), (1/256, '16.42')):
        show(f'separation ratio of the lattice current at the gain 256, pitch 1/{round(1/h)}', lad['pair', h, 8]['R'], q)

    section('Accuracy of the simulations (Section 8.4)')
    fields = ('fixed_V', 'fixed_J', 'fixed_Vt', 'fixed_W')
    show('largest error of the lattice with pitch 2^-8 at the gain 256',
         max(comp[case, 1/256, 8][f] for case in ('skew', 'pair') for f in fields), '3.0e-3', '<')
    orders = [np.log2(comp[case, 1/128, k][f]/comp[case, 1/256, k][f])
              for case in ('skew', 'pair') for k in (4, 8) for f in fields]
    show('smallest observed order between the two finest pitches', min(orders), '1.992')
    show('largest observed order', max(orders), '2.000')
    table = {(r['case'], None if r['model'] == 'continuum' else r['h'], int(r['k'])): r for r in events}
    key = lambda r: (r['case'], None if r['model'] == 'continuum' else r['h'], int(r['k']))
    direct = read('ladder/direct.csv')
    show('change under direct integration in physical space, pitch 1/8',
         max(abs(r[k]/table[r['case'], r['h'], int(r['k'])][k] - 1) for r in direct for k in ('t', 'Jinf', 'Winf', 'D')),
         '2.4e-9', '<')
    names = ('t', 'Jinf', 'Winf', 'D', 'width', 'power_ratio', 'ell_J', 'IQR_J', 'R')
    controls = read('ladder/controls.csv')
    for control, text, q in (('spectral_grid', 'halving the number of nodes', '3.6e-8'),
                             ('spectral_time', 'halving the time step', '4.5e-10')):
        rows = [r for r in controls if r['control'] == control and r['k'] > 0]
        show(f'change of the continuum under {text}', max(abs(r[k]/table[key(r)][k] - 1) for r in rows for k in names), q, '<')
    rows = [r for r in controls if r['control'] == 'spectral_box' and r['k'] > 0]
    change = max(abs(r[k]/table[key(r)][k] - 1) for r in rows for k in names)
    print(f'  change of the continuum under a wider interval: {change:.3g}   [1.1e-13, a rounding-level figure that depends on the platform]')
    if change > 1e-11:
        failures.append('wider interval')


def thermal():
    section('Identification of the heat-flux closure (Section 8.5)')
    for r, det, cond in zip(read('thermal/thermal_projections.csv')[::2], ('-0.0320', '-0.0080'), ('80.6', '55.7')):
        show(f"closure ({r['delta']:g}, {r['chi4']:g}), determinant", r['det'], det)
        show('condition number', r['cond2'], cond)
        show('largest error of the two coefficients without noise',
             max(abs(r['delta_hat'] - r['delta']), abs(r['chi4_hat'] - r['chi4'])), '1.7e-8', '<')
    rows = [r for r in read('thermal/thermal_refinement.csv') if r['test'] == 'space_quadrature' and r['sites'] == 32]
    show('largest error of b_2 with 32 sites', max(r['delta_abs_error'] for r in rows), '1.2e-2')
    quoted = {(1.0, 'delta'): ('0.902', '1.110'), (1.2, 'delta'): ('1.011', '1.436'),
              (1.0, 'chi4'): ('-0.0079', '0.0098'), (1.2, 'chi4'): ('0.0667', '0.1455')}
    for r in read('thermal/thermal_noise.csv'):
        if r['block'] == 4:
            for name, text in (('delta', 'b_2'), ('chi4', 'b_4')):
                lo, hi = quoted[r['delta'], name]
                show(f"shared errors, closure ({r['delta']:g}, {r['chi4']:g}), lower end of the 95% range of {text}", r[name + '_q025'], lo)
                show('upper end', r[name + '_q975'], hi)


if __name__ == '__main__':
    phi, psi, a, b = profiles()
    pair_structure(phi, psi)
    evans_scan()
    collapse(phi)
    events, cont = statistics(a, b)
    pitch(events, cont)
    thermal()
    print()
    if failures:
        raise SystemExit(f'{len(failures)} of {count} values differ from the article: ' + '; '.join(failures))
    print(f'VALUES_OK {count} values agree with the article')
