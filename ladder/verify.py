"""Regression and algebra tests, including a direct real-space stencil comparison."""
from solver import CASES, Grid, KAPPA, np
from direct import rhs
from experiment import HERE, DEPTH, LONG_DEPTH, PITCHES
import csv


def read(name):
    with (HERE/name).open() as stream:
        return [{k: (v if k in ('case','model','control') else float(v) if v else None)
                 for k, v in row.items()} for row in csv.DictReader(stream)]


def check_operator():
    rng = np.random.default_rng(32870)
    for n in (16, 62, 256, 1024):
        grid = Grid(n)
        v, j = rng.normal(size=(2,n))
        y = grid.encode(v, j)
        a, b, d = grid.fields(y)
        np.testing.assert_allclose([a,b], [v,j], atol=5e-14)
        # Compare derivatives of all modes, including the mean and Nyquist.
        dv, dj, _ = grid.fields(grid.rate*y + grid.source(y))
        vt, jt = rhs(0, np.concatenate((v,j)), grid.h).reshape(2, n)
        for actual, expected in ((dv, vt), (d, vt), (dj, jt)):
            assert np.linalg.norm(actual-expected) < 1e-12*np.linalg.norm(expected)
        drive = (v**2 + np.roll(v**2, -1))/4
        predicted = grid.h*(j@drive - vt@vt - j@j)
        computed = grid.h*(KAPPA*v@dv + j@dj)
        np.testing.assert_allclose(predicted, computed, rtol=2e-13)
    print('Staggered stencil, mean current, Nyquist mode and energy identity passed.')


def main():
    check_operator()
    events = read('events.csv')
    controls = read('controls.csv')
    direct = read('direct.csv')
    comparisons = read('comparisons.csv')
    assert len(events) == len(CASES)*(LONG_DEPTH+1+len(PITCHES)*(DEPTH+1))
    assert len(direct) == len(CASES)*DEPTH
    assert len(comparisons) == len(CASES)*len(PITCHES)*DEPTH
    assert len(controls) == len(CASES)*(3*(LONG_DEPTH+1) + 4*(DEPTH+1))

    def index(row, k=None):
        pitch = None if row.get('model') == 'continuum' else row['h']
        return row['case'], pitch, row['k'] if k is None else k
    tab = {index(row): row for row in events}
    assert len(tab) == len(events)
    for row in events + controls:
        assert abs(row['Vinf']/(25*2**row['k'])-1) < 1e-9
        if row['case'] == 'pair':
            assert max(row['odd_V'], row['even_J']) < 1e-8
        if row['k'] == 0:
            assert row['D'] is None and row['R'] is None and row['J2'] == 0
            continue
        assert row['t'] > tab[index(row, row['k']-1)]['t']
        assert row['power_ratio'] > 1
        assert abs(row['mass'] - tab[index(row, 0)]['mass']) < 2e-7
        np.testing.assert_allclose(
            [row['D'], row['R'], row['ell_J']],
            [row['Vt2']*row['J2']/row['Jinf']**2,
             (row['q75']-row['q25'])/row['ell_J'], (row['J2']/row['Jinf'])**2],
            rtol=1e-13)
    p = max(row['tail'] for row in events if row['model'] == 'continuum')
    assert p < 1e-10
    print(f'Largest reference spectral tail fraction by norm {p:.4g}')
    for case in CASES:
        ref = tab[case, None, LONG_DEPTH]
        print(f"{case} at gain {int(ref['gain'])}  D = {ref['D']:.9g}  R = {ref['R']:.9g}")
        if case == 'skew':
            assert abs(ref['D']-1.22577255) < 2e-6 and abs(ref['R']-0.633052) < 2e-6
        else:
            assert abs(ref['D']-2.45154520) < 2e-6 and abs(ref['R']-115.33790) < 1e-4

    def delta(rows, keys):
        return max(abs(row[k]/tab[index(row)][k]-1) for row in rows for k in keys)
    base = ('t','Jinf','Winf','D')
    d = delta(direct, base)
    print(f'Direct real-space DOP853 check, maximum relative difference {d:.4g}')
    assert d < 1e-8
    for test in sorted({row['control'] for row in controls}):
        rows = [r for r in controls if r['control']==test and r['k']>0]
        d = delta(rows, base+('width','power_ratio','ell_J','IQR_J','R'))
        print(f'{test} maximum relative difference {d:.4g}')
        assert d < (1e-7 if test == 'spectral_grid' else 1e-8)

    # Fixed-time errors avoid comparing maxima at different physical sites.
    errors = {index(row):row for row in comparisons}
    for case in CASES:
        for k in (4,8):
            last = errors[case, PITCHES[-1], k]
            prev = errors[case, PITCHES[-2], k]
            p = [np.log2(prev['fixed_'+a]/last['fixed_'+a]) for a in ('V','J','Vt','W')]
            print(f'{case} gain {2**k} finest two pitches, observed orders '
                  + ' '.join(f'{a:.5f}' for a in p))
            assert min(p)>1.96 and max(p)<2.04
            assert last['fixed_W'] < 0.0031
    print('LADDER_OK')


if __name__ == '__main__':
    main()
