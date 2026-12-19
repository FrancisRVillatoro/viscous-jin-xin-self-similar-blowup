"""Generate the raw level, comparison and refinement tables next to this file."""
from solver import CASES, Grid, KAPPA, simulate, np
from pathlib import Path
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import chain
import argparse

HERE = Path(__file__).resolve().parent
REFERENCE_N = 16384
NF = 8192
DT = 1/512
L = 16
DEPTH = 8
LONG_DEPTH = 16
PITCHES = [2**(-i) for i in range(1, 9)]


def write(filename, rows):
    with (HERE/filename).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def components(grid, state):
    v, j, vt = grid.fields(state)
    return dict(V=v, J=j, Vt=vt, W=v+vt/KAPPA)


def compare(case):
    ref = Grid(REFERENCE_N, L, True)
    raw, states, _ = simulate(case, ref, LONG_DEPTH, DT)
    ref_obs = raw[:DEPTH+1]
    ref_fields = [components(ref, u) for u in states[:DEPTH+1]]
    times = [r['t'] for r in ref_obs]
    comparison = []
    for h in PITCHES:
        n = int(2*L/h)
        g = Grid(n, L)
        stride = REFERENCE_N // n
        assert stride % 2 == 0
        data, hits, fixed = simulate(case, g, DEPTH, DT, checkpoints=times)
        assert len(fixed) == DEPTH+1
        raw.extend(data)
        for i in range(1, DEPTH+1):
            row, ref_row = data[i], ref_obs[i]
            out = dict(case=case, h=h, N=n, k=i, gain=2**i, t_ref=times[i],
                       t_ladder=row['t'], delay=row['t']-times[i],
                       cells_ref=ref_row['width']/h)
            for key in ('t', 'Jinf', 'Winf', 'D', 'power_ratio', 'width'):
                out['rel_'+key] = row[key]/ref_row[key] - 1
            sampled = {}
            for field, a in ref_fields[i].items():
                offset = stride//2 if field == 'J' else 0
                sampled[field] = a[offset::stride]
                # Sampling alone, with an unchanged continuum trajectory.
                out['sample_'+field] = np.max(abs(sampled[field]))/ref_row[field+'inf'] - 1
            for prefix, sol in [('fixed', fixed[i]), ('level', hits[i])]:
                for field, a in components(g, sol).items():
                    b = sampled[field]
                    out[prefix+'_'+field] = np.linalg.norm(a-b)/np.linalg.norm(b)
                    out[prefix+'_sup_'+field] = np.max(abs(a))/ref_row[field+'inf'] - 1
            comparison.append(out)
        print(f'{case} h={h:g} complete', flush=True)
    return raw, comparison


def refinement(task):
    label, case, n, length, dt, spectral = task
    grid = Grid(n, length, spectral)
    data, _, _ = simulate(case, grid, LONG_DEPTH if spectral else DEPTH, dt)
    print(f'{label} {case} N={n} complete', flush=True)
    return [dict(control=label, **row) for row in data]


def checks():
    for case in CASES:
        yield 'spectral_grid', case, NF, L, DT, True
        yield 'spectral_time', case, REFERENCE_N, L, DT/2, True
        yield 'spectral_box', case, REFERENCE_N*3//2, L*3//2, DT, True
        for n in (128, NF):
            yield 'ladder_time', case, n, L, DT/2, False
            yield 'ladder_box', case, n*3//2, L*3//2, DT, False


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1, choices=(1, 2, 3))
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        cases = [pool.submit(compare, case) for case in CASES]
        tests = [pool.submit(refinement, job) for job in checks()]
        base, errors = zip(*(f.result() for f in cases))
        write('events.csv', list(chain.from_iterable(base)))
        write('comparisons.csv', list(chain.from_iterable(errors)))
        write('controls.csv', list(chain.from_iterable(f.result() for f in tests)))
