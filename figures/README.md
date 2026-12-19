# Figures and quoted values

This directory produces the figures of the article and the double-precision and simulation values quoted in its text. Nothing here enters the proofs. Run the experiments of `../ladder` and `../thermal` first, since their tables are read here.

```bash
python3 -B values.py
python3 -B cell.py
python3 -B figures.py
```

`values.py` prints each value next to the figure printed in the article and ends with `VALUES_OK` when all of them agree at the quoted precision. `cell.py` draws the circuit of Figure 1 and `figures.py` the 18 panels of Figures 2 to 8, one PDF file per panel, in the folder `pdf/`. They end with `CELL_OK` and `FIGURES_OK`. Both accept `--out DIRECTORY`, and `figures.py` also accepts the names of the groups to draw. The three commands take about two minutes. They need NumPy, SciPy and Matplotlib.

| File of `pdf/` | Figure of the article |
| --- | --- |
| `cell.pdf` | 1, cell of the active transmission line |
| `profiles_a.pdf` to `profiles_d.pdf` | 2, the two profiles and their fluxes |
| `modes_a.pdf`, `modes_b.pdf` | 3, additional eigenfunctions of the odd profile |
| `launches_a.pdf`, `launches_b.pdf` | 4, voltage of the two launches |
| `collapse_a.pdf` to `collapse_d.pdf` | 5, collapse onto the stable profile |
| `separation_a.pdf`, `separation_b.pdf` | 6, flux statistics against the gain |
| `pitch_a.pdf`, `pitch_b.pdf` | 7, errors of the lattice |
| `thermal_a.pdf`, `thermal_b.pdf` | 8, estimates of the closure coefficients |

The modules behind the two scripts are the following.

- `profiles_fp.py` samples the two profiles on the line in double precision, restarting the integration of the profile equations at the nodes of `../certificate/data` every quarter unit.
- `spectral_fp.py` evaluates the Evans function in double precision, with the Taylor series of the regular solutions at the origin and the adjoint row transported inward from r = 22, and computes the two additional eigenvalues of the odd profile and their eigenfunctions. It shares no code with the verification programs, and it reproduces the two certified eigenvalues to twelve digits.
- `rescaling.py` runs the continuum solver of `../ladder` for the two launches, estimates the blow-up time and point of each concentration at the highest gain from the peak of the voltage, and rescales the fields at lower gains to similarity variables.
