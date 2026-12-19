# Self-similar blow-up in a viscous Jin–Xin system: programs and data

Programs and data for the article

> F. R. Villatoro, *Stable and codimension-two self-similar blow-up in a viscous Jin–Xin system*.

Author: Francisco R. Villatoro, Escuela de Ingenierías Industriales, Universidad de Málaga, Spain. ORCID [0000-0003-4314-6213](https://orcid.org/0000-0003-4314-6213).

They verify the computer-assisted parts of the proofs (Theorems 3.2 and 3.3 and Table 1 of the article), run the numerical experiments of its Section 8, and produce every figure and every floating-point value quoted in the text. The estimates behind the verification are described in the supplementary materials of the article, Sections SM1 to SM5.

## Contents

| Folder | Purpose | In the article |
| --- | --- | --- |
| `certificate/` | Verification, in exact integer and rational arithmetic, of the two similarity profiles and of the count of the eigenvalues of their linearizations, with the input tables and the programs that generate them | Theorems 3.2 and 3.3, Section 5, Sections SM1 to SM3 |
| `observables/` | Enclosures, in exact arithmetic, of the norms and flux observables of the two profiles | Table 1, Section SM4 |
| `ladder/` | Continuum and lattice simulations of the active transmission line | Sections 8.1 to 8.4 |
| `thermal/` | Identification of the heat-flux closure from synthetic temperature data | Section 8.5 |
| `figures/` | Figures of the article and the values quoted in its text | Figures 1 to 8 |

Each folder has its own `README.md` with the details.

## Running everything

On Linux, from this directory,

```bash
bash run_all.sh
```

runs the following stages in order, stops at the first failure and ends with `ALL_CHECKS_PASSED`. The whole run takes about six minutes on two cores.

1. The files are compared with the digests of `SHA256SUMS`.
2. `certificate/run.sh` verifies the two profiles and counts the eigenvalues. It ends with `CERTIFICATE_OK`.
3. `observables/shape.py` computes the enclosures of Table 1. The stage ends with `OBSERVABLES_OK`.
4. The programs of `ladder/` and `thermal/` run the simulations and check them. They end with `LADDER_OK`, `DIMENSIONAL_OK` and `THERMAL_OK`.
5. `figures/values.py` compares 111 values quoted in the article with the computed ones and ends with `VALUES_OK`. Then `figures/cell.py` and `figures/figures.py` write the 19 figure panels to `figures/pdf/` and end with `CELL_OK` and `FIGURES_OK`.

Stages 2 and 3 are the only ones that enter the proofs. They can be run on their own, they use only integer and rational arithmetic, and their outputs are identical on every platform, which the scripts confirm by comparing digests. The other stages use double precision. Their results can differ in the last digits from one platform to another, and their checks use tolerances.

The repository contains no computed results. The tables and figures are written by the programs to `certificate/results/`, `observables/bounds.csv`, `ladder/*.csv`, `thermal/*.csv` and `figures/pdf/`.

The seven tables of `certificate/data/` are the exception. They are the witnesses that the proofs verify, namely the numerical candidates for the two profiles, the approximate inverses used as preconditioners, the polynomial pieces of the profiles and the polynomial of the boundary condition. They can be rebuilt with

```bash
python3 -B certificate/generate_inputs.py
```

as explained in `certificate/GENERATION.md`. They are archived because two of them are floating-point inverses whose last digits depend on the platform, and Table 2 of the article refers to the archived ones.

## Requirements

- Stages 1 to 3 need Bash with the GNU core utilities, Python 3.9 or later with its standard library, and GNU C++17 with 128-bit integers, OpenMP and the undefined-behavior sanitizer.
- Stages 4 and 5 also need NumPy, SciPy and Matplotlib (see `requirements.txt`).
- Rebuilding the input tables also needs the GNU MP development headers and libraries for C and C++.

No network access, downloads, GPU or proprietary software are needed. All the programs were run on x86-64 Linux with CPython 3.13.18, NumPy 2.5.3, SciPy 1.18.1, Matplotlib 3.11.2, GNU g++ 13.3.0 and GMP 6.3.0. The verification, the experiments and the generation of the input tables were also run on a second x86-64 Linux system, the one on which the archived tables were built, with CPython 3.12.16, NumPy 2.3.5, SciPy 1.17.0, GNU g++ 14.2.0 and GMP 6.3.0.

## Notation

The programs keep the names under which they were developed. They correspond to the notation of the article as follows.

- In `certificate/` the radial variable is r = |η| and f(r) = ±F(±r) with matching signs, as in equation (5.1) of the article, where H and P are also defined. The flux is K = P − f′ = H − rf/2. The profile Φ is called `reference` and Ψ is called `odd`. The two factors of the Evans function of Ψ are called `even` and `odd`.
- In `observables/` the symbol Z is the derivative of K, and the quantities `D` and `power` of the table are the gradient ratio and the loss fraction.
- In `ladder/` the fields V, J and W are the dimensionless voltage U, the current I and the node voltage, t is the time ϑ and h is the pitch ΔX. The columns `D`, `ell_J`, `IQR_J` and `R` are the gradient ratio, the effective width, the distance between quartiles and the separation ratio, and `power_ratio` is the inverse of the loss fraction. All quantities of `dimensional.py` are in SI units.
- In `thermal/` the columns `delta` and `chi4` are the coefficients b₂ and b₄.

## License, funding and credits

This material is distributed under the MIT License (see `LICENSE`).

This work was supported by the Universidad de Málaga through project PRO-B4-2026-011 of its Plan Propio de Investigación, Transferencia y Divulgación Científica.

The programs were developed with the assistance of OpenAI ChatGPT, including Codex, and Anthropic Claude, as disclosed in the article. The author is responsible for their content. This material is independent of the earlier dynamic-rescaling software cited in the article.
