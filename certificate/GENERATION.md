# Building the input tables of the certificate

The verification programs take seven tables as input, `data/graph.csv` and, for each of the two profiles, `nodes.txt`, `inverse.txt.gz` and `coefficients.txt`. The proofs use these tables only through their residuals, which the verification programs bound, so they do not depend on how the tables were obtained. This file documents how they were obtained and how to rebuild them.

## Two ways to run

Start in the top-level directory on Linux, with the same Python environment for `python3` and its child processes.

1. Rebuild the seven tables in temporary storage, check them with `stationary.py` and compare them with the archived tables.

       python3 -B certificate/generate_inputs.py

   The run takes under a minute. Each table is reported as `IDENTICAL` or, for the two preconditioners, possibly as `ROUNDING` (see the last section). The final messages are `STATIONARY_OK` and a line that begins with `INPUTS_OK`.

2. Save the rebuilt tables to a new directory, after the same stationary checks and without comparing them.

       python3 -B certificate/generate_inputs.py --output rebuilt
       diff -qr certificate/data rebuilt

   The second command is an optional comparison with the archived tables. The driver refuses to overwrite an existing destination. In this mode only `generate_inputs.py`, `stationary.py` and `generation/` are needed under `certificate/`.

## Requirements

Besides the requirements of the verification, generation needs Python 3.10 or later, NumPy, SciPy, Bash, GNU C++17 and the GNU MP development headers and libraries for C and C++ (`gmpxx.h`, `-lgmpxx -lgmp`). Both `python3` and `g++` must be on `PATH`. The temporary area must be writable and allow execution. No network access is needed.

The archived tables were built on x86-64 Linux with CPython 3.12.16, NumPy 2.3.5 with one-thread OpenBLAS 0.3.30 (SkylakeX), SciPy 1.17.0, GNU g++ 14.2.0 and GMP 6.3.0. On a second x86-64 Linux system with CPython 3.13.18, NumPy 2.5.3 with OpenBLAS 0.3.34 (Haswell), SciPy 1.18.1, GNU g++ 13.3.0 and GMP 6.3.0, the graph, the nodes and the panel coefficients were identical to the archived ones, and the two preconditioners differed from them by at most 2.4e-14 per entry and passed all the tests.

## Dependencies and provenance

Only the eleven source files in `generation/` enter the build. The driver copies an explicit list into a temporary directory and maps their Spanish working names, which are preserved from the mathematical development, to the published file names. The archived tables under `data/` are the witnesses of the proofs. Neither those tables nor their digests initialize the shooting method.

| Target | Generating code, relative to generation/ | Intermediate name |
| --- | --- | --- |
| graph.csv | cola/verificar_cola.py --generar | cola/grafo.csv |
| reference/nodes.txt | base/base/control_perfiles.py, semilla/inicio.py, semilla/reproducir.sh and semilla/disparo.cpp | semilla/semilla.txt |
| odd/nodes.txt | impar/semilla/inicio.py and impar/semilla/reproducir.sh using the common collocation and shooting code | impar/semilla/semilla.txt |
| reference/inverse.txt.gz | perfil/certificar_perfil.py --nueva-inversa | perfil/inversa.txt.gz |
| odd/inverse.txt.gz | impar/perfil/certificar_impar.py --nueva-inversa with the common profile routines | impar/perfil/inversa.txt.gz |
| reference/coefficients.txt | coeficientes/generar.py | coeficientes/coef.txt |
| odd/coefficients.txt | impar/coeficientes/generar.py | impar/coeficientes/coef.txt |

### Tail graph and nodes

The tail routine generates the degree-32 polynomial graph recursively from its leading term H minus P, using integer arithmetic. The graph supplies both terminal conditions at radius 24.

The collocation starts use the approximate central values and the stopping radii of the initial-value integrations in the `RAMAS` dictionary of `control_perfiles.py`. They select two of the five branches found in the earlier numerical study that the article cites. The routine makes no claim to find all branches.

| Branch | Initial field | Initial slope | Right cutoff | Left cutoff |
| --- | ---: | ---: | ---: | ---: |
| reference | 0.098168083668 | -0.10939073261 | 5.5 | 9.25 |
| odd_1 | 0 | -0.21814006800 | 9.25 | 9.25 |

DOP853 supplies an interior initial guess. A reduced exterior system continues it to radius 100. SciPy collocation solves for both central parameters, using a local regular series near the origin and a leading algebraic condition at the outer boundary. For the odd start the central value is set to zero and the right triples are copied to the left ray. Multiple shooting refines the central pair and the 96 pairs of triples under the polynomial terminal conditions. The C++ routine transports Taylor solutions and derivatives, condenses the two boundary rows back to the center and solves a two-by-two system for the central correction. The script runs four Newton steps at 384 bits and degree 80, then two at 512 bits and degree 116. One further step at 640 bits and degree 160 checks the rounded 78-significant-digit candidate. It is the 512-bit result that is exported.

### Inverses and panels

The construction uses the original 210-step affine model to propose the two 578 by 578 preconditioners. The flag --nueva-inversa forces a fresh NumPy inverse. Scale the floating-point entries by 2^72, truncate toward zero and store decimal integers in row order, using gzip with mtime zero. Each proposal must pass integer residual tests. The verification program `stationary.py` independently uses the 418-step model of Section SM1 of the supplementary materials to bound the actual preconditioned shooting map.

The panel builders start from the new nodal values and compute degree-20 expansions in the inward coordinate on a dyadic mesh. They use internal scale 2^156 and export 21 integers per panel at scale 2^58. They produce 736 panels per ray. The final checker uses separate degree-24 models and scale 2^200 to bound the exported error.

## Reproducibility of each table

The graph, the nodes and the panel coefficients come from integer arithmetic or from multiple-precision arithmetic followed by rounding to a fixed number of digits. They are expected to be identical on every platform, and the driver stops if they are not.

The two preconditioners are floating-point inverses. Their last digits can depend on the linear algebra library and on the hardware, and the Python and zlib versions can change the gzip container while preserving every integer. The driver therefore compares the integers and reports the largest difference between corresponding entries. A preconditioner that differs from the archived one is equally valid for the proof as long as `stationary.py` accepts it, which the driver checks, but it gives slightly different values of the two bounds of Table 2 of the article. That table, and the digests of `expected.sha256`, refer to the archived preconditioners. To inspect a rebuilt matrix by hand, save the tables with `--output` and compare the decompressed files, for example in Bash

    cmp <(gzip -dc certificate/data/odd/inverse.txt.gz) <(gzip -dc rebuilt/odd/inverse.txt.gz)

The verification never substitutes rebuilt tables for the archived ones, and its inequalities do not assume that the candidate generator converges.
