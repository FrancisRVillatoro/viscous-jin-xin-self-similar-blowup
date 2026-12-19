# Stationary profiles and Evans counts

This directory contains the finite checks behind Theorems 3.2 and 3.3 of the article, for the stable profile (called `reference` here) and the odd profile (`odd`). It verifies candidate data, encloses the spectral functions on the boundary of a rectangle, computes three winding numbers and checks two real root brackets. The analytical arguments that connect these tests to existence, local uniqueness and spectral multiplicities are in Section 5 of the article, and the estimates are described in Sections SM1 to SM3 of its supplementary materials.

## Verify the certificate

From this directory, run

```bash
bash run.sh
```

The script uses Bash, Python 3.9 or later with its standard library, GNU C++17 with signed `__int128`, OpenMP and the undefined-behavior sanitizer, plus `dirname`, `mktemp`, `tee`, `cp`, `sha256sum` and `rm`. It needs a writable temporary directory that allows execution. No network access or external data are required.

The default is four OpenMP threads. Use `OMP_NUM_THREADS=1 bash run.sh` for serial execution. Allow a few minutes. The transport calculation is silent until it finishes. Intermediate files are temporary. To retain them for inspection, remove the `trap` line in a working copy and print the value of `$tmp` after `mktemp`.

A successful run ends with `CERTIFICATE_OK` and exits with status zero. A failed bound, compiler error, sanitizer finding or digest mismatch stops the run. The transcript `checks.txt` and the tables `disks_reference.csv`, `disks_even.csv`, `disks_odd.csv` and `signs.csv` are written to `results/`, and their SHA-256 digests are compared with `expected.sha256`. Every output comes from integer arithmetic, so the outputs do not depend on the platform or on the number of threads.

## Generate the inputs

The seven tables of `data/` are the witnesses that the programs verify. They can be rebuilt from scratch with

```bash
python3 -B generate_inputs.py
```

which also checks the rebuilt tables with `stationary.py` and compares them with the archived ones. See [GENERATION.md](GENERATION.md) for the algorithms, the requirements and the reproducibility of each table.

## Inputs and stationary checks

For each half-line use `r = |eta|` and `f(r) = ±Phi(±r)` with matching signs. The radial state satisfies

```text
f' = r f/2 - H + P,    H' = -f,    r P' = f² - 4P.
```

The same `data/graph.csv` serves both profiles. Its 2,074 records `n,i,j,c` encode integer monomials `c t^n h^i p^j` in the polynomial G for `r f/2`. At r = 24 use `t = 1/576`, `h = H(24)` and `p = P(24)`. The approximation for f(24) is G/12.

Both `data/reference/` and `data/odd/` contain the following candidates.

| File | Interpretation |
| --- | --- |
| `nodes.txt` | Exact decimal rationals. The first line gives the profile value and derivative at zero. Lines 2–97 give the right and left triples (f,H,P) at r = k/4, k = 1,…,96. |
| `inverse.txt.gz` | The 578 by 578 integer matrix divided by 2^72 gives the proposed preconditioner A. |
| `coefficients.txt` | Each row gives the right endpoint r₀, step h and 21 integer coefficients in increasing powers of x = (r₀−r)/h, scaled by 2^58. Each side has 736 inward panels from 22 to 1/2, right side first. |

`stationary.py` expands the entire graph residual and checks its vanishing through degree 32 in t. It verifies the tail contraction and bounds the residual norm by 1.1374970 × 10⁻²⁵, giving an error at r = 24 of at most 9.479142 × 10⁻²⁷. It propagates affine models over 418 steps per profile in units of 10⁻⁷². The input polydisc has radius 10⁻¹⁶. Exact row sums bound the image of the preconditioned shooting map and check the Cauchy contraction on the inner polydisc of radius 10⁻²⁶.

| Computed upper bound | Reference | Odd |
| --- | ---: | ---: |
| Maximum absolute row sum of I − AJ | 5.016703 × 10⁻¹³ | 5.865185 × 10⁻¹³ |
| Image radius | 9.932622 × 10⁻²⁷ | 9.928872 × 10⁻²⁷ |
| Degree-20 panel error | 1.450467 × 10⁻¹⁷ | 1.568657 × 10⁻¹⁷ |

Directed Horner evaluation by dyadic subdivision checks the four profile bounds. In the order `|f|, |rf'/2|, |rf/2|, |r³f|` the strict thresholds are (27.813, 58.650, 61.349, 9647) and (27.811, 58.645, 61.328, 9640.1), respectively. The first three apply on [0,24] and the fourth on [14,24]. For the panel comparison the program starts from the weaker nodal radius 10⁻²⁴ and builds new degree-24 models in units of 2⁻²⁰⁰. All stated decimal upper bounds are rounded upward.

## Spectral calculation

1. `tail.py` checks the adjoint boundary inequalities with rational arithmetic. A terminal row (1,B,C) at r = 22 with |B| and |C| at most 0.105 gives normalized component errors below 2.4 × 10⁻²⁰ at r = 14. The distance between two such normalized rows is below 4.8 × 10⁻²⁰.
2. `region.py` checks the search bounds, regular-column estimates and mesh. It converts the panel coefficients to units of 2⁻⁵⁰ with total profile error below 11 such units. The temporary file `mesh.txt` contains 2,208 panels, ordered by reference right, reference left and odd-profile right.
3. `transport.cpp` uses `center.hpp` to enclose the regular columns at r = 1/2 through degree 105 in 2r, with a Cauchy remainder. The adjoint starts at (1,0,0) at r = 22. At r = 14 the error allowance includes 5 × 10⁻²⁰ per normalized component. On each inward panel the row polynomial has degrees 21 in x and 8 in z, where λ = λ₀ + z/32 and |z| ≤ 1. The program checks the residual including all omitted high-degree terms. Its weighted error uses diagonal weights (2,2u,V).
4. `winding.py` reads the temporary `rows.txt` and pairs rows and columns by transpose. Column 0 has physical initial data (value,slope) = (1,0) and column 1 has (0,1). If U and V are the two resulting pairs on the right and left of the reference profile, the determinant is U₀V₁ − U₁V₀. Products use all polynomial coefficients before disk enclosure. For the odd profile the two right-hand pairings are the even and odd factors, in that order.
5. `signs.py` recomputes the real endpoint enclosures on the right half-line of the odd profile. It uses arbitrary-length integers in units of 2⁻²⁰⁰, degree 150 at the center and degree 29 for the unscaled adjoint on each panel.

## Reading the results

The contour is the counterclockwise boundary of [−1/16, 9/2] × [−107/2, 107/2] in the complex λ-plane. The 1,785 upper segments start at 9/2. Reflection and reversal give 3,570 segments in all. The program joins adjacent disk centers by straight segments. Each segment stays in the union of the two overlapping disks, which excludes zero. The resulting polygon has the same winding as the exact image curve. Each of the four crossing rays (1,0), (0,1), (3,−1), (−7,4) gives the same index.

| File in `results/` | Index | Maximum relative radius, upper bound | Minimum relative overlap, lower bound |
| --- | ---: | ---: | ---: |
| `disks_reference.csv` | 2 | 0.290480666643 | 0.079018438251 |
| `disks_even.csv` | 2 | 0.136821729220 | 0.029970367590 |
| `disks_odd.csv` | 2 | 0.126430758640 | 0.030333329740 |

Each disk CSV lists only the upper segments. `arc` starts at zero. Divide the four endpoint coordinates by 32. Multiply `x + i y` and `R` by `2^exp2` to obtain the image disk center and radius. Divide `rel_1e12` by 10¹² to obtain an upper bound on the ratio of radius to center modulus. Relative overlap is one minus the distance between adjacent centers divided by the sum of radii. All disks exclude zero, consecutive disks overlap strictly and consecutive centers have positive dot product.

In `signs.csv` multiply `lower_U` and `upper_U` by 2⁻²⁰⁰. The endpoints in `lambda` are exact decimals. The signs use the right half-line convention.

| Factor | Column | Lower endpoint | Upper endpoint | Signs |
| --- | ---: | ---: | ---: | --- |
| Odd | 1 | 0.49941611519664 | 0.49941611519665 | +, − |
| Even | 0 | 0.99995189923960 | 0.99995189923961 | −, + |

The brackets have width 10⁻¹⁴. Together with the geometric zeros in the paper, these crossings account for the two zeros of each parity factor, counted with multiplicity. `checks.txt` records the numerical checks before the final file comparisons.
