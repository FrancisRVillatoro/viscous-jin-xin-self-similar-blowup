# Active transmission line: lattice and continuum simulations

These programs produce the simulations of Sections 8.1 to 8.4 of the article. Two smooth localized launches test voltage gain, terminal stresses and the spatial distribution of current. Both start with zero current. There is no prescribed similarity profile, fitted center, fitted clock or imposed reflection symmetry. The calculations concern finite levels in an ideal, unclipped periodic model. They do not establish a singularity of any circuit or identify a limiting profile.

## Reproduction

The programs need Python 3 with NumPy and SciPy. No data downloads or compilation are needed. From this directory, generate the four CSV tables and check them with

~~~bash
python3 -B experiment.py --jobs 3
python3 -B direct.py
python3 -B verify.py
~~~

The last line should be `LADDER_OK`. The worker count can be reduced to one. Each worker uses single-threaded FFTs and BLAS. The first command takes about one minute. The checks use tolerances because floating-point results can vary across platforms in their last digits. The dimensional example of Section 8.3 of the article is computed separately by `python3 -B dimensional.py`, which ends with `DIMENSIONAL_OK`.

The symbols of this directory correspond to those of the article as follows. V, J and W are the dimensionless voltage U, the current I and the node voltage U + U_ϑ/κ. The time t is ϑ and the pitch h is ΔX. The column `gain` is G, `D` is the gradient ratio, `ell_J` the effective width of the current, `IQR_J` the distance between its quartiles and `R` the separation ratio. The column `power_ratio` is the input power divided by the loss, that is, the inverse of the loss fraction of the article.

## Equations and initial data

The coordinates and fields are expressed in units of √δ, τ, Vₛ and Vₛ√δ/τ, respectively, with Vₛ = √δ/(2ετ). The parameters are τ = δ = 1, μ = κ = ε = 1/2 and α = a = 0. The dimensionless fields satisfy

    V_t = −J_x
    J_t = J_xx − J − κ V_x + V²/2
    W   = V + V_t/κ.

The periodic box is [−L,L) with L = 16. For g(x) = exp(−x²/2), the two launches are

    skew    V(x,0) = 25 g(x) [1 + x³ g(x)/4]
    pair    V(x,0) = 25 x exp[(1−x²)/2].

The second launch is odd with positive voltage on the right. Its two absolute maxima start at ±1. The periodic extension of the samples has exponentially small endpoint mismatch, below 10⁻⁵¹ in voltage. A wider box tests the effect of this truncation. The continuum launch is the projected Fourier representation. At gain one the table records the specified zero launch current exactly.

The ladder has N nodes xₙ = −L + nh and N links xₙ + h/2. With jₙ denoting the right link current at node n and all indices cyclic,

    dVₙ/dt = −(jₙ − jₙ₋₁)/h
    djₙ/dt = (jₙ₊₁ − 2jₙ + jₙ₋₁)/h² − jₙ
             − κ(Vₙ₊₁ − Vₙ)/h + (Vₙ² + Vₙ₊₁²)/4.

The pitch h takes all eight dyadic values from 1/2 through 1/256. At every pitch both initial peaks are represented on the nodes. An FFT diagonalizes the linear ladder equations. The difference and link-average symbols are 2 sin(kh/2)/h and cos(kh/2), with the link phase removed. Every discrete mode is included, and the quadratic source is evaluated on the native nodes. The independent continuum spatial discretization uses derivative k in the same phase convention and average multiplier one. It retains |m| < N/3 at k = πm/L with N = 16384 quadrature nodes. Products at these nodes give the alias-free Galerkin projection.

## Integration, measurements and controls

The main integrator in `solver.py` is the fourth-order Cox–Matthews exponential Runge–Kutta method applied to the two modal eigencomponents. The zero mode includes the driven mean current. Between gains 2ʳ and 2ʳ⁺¹ the time step is 2⁻⁹ 2^(−2r/3). The first detected rising crossing of max |V| = 25 × 2ʳ is located by a scalar root search with a partial step from the preceding time. The continuum uses local degree-12 interpolation for spatial extrema. The ladder records actual site or branch extrema. Linear interpolation is used only for the ladder half-height width.

- `events.csv` contains 178 rows. For each launch, the continuum reaches gain 65536 through 17 levels including launch. Each of the eight ladders reaches gain 256 through nine levels. The continuum column h denotes quadrature spacing. Use the model column to distinguish the two systems.
- `comparisons.csv` contains 128 rows for all positive k up to eight, with gain = 2ᵏ. The time delay equals ladder time minus continuum time. The columns beginning with `rel_` are the ratios of the ladder event values to the continuum event values minus one. The column `cells_ref` equals continuum positive-lobe FWHM divided by pitch.
- The fields `fixed_V`, `fixed_J`, `fixed_Vt` and `fixed_W` measure the relative Euclidean norm of the field difference at the **same continuum crossing time**. The reference samples coincide with the native nodes or midlinks, with no interpolation or recentering. The corresponding `level_` columns compare the fields at each system's own crossing time. Columns containing `_sup_` give signed relative deviations of maxima of absolute fields from continuum extrema. Columns beginning with `sample_` report that deviation for samples of the unchanged continuum solution alone.
- `controls.csv` repeats the spectral calculation at N = 8192, at half time step, and on [−24,24) with unchanged spatial spacing. Each control changes one setting at a time. The half-step and wider-box controls also cover ladders at h = 1/4 and 1/256.
- `direct.csv` uses `direct.py` to integrate the primitive staggered equations at h = 1/8 by adaptive DOP853. Its relative and absolute tolerances are 2 × 10⁻¹² and 10⁻¹². It does not use any Fourier transformations or the main time integrator. Across the two launches and eight nonzero levels, the largest relative change in time, maximum current, maximum loaded voltage or D was 2.37 × 10⁻⁹ or less.

## Reading the observables

The suffix `inf` denotes a spatial absolute maximum, and the suffix `2` denotes the spatial L² norm, with squared norm h Σ fₙ². The symbols Vt and W denote the exact voltage derivative from current divergence and the loaded voltage, respectively. All field maxima are measured separately at each crossing. They need not occur at the same site. No history maximum, component rating or saturation threshold is assumed.

The columns `Vmax`, `Vmin`, `xplus` and `xminus` refer to signed extrema and their positions. The `width` column is the full width of the dominant positive lobe at half height. The columns `odd_V` and `even_J` measure the peak-normalized reflection defects of voltage and current. These are symmetry checks for the pair only. The `mass` column gives the integral of V. The `tail` column is the largest ratio of the spectral norm over the highest approximately 15% of nonnegative modes to the norm over all nonnegative modes, taken over V, J and Vt.

With N(V) denoting the quadratic link drive or its continuum counterpart, periodic summation by parts gives

    E = (κ ||V||₂² + ||J||₂²)/2
    dE/dt = ⟨J,N(V)⟩ − ||J||₂² − ||V_t||₂².

The corresponding columns are `energy`, `power_in`, `loss_J`, and `loss_Vt`. The `power_ratio` column divides the input power by the sum of the two losses. At zero launch current this ratio and the current shape measurements are undefined and left blank.

    D = ||J||₂ ||V_t||₂ / ||J||∞²
    ell_J = ||J||₂² / ||J||∞²
    IQR_J = q75 − q25
    R = IQR_J / ell_J.

The quartiles use the probability density J² / ||J||₂² on the unwrapped box starting at −L. For the ladder, each link current is constant over its cell. For the continuum, J is evaluated at 2N points, so J² fits below Nyquist. Analytic integration of its Fourier modes and local degree-12 interpolation give the CDF crossings. This coordinate-dependent choice of cut assumes the current concentrations stay clear of both ends. Two well-separated, equally energetic lobes can place the quartiles in different lobes. If one lobe carries less than a quarter of the total mass in J², this diagnostic may miss it.

## Numerical interpretation

At the continuum pair crossing of |V| = 400, sampling the continuum on h = 1/4 lowers its peak by 0.126%. The evolved ladder peak at the same time is lower by 34.98%. The timing discrepancy therefore exceeds the sampling effect. At each system's own crossing of |V| = 6400, this ladder draws 36.9% higher peak current while reaching 40.3% lower peak loaded voltage than the continuum.

Between h = 1/128 and 1/256, the observed fixed-time convergence orders of V, J, Vt and W range from 1.992 to 2.000 at gains 16 and 256 for the two launches. At gain 256, the finest relative field errors are below 0.0030 for all four fields. The spectral resolution control changes the nine quantities checked in `verify.py` by at most 3.58 × 10⁻⁸ in relative terms through gain 65536. The corresponding changes on halving the time step and enlarging the box are below 4.5 × 10⁻¹⁰ and 1.1 × 10⁻¹³. These are measured sensitivities, with no rigorous continuum error bound implied.

At continuum gain 65536, D is 1.225773 for the skew pulse and 2.451545 for the pair. For the skew pulse R changes from 0.6154 at gain 16 to 0.6331 at gain 65536. For the pair it grows from 5.4304 to 115.3379, with final current quartiles at ±6.16384. Those observations support two spatially separated concentrations in the odd launch at the tested levels. Odd symmetry alone cannot select a unique similarity profile.
