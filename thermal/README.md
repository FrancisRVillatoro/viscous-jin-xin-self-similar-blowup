# Separating flux spreading and a fourth spatial derivative

This directory contains the experiment of Section 8.5 of the article. The synthetic check asks whether two closures with the same long-wave expansion can be distinguished using only temperature snapshots. The pulse, time interval, spatial weights, sampling pattern and noise law are prescribed. No measurements or material-specific estimates enter the calculation.

## Reproduction

Run these commands in this directory with Python 3, NumPy and SciPy installed.

```bash
python3 -B thermal.py
python3 -B check_thermal.py
```

The first command writes five CSV files in a few seconds on one CPU. The second runs separate consistency checks without writing results and ends with `THERMAL_OK`. All code and CSV quantities are dimensionless. The column names `delta` and `chi4` denote $b_2$ and $b_4$, respectively. The code constant `MU` denotes $\kappa_0$. The time $s$, the window $h(s)$ and the weights $w_q$ of this file are $\vartheta$, $\chi(\vartheta)$ and $\phi_q$ in the article.

## Fixed scales and the two closures

For temperature perturbation $u$ and flux $J$, take

$$
u_t=-J_x,\qquad \tau J_t+J=\varepsilon u^2-\mu u_x+\delta J_{xx}+\chi_4 u_{xxx}.
$$

Let $L_c=\sqrt{\delta_0}$, $U_c=L_c/(2\varepsilon\tau)$ and $J_c=U_c L_c/\tau$. Use the same reference $\delta_0>0$ for both runs. With $X=x/L_c$, $s=t/\tau$, $U=u/U_c$ and $I=J/J_c$, the equations become

$$
U_s=-I_X,\qquad I_s=b_2 I_{XX}-I-\kappa_0 U_X+U^2/2+b_4 U_{XXX},
$$

where $b_2=\delta/\delta_0$, $b_4=\chi_4\tau/\delta_0^2$ and $\kappa_0=\mu\tau/\delta_0=1/2$. Flux spreading acts on $I$ in the relaxation equation. The competing term supplies a fourth derivative of $U$ after eliminating $I$.

Linearization about zero gives $\lambda^2+(1+b_2 k^2)\lambda+\kappa_0 k^2+b_4 k^4=0$. The slow root satisfies

$$
\lambda=-\kappa_0 k^2+(\kappa_0 b_2-\kappa_0^2-b_4)k^4+O(k^6).
$$

Both $(b_2,b_4)=(1,0)$ and $(1.2,0.1)$ give $-k^2/2+k^4/4$ through this order. The test therefore uses finite spatial scales and a transient.

## Weak equations from snapshots

On the periodic interval $[-12,12)$, start with zero flux and the periodization of $0.1\exp[-X^2/(2\cdot0.45^2)]$. Over $0\leq s\leq4$, set $h(s)=\sin^4(\pi s/4)$. Let $w_q$ be the periodization of $\exp(-X^2/8)\cos(qX)$ for $q=1,2.5$. These weights give different emphasis to wavelengths within the bandwidth of the initial pulse. The nearest copies on both sides suffice in double precision.

Eliminating $I$ gives

$$
U_{ss}+U_s-\kappa_0 U_{XX}+(U^2/2)_X=b_2 U_{sXX}-b_4 U_{XXXX}.
$$

For each $w=w_q$, integrate against $hw$ over the full space-time window. Periodicity and $h=h'=0$ at the two times remove boundary terms. Writing $\langle f\rangle=\int_0^4\int_{-12}^{12}f\,dX\,ds$, the two rows of $M(b_2,b_4)^T=b$ are

$$
\begin{aligned}
M_{q,:}&=(A,B),\\
A&=-\langle h'w'' U\rangle,\qquad B=-\langle hw^{(4)}U\rangle,\\
b_q&=\langle ((h''-h')w-\kappa_0hw'')U-hw'U^2/2\rangle.
\end{aligned}
$$

Derivatives act exclusively on known weights. Computing these moments needs spatially resolved snapshots, including the pointwise square of $U$ before integration. The two traces $\int w_q U\,dX$ alone are insufficient. No flux samples, reconstructed derivatives of $U$, regularization or positivity constraints are used. The two nonparallel rows determine the parameters for the specified data. Rank can fail for other excitations or weights.

## Numerical checks

The forward solver uses Strang splitting on 384 uniform spatial nodes with 3,200 steps. Each retained mode $|m|<384/3$ advances by the exact linear matrix exponential between quadratic flux kicks. The strict one-third cutoff removes quadratic aliasing. Sample $U$ on 192 sites at 161 times including both endpoints. Apply periodic trapezoidal quadrature in space and trapezoidal quadrature in time. Here $h$, $h'$ and $h''$ all vanish at the endpoints.

| Truth $(b_2,b_4)$ | $\det M$ | $\mathrm{cond}_2(M)$ | Absolute error in $b_2$ | Absolute error in $b_4$ |
|---|---:|---:|---:|---:|
| (1, 0) | −0.031988 | 80.56 | 1.64e−8 | 1.26e−10 |
| (1.2, 0.1) | −0.008023 | 55.72 | 1.24e−8 | 1.63e−9 |

The condition numbers use unscaled rows and columns. Doubling both solver resolutions changes sampled $U$ by at most $7.7\times10^{-10}$. Reducing the number of time intervals from 160 to 20 raises the maximum absolute $b_2$ error to $6.92\times10^{-5}$. Reducing the spatial sample count from 192 to 32 at 160 time intervals gives a maximum error of about 0.0125. The optional check compares the weight derivatives with spectral differentiation and independently integrates the eliminated equation in $(U,U_s)$ by DOP853. On 192 nodes the two time integrators agree in $U$ within $1.1\times10^{-9}$.

## Sensitivity to observation errors

Add centered Gaussian errors with standard deviation 0.001, equal to 1% of the initial peak, before taking any moments. Errors are independent across samples or shared within disjoint blocks of four consecutive frames and four adjacent sites. Blocks start at the first time and leftmost site. The final zero-weight frame is left unchanged. Draw 1,000 realizations per case and pattern with NumPy's default generator seeded once at 271828. Recompute both columns of $M$ and the right side for each draw.

| Truth | Noise pattern | SD of fitted $b_2$ | SD of fitted $b_4$ | Central 95% of fitted $b_4$ |
|---|---|---:|---:|---:|
| (1, 0) | Independent | 0.01350 | 0.001118 | [−0.00224, 0.00206] |
| (1, 0) | Shared blocks | 0.05264 | 0.004345 | [−0.00794, 0.00984] |
| (1.2, 0.1) | Independent | 0.02762 | 0.005179 | [0.09018, 0.11010] |
| (1.2, 0.1) | Shared blocks | 0.10640 | 0.019700 | [0.06670, 0.14549] |

The central 95% ranges of the fitted $b_2$ overlap under shared errors, while those of $b_4$ remain separated. Negative fits near $b_4=0$ are retained as estimation errors. The intervals describe these simulated draws only. The test assumes known remaining coefficients, resolved temperature fields, periodic boundaries and a correctly specified closure. It gives no empirical evidence about the dominant mechanism in a real material.

## Output files

- `thermal_projections.csv` gives each row of $M$, $b_q$, the slope and intercept of $b_4=(b_q-A b_2)/B$, and the noiseless solution.
- `thermal_signals.csv` gives $U(0,s)$ and the two integrals $\int w_q U\,dX$ for illustration.
- `thermal_draws.csv` contains all 4,000 paired estimates. The block value is the side length in samples.
- `thermal_noise.csv` reports means, sample standard deviations, root mean square errors, quantiles and linearized standard deviations. The latter use $d\theta=M^{-1}(db-dM\,\theta)$ with sensitivities summed inside each noise block before computing their Euclidean norm and multiplying by 0.001.
- `thermal_refinement.csv` separates forward-grid and quadrature changes. For forward rows, `max_U_change` compares with a 768-node, 6,400-step solution on the common observation grid. Fourier interpolation supplies 192 samples from the 96-node forward run.
