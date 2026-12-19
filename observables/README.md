# Full-line shape and power bounds

This directory computes the enclosures of Table 1 of the article, as described in Section SM4 of its supplementary materials. The stationary certificate in `../certificate/` supplies both profiles. After verifying it, run the following from this directory with Python 3.9 or later and its standard library.

```bash
python3 -B shape.py > bounds.csv
sha256sum -c expected.sha256
```

The first command writes the table of enclosures and the second compares its digest with the expected one. The script uses integer and rational arithmetic, so its output does not depend on the platform. It checks both strict comparisons before rounding any endpoints. The nine decimal places in the CSV specify outward rounding. The interval widths indicate the accuracy.

For either profile $F$ use $r=|\eta|$ and $f(r)=\pm F(\pm r)$ with matching signs. On each ray the scaled current and its radial derivative satisfy

$$
K=H-rf/2=P-f',\qquad Z=K'=-3f/2-r(P-K)/2.
$$

The sign change between radial and spatial derivatives on the left disappears on squaring. Write $I_g=\int_{\mathbb R}|g|^2$ and $M_g=\sup_{\mathbb R}|g|$. The two derived columns are

$$
D=\sqrt{I_K I_Z}/M_K^2,\qquad
\mathrm{power}=4I_Z/(4I_Z+7I_K).
$$

For positive inputs use the lower endpoints in increasing arguments and the upper endpoints in decreasing arguments to get a lower bound. Reverse these choices for the upper bound. The code compares $D^2$ and uses an integer square root for display. In particular, the printed intervals imply

$$
D_{\rm odd}-2D_{\rm reference}\ge 0.000018461,\qquad
\mathrm{power}_{\rm odd}-\mathrm{power}_{\rm reference}\ge 0.000068199.
$$

## Interior enclosures

The only input files are the two `nodes.txt` tables. We enlarge the certified radius to $\rho=10^{-24}$ for each coordinate. On each quarter interval the calculation restarts at its left node. At zero the two inputs $a,b$ give $f(0)=\pm a$ and $H(0)=a^2/4-b$. Since $|a|\le1$ at the tabulated center, the starting error in either component is bounded by $2\rho+1/S$ including conversion to units $1/S=10^{-50}$. The regular equation determines $P$ there.

On each of four steps per quarter interval let $x=dr-m\in[0,1]$, $d=16$. The degree-24 model $(u,v,w)$ approximates $(f,H,P)$. Coefficient matching with floors constructs it. The error test takes the sums of absolute coefficients of the complete residuals

$$
u_x-\frac{(m+x)u}{2d^2}+\frac{v-w}{d},\qquad
v_x+\frac ud,\qquad
(m+x)w_x+4w-u^2 .
$$

Let $\delta$ be the largest of the three sums after dividing the last by $m$ if $m>0$ and by 4 otherwise. Put $U=\sum_j|u_j|$. Assume a unit error tube in the maximum norm, so $|f^2-u^2|\le(2U+1)|f-u|$. For $m>0$ a Lipschitz bound is

$$
L=\left\lceil\max\left(\frac{m+1+4d}{2d^2},\frac{5+2U}{m}\right)\right\rceil .
$$

Gronwall's inequality gives $E=3^L(e+\delta)$ as a uniform error bound from input error $e$. At $m=0$ the regular inverse of $x\partial_x+4$ has norm $1/4$ by integration against $x^{-4}t^3$ on $[0,x]$. The code verifies $U\le 1/2$. Each integrated equation then has Lipschitz bound at most $1/2$, giving $E=2(e+\delta)$. The checks $E<10^{-12}$ close the tube by continuation and allow propagation from the polynomial endpoint.

Substitution into $f,K,Z$ costs at most $E,13E,170E$ respectively since $r\le24$. For a polynomial $g$ with uniform error $\epsilon$, exact integration of $g^2$ on the step costs an additional error at most $\epsilon(2\sum_j|g_j|+\epsilon)/d$. In computing maxima, on any dyadic cell of length $1/n$ in $x$, the linear interpolant of $g$ has uniform error at most $\sum_j j(j-1)|g_j|/(8n^2)$. The larger absolute endpoint value bounds this interpolant and gives a sample for a lower bound. Each floored Horner operation adds at most one unit at the working scale. Subdivision ends when the upper bound on every cell lies within $10^{-8}$ of the running lower bound.

## Tail comparison

On each ray set $R=24$, $y=(R/r)^2$ and

$$
J=K/y^2,\qquad V=H/y,\qquad W=rf/(2y),\qquad Q=P/y^2.
$$

The stationary tail estimates $|P|\le2y^2$ and $|rf'|\le6y^{3/2}$ give $|J|\le C=9/4$. Write $h=H(R)$, $p=P(R)$ with positive lower and upper endpoints denoted by subscripts $-,+$. The equations $H'=-f$ and $rP'=f^2-4P$ give

$$
V=h+\int_y^1 J,\qquad W=V-yJ,\qquad
Q=p+\frac{2}{R^2}\int_y^1 W^2 .
$$

Hence $|V-h|\le C(1-y)$ and $|W-h|\le C$. The identity for $K'$ gives

$$
\mathcal L J=R^2 Q+6V,\qquad
\mathcal L=4y^2\partial_y+R^2+14y .
$$

For bounded functions $\mathcal L g\ge0$ implies $g\ge0$. Indeed the integrating factor $y^{7/2}\exp(-R^2/(4y))$ vanishes at zero. For $U=c+b(1-y)$ with $c=(R^2p_*+6h_*+4b)/(R^2+14)$,

$$
\mathcal L U=R^2p_*+6h_*+\big[(R^2+4+18y)b-14c\big](1-y).
$$

Use the upper endpoints and $b_+=[2(h_++C)^2+20C]/R^2$. The check $c_+\le C$ gives $\mathcal L U_+\ge |R^2 Q+6V|$ and therefore $|J|\le U_+$. When $h_->C$ and $2(h_--C)^2>6C$, use the lower endpoints and $b_-=[2(h_--C)^2-6C]/(R^2+22)$. Then $\mathcal L U_-\le R^2 Q+6V$, giving $J\ge U_-$. Otherwise take $c_-=b_-=0$ for the trivial lower bound on $|J|$.

The respective bounds on $\int_R^\infty K^2$ are

$$
A_\pm=\frac R7\left(c_\pm^2+\frac49 c_\pm b_\pm+\frac8{99}b_\pm^2\right)
$$

by integrating $y^4U_\pm^2$. Replace $C$ in the bound on $|W-h|$ by $C_*=c_++b_+$. With $w_-=\max(0,h_--C_*)$ and $w_+=h_++C_*$ we obtain bounds $4w_\pm^2/(5R)$ on $\int_R^\infty f^2$. The code checks that $C_*$ and $2w_+/R$ lie below the respective interior lower bounds on $M_K$ and $M_F$.

Finally $K(R)^2=-2\int_R^\infty KK'$ yields $\int_R^\infty Z^2\ge c_-^4/(4A_+)$ by Cauchy–Schwarz. Differentiate the current identity and use the profile equations to get $2K+rK'/2-K''=f^2/2$. Multiplication by $2K'$ and integration give

$$
\int_R^\infty r Z^2=2K(R)^2-Z(R)^2+\int_R^\infty f^2 Z .
$$

Boundary terms vanish by the stationary estimates. Using $|f^2Z|\le 2Z^2+f^4/8$ and $|f|\le 2w_+y/r$ proves the upper bound

$$
\int_R^\infty Z^2\le
\frac{2c_+^2+2w_+^4/(11R^3)}{R-2}.
$$

The two tail contributions are added separately to the interior bounds.
