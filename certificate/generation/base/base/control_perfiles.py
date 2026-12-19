#!/usr/bin/env python3
"""Control por colocación de la identidad cuadrática en las cinco ramas.

Ejecutar «python3 control_perfiles.py». Escribe control_perfiles.csv junto al
script. Requiere NumPy y SciPy. Cálculo en doble precisión, sin certificación.
Los valores centrales del suplemento son semillas. Las incógnitas libres del
problema de contorno incluyen tanto Phi(0) como Phi'(0).
"""
import csv
import os
from pathlib import Path
import platform

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import scipy
from scipy.integrate import solve_ivp, solve_bvp
from scipy.optimize import minimize_scalar
from numpy.polynomial.polynomial import polyval, polyder


# a0, b0, radios hasta los que se integra el PVI inicial en los lados + y -.
# Los radios evitan el crecimiento del error gaussiano en el disparo inicial.
RAMAS = {
    "reference": (0.098168083668, -0.10939073261, 5.5, 9.25),
    "odd_1": (0.0, -0.21814006800, 9.25, 9.25),
    "asym_2": (-0.89935897474, -0.90363470887, 10.0, 5.5),
    "odd_2": (0.0, -1.79728907067, 10.0, 10.0),
    "asym_3": (3.58473339662, -3.42871754819, 9.0, 12.0),
}
# R, tolerancia, radio de empalme, grado del desarrollo de f, nodos iniciales
# de la zona interior. La última fila modifica discretización y empalme.
CASOS = [(100, 1.e-8, .025, 11, 600), (400, 1.e-8, .025, 11, 600),
         (1600, 1.e-8, .025, 11, 600), (1600, 1.e-9, .0125, 14, 900)]


def serie(r, a, b, grado):
    """f(0)=a, f'(0)=b. Se usa P'=f''-3f/2-rf'/2."""
    c = [a, b]
    z = [a*a/4, 2*a*b/5]
    for n in range(2, grado+1):
        c.append(((n+1)*c[n-2]/2 + (n-1)*z[n-1])/(n*(n-1)))
        z.append(sum(c[i]*c[n-i] for i in range(n+1))/(n+4))
    f, p = polyval(r, c), polyval(r, z)
    return np.array([f, p - polyval(r, polyder(c)) + r*f/2, p])


def sistema(r, y):
    """f=±Phi(±r), U=P-f'+rf/2, P=integral_0^1 t^3 f(tr)^2 dt."""
    f, u, p = y
    return np.array([p-u+r*f/2, -f, (f*f-4*p)/r])


def semilla(x, a, b, corte, grado):
    interior = solve_ivp(sistema, [x[0], corte], serie(x[0], a, b, grado),
                         method="DOP853", rtol=2.e-13, atol=5.e-15,
                         dense_output=True)

    def reducido(r, up):
        # Sólo para generar una semilla exterior. Se omite f' frente a rf/2.
        u, p = up
        f = 2*(u-p)/r
        return [-f, (f*f-4*p)/r]

    if not interior.success:
        raise RuntimeError(interior.message)
    exterior = solve_ivp(reducido, [corte, x[-1]], interior.y[1:, -1],
                         rtol=1.e-7, atol=1.e-11, dense_output=True)
    if not exterior.success:
        raise RuntimeError(exterior.message)
    r = x[x > corte]
    u, p = exterior.sol(r)
    return np.column_stack((interior.sol(x[x <= corte]),
                            np.array([2*(u-p)/r, u, p])))


def resolver(rama, R, tol, inicio, grado, n):
    a0, b0, corte_mas, corte_menos = RAMAS[rama]
    x = np.r_[np.linspace(inicio, 15, n), np.geomspace(15, R, 180)[1:]]
    y = np.vstack([semilla(x, a0, b0, corte_mas, grado),
                   semilla(x, -a0, b0, corte_menos, grado)])

    def ecuaciones(r, y, ab):
        return np.vstack((sistema(r, y[:3]), sistema(r, y[3:])))

    def contorno(ya, yb, ab):
        a, b = ab
        # Dos condiciones aproximadas de cola, 3f(R)+Rf'(R)=0.
        return np.r_[ya[:3] - serie(inicio, a, b, grado),
                     ya[3:] - serie(inicio, -a, b, grado),
                     3*yb[0] + R*sistema(R, yb[:3])[0],
                     3*yb[3] + R*sistema(R, yb[3:])[0]]

    sol = solve_bvp(ecuaciones, contorno, x, y, p=[a0, b0], tol=tol,
                    max_nodes=50000)
    if not sol.success:
        raise RuntimeError(sol.message)
    if max(abs(sol.p - [a0, b0])) > 1.e-5:
        raise RuntimeError("La solución se apartó de la rama " + rama)
    return sol


def diagnostico(rama, R, tol, inicio, grado, n):
    sol = resolver(rama, R, tol, inicio, grado, n)
    a, b = sol.p
    # Gauss-Legendre de 8 puntos en cada celda de la malla adaptada y [0,inicio].
    z, w = np.polynomial.legendre.leggauss(8)
    malla = np.r_[0, sol.x]
    dr = np.diff(malla)[None, :]/2
    r = (malla[:-1] + dr*(1+z[:, None])).ravel()
    pesos = (w[:, None]*dr).ravel()
    y = sol.sol(np.maximum(r, inicio))
    pen = r < inicio
    y[:3, pen] = serie(r[pen], a, b, grado)
    y[3:, pen] = serie(r[pen], -a, b, grado)
    i2 = i4 = iresto = borde = 0.
    colas = {}
    maximo = abs(a)
    for j in (0, 3):
        f, u, p = y[j:j+3]
        v = p-u+r*f/2
        i2 += pesos @ f**2
        i4 += pesos @ f**4
        iresto += pesos @ ((p-f**2/7-2*v)**2)
        etiqueta = 'mas' if j == 0 else 'menos'
        # H recoge la primitiva. En el signo menos la reflexión ya
        # está incluida en f. Ambas colas usan A en la serie en eta.
        colas["A_integral_"+etiqueta]=4*(a*a/4-b)+2*(pesos @ (r*f*f))
        colas["A_directo_"+etiqueta]=R**3*sol.y[j,-1]
        colas["U_min_nodos_"+etiqueta]=min(u)
        # Corrección exacta en intervalo finito, evaluada con los datos del BVP.
        # Los bordes en r=0 se cancelan al sumar los dos semiejes.
        f, u, p = sol.y[j:j+3, -1]
        v = p-u+R*f/2
        borde += R*p*p/7 + 4*(f*p - f**3/21 - f*v + R*f*f/4)
        k = np.argmax(abs(sol.y[j]))
        if 0 < k < len(sol.x)-1:
            pico = minimize_scalar(lambda t: -abs(sol.sol(t)[j]),
                                   bounds=sol.x[[k-1, k+1]], method="bounded",
                                   options={"xatol": 1.e-11})
            maximo = max(maximo, -pico.fun)
        else:
            maximo = max(maximo, abs(sol.y[j, k]))
    defecto = i4/49 - 5*i2 - iresto
    return dict(rama=rama, R=R, tol=tol, inicio=inicio, grado=grado,
                n_interior=n, nodos=sol.x.size, residuo_max=max(sol.rms_residuals),
                phi0=a, dphi0=b, U0=a*a/4-b, max_abs=maximo, cociente=np.sqrt(i4/i2),
                I2=i2, I4=i4, Iresto=iresto, borde=borde,
                defecto_rel=defecto*49/i4, defecto_rel_corregido=(defecto-borde)*49/i4, **colas)


def main():
    print("Python", platform.python_version(), "NumPy", np.__version__, "SciPy",
          scipy.__version__)
    registros = []
    for caso in CASOS:
        for rama in RAMAS:
            fila = diagnostico(rama, *caso)
            registros.append(fila)
            print("{rama:10} R={R:4d} tol={tol:.0e} cociente={cociente:.10f} "
                  "defecto={defecto_rel:.3e} corregido={defecto_rel_corregido:.3e}"
                  .format(**fila), flush=True)
    with Path(__file__).with_suffix(".csv").open("w", newline="", encoding="utf-8") as f:
        escritor = csv.DictWriter(f, fieldnames=registros[0].keys())
        escritor.writeheader()
        escritor.writerows(registros)


if __name__ == "__main__":
    main()
