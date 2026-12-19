"""Verify the numerical inequalities for the adjoint boundary enclosure."""

from fractions import Fraction as Q
from math import factorial


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def exp_upper(x):
    # For x > 0, the reciprocal of the partial sum bounds exp(-x) above.
    return 1/sum(x**j/factorial(j) for j in range(161))


def main():
    S, R, F, M, A, K, k, nu, U = map(Q, ('14', '22', '20000', '56', '18', '2.3', '6', '.338', '.105'))
    P = 2+A/S**2

    def g(r):
        return 2*F/r**4

    def b(r):
        return (2+A/r**2)/r

    def H(r):
        return 2*M/r

    def E(r):
        return exp_upper(nu*(R**2-r**2)/2)

    def coef(r):
        return 2*M/r**2+H(r)*(2*M*A/r**3+g(r)*K/r)+k*g(r)*(1+H(r)*b(r))

    check(A/2 - M*A**2/S**4 - 2*F*P*K/S**4 - 2 > Q('1.5'), 'b invariance')
    check((Q('0.5')-M*A/S**4 - 2*F*K/S**6)*K-1 > Q('.06'), 'C invariance')
    d1 = Q('0.5')-2*M*A/S**4-2*F*(K+k*P)/S**6
    d2 = Q('0.5')-M*A/S**4-4*F*K/S**6-M*K/(k*S**2)
    check(min(d1, d2) > nu, 'decay rate')
    check(b(R) < Q('.093') and K/R < U, 'terminal disks')
    check(max(U+b(R), (U+K/R)/k) < Q('.2'), 'initial error')
    check(E(S) < Q('8e-22') and E(Q(20)) < Q('1e-6'), 'exponential bounds')
    check(coef(Q(14)) < 22 and coef(Q(20)) < Q('4.22'), 'integral coefficients')
    check(2/(nu*(20+R)) < Q('.141'), 'integral from 20 to 22')
    check((R/4)**2 > Q('.209')**2*2*(R**2/4+4*M), 'real part of alpha/Delta')
    check(H(R) < Q('5.1') and A/R**3 < Q('.0017'), 'bounds at 22')
    guard = (Q('.709') - Q('5.1')*(U+Q('.0017'))
             - Q('.2')*(8*Q('8e-22')+22*6*Q('1e-6')+Q('4.22')*Q('.141')))
    check(guard > Q('.04'), 'nonvanishing of a')
    err = Q('.2')*k*Q('8e-22')/Q('.04')
    check(err == Q('2.4e-20'), 'terminal error')
    print('Terminal radius at r=22', U)
    print('Normalized component error at r=14 <', err)
    print('Distance between normalized rows at r=14 <', 2*err)
    print('TAIL_OK')


if __name__ == '__main__':
    main()
