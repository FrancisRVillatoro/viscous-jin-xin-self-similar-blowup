"""Verify the contour and Taylor bounds, then prepare the transport mesh."""

from fractions import Fraction as Q
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def check(ok):
    if not ok:
        raise ArithmeticError("Contour, coefficient or mesh check failed")


def main():
    a, b = Q(19, 16), Q(27, 16)
    A, B = 28 + 60/b, 63/b
    check(107 - B > 0 and (107 - B)**2 > B*B + A*A/a)
    check(4*(Q(9, 2) + Q(7, 4))**2*(Q(9, 2) + Q(5, 4)) > 28**2)
    check(176**2 + 1712**2 < (32*54 - 1)**2)
    check(3*Q(1, 32) < Q(1, 10))
    check(Q(8) + Q('0.4') + Q('1.6')/(4 - Q(6, 32)) < Q('8.82'))
    check((1 - Q('8.82')*Q(4, 5)/256)**(-256) < 1300)
    check(8*1300*Q(5, 8)**106/Q(3, 8) < Q(1, 2**54))

    # Converting 21 coefficients from 58 to 50 fractional bits.
    check(21*Q(1, 2) + Q(2, 10**17)*2**50 < 11)
    lines = []
    for case in range(3):
        folder = DATA / ('odd' if case == 2 else 'reference')
        x, y = map(Q, (folder/'nodes.txt').read_text().splitlines()[0].split())
        a0 = 0 if case == 2 else 9816808366471416
        b0 = -21814006800071274 if case == 2 else -10939073260086917
        check(case != 2 or x == 0)
        for q, j in [(x, a0), (y, b0)]:
            check(abs(q - Q(j, 10**17)) + Q(1, 10**26) < Q(1, 10**17))

        tab = (folder/'coefficients.txt').read_text().splitlines()
        check(len(tab) == 1472 and (case != 2 or tab[:736] == tab[736:]))
        start = 736 if case == 1 else 0
        pos = Q(22)
        for rec in tab[start:start+736]:
            r, h, *v = rec.split()
            r, h = Q(r), Q(h)
            check(r == pos and 1/h in (16, 32, 64, 128, 256) and (r/h).denominator == 1)
            pos -= h
            f = [(int(c)+128)//256 for c in v]
            check(len(f) == 21 and sum(abs(c) for c in f) < 40*2**50)
            lines.append(' '.join(str(t) for t in (int(r/h), int(1/h), *f)))
        check(pos == Q(1, 2))
    Path('mesh.txt').write_text('\n'.join(lines)+'\n')
    print('REGION_OK  [-1/16,9/2] x [-107/2,107/2]  panels', len(lines))


if __name__ == '__main__':
    main()
