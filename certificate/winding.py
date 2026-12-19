"""Form the Evans determinant and parity factors, then count by integer crossings."""

import csv
from math import isqrt
from pathlib import Path

NAMES = ('reference', 'even', 'odd')
ARCS = 1785
DEGREE = 8


def check(ok, message='invalid transport record'):
    if not ok:
        raise ArithmeticError(message)


def pos(j):
    """Upper contour vertices, counterclockwise, in units of 1/32."""
    right, top, left = 144, 1712, -2
    width = (right-left)//2
    if 2*j <= top:
        return right, 2*j
    if 2*(j-width) <= top:
        return right+top-2*j, top
    return left, 2*(top+width-j)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def prod(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def norm2(a):
    return sum(t*t for t in a)


def upper(a):
    t = norm2(a)
    return 0 if not t else isqrt(t-1)+1


def sum_complex(values):
    x = y = 0
    for a, b in values:
        x += a
        y += b
    return x, y


def convolve(v, w):
    result = [(0, 0)]*(len(v)+len(w)-1)
    for i, a in enumerate(v):
        for j, b in enumerate(w):
            result[i+j] = add(result[i+j], prod(a, b))
    return result


def pairings(record, j, case):
    """Pair a degree-8 row with both regular columns by transpose."""
    x, y = pos(j)
    u, v = pos(j+1)
    check(abs(u-x)+abs(v-y) == 2)
    check(record[:4] == [j, case, (x+u)//2, (y+v)//2] and len(record) == 80)
    U, V, S, E = record[4:8]
    # The row and column units are 2^(S-55) and 2^(-48).
    s = S-103
    check(1 <= U <= 8 and V == (1 if case == 0 else 2) and 0 <= E < 2**62 and abs(s) < 500)
    start = 8 + (DEGREE+1)*6
    A = [[(record[i], record[i+1]) for i in range(base, base+6, 2)]
         for base in range(8, start, 6)]
    values = []
    for base in (start, start+9):
        w = [(record[i], record[i+1]) for i in range(base, base+9, 3)]
        r = record[base+2:base+9:3]
        check(min(r) >= 0)
        p = [sum_complex(prod(a, b) for a, b in zip(row, w)) for row in A]
        # Include the product of both errors.
        e = sum((upper(w[i])+r[i])*((E+h-1)//h) + r[i]*sum(upper(row[i]) for row in A)
                for i, h in enumerate((2, 2*U, V)))
        values.append((p, e, s))
    return values


def multiply(v, w):
    a, e, s = v
    b, h, t = w
    return convolve(a, b), e*(sum(map(upper, b))+h)+h*sum(map(upper, a)), s+t


def determinant(U, V):
    A, r, s = multiply(U[0], V[1])
    B, h, t = multiply(U[1], V[0])
    check(s == t)
    return list(map(sub, A, B)), r+h, s


def enclose(value):
    p, e, s = value
    return p[0][0], p[0][1], e+sum(map(upper, p[1:])), s


def assemble():
    rows = [list(map(int, line.split())) for line in Path('rows.txt').read_text().splitlines()]
    check(len(rows) == 3*ARCS)
    result = [[], [], []]
    for j in range(ARCS):
        U, V, O = [pairings(rows[3*j+k], j, k) for k in range(3)]
        for col, value in zip(result, (determinant(U, V), *O)):
            col.append(enclose(value))
    return result


def crossings(v, direction):
    """Count oriented crossings of a ray. Positive scale factors cancel."""
    a, b = direction
    k = 0
    for (x, y, _, _), (u, w, _, _) in zip(v, v[1:]+v[:1]):
        p, q = a*y-b*x, a*w-b*u
        if p <= 0 < q and x*w > u*y:
            k += 1
        if p > 0 >= q and x*w < u*y:
            k -= 1
    return k


def count(c, name):
    check(len(c) == ARCS and pos(len(c)) == (-2, 0), 'incomplete contour')
    v = c + [(x, -y, r, s) for x, y, r, s in reversed(c)]
    margin = 10**12
    for (x, y, r, s), (u, w, t, e) in zip(v, v[1:]+v[:1]):
        check(r >= 0 and 4*r*r < x*x+y*y and x*u+y*w > 0, 'disk radius or angular jump')
        # Put both disks on the finer of the two integer scales.
        f, g = 2**max(s-e, 0), 2**max(e-s, 0)
        a, b = f*r+g*t, (f*x-g*u, f*y-g*w)
        check(a > 0 and norm2(b) <= a*a, 'disjoint consecutive disks')
        margin = min(margin, (a-upper(b))*10**12//a)
    check(margin > 0, 'no strict overlap')
    indices = [crossings(v, d) for d in [(1, 0), (0, 1), (3, -1), (-7, 4)]]
    check(indices == [2]*4, 'winding number differs from two')
    ratios = [(10**12*r-1)//isqrt(x*x+y*y)+1 for x, y, r, s in c]
    with open('disks_'+name+'.csv', 'w', newline='') as file:
        writer = csv.writer(file, lineterminator='\n')
        writer.writerow('arc re0_32 im0_32 re1_32 im1_32 x y R exp2 rel_1e12'.split())
        for i, disk in enumerate(c):
            writer.writerow([i, *pos(i), *pos(i+1), *disk, ratios[i]])
    print(name, len(v), 'arcs, indices', *indices, 'max relative radius / 1e-12', max(ratios),
          'arc', ratios.index(max(ratios)), 'min overlap / 1e-12', margin)


if __name__ == '__main__':
    for name, disks in zip(NAMES, assemble()):
        count(disks, name)
    print('WINDING_OK')
