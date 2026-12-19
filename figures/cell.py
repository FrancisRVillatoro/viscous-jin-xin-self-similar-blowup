"""Draw the repeated cell of the active transmission line at its publication size.

Requires Python 3 and Matplotlib only.
Usage: python3 cell.py [--out DIRECTORY]
The file cell.pdf (Figure 1 of the article) is written to the folder pdf beside this file unless
another one is given. Coordinates and stroke widths are in points.
"""
import logging
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.patches import Arc, Circle, Polygon, Rectangle


logging.getLogger('fontTools').setLevel(logging.ERROR)   # notices about the embedded fonts

INK = "#191919"      # wires, components and all labels
CONTROL = "#257de0"  # sensing and control paths
SOURCE = "#f47230"   # controlled source
WIDTH, HEIGHT = 5.95, 2.45


def draw_cell(output):
    """Render a floating controlled voltage source with two sensing inputs."""
    width, height = WIDTH * 72, HEIGHT * 72
    mid = width / 2
    left, right = mid - 157, mid + 157
    rail, sense = 142, 78
    fig = Figure(figsize=(WIDTH, HEIGHT), facecolor="white")
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(0, height))
    ax.set_axis_off()

    def line(points, color=INK, lw=1.1, dashed=False):
        xs, ys = zip(*points)
        ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round",
                solid_joinstyle="round", dash_capstyle="butt",
                ls=(0, (3.4, 2.4)) if dashed else "-")

    def label(x, y, text, color=INK, size=9.5):
        ax.text(x, y, text, color=INK, ha="center", va="center", fontsize=size)

    def arrowhead(x, y, dx, dy, color, length=7, radius=2.7):
        """Draw a solid triangular arrowhead in a cardinal direction."""
        u, v = x - length * dx, y - length * dy
        ax.add_patch(Polygon([(x, y), (u - radius * dy, v + radius * dx),
                             (u + radius * dy, v - radius * dx)],
                             closed=True, facecolor=color, edgecolor="none", zorder=3))

    def resistor(x, y, vertical=False):
        """A 36-point zigzag, centered at (x, y)."""
        path = [(-18, 0)] + [(-16.5 + 3*j, 4*(-1)**j) for j in range(12)]
        path.append((18, 0))
        line([(x + b, y + a) if vertical else (x + a, y + b)
              for a, b in path])

    # The control signal is computed from capacitor voltages. Both input
    # paths are dashed and terminate at the block, not at the top rail.
    half_width = 82
    top = sense + 16
    ax.add_patch(Rectangle((mid - half_width, sense - 16), 2*half_width, 32,
                           facecolor="#f3f8fe", edgecolor=CONTROL, lw=0.95))
    label(mid, sense, r"$e_{n+1/2}=\frac{1}{2}\,r_0 c_0 h\,[f(u_n)+f(u_{n+1})]$", CONTROL)
    line([(mid, top), (mid, rail - 22)], CONTROL, 1, dashed=True)
    arrowhead(mid, rail - 16, 0, 1, CONTROL)

    # The series path continues into the two adjacent cells.
    x_r, x_l = mid - 91, mid + 91
    for start, end in [(16, x_r - 18), (x_r + 18, mid - 17),
                       (mid + 17, x_l - 20), (x_l + 20, width - 16)]:
        line([(start, rail), (end, rail)])
    for x in (8, width - 8):
        for offset in (-3.5, 0, 3.5):
            ax.add_patch(Circle((x + offset, rail), 0.8, color=INK, lw=0))
    resistor(x_r, rail)
    label(x_r, rail + 18, r"$R_h$")
    for j in range(4):
        ax.add_patch(Arc((x_l - 15 + j * 10, rail), 10, 12, theta1=0,
                         theta2=180, lw=1.1, edgecolor=INK, capstyle="round"))
    label(x_l, rail + 18, r"$L_h$")
    for x, index in [(25, "n-1/2"), (mid + 44, "n+1/2"), (width - 25, "n+3/2")]:
        arrowhead(x + 4, rail, 1, 0, INK, length=8, radius=3)
        label(x, rail + 14, rf"$i_{{{index}}}$")

    # The source supplies a positive voltage rise in the current direction.
    line([(mid-17, rail), (mid, rail+14), (mid+17, rail),
          (mid, rail-14), (mid-17, rail)], SOURCE, 1.2)
    for x in (mid - 7, mid + 7):
        line([(x-2.5, rail), (x+2.5, rail)], SOURCE, 1)
    line([(mid+7, rail-2.5), (mid+7, rail+2.5)], SOURCE, 1)
    label(mid, rail + 25, r"$e_{n+1/2}$", SOURCE)

    # Each capacitor is grounded. The resistor is between its sensing tap
    # and the terminal B, so the feedback excludes the resistor drop.
    for x, index, inward in [(left, "n", 1), (right, "n+1", -1)]:
        line([(x, rail), (x, 128)])
        resistor(x, 110, vertical=True)
        line([(x, 92), (x, 55)])
        for y in (55, 50):
            line([(x-10, y), (x+10, y)], lw=1.5)
        line([(x, 50), (x, 32)])
        for y, length in [(32, 9), (28.5, 6), (25, 3)]:
            line([(x-length, y), (x+length, y)])
        ax.add_patch(Circle((x, rail), 2.3, color=INK, lw=0, zorder=4))
        ax.add_patch(Circle((x, sense), 2.4, color=CONTROL, lw=0, zorder=4))
        label(x, rail + 14, rf"$B_{{{index}}}$")
        label(x - inward*17, 110, r"$r_h$")
        label(x - inward*21, 52.5, r"$C_h$")
        label(x - inward*18, sense, rf"$u_{{{index}}}$", CONTROL)
        target = mid - inward * half_width
        line([(x, sense), (target - inward*6, sense)], CONTROL, 1, dashed=True)
        arrowhead(target, sense, inward, 0, CONTROL)

        # The pitch is measured between neighboring shunt centerlines.
        line([(x, 5), (x, 16)], lw=0.65)
        line([(x, 10.5), (mid - inward*10, 10.5)], lw=0.65)
        arrowhead(x, 10.5, -inward, 0, INK, length=6, radius=1.8)
    label(mid, 10.5, r"$h$")
    fig.savefig(output, format="pdf", metadata={
        "Title": "Repeated cell of the active electrical line",
        "Subject": "Controlled series voltage rise from two capacitor voltages",
        "CreationDate": None, "ModDate": None,
    })


if __name__ == "__main__":
    with mpl.rc_context({"pdf.fonttype": 42, "mathtext.fontset": "cm",
                         "font.family": "serif", "font.serif": ["cmr10"],
                         "axes.unicode_minus": False, "text.usetex": False,
                         "savefig.bbox": None}):
        import sys
        out = Path(sys.argv[2]) if sys.argv[1:2] == ["--out"] else Path(__file__).resolve().parent/"pdf"
        out.mkdir(parents=True, exist_ok=True)
        draw_cell(out/"cell.pdf")
        print("CELL_OK 1 panel written to", out.resolve())
