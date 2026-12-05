#!/usr/bin/env python3
"""Figures of new-theorem-1-over-pi-minus-3 (Maher EL HMISSI, 2026).

    python3 make_figures.py      # writes fig0..fig4 (PNG) next to this file

Needs numpy, matplotlib and mpmath. About 20 s.
"""
import math
from pathlib import Path

import matplotlib
import mpmath as mp
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

HERE = Path(__file__).resolve().parent
CREDIT = ("Maher EL HMISSI, 2026  ·  "
          "github.com/Maher75017/new-theorem-1-over-pi-minus-3")
GREY = "#6b6b6b"
COLORS = {"A": "#1f4e79", "A½": "#6fa8dc", "B": "#9c4a1a", "B′": "#e69f00"}

# name: (a(n), b(n), value of the continued fraction)
FORMULAS = {
    "A": (lambda n: 7 * n * n + 17 * n + 7,
          lambda n: 2 * n * n * (2 * n - 1) ** 2,
          lambda: 1 / (mp.pi - 3)),
    "A½": (lambda n: 28 * n * n + 96 * n + 69,
           lambda n: 32 * n * n * (2 * n + 1) ** 2,
           lambda: 1 / (5 - 4 * mp.sqrt(2) * mp.log(1 + mp.sqrt(2)))),
    "B": (lambda n: 10 * n * n + 11 * n + 4,
          lambda n: -4 * n * n * (2 * n - 1) ** 2,
          lambda: 2 / (3 * mp.log(3) - 4 * mp.log(2))),
    "B′": (lambda n: 20 * n * n + 26 * n + 9,
           lambda n: -9 * n * n * (2 * n - 1) ** 2,
           lambda: 3 / (10 * mp.log(2) - 6 * mp.log(3))),
}
VALUES = {"A": "1/(π − 3)", "A½": "1/(5 − 4√2 log(1+√2))",
          "B": "2/ln(27/16)", "B′": "3/ln(1024/729)"}


def style():
    """Plain matplotlib settings (sizes 10/9/8 pt, open frame)."""
    plt.rcParams.update({
        "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
        "legend.fontsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "legend.frameon": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "savefig.bbox": "tight", "pdf.fonttype": 42,
    })


def add_credit(fig, y=-0.01):
    fig.text(0.995, y, CREDIT, ha="right", va="top", fontsize=8, color=GREY)


def convergents(a, b, n_max):
    """Numerators p(0..n_max) and denominators q(0..n_max), exact."""
    p, q = [1, a(0)], [0, 1]
    for n in range(1, n_max + 1):
        p.append(a(n) * p[-1] + b(n) * p[-2])
        q.append(a(n) * q[-1] + b(n) * q[-2])
    return p[1:], q[1:]


# generating functions of the normalised numerators (see note/)
def gen_a(z):
    """A: sum of 4^n p(n)/(2n+1)! z^n."""
    s = np.sqrt(1 - 8 * z + 0j)
    return (9 + 6 * s - s ** 2) / (2 * s ** 5) * np.sqrt((3 - s) / (1 + s))


def gen_a_half(z):
    """A½: sum of p(n-1)/(2 (2n)!) z^n."""
    s = np.sqrt(1 - 8 * z + 0j)
    return ((9 - 6 * s - s ** 2) / (4 * s ** 5)
            * np.sqrt((1 + s) * (3 + s) / 8))


def fig_diagram():
    """Figure 0: the steps of the proofs of A and A½."""
    fig = plt.figure(figsize=(7.2, 5.2))
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    boxes = {  # key: (x centre, y centre, width, text)
        "rec": (5, 9.0, 6.4, "p(n), q(n): the three-term recurrence"),
        "norm": (5, 7.55, 8.6, "Normalise:   A: 4ⁿ p(n) / (2n+1)!     "
                 "A½: p(n−1) / (2·(2n)!)"),
        "ode": (5, 6.05, 8.6, "Linear differential equation for the "
                "generating functions,\nfactorised into an operator of "
                "order 2"),
        "num": (2.75, 4.35, 4.3, "Numerators: an explicit algebraic\n"
                "function of s = √(1 − 8z)"),
        "den": (7.25, 4.35, 4.3, "Denominators: variation of constants\n"
                "(arctan for A, artanh for A½)"),
        "sing": (5, 2.7, 8.6, "On the circle |z| = 1/8 the only singularity "
                 "is z = 1/8:\nFlajolet–Odlyzko transfer theorem"),
        "lim": (5, 1.15, 8.6, "A:  p(n)/q(n) → 1/(π − 3)          "
                "A½:  p(n)/q(n) → 1/(5 − 4√2 log(1+√2))"),
    }
    height = {"rec": 0.75, "norm": 0.75, "lim": 0.8}
    for key, (xc, yc, w, text) in boxes.items():
        h = height.get(key, 1.05)
        last = key == "lim"
        ax.add_patch(FancyBboxPatch(
            (xc - w / 2, yc - h / 2), w, h,
            boxstyle="round,pad=0.02,rounding_size=0.15",
            fc="#dbe8f5" if last else "#f4f4f4",
            ec=COLORS["A"] if last else "#9a9a9a", lw=1.3 if last else 0.9))
        ax.text(xc, yc, text, ha="center", va="center", fontsize=9.5,
                fontweight="bold" if last else "normal",
                linespacing=1.4)
    arrows = [("rec", "norm"), ("norm", "ode"), ("ode", "num"),
              ("ode", "den"), ("num", "sing"), ("den", "sing"),
              ("sing", "lim")]
    for a, b in arrows:
        xa, ya = boxes[a][0], boxes[a][1] - height.get(a, 1.05) / 2
        xb, yb = boxes[b][0], boxes[b][1] + height.get(b, 1.05) / 2
        ax.annotate("", xy=(xb, yb + 0.03), xytext=(xa, ya - 0.03),
                    arrowprops=dict(arrowstyle="-|>", color="#555555",
                                    lw=1.1, shrinkA=0, shrinkB=0))
    ax.text(0.2, 9.85, "How the proofs of A and A½ work", fontsize=10.5,
            va="top")
    add_credit(fig, y=0.02)
    return fig


def fig_relief():
    """Figure 1: 3D relief of log10|G(z)| for A."""
    x = np.linspace(-0.45, 0.40, 341)
    y = np.linspace(-0.35, 0.35, 280)  # even count: y = 0 is not on the grid
    X, Y = np.meshgrid(x, y)
    lo, hi = -0.2, 3.0
    L = np.clip(np.log10(np.abs(gen_a(X + 1j * Y))), lo, hi)
    fig = plt.figure(figsize=(7.2, 4.3))
    ax = fig.add_axes((0.0, 0.0, 1.0, 0.84), projection="3d")
    ax.plot_surface(X, Y, L, cmap="viridis", vmin=lo, vmax=hi,
                    rcount=170, ccount=170, linewidth=0, antialiased=True)
    # the circle of convergence |z| = 1/8, drawn on the surface
    t = np.linspace(0.02, 2 * np.pi - 0.02, 400)
    zc = 0.999 * np.exp(1j * t) / 8
    lc = np.clip(np.log10(np.abs(gen_a(zc))), lo, hi) + 0.03
    ax.plot(zc.real, zc.imag, lc, color="white", lw=1.4, ls="--",
            zorder=10)
    ax.scatter([1 / 8], [0], [hi], color="black", s=18, depthshade=False)
    ax.text(1 / 8 + 0.02, 0.02, hi + 0.15, "z = 1/8", fontsize=9)
    ax.set_xlabel("Re z", labelpad=4)
    ax.set_ylabel("Im z", labelpad=4)
    ax.set_zlabel("log₁₀ |G(z)|", labelpad=2)
    ax.set_zlim(lo, hi + 0.3)
    ax.view_init(elev=28, azim=-125)
    ax.set_box_aspect((1.2, 1, 0.75), zoom=1.15)
    fig.text(0.02, 0.99, "Formula A, 1/(π − 3): generating function G(z) of "
             "the normalised numerators.\nOn the circle |z| = 1/8 (dashed) it "
             "blows up only at z = 1/8.", va="top", fontsize=10)
    fig.text(0.02, 0.86, r"$G(z)=\frac{9+6s-s^2}{2s^5}\sqrt{\frac{3-s}{1+s}}"
             r",\ \ s=\sqrt{1-8z}$", va="top", fontsize=10)
    add_credit(fig, y=-0.09)
    return fig


def _phase_panel(ax, gen, cuts, points, title):
    x = np.linspace(-1.25, 0.45, 700)
    y = np.linspace(-0.6, 0.6, 500)
    X, Y = np.meshgrid(x, y)
    G = gen(X + 1j * Y)
    im = ax.imshow(np.angle(G), extent=(x[0], x[-1], y[0], y[-1]),
                   origin="lower", cmap="twilight_shifted",
                   vmin=-np.pi, vmax=np.pi, interpolation="bilinear")
    with np.errstate(divide="ignore"):
        lm = np.log10(np.abs(G))
    ax.contour(X, Y, lm, levels=np.arange(-1.5, 4.01, 0.5), colors="black",
               linewidths=0.4, alpha=0.45)
    t = np.linspace(0, 2 * np.pi, 300)
    halo = [pe.withStroke(linewidth=2.6, foreground="white")]
    ax.plot(np.cos(t) / 8, np.sin(t) / 8, color="black", lw=1.2, ls="--",
            path_effects=halo)
    for x0, x1 in cuts:
        ax.plot([x0, x1], [0, 0], color="black", lw=2.4,
                solid_capstyle="butt")
    ax.scatter([p for p in points], [0] * len(points), s=30, color="white",
               edgecolors="black", linewidths=1.0, zorder=5)
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(y[0], y[-1])
    ax.set_aspect("equal")
    ax.set_title(title)
    ax.set_xlabel("Re z")
    return im


def fig_phase():
    """Figure 2: phase portraits of G(z) for A and A½."""
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True)
    fig.subplots_adjust(left=0.08, right=0.88, bottom=0.24, wspace=0.06)
    _phase_panel(axs[0], gen_a, [(1 / 8, 0.45), (-1.25, -1.0)],
                 [1 / 8, -1.0], "A, 1/(π − 3): singular at 1/8 and −1")
    im = _phase_panel(axs[1], gen_a_half, [(1 / 8, 0.45)], [1 / 8],
                      "A½ (Cohen's shift): singular only at 1/8")
    axs[0].set_ylabel("Im z")
    for ax, letter in zip(axs, "ab"):
        ax.text(-0.02, 1.04, letter, transform=ax.transAxes, ha="right",
                va="bottom", fontweight="bold", fontsize=11)
    fig.canvas.draw()  # apply the equal aspect before placing the colour bar
    pos = axs[1].get_position()
    cax = fig.add_axes((pos.x1 + 0.015, pos.y0, 0.015, pos.height))
    cb = fig.colorbar(im, cax=cax, ticks=[-np.pi, 0, np.pi])
    cb.ax.set_yticklabels(["−π", "0", "π"])
    cb.set_label("arg G(z)")
    halo = [pe.withStroke(linewidth=2.6, foreground="white")]
    handles = [
        Line2D([], [], color="black", lw=1.2, ls="--", path_effects=halo,
               label="|z| = 1/8, radius of convergence"),
        Line2D([], [], color="black", lw=2.4, label="branch cut"),
        Line2D([], [], ls="none", marker="o", mfc="white", mec="black",
               label="singular point"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=3,
               bbox_to_anchor=(0.45, 0.08))
    add_credit(fig, y=-0.06)
    return fig


def fig_convergence(n_max=250):
    """Figure 3: correct digits of the limit after n terms."""
    mp.mp.dps = 400
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    rate = {"A": "log₁₀ 8 ≈ 0.90", "A½": "log₁₀ 8 ≈ 0.90",
            "B": "log₁₀ 4 ≈ 0.60", "B′": "log₁₀ 9 ≈ 0.95"}
    for name, (a, b, v) in FORMULAS.items():
        p, q = convergents(a, b, n_max)
        val = v()
        n = np.arange(1, n_max + 1)
        d = [float(-mp.log10(abs(mp.mpf(p[k]) / q[k] - val))) for k in n]
        ax.plot(n, d, color=COLORS[name], lw=1.8,
                label=f"{name}: {VALUES[name]},  {rate[name]} digits/term")
    ax.legend(loc="upper left")
    ax.set_xlim(0, n_max)
    ax.set_ylim(0, 260)
    ax.set_xlabel("number of terms n")
    ax.set_ylabel("correct digits of the limit")
    ax.set_title("Each term adds a fixed number of correct digits of the "
                 "limit")
    add_credit(fig)
    return fig


def _small_primes(bound):
    sieve = bytearray([1]) * (bound + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(bound ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(bound + 1) if sieve[i]]


def fig_large_primes(n_max=60, bound=10 ** 4):
    """Figure 4: digits of p(n) carried by primes >= bound."""
    primes = _small_primes(bound)
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    for name, (a, b, _) in FORMULAS.items():
        p, _ = convergents(a, b, n_max)
        n = np.arange(1, n_max + 1)
        rough = []
        for k in n:
            x = abs(p[k])
            for pr in primes:
                while x % pr == 0:
                    x //= pr
            rough.append(math.log10(x) if x > 1 else 0.0)
        big = name == "B"  # B and B′ coincide at 0: draw B larger, below
        ax.plot(n, rough, color=COLORS[name], lw=1.6, marker="o",
                ms=5 if big else 2.5, zorder=1 if big else 2,
                label=f"{name}: {VALUES[name]}")
    ax.legend(loc="upper left")
    ax.set_xlim(0, n_max)
    ax.margins(y=0.05)
    ax.set_xlabel("n")
    ax.set_ylabel("digits of p(n) from primes ≥ 10⁴")
    ax.set_title("The numerators of B and B′ are products of small primes;"
                 " those of A and A½ are not")
    add_credit(fig)
    return fig


FIGURES = {
    "fig0_proof_diagram.png": fig_diagram,
    "fig1_generating_function_3d.png": fig_relief,
    "fig2_phase_portraits.png": fig_phase,
    "fig3_convergence.png": fig_convergence,
    "fig4_large_prime_factors.png": fig_large_primes,
}


def main(out_dir=HERE):
    style()
    for name, make in FIGURES.items():
        fig = make()
        fig.savefig(Path(out_dir) / name, dpi=200)
        plt.close(fig)
        print("wrote", name)


if __name__ == "__main__":
    main()
