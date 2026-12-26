"""Finite-field examples and two asymptotic comparison functions."""

from verify import load, UNIT, SIZES
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "text.color": "#16304A",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#8DA1AF",
        "axes.labelcolor": "#16304A",
        "xtick.color": "#254960",
        "ytick.color": "#254960",
    }
)
fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.15), layout="constrained")
v = load()
x = np.linspace(0.35, 0.9, 300)
for r, c, title in [
    (1, "#00685E", "Nonnegative optimum"),
    (0, "#A8421B", "Signed lower bound"),
]:
    y = np.exp(x) * (np.exp(x) - x + r * x**3 / 6) / x
    a.plot(x, y, color=c, lw=2, label=title)
    a.scatter(
        v["u" + str(r)] / UNIT,
        v["C" + str(r)] / UNIT,
        color=c,
        edgecolor="white",
        s=46,
        zorder=4,
    )
    b.axhline(v["C" + str(r)] / UNIT, color=c, lw=1.5, ls="--")
S = SIZES[2:]
b.set_xscale("log", base=2)
b.scatter(
    S, [v[str(m)] / UNIT for m in S], color="#173B56", zorder=4, edgecolor="white", s=44
)
b.set_xticks(S[::2], labels=S[::2])
a.set_title("A    Asymptotic bounds", pad=9)
b.set_title("B    Explicit family at the optimal u", pad=9)
a.set_xlabel("Angle scale  u")
b.set_xlabel("Size parameter  m")
a.set_ylabel(r"$F_r(u)$")
b.set_ylabel(r"$m^2\,\xi^2$")
a.legend(frameon=False, fontsize=9)
a.set_ylim(3.63, 4.66)
b.set_ylim(3.55, 3.87)
for ax in (a, b):
    ax.grid(axis="y", color="#E0E8EB")
fig.savefig("bounds.png", dpi=225)
