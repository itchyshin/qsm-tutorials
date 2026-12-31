import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt, numpy as np

mpl.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.size": 10,
        "text.color": "#193248",
        "axes.labelcolor": "#193248",
        "xtick.color": "#52677a",
        "ytick.color": "#52677a",
    }
)
import csv

z = np.loadtxt("article-scores.csv", skiprows=1, delimiter=",")
with open("adjusted.csv") as file:
    r = {row["term"]: row for row in csv.DictReader(file)}
L = np.array(
    [
        [float(r[f"LV_{axis}_{item}"]["estimate"]) for axis in range(1, 4)]
        for item in range(1, 12)
    ]
)
assert z.shape == (227, 3)
colors = ["#17617c", "#243d49", "#b85425"] + ["#243d49"] * 8
fig = plt.figure(figsize=(10, 9.65))
for k, (x, y) in enumerate([(0, 1), (0, 2), (1, 2)]):
    ax = fig.add_axes(
        [
            [0.566, 0.563, 0.40, 0.404],
            [0.069, 0.075, 0.40, 0.404],
            [0.566, 0.075, 0.40, 0.404],
        ][k]
    )
    ax.set(
        aspect="equal",
        xlim=(-2.55, 3.55) if x == 0 else (-2.9, 3.2),
        ylim=(-2.92, 2.92),
        xticks=range(-2, 4 if x == 0 else 3),
        yticks=range(-2, 3),
        xlabel="LV" + str(x + 1),
        ylabel="LV" + str(y + 1),
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.axhline(0, color="#bdcbd4", lw=0.7)
    ax.axvline(0, color="#bdcbd4", lw=0.7)
    ax.scatter(z[:, x], z[:, y], s=17, c="#346e80", alpha=0.37, lw=0)
    fig.text([0.51, 0.014, 0.51][k], [0.96, 0.472, 0.472][k], "BCD"[k], fontsize=14)
    for j in [1, 3, 4, 5, 6, 7, 8, 9, 10, 0, 2]:
        a, b = L[j, [x, y]]
        ax.annotate(
            "",
            (a, b),
            (0, 0),
            arrowprops=dict(
                arrowstyle="-|>",
                lw=1.6 if j in [0, 2] else 1,
                mutation_scale=10,
                shrinkA=0,
                shrinkB=0,
                color=colors[j],
            ),
        )
        u, v = np.array([a, b]) * (1 + 0.21 / np.hypot(a, b))
        u, v = {
            (0, 8): (-0.60, 0.34),
            (0, 9): (-0.34, -0.26),
            (0, 2): (0.37, 0.51),
            (1, 1): (1.56, -0.11),
            (1, 4): (-0.44, 0.43),
            (1, 8): (-0.60, 0.15),
            (1, 9): (0.08, 0.43),
            (1, 2): (0.34, -0.55),
            (2, 1): (0.23, -0.48),
            (2, 4): (-1.05, 0.49),
            (2, 0): (-0.01, -0.96),
            (2, 2): (0.56, -0.49),
            (2, 8): (0.36, 0.24),
            (2, 9): (-0.29, 0.37),
        }.get((k, j), (u, v))
        ax.text(
            u,
            v,
            str(j + 1),
            ha="center",
            va="center",
            fontsize=9,
            weight="normal",
            color=colors[j],
            bbox=dict(boxstyle="circle,pad=.1", fc="white", ec="none", alpha=0.9),
        )
from matplotlib.colors import LinearSegmentedColormap

fig.text(0.014, 0.96, "A", fontsize=14)
ax = fig.add_axes([0.194, 0.552, 0.283, 0.396])
labels = [
    "Animal-source food",
    "Plant-based food",
    "GHG emissions",
    "WTP organic",
    "Organic food",
    "Climate-certified",
    "Local food",
    "WTP local",
    "WTP climate-certified",
    "WTP animal food",
    "Water use",
]
ax.imshow(
    L,
    aspect="auto",
    cmap=LinearSegmentedColormap.from_list("p", ["#4180ab", "#f8f8f7", "#c15609"]),
    vmin=-3.1,
    vmax=3.1,
)
ax.set_xticks(range(3), ["LV1", "LV2", "LV3"])
ax.xaxis.tick_top()
ax.set_yticks(range(11), [f"{j + 1}   {t}" for j, t in enumerate(labels)])
ax.tick_params(length=0, pad=4, labelsize=8.8)
for s in ax.spines.values():
    s.set_visible(False)
for i, t in enumerate(ax.get_yticklabels()):
    t.set_color(colors[i])
    for j in range(3):
        v = r[f"LV_{j + 1}_{i + 1}"]
        m, l, h = [float(v[k]) for k in ["estimate", "lower", "upper"]]
        assert abs(m - L[i, j]) < 1e-6
        col = "white" if m > 2 else "#142a35"
        fmt = lambda x: f"{x:.2f}".replace("-0.00", "0.00")
        ax.text(j, i - 0.155, fmt(m), ha="center", va="center", fontsize=9.6, color=col)
        ax.text(
            j,
            i + 0.191,
            "[" + fmt(l) + ", " + fmt(h) + "]",
            ha="center",
            va="center",
            fontsize=7.5,
            color=col,
        )
        if i == 0:
            ax.axvline(j + 0.5, color="white", lw=0.5)
fig.savefig("fig4.pdf", dpi=200)
