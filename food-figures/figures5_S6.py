import numpy as np, matplotlib as mpl, csv

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

mpl.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
    }
)


def load(f):
    return {r["term"]: r for r in csv.DictReader(open(f))}


d = load("adjusted.csv")
s = load("unadjusted.csv")
items = [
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
short = [
    "Animal",
    "Plant",
    "GHG",
    "WTP organic",
    "Organic",
    "Climate-cert.",
    "Local",
    "WTP local",
    "WTP climate",
    "WTP animal",
    "Water",
]
blue, orange = "#126584", "#c76840"
cm = LinearSegmentedColormap.from_list("corr", ["#77a9c0", "white", "#de8864"])


def vals(data, k):
    return [float(data[k][x]) for x in ("estimate", "lower", "upper")]


def fmt(x):
    return ("%.2f" % x).replace("-0.00", "0.00")


def matrix(ax, data, fs):
    a = np.eye(11)
    for i in range(11):
        for j in range(i + 1, 11):
            m, l, h = vals(data, f"rho_{i + 1}_{j + 1}")
            a[i, j] = m
            a[j, i] = m * 0.26
            ax.text(j, i, fmt(m), ha="center", va="center", fontsize=fs)
            ax.text(
                i,
                j,
                fmt(l) + "\n" + fmt(h),
                ha="center",
                va="center",
                fontsize=fs - 0.55,
                linespacing=1.07,
            )
        ax.text(i, i, "1", ha="center", va="center", fontsize=fs)
    np.fill_diagonal(a, 0)
    ax.pcolormesh(
        np.arange(12) - 0.5,
        np.arange(12) - 0.5,
        a,
        cmap=cm,
        vmin=-1,
        vmax=1,
        edgecolors="white",
        lw=0.6,
    )
    ax.set(
        xticks=range(11),
        yticks=range(11),
        yticklabels=items,
        ylim=(10.5, -0.5),
        xlim=(-0.5, 10.5),
    )
    ax.set_xticklabels(short, rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(labelsize=fs + 0.7)
    ax.set_title(
        "Above diagonal: estimate      Below diagonal: 95% interval",
        fontsize=fs + 1,
        pad=11,
    )


fig = plt.figure(figsize=(8.5, 8.4))
matrix(fig.add_axes([0.183, 0.245, 0.80, 0.71]), s, 10.4)
fig.savefig("figS6.pdf", bbox_inches="tight", pad_inches=0.08)
fig = plt.figure(figsize=(9.8, 10))
matrix(fig.add_axes([0.158, 0.49, 0.522, 0.45]), d, 8.4)
ax = fig.add_axes([0.727, 0.49, 0.25, 0.45])
for i in range(11):
    m, l, h = vals(d, "h2_" + str(i + 1))
    ax.plot([l, h], [i, i], color=blue, lw=1.25)
    ax.plot(m, i, "o", color=blue, ms=5)
ax.set(
    ylim=(10.5, -0.5),
    xlim=(-0.03, 1.03),
    yticks=range(11),
    yticklabels=[],
    xticks=[0, 0.25, 0.50, 0.75, 1],
    xlabel="Communality",
)
with open("observed.csv") as file:
    counts = {
        (int(row["year"]), int(row["animal_source_food"])): (
            int(row["emissions"]),
            int(row["articles"]),
        )
        for row in csv.DictReader(file)
    }
ax = fig.add_axes([0.118, 0.108, 0.856, 0.215])
yr = np.arange(2015, 2021)
for pres, c, k, lab in [
    (1, blue, "with", "Animal-source food present"),
    (0, orange, "without", "Animal-source food absent"),
]:
    m, l, h = np.array([vals(d, k + "_" + str(z)) for z in yr]).T
    obs = [counts[(year, pres)] for year in yr]
    y = [100 * (emissions / articles) for emissions, articles in obs]
    ax.fill_between(yr, l, h, color=c, alpha=0.14, lw=0)
    ax.plot(yr, m, color=c, lw=1.65, label=lab)
    ax.scatter(yr, y, facecolors="white", edgecolors=c, s=25)
    ax.text(2018.11, y[3], f"{obs[3][0]}/{obs[3][1]}", color=c, va="center")
ax.set(
    xticks=yr,
    ylim=(-3, 61),
    xlim=(2014.87, 2020.13),
    ylabel="GHG emissions coded (%)",
    xlabel="Publication year",
)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.26), ncol=2, frameon=False)
for lab, x, y in [("A", 0.006, 0.968), ("B", 0.704, 0.968), ("C", 0.006, 0.335)]:
    fig.text(x, y, lab, fontsize=14)
fig.savefig("fig5.pdf", bbox_inches="tight", pad_inches=0.08)
