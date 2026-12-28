#!/usr/bin/env python3
"""Draw Figures 1 to 4 of the manuscript at journal size.

Every number is read from the committed results of the canonical run and of
Section 8, and checked against the summary tables where one exists: the script
stops if the power curve, the permutation means, the I-squared fractions or the
credible-set ranks disagree with them. Figure 1 is a diagram and reads no data.

Figures are 174 mm wide with lettering of at least 8 pt, written as PDF, EPS and
PNG (600 dpi). They replace the output of fig2_power.R, fig3_calibration.R and
fig4_replicates.R, whose lettering was below the size the journal asks for.

Usage:    python3 scripts/dev/figures/manuscript_figures.py . OUTPUT_DIR
Requires: numpy, pandas, matplotlib
"""

import sys, math, numpy as np, pandas as pd, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Patch
from matplotlib.lines import Line2D

R, O = sys.argv[1] + "/sections/", sys.argv[2] + "/"
MM = 1 / 25.4
INK = "#222222"
A = "#1f4e79"
B = "#b5651d"
G = "#8c8c8c"
plt.rcParams.update(
    {
        "font.family": "Liberation Sans",
        "font.size": 8,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Liberation Sans",
        "mathtext.it": "Liberation Sans:italic",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "text.color": INK,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
    }
)
rd = lambda p: pd.read_csv(R + p, sep="\t")
LOC = [
    ("G1", r"$\it{ABO}$", "2.60"),
    ("G2", r"$\it{TERT}$/$\it{CLPTM1L}$", "1.50"),
    ("G3", "13q22.1", "1.97"),
]


def save(f, n):
    for e in ("pdf", "eps"):
        f.savefig(O + n + "." + e)
    f.savefig(O + n + ".png", dpi=600)
    plt.close(f)


def lab(ax, s, x):
    ax.text(x, 1.03, s, transform=ax.transAxes, fontsize=10, fontweight="bold")


# ---- Fig 1
f = plt.figure(figsize=(174 * MM, 132 * MM))
ax = f.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 174)
ax.set_ylim(132, 0)
ax.axis("off")
steps = [
    "Design",
    "Genotyping and provenance",
    "Quality control, with chromosome X",
    "Imputation",
    "Population structure",
    "Statistical power",
    "Association testing",
    "Time-to-event analysis",
    "Meta-analysis",
    "From locus to variant to gene",
    "Reporting and data sharing",
]
bands = [
    ("Design and data", 0, 2),
    ("Quality control\nand structure", 2, 5),
    ("Analysis", 5, 9),
    ("Interpretation\nand reporting", 9, 11),
]
h = 10.6
y0 = 3
for t, a, b in bands:
    ax.add_patch(
        FancyBboxPatch(
            (2.5, y0 + a * h + 0.5),
            169,
            (b - a) * h - 1,
            boxstyle="round,pad=0,rounding_size=1.2",
            fc="#edf0f3",
            ec="none",
        )
    )
    ax.text(5, y0 + (a + b) / 2 * h, t, va="center", fontsize=9.5, color=A)
for i, s in enumerate(steps):
    y = y0 + (i + 0.5) * h
    ax.add_patch(
        FancyBboxPatch(
            (38, y - 3.4),
            65,
            6.8,
            boxstyle="round,pad=0,rounding_size=1.5",
            fc="#dbe5f0",
            ec=A,
            lw=0.8,
        )
    )
    ax.text(70.5, y, f"({i+1}) {s}", ha="center", va="center", fontsize=9, color=A)
    ax.plot([103, 109], [y, y], color=A, lw=0.8)
    ax.plot([133, 140], [y, y], color=A, lw=0.8)
    ax.add_patch(
        Polygon([(109, y), (121, y - 4.1), (133, y), (121, y + 4.1)], closed=True, fc=B, ec="none")
    )
    ax.text(121, y, "decision", ha="center", va="center", color="white", fontsize=8)
    ax.add_patch(
        FancyBboxPatch(
            (140, y - 3.2),
            29,
            6.4,
            boxstyle="round,pad=0,rounding_size=1",
            fc="white",
            ec=A,
            lw=0.8,
        )
    )
    ax.text(154.5, y, "sensitivity check", ha="center", va="center", fontsize=8, color=A)
    if i < 10:
        ax.annotate(
            "",
            (70.5, y + h - 3.4),
            (70.5, y + 3.4),
            arrowprops=dict(
                arrowstyle="-|>", color=A, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=6
            ),
        )
x = 2.5
for t, w in [
    ("E-theory: derivation", 34),
    ("E-empirical: evaluation", 38),
    ("G: guideline or standard", 39),
    ("C: convention", 26),
    ("O: our choice", 24),
]:
    ax.add_patch(
        FancyBboxPatch(
            (x, 123), w, 6, boxstyle="round,pad=0,rounding_size=1", fc="white", ec=A, lw=0.8
        )
    )
    ax.text(x + w / 2, 126, t, ha="center", va="center", fontsize=8, color=A)
    x += w + 2
save(f, "Fig1")
# ---- Fig 2
pw = rd("08_replicates/results/pdac_demo_08_power.tsv")
cs = (
    rd("08_replicates/results/pdac_demo_08_causal_structure.tsv")
    .drop_duplicates("locus")
    .set_index("locus")
)
sim = rd("08_replicates/results/pdac_demo_08_simulated_detectable_or.tsv")
tb = rd("03B_statistical_power/results/pdac_demo_07_power_table.tsv")
ne = lambda a, b: 4 / (1 / a + 1 / b)
N1 = ne(219, 392)
N2 = N1 + ne(138, 148) + ne(141, 175)
from statistics import NormalDist as ND

NCP = (ND().inv_cdf(1 - 2.5e-8) + ND().inv_cdf(0.8)) ** 2
mo = lambda N, p: np.exp(np.sqrt(NCP / (2 * p * (1 - p) * N / 4)))
assert (mo(N1, tb.MAF) - tb.min_OR_analysis_set).abs().max() < 0.006 and (
    mo(N2, tb.MAF) - tb.min_OR_all_strata
).abs().max() < 0.006
f, (a, b) = plt.subplots(
    1,
    2,
    figsize=(174 * MM, 84 * MM),
    gridspec_kw=dict(
        left=0.08, right=0.985, top=0.92, bottom=0.155, wspace=0.24, width_ratios=[1.1, 1]
    ),
)
for j, (g, n, o) in enumerate(LOC):
    for an, dx, c in (("eur_4a", -0.17, A), ("meta", 0.17, B)):
        r = pw[(pw.locus == g) & (pw.analysis == an)].iloc[0]
        x = j + dx
        a.plot([x, x], [100 * r.realised_l95, 100 * r.realised_u95], color=c, lw=1.3)
        a.plot(x, 100 * r.realised_power, "o", color=c, ms=4.5, clip_on=False, zorder=4)
        a.plot(
            x,
            100 * r.predicted_power_mean,
            "x",
            color=INK,
            ms=5.5,
            mew=1.1,
            clip_on=False,
            zorder=5,
        )
a.set_xticks(range(3), [f"{n}\nOR {o}" for _, n, o in LOC])
a.set_xlim(-0.5, 2.5)
a.set_ylim(0, 103)
a.set_ylabel(r"Power at P < 5 × 10$^{-8}$ (%)")
a.grid(axis="y", color=".92", lw=0.6)
a.set_axisbelow(True)
a.legend(
    handles=[
        Line2D([], [], marker="x", ls="", color=INK, ms=5.5),
        Line2D([], [], marker="o", color=A, ms=4.5, lw=1.3),
        Line2D([], [], marker="o", color=B, ms=4.5, lw=1.3),
    ],
    labels=[
        "Predicted by the formula",
        "Realised, European scan (95% CI)",
        "Realised, meta-analysis (95% CI)",
    ],
    frameon=False,
    loc="upper left",
    bbox_to_anchor=(0.22, 0.84),
)
p = np.linspace(0.01, 0.5, 300)
b.plot(p, mo(N1, p), color=A, lw=1.4)
b.plot(p, mo(N2, p), color=B, lw=1.4)
b.plot(tb.MAF, tb.min_OR_analysis_set, "o", color=A, ms=3.2)
b.plot(tb.MAF, tb.min_OR_all_strata, "o", color=B, ms=3.2)
w = sim[sim.test == "wald"].sort_values("or_at_80_power")
b.plot(w.maf, w.or_at_80_power, "-_", color=INK, lw=1.6, ms=7, mew=1.2)
b.set_yscale("log")
b.set_ylim(1.3, 22)
b.set_xlim(0, 0.52)
b.set_yticks([1.5, 2, 3, 5, 10, 20], ["1.5", "2", "3", "5", "10", "20"])
b.minorticks_off()
b.grid(axis="y", color=".92", lw=0.6)
for g, n, o in LOC:
    q = cs.risk_allele_freq[g]
    q = min(q, 1 - q)
    b.plot(q, float(o), "D", mfc="white", mec=INK, ms=4.8, zorder=6)
    b.annotate(
        n,
        (q, float(o)),
        xytext=(6, 1) if g == "G1" else (-6, 0),
        textcoords="offset points",
        ha="left" if g == "G1" else "right",
        va="center",
    )
b.set_xlabel("Minor allele frequency")
b.set_ylabel("Smallest OR detectable, 80% power")
b.legend(
    handles=[
        Line2D([], [], color=A, lw=1.4),
        Line2D([], [], color=B, lw=1.4),
        Line2D([], [], color=INK, lw=1.6),
        Line2D([], [], marker="D", ls="", mfc="white", mec=INK, ms=4.8),
    ],
    labels=[
        r"Formula, European set, N$_{\rm{eff}}$ 562",
        r"Formula, three strata, N$_{\rm{eff}}$ 1,160",
        "Simulation, European set, Wald test",
        "Simulated causal variant",
    ],
    frameon=False,
    loc="upper right",
)
lab(a, "a", -0.13)
lab(b, "b", -0.13)
save(f, "Fig2")
# ---- Fig 3
sc = rd("04A_association_binary/results/pdac_demo_04A_npc_scans.tsv")
pl = rd("04B_association_survival/results/pdac_demo_04B_perm_lambda.tsv")
ps = rd("04B_association_survival/results/pdac_demo_04B_perm_summary.tsv").set_index("model")
f, (a, b) = plt.subplots(
    1,
    2,
    figsize=(174 * MM, 80 * MM),
    gridspec_kw=dict(
        left=0.088, right=0.985, top=0.92, bottom=0.15, wspace=0.2, width_ratios=[0.75, 1.25]
    ),
)
a.plot(sc.n_pcs, sc["lambda"], color=G, lw=1)
a.plot(sc.n_pcs, sc["lambda"], "o", mfc="white", mec=A, ms=5)
a.plot(2, sc["lambda"][0], "o", color=A, ms=5)
for x, y in zip(sc.n_pcs, sc["lambda"]):
    a.annotate(
        f"{y:.4f}",
        (x, y),
        xytext=(-3, 6) if x > 2 else (-2, 7),
        textcoords="offset points",
        ha="right" if x > 2 else "center",
    )
a.annotate(
    "chosen",
    (2, sc["lambda"][0]),
    xytext=(0, -12),
    textcoords="offset points",
    ha="center",
    color=A,
)
a.set_xlim(-1, 22)
a.set_ylim(1, 1.044)
a.set_xticks(sc.n_pcs)
a.set_xlabel("Principal components in the model")
a.set_ylabel("λ of the logistic scan")
a.grid(axis="y", color=".92", lw=0.6)
a.set_axisbelow(True)
br = np.arange(0.975, 1.1801, 0.005)
for m, c, t in (("no_pc", G, "Sex, age"), ("primary", A, "Sex, age, ten components")):
    v = pl[(pl.model == m) & pl.fit.str.startswith("perm")]["lambda"]
    assert len(v) == 100 and abs(v.mean() - ps.perm_mean[m]) < 1e-4
    b.hist(
        v,
        br,
        color="#c4c4c4" if m == "no_pc" else "#93abc3",
        ec="white",
        lw=0.4,
        label=f"{t}: null mean {ps.perm_mean[m]:.4f}, SD {ps.perm_sd[m]:.4f}",
        zorder=2 if m == "no_pc" else 3,
    )
    o = ps.lambda_observed[m]
    b.plot([o, o], [0, 18], color="#5f5f5f" if m == "no_pc" else A, lw=1.6, zorder=4)
    b.text(
        o,
        18.4,
        f"observed {o:.4f}\nempirical P {ps.empirical_P[m]:.2f}",
        ha="center",
        va="bottom",
        color="#5f5f5f" if m == "no_pc" else A,
    )
b.set_ylim(0, 28)
b.set_yticks([0, 5, 10, 15])
b.set_xlim(0.97, 1.185)
b.set_xlabel("λ of the Cox scan")
b.set_ylabel("Permutations")
b.legend(frameon=False, loc="upper left")
lab(a, "a", -0.2)
lab(b, "b", -0.1)
save(f, "Fig3")
# ---- Fig 4
d = rd("08_replicates/results/pdac_demo_08_per_replicate.tsv")
i2 = rd("08_replicates/results/pdac_demo_08_i2.tsv").set_index("locus")
fm = rd("08_replicates/results/pdac_demo_08_finemap.tsv")
f = plt.figure(figsize=(174 * MM, 98 * MM))
gs = f.add_gridspec(1, 2, left=0.08, right=0.98, top=0.93, bottom=0.125, wspace=0.2)
ga = gs[0].subgridspec(3, 1, hspace=0.22)
b = f.add_subplot(gs[1])
for j, (g, n, _) in enumerate(LOC):
    a = f.add_subplot(ga[j])
    v = d[(d.locus == g) & (d.analysis == "meta")].I2
    assert len(v) == 200 and abs((v > 50).mean() - i2.frac_i2_gt_50[g]) < 1e-9
    if j == 0:
        a0 = a
    a.hist(v, np.arange(0, 101, 5), color="#7f9ab8", ec="white", lw=0.4)
    a.axvline(50, color=INK, ls=(0, (4, 3)), lw=0.9)
    a.set_xlim(0, 100)
    a.set_ylim(0, 170)
    a.set_yticks([0, 50, 100, 150])
    a.set_xticks([0, 25, 50, 75, 100])
    a.text(
        98,
        162,
        f"{n}\nI² = 0: {100*i2.frac_i2_zero[g]:.1f}%\nI² > 50%: {100*i2.frac_i2_gt_50[g]:.1f}%",
        ha="right",
        va="top",
        linespacing=1.25,
    )
    if j < 2:
        a.set_xticklabels([])
    else:
        a.set_xlabel("I² (%), meta-analysis of three strata")
    if j == 1:
        a.set_ylabel("Replicates")
C = [A, "#7793b0", "#bccad8", "#e0e0e0"]
xt = []
xl = []
for j, (g, n, _) in enumerate(LOC):
    for an, dx, t in (("eur_4a", -0.21, "Eur"), ("meta", 0.21, "Meta")):
        r = d[(d.locus == g) & (d.analysis == an)].causal_rank
        k = fm[(fm.locus == g) & (fm.analysis == an)].iloc[0]
        assert len(r) == 200 and abs((r == 1).mean() - k.causal_rank1) < 1e-9
        q = [(r == 1).mean(), r.between(2, 3).mean(), r.between(4, 10).mean(), (r > 10).mean()]
        z = 0
        for h_, c in zip(q, C):
            b.bar(j + dx, h_, 0.34, bottom=z, color=c, ec="white", lw=0.4)
            z += h_
        b.plot(
            [j + dx] * 2,
            [k.coverage_all_l95, k.coverage_all_u95],
            color=INK,
            lw=1,
            zorder=4,
            clip_on=False,
        )
        b.plot(j + dx, k.coverage_all, "D", mfc="white", mec=INK, ms=4.2, zorder=5, clip_on=False)
        xt.append(j + dx)
        xl.append(t)
    b.text(j, -0.115, n, ha="center", va="center", fontsize=8.5)
b.axhline(0.95, color=INK, ls=(0, (4, 3)), lw=0.9)
b.set_xticks(xt, xl)
b.tick_params(axis="x", length=0)
b.set_ylim(0, 1.24)
b.set_yticks(np.arange(0, 1.01, 0.2))
b.set_ylabel("Proportion of replicates")
b.spines["left"].set_bounds(0, 1)
b.legend(
    handles=[Patch(color=c) for c in C]
    + [Line2D([], [], marker="D", ls="-", color=INK, mfc="white", ms=4.2, lw=1)],
    labels=["rank 1", "rank 2 to 3", "rank 4 to 10", "rank > 10", "coverage (95% CI)"],
    ncol=3,
    frameon=False,
    loc="upper center",
    columnspacing=1,
    handlelength=1.2,
)
lab(b, "b", -0.13)
a0.text(-0.155, 1.1, "a", transform=a0.transAxes, fontsize=10, fontweight="bold")
save(f, "Fig4")
