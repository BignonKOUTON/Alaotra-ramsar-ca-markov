# -*- coding: utf-8 -*-
"""
06_figures_supplementaires.py : Fig. S1 (workflow CA-Markov), Fig. S2 (analyse des interfaces),
Fig. S3 (gains et pertes bruts 2005-2025) et résumé graphique, à partir des CSV produits par 04 et 05.
Lancer : python-qgis-ltr.bat 06_figures_supplementaires.py <racine_TFE>
"""
import os
import sys
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = sys.argv[1]
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "resultats")
CLS = ["OW", "FO", "GF", "HI", "MW", "RP", "SC"]
COLORS = dict(zip(CLS, ["#1f5fbf", "#1b6b2a", "#7fb24a", "#c0392b", "#46c7b8", "#f2d35b", "#d9b27c"]))
R = json.load(open(os.path.join(OUT, "chiffres_manuscrit.json"), encoding="utf-8"))


def read(name):
    with open(os.path.join(OUT, name), encoding="utf-8-sig") as fh:
        return list(csv.reader(fh, delimiter=";"))


def box(ax, x, y, w, h, text, fc="#eef3f8", ec="#2c3e50", fs=9, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.01,rounding_size=0.02", fc=fc, ec=ec, lw=1))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, wrap=True,
            fontweight="bold" if bold else "normal")


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="->", lw=1.2, color="#2c3e50"))


v = R["validation_2025"]
# ---------------------------------------------------------------- Fig. S1
fig, ax = plt.subplots(figsize=(11, 6.2)); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
ax.text(0.25, 0.96, "Phase 1: calibration and validation", ha="center", fontsize=11, fontweight="bold")
ax.text(0.75, 0.96, "Phase 2: projection to 2045", ha="center", fontsize=11, fontweight="bold")
box(ax, 0.05, 0.80, 0.40, 0.10, "Random Forest maps 2005 and 2015\naggregated to 90 m (majority rule)")
box(ax, 0.05, 0.62, 0.19, 0.12, "Markov chain:\ntransition matrix\n2005-2015 (quantities)")
box(ax, 0.26, 0.62, 0.19, 0.12, "Logistic potentials:\nslope, elevation, distances,\n5 x 5 neighbourhood, origin")
box(ax, 0.05, 0.44, 0.40, 0.10, "Competitive allocation from the 2015 map\n= simulated 2025")
box(ax, 0.05, 0.22, 0.40, 0.14,
    f"Validation against observed 2025:\nfigure of merit {100 * v['figure_of_merit'][0]:.1f}%,\nquantity and allocation disagreement,\n"
    f"persistence null model (agreement {100 * v['overall_agreement'][0]:.1f}% vs {100 * v['overall_agreement'][1]:.1f}%)", fs=8)
box(ax, 0.55, 0.80, 0.40, 0.10, "Random Forest maps 2005 and 2025\n(one 20-year step)")
box(ax, 0.55, 0.62, 0.19, 0.12, "Markov matrix 2005-2025\n+ scenario rules\n(BAU, AIS, ECS)")
box(ax, 0.76, 0.62, 0.19, 0.12, "Logistic potentials\nrefitted on 2005-2025,\napplied to 2025")
box(ax, 0.55, 0.44, 0.40, 0.10, "Competitive allocation from the 2025 map\n= 2045 BAU, AIS, ECS")
box(ax, 0.55, 0.22, 0.40, 0.14, "Interface indicators and hotspots\n(marsh-to-rice conversion, upstream rice,\nsavanna-to-rice, retained marshes)", fs=8.5)
box(ax, 0.30, 0.03, 0.40, 0.11, "Robustness test: same procedure on GLC_FCS30D\n(2002-2012-2022, projection to 2042)", fc="#fdf2e0", fs=8.5)
for x in (0.145, 0.355):
    arrow(ax, x, 0.80, x, 0.74); arrow(ax, x, 0.62, x, 0.54)
for x in (0.645, 0.855):
    arrow(ax, x, 0.80, x, 0.74); arrow(ax, x, 0.62, x, 0.54)
arrow(ax, 0.25, 0.44, 0.25, 0.36); arrow(ax, 0.75, 0.44, 0.75, 0.36)
arrow(ax, 0.45, 0.29, 0.55, 0.29)
fig.savefig(os.path.join(OUT, "Figure_S1_CA_Markov_workflow.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- Fig. S2
fig, ax = plt.subplots(figsize=(11, 4.6)); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
box(ax, 0.02, 0.38, 0.18, 0.24, "2025 map and\n2045 BAU, AIS, ECS\n(90 m)", bold=True)
items = [("Water and land", "marshes and open water\nconverted to rice; distance\nto the lake shore"),
         ("Hydrographic", "new rice paddies above\n800 m (upstream of the plain)"),
         ("Agro-pastoral", "savannas and rainfed crops\nconverted to rice"),
         ("Conservation and\nsubsistence", "marsh area retained\nunder each scenario")]
for k, (t, d) in enumerate(items):
    y = 0.78 - k * 0.24
    box(ax, 0.30, y, 0.20, 0.17, t, fc="#e8f5e9", bold=True)
    box(ax, 0.55, y, 0.24, 0.17, d, fs=8.5)
    arrow(ax, 0.20, 0.50, 0.30, y + 0.085); arrow(ax, 0.50, y + 0.085, 0.55, y + 0.085)
box(ax, 0.83, 0.30, 0.16, 0.40, "Hotspots of\nmarsh-to-rice\nconversion\n(2 km Gaussian\nkernel)", fc="#fdecea")
for k in range(4):
    arrow(ax, 0.79, 0.78 - k * 0.24 + 0.085, 0.83, 0.50)
fig.savefig(os.path.join(OUT, "Figure_S2_interface_analysis.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- Fig. S3
T = read("Table2_transitions_2005_2025_30m_ha.csv")
M = np.array([[float(x) for x in r[1:8]] for r in T[1:8]])
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
for ax, k in zip(axes, ("RP", "MW")):
    j = CLS.index(k)
    gains = [(c, M[i, j]) for i, c in enumerate(CLS) if i != j]
    losses = [(c, -M[j, i]) for i, c in enumerate(CLS) if i != j]
    y = np.arange(len(gains))
    ax.barh(y + 0.2, [g for _, g in gains], 0.4, color=[COLORS[c] for c, _ in gains], edgecolor="k", lw=0.4, label="gain from")
    ax.barh(y - 0.2, [l for _, l in losses], 0.4, color=[COLORS[c] for c, _ in losses], edgecolor="k", lw=0.4, hatch="//", label="loss to")
    ax.set_yticks(y); ax.set_yticklabels([c for c, _ in gains]); ax.axvline(0, color="k", lw=0.8)
    ax.set_title(f"{'Rice paddies' if k == 'RP' else 'Marshes and wetlands'} (RP/MW), 2005-2025", fontsize=11)
    ax.set_xlabel("ha (gains > 0, losses < 0)")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, p: f"{x:,.0f}"))
axes[0].legend(fontsize=8, loc="lower right")
fig.savefig(os.path.join(OUT, "Figure_S3_gross_flows_RP_MW.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- Résumé graphique
S = read("T_surfaces_30m_ha.csv")
chg = {r[0]: float(r[5]) for r in S[1:8]}
T3 = {r[0]: r[1:] for r in read("Table3_scenarios_2045.csv")}
glc = R["glc"]["scenarios"]
fig = plt.figure(figsize=(13.3, 5.2))
a1 = fig.add_axes([0.05, 0.14, 0.27, 0.70]); a2 = fig.add_axes([0.40, 0.14, 0.27, 0.70]); a3 = fig.add_axes([0.72, 0.05, 0.27, 0.85])
order = ["FO", "RP", "OW", "SC", "MW", "HI", "GF"]
a1.barh(range(7), [chg[c] for c in order], color=[COLORS[c] for c in order], edgecolor="k", lw=0.4)
a1.set_yticks(range(7)); a1.set_yticklabels(order); a1.axvline(0, color="k", lw=0.8)
for i, c in enumerate(order):
    a1.text(chg[c] + (3 if chg[c] >= 0 else -3), i, f"{chg[c]:+.1f}%", va="center", ha="left" if chg[c] >= 0 else "right", fontsize=8)
a1.set_xlim(-60, 140); a1.set_title("Observed change 2005-2025\n(Random Forest, Landsat)", fontsize=10)
sc = ["BAU", "AIS", "ECS"]
rf_mw = [float(T3["Marsh change vs. 2025 (ha)"][k + 1].replace(",", "")) for k in range(3)]
rf_rp = [float(T3["Rice-paddy change vs. 2025 (ha)"][k + 1].replace(",", "")) for k in range(3)]
g_mw = [float(glc["MW"][f"{s} vs 2022 (ha)"]) for s in sc]; g_rp = [float(glc["RP"][f"{s} vs 2022 (ha)"]) for s in sc]
x = np.arange(3)
a2.bar(x - 0.3, rf_mw, 0.2, color=COLORS["MW"], edgecolor="k", lw=0.4, label="Marshes, RF maps")
a2.bar(x - 0.1, g_mw, 0.2, color=COLORS["MW"], edgecolor="k", lw=0.4, hatch="//", label="Marshes, GLC_FCS30D")
a2.bar(x + 0.1, rf_rp, 0.2, color=COLORS["RP"], edgecolor="k", lw=0.4, label="Rice, RF maps")
a2.bar(x + 0.3, g_rp, 0.2, color=COLORS["RP"], edgecolor="k", lw=0.4, hatch="//", label="Rice, GLC_FCS30D")
a2.set_xticks(x); a2.set_xticklabels(sc); a2.axhline(0, color="k", lw=0.8)
a2.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v_, p: f"{v_ / 1000:+.0f}k"))
a2.set_ylabel("Change over 20 years (ha)"); a2.legend(fontsize=7, loc="lower left")
a2.set_title("CA-Markov scenarios, 20-year projections\n(RF: 2025-2045; GLC_FCS30D: 2022-2042)", fontsize=10)
a3.axis("off")
B = json.load(open(os.path.join(OUT, "bilan_dans_hors_site.json")))
b_rf = B["RF_2025_2045"]["site"]["AIS"]["dMW"]; b_gl = B["GLC_2022_2042"]["site"]["AIS"]["dMW"]
txt = (f"Lake Alaotra Ramsar Site and 20 km buffer,\nMadagascar\n\n"
       f"Agricultural intensification (AIS):\n"
       f"  marshes {rf_mw[1]:+,.0f} ha ({float(T3['Marsh change vs. 2025 (%)'][2]):+.1f}%)\n"
       f"  rice paddies {rf_rp[1]:+,.0f} ha\n"
       f"  marshes inside the Ramsar Site:\n  {b_rf:+,.0f} ha (RF maps), {b_gl:+,.0f} ha (GLC_FCS30D)\n\n"
       f"Conservation (ECS): marshes {rf_mw[2]:+,.0f} ha\n\n"
       f"Validation: figure of merit {100 * v['figure_of_merit'][0]:.1f}%;\n"
       f"about 29% of the area changes class\nbetween maps each decade, so map\nconsistency drives the uncertainty")
a3.text(0, 0.98, txt, va="top", fontsize=9.5, family="DejaVu Sans")
fig.savefig(os.path.join(OUT, "Graphical_abstract_2027-01-01.png"), dpi=300)
plt.close(fig)
print("OK")
