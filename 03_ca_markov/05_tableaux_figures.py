# -*- coding: utf-8 -*-
"""
05_tableaux_figures.py
Produit, à partir des rasters (aucune saisie manuelle), les tableaux et figures du manuscrit :
  Table 2 (transitions 2005-2025, 30 m), surfaces par date, taux annuels, indice de vulnérabilité,
  Table 3 (scénarios 2045, 90 m), indicateurs d'interfaces, comparaison avec GLC_FCS30D,
  Fig. 3 (cartes 2005/2015/2025), Fig. 4 (2025 + scénarios 2045), Fig. 5 (conversions vers les rizières, AIS).
Lancer : python-qgis-ltr.bat 05_tableaux_figures.py <racine_TFE>
Sorties : 08_RELANCE_MODELISATION\resultats\
"""
import os
import sys
import csv
import json
import numpy as np
from osgeo import gdal, ogr
from scipy import ndimage
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

gdal.UseExceptions()
ROOT = sys.argv[1]
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "resultats"); os.makedirs(OUT, exist_ok=True)
GEE = os.path.join(ROOT, "TFE Process", "GEE")
D90 = os.path.join(GEE, "CA_Markov_v2", "90m")
CA = os.path.join(D90, "ca_markov")
GLC = os.path.join(ROOT, "GLC_FCS30D", "04_modelisation")
LAKE = os.path.join(GEE, "OS3", "Lac_Alaotra.shp")
ELEV = os.path.join(GEE, "2025", "Elevation_SRTM_Alaotra.tif")
CLS = ["OW", "FO", "GF", "HI", "MW", "RP", "SC"]
NAMES = ["Open water (OW)", "Forest (FO)", "Gallery forest (GF)", "Habitats and infrastructures (HI)",
         "Marshes and wetlands (MW)", "Rice paddies (RP)", "Savannas and rainfed crops (SC)"]
COLORS = ["#1f5fbf", "#1b6b2a", "#7fb24a", "#c0392b", "#46c7b8", "#f2d35b", "#d9b27c"]
cmap = ListedColormap(["#ffffff"] + COLORS); norm = BoundaryNorm(np.arange(-0.5, 8.5, 1), cmap.N)
res = {}


def wcsv(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh, delimiter=";"); w.writerow(header); w.writerows(rows)


def ct(a, b, k=7):
    m = (a > 0) & (b > 0)
    return np.bincount((a[m].astype(np.int64) - 1) * k + b[m] - 1, minlength=k * k).reshape(k, k)


# ---------------------------------------------------------------- 30 m : surfaces et transitions
R30 = {y: gdal.Open(os.path.join(GEE, str(y), f"Classification_Alaotra_{y}_7Classes_TIF.tif")) for y in (2005, 2015, 2025)}
g = R30[2025].GetGeoTransform(); px = abs(g[1] * g[5]) / 1e4
M30 = {y: R30[y].ReadAsArray() for y in R30}
mask = np.logical_and.reduce([(M30[y] >= 1) & (M30[y] <= 7) for y in M30])
for y in M30: M30[y] = np.where(mask, M30[y], 0).astype(np.uint8)
A30 = {y: np.bincount(M30[y][mask], minlength=8)[1:] * px for y in M30}
res["study_area_30m_ha"] = float(mask.sum() * px)
wcsv("T_surfaces_30m_ha.csv", ["Class", "2005", "2015", "2025", "Change 2005-2025 (ha)", "Change (%)", "Annual rate r (%/yr)"],
     [[c, f"{A30[2005][i]:.0f}", f"{A30[2015][i]:.0f}", f"{A30[2025][i]:.0f}", f"{A30[2025][i] - A30[2005][i]:+.0f}",
       f"{100 * (A30[2025][i] / A30[2005][i] - 1):+.2f}", f"{100 * np.log(A30[2025][i] / A30[2005][i]) / 20:+.2f}"]
      for i, c in enumerate(CLS)] + [["Total", f"{A30[2005].sum():.0f}", f"{A30[2015].sum():.0f}", f"{A30[2025].sum():.0f}", "", "", ""]])
T = ct(M30[2005], M30[2025]) * px
wcsv("Table2_transitions_2005_2025_30m_ha.csv", ["From \\ To"] + CLS + ["Total 2005"],
     [[c] + [f"{x:.0f}" for x in T[i]] + [f"{T[i].sum():.0f}"] for i, c in enumerate(CLS)] +
     [["Total 2025"] + [f"{x:.0f}" for x in T.sum(0)] + [f"{T.sum():.0f}"]] +
     [["Net change (%)"] + [f"{100 * (T[:, i].sum() / T[i].sum() - 1):+.2f}" for i in range(7)] + [""]])
for a, b in ((2005, 2015), (2015, 2025)):
    t = ct(M30[a], M30[b]) * px
    wcsv(f"transitions_{a}_{b}_30m_ha.csv", ["From \\ To"] + CLS, [[c] + [f"{x:.0f}" for x in t[i]] for i, c in enumerate(CLS)])
stab = np.diag(T); gain = T.sum(0) - stab; loss = T.sum(1) - stab
vi = gain / stab - loss / stab
wcsv("indice_vulnerabilite_2005_2025.csv", ["Class", "Stable (ha)", "Gain (ha)", "Loss (ha)", "Gain/stable", "Loss/stable", "Index"],
     [[c, f"{stab[i]:.0f}", f"{gain[i]:.0f}", f"{loss[i]:.0f}", f"{gain[i] / stab[i]:.3f}", f"{loss[i] / stab[i]:.3f}", f"{vi[i]:+.3f}"] for i, c in enumerate(CLS)])
res["changed_share_2005_2025_pct"] = float(100 * (1 - stab.sum() / T.sum()))
for a, b in ((2005, 2015), (2015, 2025)):
    t = ct(M30[a], M30[b]); res[f"changed_share_{a}_{b}_pct"] = float(100 * (1 - np.trace(t) / t.sum()))

# Altitude des marais RF (contrôle)
el30 = gdal.Open(ELEV).ReadAsArray().astype(float)
for y in M30:
    res[f"MW_below_700m_{y}_ha"] = float(((M30[y] == 5) & (el30 > 0) & (el30 < 700)).sum() * px)

# Figure 3
ext30 = (g[0], g[0] + g[1] * M30[2005].shape[1], g[3] + g[5] * M30[2005].shape[0], g[3])
fig, axes = plt.subplots(1, 3, figsize=(13, 6.6), constrained_layout=True)
for ax, y in zip(axes, (2005, 2015, 2025)):
    ax.imshow(M30[y][::2, ::2], cmap=cmap, norm=norm, extent=ext30, interpolation="nearest")
    ax.set_title(str(y), fontsize=13); ax.set_xticks([]); ax.set_yticks([])
fig.legend(handles=[Patch(color=c, label=n) for c, n in zip(COLORS, NAMES)], loc="lower center", ncol=4, fontsize=9,
           frameon=False, bbox_to_anchor=(0.5, -0.07))
fig.savefig(os.path.join(OUT, "Figure_3_land_cover_2005_2015_2025.png"), dpi=300, bbox_inches="tight"); plt.close(fig)
del M30, el30

# ---------------------------------------------------------------- 90 m : scénarios et interfaces
ref = gdal.Open(os.path.join(D90, "OCS_2025.tif")); G9 = ref.GetGeoTransform(); NX, NY = ref.RasterXSize, ref.RasterYSize
ha = 0.81
O25 = gdal.Open(os.path.join(CA, "SIM_2045_BAU.tif")).ReadAsArray()  # pour le masque valide
valid = O25 > 0
O25 = np.where(valid, ref.ReadAsArray(), 0)
S = {s: gdal.Open(os.path.join(CA, f"SIM_2045_{s}.tif")).ReadAsArray() for s in ("BAU", "AIS", "ECS")}
BOUNDS = (G9[0], G9[3] + NY * G9[5], G9[0] + NX * G9[1], G9[3])
alt = gdal.Warp("", ELEV, format="MEM", outputBounds=BOUNDS, xRes=90, yRes=90, dstSRS=ref.GetProjection(),
                resampleAlg="average", outputType=gdal.GDT_Float32).ReadAsArray()
# distance au lac
burn = gdal.GetDriverByName("MEM").Create("", NX, NY, 1, gdal.GDT_Byte)
burn.SetGeoTransform(G9); burn.SetProjection(ref.GetProjection())
tmp = "/vsimem/lake.gpkg"
gdal.VectorTranslate(tmp, LAKE, format="GPKG", dstSRS=ref.GetProjection())
gdal.Rasterize(burn, tmp, burnValues=[1], allTouched=True)
dist = gdal.GetDriverByName("MEM").Create("", NX, NY, 1, gdal.GDT_Float32)
dist.SetGeoTransform(G9); dist.SetProjection(ref.GetProjection())
gdal.ComputeProximity(burn.GetRasterBand(1), dist.GetRasterBand(1), ["VALUES=1", "DISTUNITS=GEO"])
dlake = dist.ReadAsArray(); lakemask = burn.ReadAsArray() == 1
A25 = np.bincount(O25[valid], minlength=8)[1:] * ha
rows, inter = [], {}
for s in S:
    a = np.bincount(S[s][valid], minlength=8)[1:] * ha
    rows.append((s, a))
    new_rp = valid & (O25 != 6) & (S[s] == 6)
    mw_rp = valid & (O25 == 5) & (S[s] == 6)
    inter[s] = {
        "new_RP_ha": float(new_rp.sum() * ha),
        "MW_to_RP_ha": float(mw_rp.sum() * ha),
        "MW_to_RP_within_5km_of_lake_ha": float((mw_rp & (dlake <= 5000)).sum() * ha),
        "new_RP_within_5km_of_lake_ha": float((new_rp & (dlake <= 5000)).sum() * ha),
        "new_RP_above_800m_ha": float((new_rp & (alt >= 800)).sum() * ha),
        "SC_to_RP_ha": float((valid & (O25 == 7) & (S[s] == 6)).sum() * ha),
        "HI_to_RP_ha": float((valid & (O25 == 4) & (S[s] == 6)).sum() * ha),
        "MW_retained_ha": float((valid & (O25 == 5) & (S[s] == 5)).sum() * ha),
        "MW_2045_ha": float(a[4]), "MW_share_2045_pct": float(100 * a[4] / a.sum()),
        "RP_share_2045_pct": float(100 * a[5] / a.sum()), "SC_share_2045_pct": float(100 * a[6] / a.sum()),
    }
inter["2025"] = {"MW_share_pct": float(100 * A25[4] / A25.sum()), "RP_share_pct": float(100 * A25[5] / A25.sum()),
                 "SC_share_pct": float(100 * A25[6] / A25.sum()),
                 "MW_within_5km_of_lake_ha": float((valid & (O25 == 5) & (dlake <= 5000)).sum() * ha)}
res["interfaces"] = inter
val = {}
with open(os.path.join(CA, "validation_2025.csv"), encoding="utf-8-sig") as fh:
    for r in list(csv.reader(fh, delimiter=";"))[1:]:
        val[r[0]] = (float(r[1]), float(r[2]))
res["validation_2025"] = val

hdr = ["Class / indicator", "2025", "BAU 2045", "AIS 2045", "ECS 2045"]
t3 = [[f"{c} (ha)", f"{A25[i]:,.0f}"] + [f"{a[i]:,.0f}" for _, a in rows] for i, c in enumerate(CLS)]
t3.append(["Total (ha)", f"{A25.sum():,.0f}"] + [f"{a.sum():,.0f}" for _, a in rows])
t3.append(["Rice-paddy change vs. 2025 (ha)", ""] + [f"{a[5] - A25[5]:+,.0f}" for _, a in rows])
t3.append(["Marsh change vs. 2025 (ha)", ""] + [f"{a[4] - A25[4]:+,.0f}" for _, a in rows])
t3.append(["Marsh change vs. 2025 (%)", ""] + [f"{100 * (a[4] / A25[4] - 1):+.1f}" for _, a in rows])
t3.append(["Marsh converted to rice (ha)", ""] + [f"{inter[s]['MW_to_RP_ha']:,.0f}" for s, _ in rows])
wcsv("Table3_scenarios_2045.csv", hdr, t3)

# GLC_FCS30D (contrôle de robustesse)
glc = {}
with open(os.path.join(GLC, "scenarios_2042_surfaces_ha.csv"), encoding="utf-8-sig") as fh:
    rr = list(csv.reader(fh, delimiter=";"))
    h = rr[0]
    for r in rr[1:]:
        glc[r[0]] = dict(zip(h, r))
with open(os.path.join(GLC, "validation_2022.csv"), encoding="utf-8-sig") as fh:
    gv = {r[0]: (float(r[1]), float(r[2])) for r in list(csv.reader(fh, delimiter=";"))[1:]}
res["glc"] = {"scenarios": glc, "validation_2022": gv}
wcsv("TableS4_robustness_GLC_FCS30D.csv",
     ["Indicator", "RF maps (2025 -> 2045)", "GLC_FCS30D (2022 -> 2042)"],
     [["Marsh area at start (ha)", f"{A25[4]:,.0f}", glc["MW"]["2022 obs"]],
      ["Rice area at start (ha)", f"{A25[5]:,.0f}", glc["RP"]["2022 obs"]]] +
     [[f"{s}: marsh change (ha)", f"{dict(rows)[s][4] - A25[4]:+,.0f}", glc["MW"][f"{s} vs 2022 (ha)"]] for s in ("BAU", "AIS", "ECS")] +
     [[f"{s}: rice change (ha)", f"{dict(rows)[s][5] - A25[5]:+,.0f}", glc["RP"][f"{s} vs 2022 (ha)"]] for s in ("BAU", "AIS", "ECS")] +
     [["Figure of merit (validation)", f"{100 * val['figure_of_merit'][0]:.1f}%", f"{100 * gv['figure_of_merit'][0]:.1f}%"]])

# Figure 4
ext9 = (G9[0], G9[0] + G9[1] * NX, G9[3] + G9[5] * NY, G9[3])
fig, axes = plt.subplots(1, 4, figsize=(16.5, 6.4), constrained_layout=True)
for ax, (t, arr) in zip(axes, [("2025 (observed)", O25)] + [(f"2045 {s}", S[s]) for s in ("BAU", "AIS", "ECS")]):
    ax.imshow(arr, cmap=cmap, norm=norm, extent=ext9, interpolation="nearest")
    ax.set_title(t, fontsize=13); ax.set_xticks([]); ax.set_yticks([])
fig.legend(handles=[Patch(color=c, label=n) for c, n in zip(COLORS, NAMES)], loc="lower center", ncol=4, fontsize=9,
           frameon=False, bbox_to_anchor=(0.5, -0.07))
fig.savefig(os.path.join(OUT, "Figure_4_scenarios_2045.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# Figure 5 : conversions vers les rizières sous AIS, densité des conversions MW -> RP
new = np.zeros_like(O25)
for k in (5, 7, 4, 1, 2, 3):
    new[valid & (O25 == k) & (S["AIS"] == 6)] = k
dens = ndimage.gaussian_filter(((O25 == 5) & (S["AIS"] == 6)).astype(float), sigma=2000 / 90) * 100  # % des cellules, noyau 2 km
r0, r1 = np.where(valid.any(1))[0][[0, -1]]; c0, c1 = np.where(valid.any(0))[0][[0, -1]]
win = (slice(max(r0, int(NY * 0.25)), int(NY * 0.80)), slice(int(NX * 0.25), int(NX * 0.85)))
sub_ext = (G9[0] + win[1].start * 90, G9[0] + win[1].stop * 90, G9[3] - win[0].stop * 90, G9[3] - win[0].start * 90)
fig, axes = plt.subplots(1, 2, figsize=(13, 7.2), constrained_layout=True)
base = np.where(valid, 0.0, np.nan)
cm5 = ListedColormap(["#eeeeee", COLORS[0], COLORS[1], COLORS[2], COLORS[3], COLORS[4], COLORS[5], COLORS[6]])
axes[0].imshow(np.where(valid, new, np.nan)[win], cmap=cm5, norm=BoundaryNorm(np.arange(-0.5, 8.5, 1), 8),
               extent=sub_ext, interpolation="nearest")
axes[0].contour(lakemask[win].astype(float), levels=[0.5], colors="k",
                linewidths=0.6, extent=(sub_ext[0], sub_ext[1], sub_ext[3], sub_ext[2]))
axes[0].set_title("(a) Cells converted to rice paddies, 2025-2045 (AIS),\ncoloured by 2025 class", fontsize=11)
axes[0].legend(handles=[Patch(color=COLORS[i - 1], label=f"from {CLS[i - 1]}") for i in (5, 7, 4, 1, 2, 3)],
               loc="lower right", fontsize=8, frameon=True)
im = axes[1].imshow(np.where(valid, dens, np.nan)[win], cmap="magma_r", extent=sub_ext, interpolation="bilinear")
axes[1].contour(lakemask[win].astype(float), levels=[0.5], colors="#1f5fbf", linewidths=0.8,
                extent=(sub_ext[0], sub_ext[1], sub_ext[3], sub_ext[2]))
axes[1].set_title("(b) Density of marsh-to-rice conversion (AIS),\n% of cells within a 2 km Gaussian kernel", fontsize=11)
plt.colorbar(im, ax=axes[1], shrink=0.7, label="%")
for ax in axes: ax.set_xticks([]); ax.set_yticks([])
fig.savefig(os.path.join(OUT, "Figure_5_rice_conversion_AIS_2045.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

with open(os.path.join(OUT, "chiffres_manuscrit.json"), "w", encoding="utf-8") as fh:
    json.dump(res, fh, ensure_ascii=False, indent=1, default=float)
print(json.dumps(res, indent=1, default=float)[:6000])
