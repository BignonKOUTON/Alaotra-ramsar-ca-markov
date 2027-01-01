# -*- coding: utf-8 -*-
"""
10_figure1_et_site_ramsar.py
  - Figure 1 limitée à la zone d'étude (relief SRTM, limite Ramsar officielle RSIS, lac, routes, cours d'eau) ;
  - changements 2025-2045 à l'intérieur du site Ramsar n° 1312.
Lancer : python-qgis-ltr.bat 10_figure1_et_site_ramsar.py <racine_TFE>
"""
import os
import sys
import csv
import json
import numpy as np
from osgeo import gdal, ogr, osr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

gdal.UseExceptions(); ogr.UseExceptions()
ROOT = sys.argv[1]
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "resultats")
TP = os.path.join(ROOT, "TFE Process"); GEE = os.path.join(TP, "GEE"); D90 = os.path.join(GEE, "CA_Markov_v2", "90m")
RAMSAR = os.path.join(TP, "Results", "OS1", "GIS_Data", "Site boundaries", "features_param_idrvis.shp")
AREA = os.path.join(TP, "Results", "OS1", "GEE", "Study_area", "SA_buf.shp")
LAKE = os.path.join(GEE, "OS3", "Lac_Alaotra.shp")
CRS = "EPSG:32738"


def vec(path, tag):
    p = f"/vsimem/{tag}.gpkg"
    gdal.VectorTranslate(p, path, format="GPKG", dstSRS=CRS, geometryType="PROMOTE_TO_MULTI", layerName=tag)
    return p


def rings(p):
    out = []
    ds = ogr.Open(p)
    for f in ds.GetLayer(0):
        for poly in f.geometry():
            out.append(np.array(poly.GetGeometryRef(0).GetPoints())[:, :2] / 1000)
    return out


pr, pa, pl = vec(RAMSAR, "ramsar"), vec(AREA, "area"), vec(LAKE, "lake")

# ------------------------------------------------------------ bilan dans le site Ramsar (grille 90 m)
ref = gdal.Open(os.path.join(D90, "OCS_2025.tif")); gt = ref.GetGeoTransform(); nx, ny = ref.RasterXSize, ref.RasterYSize
m = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Byte); m.SetGeoTransform(gt); m.SetProjection(ref.GetProjection())
gdal.Rasterize(m, pr, burnValues=[1]); inside = m.ReadAsArray() == 1
S = {s: gdal.Open(os.path.join(D90, "ca_markov", f"SIM_2045_{s}.tif")).ReadAsArray() for s in ("BAU", "AIS", "ECS")}
k = inside & (S["BAU"] > 0); o = ref.ReadAsArray(); ha = 0.81
n = lambda a: float(a.sum() * ha)
rows, js = [], {"ramsar_mapped_ha": n(k), "MW_2025_ha": n(k & (o == 5)), "RP_2025_ha": n(k & (o == 6))}
for s, a in S.items():
    r = {"MW_change_ha": n(k & (a == 5)) - js["MW_2025_ha"], "RP_change_ha": n(k & (a == 6)) - js["RP_2025_ha"],
         "MW_to_RP_ha": n(k & (o == 5) & (a == 6)), "MW_to_RP_total_ha": n((S["BAU"] > 0) & (o == 5) & (a == 6))}
    r["MW_change_pct"] = 100 * r["MW_change_ha"] / js["MW_2025_ha"]; js[s] = r
    rows.append([s] + [f"{r[c]:.1f}" for c in ("MW_change_ha", "MW_change_pct", "RP_change_ha", "MW_to_RP_ha", "MW_to_RP_total_ha")])
with open(os.path.join(OUT, "site_ramsar_2045.csv"), "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.writer(fh, delimiter=";"); w.writerow(["Scenario", "Marsh change (ha)", "Marsh change (%)", "Rice change (ha)",
                                                  "Marsh to rice in site (ha)", "Marsh to rice, study area (ha)"]); w.writerows(rows)
json.dump(js, open(os.path.join(OUT, "site_ramsar_2045.json"), "w"), indent=1)
print(json.dumps(js, indent=1))

# ------------------------------------------------------------ Figure 1
ext = (791500, 7958600, 924000, 8138200)
dem = gdal.Warp("", os.path.join(GEE, "2025", "Elevation_SRTM_Alaotra.tif"), format="MEM", dstSRS=CRS, outputBounds=ext, xRes=150,
                yRes=150, resampleAlg="average", cutlineDSName=pa, outputType=gdal.GDT_Float32, dstNodata=-9999).ReadAsArray()
bad = dem <= 0; z = np.where(bad, np.nan, dem)
print("altitude min/max", np.nanmin(z), np.nanmax(z))
hs = LightSource(315, 45).hillshade(np.where(bad, np.nanmedian(z), dem), vert_exag=3, dx=150, dy=150)
e = (ext[0] / 1000, ext[2] / 1000, ext[1] / 1000, ext[3] / 1000)
fig, ax = plt.subplots(figsize=(6.6, 8.2))
im = ax.imshow(z, extent=e, cmap="YlOrBr", alpha=.9, vmin=np.nanpercentile(z, 1), vmax=np.nanpercentile(z, 99))
ax.imshow(np.where(bad, np.nan, hs), extent=e, cmap="gray", alpha=.3, vmin=0, vmax=1)
for r in rings(pa): ax.plot(*r.T, color="#333333", lw=1.1, ls="--")
for r in rings(pr): ax.plot(*r.T, color="#b2182b", lw=1.6)
for r in rings(pl): ax.fill(*r.T, color="#2b6cb0", lw=0)
tr = osr.SpatialReference(); tr.ImportFromEPSG(4326); tr.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
u = osr.SpatialReference(); u.ImportFromEPSG(32738); u.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
T = osr.CoordinateTransformation(tr, u)
for name, lon, lat, dx in (("Ambatondrazaka", 48.42, -17.83, 2), ("Amparafaravola", 48.22, -17.58, 2)):
    x, y, _ = T.TransformPoint(lon, lat); ax.plot(x / 1000, y / 1000, "o", color="k", ms=4)
    ax.annotate(name, (x / 1000 + dx, y / 1000 - 1.5), fontsize=8, va="top", bbox=dict(fc="white", ec="none", alpha=.7, pad=.8))
x0, y0 = e[0] + 6, e[2] + 5
for i in range(2): ax.fill_between([x0 + 10 * i, x0 + 10 * (i + 1)], y0, y0 + 1.4, color="k" if i == 0 else "w", ec="k", lw=.7)
for v in (0, 10, 20): ax.text(x0 + v, y0 + 2.2, str(v) if v < 20 else "20 km", ha="center", fontsize=8)
ax.annotate("N", xy=(e[0] + 9, e[3] - 5), xytext=(e[0] + 9, e[3] - 19), ha="center", fontsize=11, arrowprops=dict(arrowstyle="-|>", color="k", lw=1.5))
ax.set_xlim(e[0] - 2, e[1] + 2); ax.set_ylim(e[2] - 2, e[3] + 2); ax.set_aspect("equal")
ax.set_xlabel("Easting (km), WGS 84 / UTM zone 38S", fontsize=9); ax.set_ylabel("Northing (km)", fontsize=9); ax.tick_params(labelsize=8)
fig.colorbar(im, ax=ax, shrink=.45, label="Elevation (m a.s.l.)", pad=.02)
fig.legend(handles=[Line2D([], [], color="#333333", ls="--", label="Study area"), Line2D([], [], color="#b2182b", lw=1.6, label="Ramsar Site No. 1312"),
                    Patch(color="#2b6cb0", label="Lake Alaotra"), Line2D([], [], color="k", marker="o", ls="", ms=4, label="District capital")],
           loc="lower center", bbox_to_anchor=(.5, .035), ncol=4, fontsize=8, frameon=False)
fig.subplots_adjust(bottom=.11, top=.98, left=.11, right=.95)
fig.savefig(os.path.join(OUT, "Figure_1_study_area.png"), dpi=400, bbox_inches="tight", pad_inches=.08)

# ------------------------------------------------------------ Figure 5 : zone d'étude entière + limite Ramsar
# (la version du 12/11/2026 coupait l'ouest et l'est de la zone, où se trouve la majorité des conversions MW -> RP)
from scipy import ndimage
from matplotlib.colors import ListedColormap, BoundaryNorm
C = ["#1f5fbf", "#1b6b2a", "#7fb24a", "#c0392b", "#46c7b8", "#f2d35b", "#d9b27c"]; CL = ["OW", "FO", "GF", "HI", "MW", "RP", "SC"]
v = S["AIS"] > 0; new = np.where(v & (o != 6) & (S["AIS"] == 6), o, 0); mr = v & (o == 5) & (S["AIS"] == 6)
dens = ndimage.gaussian_filter(mr.astype(float), sigma=2000 / 90) * 100
ex = (gt[0] / 1000, (gt[0] + nx * 90) / 1000, (gt[3] - ny * 90) / 1000, gt[3] / 1000)
fig, axs = plt.subplots(1, 2, figsize=(12, 7.9), constrained_layout=True)
axs[0].imshow(np.where(v, new, np.nan), cmap=ListedColormap(["#eeeeee"] + C), norm=BoundaryNorm(np.arange(-.5, 8.5), 8), extent=ex, interpolation="nearest")
axs[0].set_title("(a) Cells converted to rice paddies, 2025-2045 (AIS),\ncoloured by 2025 class", fontsize=11)
im = axs[1].imshow(np.where(v, dens, np.nan), cmap="magma_r", extent=ex)
axs[1].set_title("(b) Density of marsh-to-rice conversion (AIS),\n% of cells within a 2 km Gaussian kernel", fontsize=11)
fig.colorbar(im, ax=axs[1], shrink=.6, label="%")
for a in axs:
    for r in rings(pr): a.plot(*r.T, color="#b2182b", lw=1.3)
    for r in rings(pl): a.plot(*r.T, color="k", lw=.7)
    a.set_xticks([]); a.set_yticks([]); a.set_xlim(ex[0], ex[1]); a.set_ylim(ex[2], ex[3])
fig.legend(handles=[Patch(color=C[i - 1], label=f"from {CL[i - 1]}") for i in (5, 7, 4, 1, 2, 3)] +
           [Line2D([], [], color="#b2182b", label="Ramsar Site"), Line2D([], [], color="k", lw=.7, label="Lake Alaotra")],
           loc="outside lower center", ncol=8, fontsize=9, frameon=False)
fig.savefig(os.path.join(OUT, "Figure_5_rice_conversion_AIS_2045_full_area.png"), dpi=300)
# position des marais situés hors du site
b = (gt[0], gt[3] - ny * 90, gt[0] + nx * 90, gt[3])
z9 = gdal.Warp("", os.path.join(GEE, "2025", "Elevation_SRTM_Alaotra.tif"), format="MEM", outputBounds=b, xRes=90, yRes=90,
               dstSRS=CRS, resampleAlg="average", outputType=gdal.GDT_Float32).ReadAsArray()
xmid = np.array([np.where(r)[0].mean() if r.any() else nx / 2 for r in inside]); east = np.arange(nx)[None, :] > xmid[:, None]
ed = ndimage.distance_transform_edt(o == 5)
loc = {}
for t, q in (("MW_2025", v & (o == 5)), ("MW_to_RP_AIS", mr)):
    low = q & ~inside & (z9 < 700)
    loc[t] = {"in_site": n(q & inside), "out_below_700m": n(low), "out_below_700m_east": n(low & east), "out_below_700m_west": n(low & ~east),
              "out_above_700m": n(q & ~inside & (z9 >= 700)), "share_within_180m_of_marsh_edge": float((ed[q] <= 2).mean())}
js["location"] = loc; json.dump(js, open(os.path.join(OUT, "site_ramsar_2045.json"), "w"), indent=1); print(json.dumps(loc, indent=1))