# -*- coding: utf-8 -*-
"""
04_ca_markov_rf.py
CA-Markov sur les cartes Random Forest 2005, 2015, 2025 (grille 90 m préparée par 01_preparer_entrees.py).
  - quantités : chaînes de Markov (matrices observées) ;
  - potentiels : régression logistique par classe d'arrivée (pente, altitude, log-distances aux routes,
    cours d'eau et localités, voisinage 5 x 5 de chaque classe, classe d'origine) ;
  - allocation compétitive : quotas imposés par la matrice, cellules les plus aptes d'abord ;
  - calibration 2005 -> 2015, simulation 2025, validation (FoM, désaccords, modèle nul) ;
  - projection 2025 -> 2045 avec la matrice 2005 -> 2025 (pas de 20 ans) : BAU, AIS, ECS.
Lancer : python-qgis-ltr.bat 04_ca_markov_rf.py <racine_TFE>
Sorties : TFE Process\GEE\CA_Markov_v2\90m\ca_markov\
"""
import os
import sys
import csv
import json
import numpy as np
from osgeo import gdal
from scipy import ndimage

gdal.UseExceptions()
ROOT = sys.argv[1]
RES = 90
D = os.path.join(ROOT, "TFE Process", "GEE", "CA_Markov_v2", "90m")
OUT = os.path.join(D, "ca_markov")
os.makedirs(OUT, exist_ok=True)
ELEV_SRC = os.path.join(ROOT, "TFE Process", "GEE", "2025", "Elevation_SRTM_Alaotra.tif")
CLS = ["OW", "FO", "GF", "HI", "MW", "RP", "SC"]
I = {c: i for i, c in enumerate(CLS)}
CELL_HA = RES * RES / 1e4
rng = np.random.default_rng(2026)
SCENARIOS = {
    "BAU": [],
    "AIS": [("MW", "RP", "mult", 1.5), ("SC", "RP", "mult", 1.3)],
    "ECS": [("MW", "RP", "set", 0.0), ("OW", "RP", "set", 0.0)],
}

ref = gdal.Open(os.path.join(D, "OCS_2025.tif"))
GT, PRJ = ref.GetGeoTransform(), ref.GetProjection()
NX, NY = ref.RasterXSize, ref.RasterYSize
BOUNDS = (GT[0], GT[3] + NY * GT[5], GT[0] + NX * GT[1], GT[3])


def save(name, arr):
    ds = gdal.GetDriverByName("GTiff").Create(os.path.join(OUT, name), NX, NY, 1, gdal.GDT_Byte,
                                              options=["COMPRESS=DEFLATE", "TILED=YES"])
    ds.SetGeoTransform(GT); ds.SetProjection(PRJ)
    b = ds.GetRasterBand(1); b.WriteArray(arr); b.SetNoDataValue(0); ds = None


def wcsv(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh, delimiter=";"); w.writerow(header); w.writerows(rows)


YEARS = (2005, 2015, 2025)
M = {y: gdal.Open(os.path.join(D, f"OCS_{y}.tif")).ReadAsArray().astype(np.uint8) for y in YEARS}
fac = {n: gdal.Open(os.path.join(D, f"{n}.tif")).ReadAsArray().astype(np.float64)
       for n in ("Pente", "Dist_Routes", "Dist_Eau", "Dist_Localites")}
fac["Altitude"] = gdal.Warp("", ELEV_SRC, format="MEM", dstSRS=PRJ, outputBounds=BOUNDS, xRes=RES, yRes=RES,
                            resampleAlg="average", outputType=gdal.GDT_Float32, dstNodata=-9999
                            ).ReadAsArray().astype(np.float64)
valid = np.logical_and.reduce([(M[y] >= 1) & (M[y] <= 7) for y in YEARS] +
                              [np.isfinite(fac[k]) & (fac[k] > -9999) for k in fac])
for y in YEARS:
    M[y][~valid] = 0
N = int(valid.sum())
print(f"Grille {NX} x {NY}, cellules valides {N} ({N * CELL_HA:,.0f} ha)", flush=True)


def areas(a):
    return np.bincount(a[a > 0].astype(np.int64), minlength=8)[1:] * CELL_HA


def crosstab(a, b):
    m = (a > 0) & (b > 0)
    return np.bincount((a[m].astype(np.int64) - 1) * 7 + b[m] - 1, minlength=49).reshape(7, 7)


def prob(ct):
    r = ct.sum(1, keepdims=True).astype(float)
    p = np.divide(ct, r, out=np.zeros(ct.shape), where=r > 0)
    for i in range(7):
        if r[i, 0] == 0: p[i, i] = 1
    return p


def rules(p, rl):
    q = p.copy()
    for s, d, mode, v in rl:
        i, j = I[s], I[d]; old = q[i, j]; new = old * v if mode == "mult" else v
        q[i, j] = new; q[i, i] -= new - old
        assert q[i, i] >= 0
    return q


def features(start):
    cols = [fac["Pente"], np.log1p(np.maximum(fac["Dist_Routes"], 0)), np.log1p(np.maximum(fac["Dist_Eau"], 0)),
            np.log1p(np.maximum(fac["Dist_Localites"], 0)), fac["Altitude"]]
    X = [c[valid] for c in cols]
    for k in range(1, 8):
        X.append(ndimage.uniform_filter((start == k).astype(np.float32), size=5)[valid])
    for k in range(1, 7):
        X.append((start[valid] == k).astype(np.float64))
    return np.column_stack(X).astype(np.float64)


FEAT = ["pente", "log_dist_routes", "log_dist_eau", "log_dist_localites", "altitude"] + \
       [f"voisinage_{c}" for c in CLS] + [f"origine_{c}" for c in CLS[:6]]


def logit_fit(X, y, iters=25, lam=1e-3):
    Xb = np.column_stack([np.ones(len(X)), X]); b = np.zeros(Xb.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-np.clip(Xb @ b, -30, 30)))
        H = (Xb * (p * (1 - p))[:, None]).T @ Xb + lam * np.eye(len(b))
        step = np.linalg.solve(H, Xb.T @ (y - p)); b += step
        if np.abs(step).max() < 1e-6: break
    return b


def fit_potentials(t0, t1):
    X = features(t0); mu, sd = X.mean(0), X.std(0); sd[sd == 0] = 1; Z = (X - mu) / sd
    a0, a1 = t0[valid], t1[valid]
    B, aucs = {}, {}
    for j in range(1, 8):
        cand = np.where(a0 != j)[0]
        pos = cand[a1[cand] == j]; neg = cand[a1[cand] != j]
        pos_s = rng.choice(pos, min(len(pos), 60000), replace=False) if len(pos) else pos
        neg_s = rng.choice(neg, min(len(neg), 120000), replace=False)
        idx = np.concatenate([pos_s, neg_s]); y = np.r_[np.ones(len(pos_s)), np.zeros(len(neg_s))]
        b = logit_fit(Z[idx], y); B[CLS[j - 1]] = b
        s = 1 / (1 + np.exp(-np.clip(np.column_stack([np.ones(len(idx)), Z[idx]]) @ b, -30, 30)))
        o = s.argsort(); r = np.empty(len(s)); r[o] = np.arange(1, len(s) + 1); npos = y.sum()
        aucs[CLS[j - 1]] = float((r[y == 1].sum() - npos * (npos + 1) / 2) / (npos * (len(y) - npos))) if npos else float("nan")
    return (mu, sd, B), aucs


def apply_potentials(model, start):
    mu, sd, B = model
    Z = np.column_stack([np.ones(N), (features(start) - mu) / sd])
    return np.column_stack([1 / (1 + np.exp(-np.clip(Z @ B[c], -30, 30))) for c in CLS])


def allocate(t0, P, pot):
    a0 = t0[valid].astype(np.int64); out = a0.copy()
    for i in range(1, 8):
        cells = np.where(a0 == i)[0]; n = len(cells)
        if n == 0: continue
        raw = n * P[i - 1]; q = np.floor(raw).astype(int); rem = n - q.sum()
        q[np.argsort(-(raw - q))[:rem]] += 1
        q[i - 1] = 0
        if q.sum() == 0: continue
        S = pot[cells].copy(); S[:, i - 1] = -1
        js = np.array([j for j in range(7) if q[j] > 0]); sub = S[:, js]
        ci, cj = np.unravel_index(np.argsort(-sub, axis=None), sub.shape)
        taken = np.zeros(n, bool); left = q[js].copy()
        for r, c in zip(ci, cj):
            if left[c] == 0 or taken[r]: continue
            taken[r] = True; left[c] -= 1; out[cells[r]] = js[c] + 1
            if left.sum() == 0: break
    res = np.zeros_like(t0); res[valid] = out
    return res


def scores(start, obs, sim):
    s, o, p = start[valid].astype(int), obs[valid].astype(int), sim[valid].astype(int)
    oa = (o == p).mean()
    ct = np.bincount((o - 1) * 7 + p - 1, minlength=49).reshape(7, 7) / len(o)
    pe = (ct.sum(1) * ct.sum(0)).sum(); kappa = (oa - pe) / (1 - pe)
    qd = 0.5 * np.abs(ct.sum(1) - ct.sum(0)).sum(); ad = (1 - oa) - qd
    oc, sc = o != s, p != s
    hits = (oc & sc & (o == p)).sum(); wrong = (oc & sc & (o != p)).sum()
    miss = (oc & ~sc).sum(); fa = (~oc & sc).sum()
    return dict(overall_agreement=oa, kappa=kappa, quantity_disagreement=qd, allocation_disagreement=ad,
                figure_of_merit=hits / (hits + wrong + miss + fa), hits_ha=hits * CELL_HA,
                wrong_hits_ha=wrong * CELL_HA, misses_ha=miss * CELL_HA, false_alarms_ha=fa * CELL_HA,
                observed_change_pct=100 * oc.mean(), simulated_change_pct=100 * sc.mean())


log = {"cellules_valides": N, "surface_ha": N * CELL_HA}
A = {y: areas(M[y]) for y in YEARS}
wcsv("surfaces_observees_90m_ha.csv", ["Class"] + [str(y) for y in YEARS],
     [[c] + [f"{A[y][i]:.0f}" for y in YEARS] for i, c in enumerate(CLS)] + [["Total"] + [f"{A[y].sum():.0f}" for y in YEARS]])

# Calibration 2005 -> 2015, simulation 2025
P10 = prob(crosstab(M[2005], M[2015]))
mod, aucs = fit_potentials(M[2005], M[2015])
log["calibration_AUC"] = aucs
sim25 = allocate(M[2015], P10, apply_potentials(mod, M[2015]))
save("SIM_2025_calibration.tif", sim25)
val, nul = scores(M[2015], M[2025], sim25), scores(M[2015], M[2025], M[2015])
log["validation_2025"] = {"model": val, "null_persistence": nul}
wcsv("validation_2025.csv", ["Indicator", "CA-Markov", "Null model (persistence)"],
     [[k, f"{val[k]:.4f}", f"{nul[k]:.4f}"] for k in val])
qA = areas(sim25)
wcsv("calibration_surfaces_2025_ha.csv", ["Class", "2015 obs", "2025 simulated", "2025 obs", "Difference (ha)"],
     [[c, f"{A[2015][i]:.0f}", f"{qA[i]:.0f}", f"{A[2025][i]:.0f}", f"{qA[i] - A[2025][i]:+.0f}"] for i, c in enumerate(CLS)])
print("Validation 2025 :", {k: round(float(v), 4) for k, v in val.items()}, flush=True)
print("Modèle nul      :", {k: round(float(v), 4) for k, v in nul.items()}, flush=True)

# Projection 2025 -> 2045
P20 = prob(crosstab(M[2005], M[2025]))
modP, aucsP = fit_potentials(M[2005], M[2025])
log["projection_AUC"] = aucsP
log["projection_coefficients"] = {c: dict(zip(["intercept"] + FEAT, np.round(modP[2][c], 4).tolist())) for c in CLS}
pot25 = apply_potentials(modP, M[2025])
proj = {}
for name, rl in SCENARIOS.items():
    Pm = rules(P20, rl)
    wcsv(f"matrix_{name}_2025_2045_prob.csv", ["From \\ To"] + CLS, [[c] + [f"{x:.4f}" for x in Pm[i]] for i, c in enumerate(CLS)])
    s = allocate(M[2025], Pm, pot25); save(f"SIM_2045_{name}.tif", s); proj[name] = s
    print(f"{name} 2045 :", {c: round(v) for c, v in zip(CLS, areas(s))}, flush=True)

rows = []
for i, c in enumerate(CLS):
    r = [c, f"{A[2025][i]:.0f}"]
    for n in SCENARIOS:
        v = areas(proj[n])[i]; r += [f"{v:.0f}", f"{v - A[2025][i]:+.0f}", f"{100 * (v - A[2025][i]) / A[2025][i]:+.1f}"]
    rows.append(r)
hdr = ["Class", "2025 obs"]
for n in SCENARIOS:
    hdr += [f"{n} 2045", f"{n} change (ha)", f"{n} change (%)"]
wcsv("scenarios_2045_areas_ha.csv", hdr, rows)
rows = []
for n in SCENARIOS:
    ct = crosstab(M[2025], proj[n]) * CELL_HA
    rows.append([n, "MW"] + [f"{x:.0f}" for x in ct[I["MW"]]])
    rows.append([n, "to RP"] + [f"{x:.0f}" for x in ct[:, I["RP"]]])
wcsv("scenarios_2045_marsh_and_rice_flows_ha.csv", ["Scenario", "Row"] + CLS, rows)
with open(os.path.join(OUT, "journal_ca_markov.json"), "w", encoding="utf-8") as fh:
    json.dump(log, fh, ensure_ascii=False, indent=1, default=float)
print("Terminé :", OUT)
