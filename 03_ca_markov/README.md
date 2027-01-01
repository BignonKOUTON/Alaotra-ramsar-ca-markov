# 03 - Modèle CA-Markov (Python)

Remplace la modélisation MOLUSCE de la première version. Python de QGIS 3.44 (GDAL, NumPy, SciPy, Matplotlib), graine aléatoire fixée (2026).

| Script | Rôle |
|---|---|
| `01_preparer_entrees.py` | Grille de 90 m et variables explicatives |
| `02_markov_scenarios.py` | Matrices de Markov et règles des scénarios |
| `04_ca_markov_rf.py` | Potentiels logistiques, allocation, validation 2025, projections 2045 |
| `05_tableaux_figures.py` | Tableaux 2 et 3, figures 3 et 4 |
| `11_bilan_dans_hors_site.py` | Bilan dans le site Ramsar et dans le tampon (tableau S7) |
| `06_figures_supplementaires.py` | Figures S1 à S3 et résumé graphique |
| `10_figure1_et_site_ramsar.py` | Figures 1 et 5 |

Exécuter dans cet ordre : `python-qgis-ltr.bat <script> <racine_du_projet>` (ajouter `90` pour 01 et 02).

Les scripts attendent l'arborescence du projet d'origine (`TFE Process/GEE/...`), à adapter. Les couches vectorielles (routes, cours d'eau, localités, limite Ramsar) et le MNT SRTM ne sont pas inclus.
