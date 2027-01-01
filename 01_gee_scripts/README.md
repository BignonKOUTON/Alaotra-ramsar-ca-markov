# 01 - Scripts Google Earth Engine

| Fichier | Description |
|---|---|
| `01_classification_RF_2005.js` | Random Forest 2005 (Landsat 5, composite 2004-2006) |
| `02_classification_RF_2015.js` | Random Forest 2015 (Landsat 8, saison sèche) |
| `03_classification_RF_2025.js` | Random Forest 2025 (Landsat 8 et 9, saison sèche) |

- Zone d'étude : site Ramsar n° 1312 et tampon de 20 km
- Variables : 6 bandes optiques, NDVI, MNDWI, NDBI, altitude et pente (SRTM 30 m)
- Random Forest : 250 arbres, 7 classes

La précision et ses limites sont décrites dans le README principal. Les scripts ne contiennent pas d'étape de validation.
