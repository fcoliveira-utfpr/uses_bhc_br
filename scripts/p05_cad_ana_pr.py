"""P-05 (parcial): CAD C2 0-100 cm (MapBiomas Solo Col. 4 + PTF Huf dos Reis 2024)
x CAD ANA/UFPR (2021), média por polígono do mapa da ANA, Paraná.

Saída: data/processed/p05_cad_ana_pr.csv
"""
from pathlib import Path

import ee
import pandas as pd

from bhc_solo import cad_gee

ee.Initialize(project="mapbiomas-brazil")
RAIZ = Path(__file__).resolve().parents[1]

pr = (ee.FeatureCollection("WM/geoLab/geoBoundaries/600/ADM1")
      .filter(ee.Filter.eq("shapeName", "Parana")).geometry())
ana = (ee.FeatureCollection("projects/fcoliveira/assets/AWC_br")
       .filterBounds(pr).filter(ee.Filter.notNull(["AWC"])))
ana = ana.map(lambda f: f.set("area_km2", f.geometry().area(100).divide(1e6)))

img = ee.Image.cat([cad_gee.cad_0_100(33), cad_gee.cad_0_100(10)])
red = ee.Reducer.mean().combine(ee.Reducer.count(), "", True)
# PTF linear em areia/argila: média da textura ~ média da CAD, então 90 m não distorce.
tab = img.reduceRegions(ana, red, scale=90, tileScale=8)

colunas = ["AWC", "ordem", "subordem", "textura", "area_km2",
           "cad_0_100_cc33_mean", "cad_0_100_cc10_mean", "cad_0_100_cc33_count"]
linhas = tab.select(colunas, retainGeometry=False).getInfo()["features"]
df = pd.DataFrame([f["properties"] for f in linhas])
df["cad_ana_mm_m"] = df["AWC"] * 1000
saida = RAIZ / "data" / "processed" / "p05_cad_ana_pr.csv"
df.to_csv(saida, index=False)
print(f"{len(df)} polígonos -> {saida}")
