"""A-02: BHC C1 (BR-DWGD, CAD 100 mm) × TerraClimate (Abatzoglou et al., 2018) em pontos do PR.

TerraClimate tem clima, ETo (Penman-Monteith) e CAD próprios (Wang-Erlandsson et al.,
2016) e um BH de Thornthwaite-Mather modificado; a comparação é de ordem de grandeza
e de fase, não de igualdade. Período 1991-2020, mensal.

Saída: data/processed/a02_terraclimate_pontos.csv e resumo no terminal.
"""
from pathlib import Path

import ee
import numpy as np
import pandas as pd
import xarray as xr

from bhc_solo import dados, io_gee

RAIZ = Path(__file__).resolve().parents[1]
PONTOS = {  # oeste, noroeste, norte, centro, campos gerais, sul, leste, litoral
    "Cascavel": (-53.6, -24.9), "Umuarama": (-53.3, -23.75), "Londrina": (-51.2, -23.3),
    "Guarapuava": (-51.5, -25.4), "Ponta Grossa": (-50.1, -25.1), "União da Vitória": (-51.1, -26.2),
    "Curitiba (RM)": (-49.4, -25.6), "Paranaguá (interior)": (-48.75, -25.55),
}
io_gee.inicializar()
tc = ee.ImageCollection("IDAHO_EPSCOR/TERRACLIMATE").filterDate("1991-01-01", "2021-01-01")
fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point(xy), {"nome": n}) for n, xy in PONTOS.items()])


def extrair(img):
    img = ee.Image(img)
    # pr em mm; pet, aet, def e soil em 0,1 mm
    esc = img.select("pr").addBands(img.select(["pet", "aet", "def", "soil"]).multiply(0.1))
    return esc.reduceRegions(fc, ee.Reducer.first(), 4638.3).map(
        lambda f: f.set("data", img.date().format("YYYY-MM")))


tab = tc.map(extrair).flatten().getInfo()["features"]
tcdf = pd.DataFrame([f["properties"] for f in tab])
tcdf["tempo"] = pd.to_datetime(tcdf["data"] + "-01")

clima = xr.open_dataset(dados.caminho("clima_pr_mensal_brdwgd.nc")).sel(tempo=slice("1991", "2020"))
b = xr.open_dataset(dados.caminho("bhc_pr_C1.nc")).sel(tempo=slice("1991", "2020"))
linhas = []
ok = b.ARM.isel(tempo=0).notnull()
lat2, lon2 = xr.broadcast(b.lat, b.lon)
for n, (x, y) in PONTOS.items():
    # pixel válido mais próximo (o ponto pode cair em área urbana ou água)
    d2 = ((lat2 - y) ** 2 + (lon2 - x) ** 2).where(ok)
    j, i = np.unravel_index(int(np.nanargmin(d2.values)), d2.shape)
    sel = dict(lon=float(b.lon[i]), lat=float(b.lat[j]), method="nearest")
    nosso = pd.DataFrame({"tempo": b.tempo.values,
                          "P": clima.P.sel(**sel).values, "ETo": clima.ETo.sel(**sel).values,
                          "ETR": b.ETR.sel(**sel).values, "ARM": b.ARM.sel(**sel).values})
    nosso["DEF"] = nosso["ETo"] - nosso["ETR"]
    t = tcdf[tcdf.nome == n].set_index("tempo").sort_index()
    m = nosso.set_index("tempo").join(t[["pr", "pet", "aet", "def", "soil"]])
    r = lambda a, c: float(np.corrcoef(m[a], m[c])[0, 1])
    linhas.append({
        "ponto": n, "P": m.P.sum() / 30, "P_tc": m.pr.sum() / 30,
        "ETo": m.ETo.sum() / 30, "PET_tc": m.pet.sum() / 30,
        "ETR": m.ETR.sum() / 30, "AET_tc": m.aet.sum() / 30,
        "DEF": m.DEF.sum() / 30, "DEF_tc": m["def"].sum() / 30,
        "r_P": r("P", "pr"), "r_ETR": r("ETR", "aet"), "r_DEF": r("DEF", "def"), "r_ARM_solo": r("ARM", "soil"),
    })
df = pd.DataFrame(linhas).round(2)
df.to_csv(RAIZ / "data" / "processed" / "a02_terraclimate_pontos.csv", index=False)
pd.set_option("display.width", 200)
print(df.round(1).to_string(index=False))
