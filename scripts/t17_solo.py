"""T17 (3): quanto dos extremos de DEF e EXC vem do solo, isolando o clima.

Dentro de cada célula de 0,1° do BR-DWGD o clima quase não varia (só o gradiente da interpolação
bilinear), mas a CAD varia de pixel para pixel. Para cada variável de extremos_<uf>_<cenário>.nc:
- anomalia dentro da célula: a = x − média de x na célula de 0,1°;
- desvio-padrão dentro da célula em C1 (CAD constante: só clima) e em C2/C3 (clima + solo);
- regressão de a(x) sobre a(CAD) (inclinação em mm por mm de CAD e R²);
- médias de x por quintil da CAD do cenário, na UF.

Uso: UF=PR python t17_solo.py
Saída: data/processed/t17_solo_<uf>.csv e t17_solo_quintis_<uf>.csv
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from bhc_solo import dados

UF = os.environ.get("UF", "PR").lower()
VARS = ("DEF_media", "DEF_ret10", "DEF_ret50", "EXCmax_media", "EXCmax_ret10", "EXCmax_ret50")
P = Path(__file__).resolve().parents[1] / "data" / "processed"

cad = xr.open_dataset(dados.caminho(f"cad_{UF}_1km.nc"))
lat2, lon2 = np.meshgrid(cad.lat.values, cad.lon.values, indexing="ij")
celula = (np.floor(lat2 * 10).astype(int) * 10000 + np.floor(lon2 * 10).astype(int)).ravel()


def anomalia(x):
    s = pd.Series(x.ravel())
    return (s - s.groupby(celula).transform("mean")).values


linhas, quintis = [], []
for c in ("C1", "C2", "C3"):
    ex = xr.open_dataset(P / f"extremos_{UF}_{c}.nc")
    capac = cad[c].values.ravel()
    ok0 = np.isfinite(capac)
    a_cad = anomalia(np.where(ok0, capac, np.nan))
    q = pd.qcut(pd.Series(capac[ok0]), 5, labels=False, duplicates="drop") if c != "C1" else None
    for v in VARS:
        x = ex[v].values.ravel()
        ok = ok0 & np.isfinite(x)
        a = anomalia(np.where(ok, x, np.nan))
        m = ok & np.isfinite(a) & np.isfinite(a_cad)
        lin = {"uf": UF.upper(), "cenario": c, "variavel": v, "media": np.nanmean(x[ok]),
               "dp_dentro_celula": np.sqrt(np.nanmean(a[m] ** 2)), "dp_entre_pixels": np.nanstd(x[ok])}
        if c != "C1" and np.nanstd(a_cad[m]) > 0:
            inc, _ = np.polyfit(a_cad[m], a[m], 1)
            r = np.corrcoef(a_cad[m], a[m])[0, 1]
            lin |= {"inclinacao_mm_por_mm_cad": inc, "r2_dentro_celula": r ** 2}
            for k, g in pd.Series(x[ok0]).groupby(q.values):
                quintis.append({"uf": UF.upper(), "cenario": c, "variavel": v, "quintil_cad": int(k) + 1,
                                "cad_media": float(np.nanmean(capac[ok0][q.values == k])), "x_media": float(g.mean())})
        linhas.append(lin)

df = pd.DataFrame(linhas).round(3)
df.to_csv(P / f"t17_solo_{UF}.csv", index=False)
pd.DataFrame(quintis).round(2).to_csv(P / f"t17_solo_quintis_{UF}.csv", index=False)
print(df.to_string(index=False))
