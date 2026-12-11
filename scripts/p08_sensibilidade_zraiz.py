"""P-08: sensibilidade de C2 a z_raiz (mín, típico, máx): CAD, DEF e EXC médios 1991-2020.

Entrada: cad_pr_1km[_zrmin|_zrmax].nc, bhc_pr_C2[_zrmin|_zrmax].nc. Saída: data/processed/p08_resumo.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from bhc_solo.grade import para_grade_fina

RAIZ = Path(__file__).resolve().parents[1]
P = RAIZ / "data" / "processed"
eto = xr.open_dataset(RAIZ / "data" / "raw" / "clima_pr_mensal_brdwgd.nc").ETo.sel(tempo=slice("1991", "2020"))
linhas, deff = [], {}
for zr, suf in (("min", "_zrmin"), ("tipico", ""), ("max", "_zrmax")):
    cad = xr.open_dataset(P / f"cad_pr_1km{suf}.nc").C2
    b = xr.open_dataset(P / f"bhc_pr_C2{suf}.nc").sel(tempo=slice("1991", "2020"))
    e = para_grade_fina(eto, b.lat, b.lon)
    etr = b.ETR.sum("tempo", min_count=1) / 30
    deff[zr] = (e.sum("tempo") / 30 - etr).where(etr.notnull())
    exc = b.EXC.sum("tempo", min_count=1) / 30
    linhas.append({"z_raiz": zr, "CAD_C2_mediana": float(cad.median()), "CAD_C2_media": float(cad.mean()),
                   "DEF_media": float(deff[zr].mean()), "EXC_media": float(exc.mean()), "ETR_media": float(etr.mean())})
df = pd.DataFrame(linhas).round(1)
for zr in ("min", "max"):
    d = (deff[zr] - deff["tipico"]).values
    d = d[np.isfinite(d)]
    df.loc[df.z_raiz == zr, "dDEF_p5"] = np.percentile(d, 5).round(1)
    df.loc[df.z_raiz == zr, "dDEF_p95"] = np.percentile(d, 95).round(1)
    df.loc[df.z_raiz == zr, "frac_dDEF_maior_10mm"] = (np.abs(d) > 10).mean().round(3)
df.to_csv(P / "p08_resumo.csv", index=False)
print(df.to_string(index=False))
