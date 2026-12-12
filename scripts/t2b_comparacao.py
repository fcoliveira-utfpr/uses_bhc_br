"""T2b/A-05: BHC com CAD mensal do calendário de soja (C2cal) × CAD fixa com a mesma máscara (C2fixo), por UF (ambiente UF, padrão PR).

Médias 1991-2020 de DEF, EXC e ETR (anuais e por mês), e diferença nos pixels com soja.
Saída: data/processed/t2b_comparacao_<uf>.csv
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from bhc_solo import dados
from bhc_solo.grade import para_grade_fina

RAIZ = Path(__file__).resolve().parents[1]
P = RAIZ / "data" / "processed"
UF = os.environ.get("UF", "PR").lower()
eto = xr.open_dataset(dados.caminho(f"clima_{UF}_mensal_brdwgd.nc")).ETo.sel(tempo=slice("1991", "2020"))
cal = xr.open_dataset(P / f"cad_{UF}_1km_calendario.nc")
soja = (cal.get("tem_soja_milho2", cal.get("frac_soja_milho2")) > 0) | (cal["K_s1_95"] > 0)

linhas, mensal = [], {}
for c in ("C2fixo", "C2cal"):
    b = xr.open_dataset(P / f"bhc_{UF}_{c}.nc").sel(tempo=slice("1991", "2020"))
    e = para_grade_fina(eto, b.lat, b.lon).where(b.ETR.notnull())
    d = e - b.ETR
    for nome, m in ((UF.upper(), xr.ones_like(soja, dtype=bool)), ("celulas_com_soja", soja)):
        linhas.append({"cenario": c, "recorte": nome,
                       "DEF": float((d.sum("tempo", min_count=1) / 30).where(m).mean()),
                       "EXC": float((b.EXC.sum("tempo", min_count=1) / 30).where(m).mean()),
                       "ETR": float((b.ETR.sum("tempo", min_count=1) / 30).where(m).mean())})
    mensal[c] = d.where(soja).groupby("tempo.month").mean().mean(("lat", "lon")).values
df = pd.DataFrame(linhas).round(1)
df.to_csv(P / f"t2b_comparacao_{UF}.csv", index=False)
print(df.to_string(index=False))
print("ΔDEF mensal (C2cal − C2fixo, células com soja, mm):",
      " ".join(f"{m}:{v:+.1f}" for m, v in zip(range(1, 13), mensal["C2cal"] - mensal["C2fixo"])))
