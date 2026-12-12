"""T2b + T2c: CAD mensal (C2) com calendário de soja → milho 2ª safra / pousio e sem pixels irrigados.

Por célula de 0,01°: CAD(mês) = [A + K_s2(z_s2(mês)) + K_s1(z_s1(mês))] / valido, com A a C2 dos
pixels que não são soja e K_g(z) a CAD integrada até z nos pixels de soja do grupo g (com/sem
2ª safra), tudo médio de 30 m (cad_gee.cad_c2_componentes). Calendário em
data/calendario_zraiz_<uf>.csv (cai no do PR se a UF não tiver); cobertura, 2ª safra e irrigação de
ANO (Col. 11). UF pelo ambiente (io_gee.UFS), padrão PR.

Saída: data/processed/cad_<uf>_1km_calendario.nc (C2cal com 12 meses, frações e componentes)
"""
import os
import sys
import time
from pathlib import Path

import ee
import numpy as np
import pandas as pd
import xarray as xr

from bhc_solo import cad_gee, io_gee

ANO = int(sys.argv[1]) if len(sys.argv) > 1 else 2025
PASSO = 0.01
UF = os.environ.get("UF", "PR").upper()
X0, Y0, X1, Y1 = io_gee.UFS[UF][1]
RAIZ = Path(__file__).resolve().parents[1]
t0 = time.time()
log = lambda m: print(f"[{time.time() - t0:5.0f} s] {m}", flush=True)

io_gee.inicializar()
pr = io_gee.limite(io_gee.UFS[UF][0])
comp = cad_gee.cad_c2_componentes(ANO)
proj30 = cad_gee._fracao("sand", "000_010").projection()
dentro = ee.Image(1).rename("dentro").toFloat()
img = (ee.Image.cat([comp, dentro]).clip(pr).unmask(0).setDefaultProjection(proj30)
       .reduceResolution(ee.Reducer.mean(), maxPixels=4096))
bandas = comp.bandNames().getInfo() + ["dentro"]
g = io_gee.amostrar_grade(img, bandas, X0, Y0, X1, Y1, PASSO, bloco=20, log=log)

ARQ_CAL = RAIZ / "data" / f"calendario_zraiz_{UF.lower()}.csv"
if not ARQ_CAL.exists():
    ARQ_CAL = RAIZ / "data" / "calendario_zraiz_pr.csv"
cal = pd.read_csv(ARQ_CAL)
prof = np.array(cad_gee.PROFUNDIDADES_CALENDARIO)
ok = (g["dentro"] > 0) & (g["valido"] > 0)
den = np.where(ok, g["valido"], np.nan)


def K(grupo, z_m):
    d = int(prof[np.argmin(np.abs(prof - min(z_m * 100, 100)))])
    return g[f"K_{grupo}_{d}"]


c2cal = np.stack([(g["A"] + K("s2", r.soja_milho2) + K("s1", r.soja_pousio)) / den for r in cal.itertuples()])
c2fixo = (g["A"] + g["K_s2_95"] + g["K_s1_95"]) / den  # soja com z típico o ano todo (= C2 sem irrigados)
lat = Y0 - PASSO * (np.arange(c2fixo.shape[0]) + 0.5)
lon = X0 + PASSO * (np.arange(c2fixo.shape[1]) + 0.5)
ds = xr.Dataset(
    {"C2cal": (("mes", "lat", "lon"), c2cal.astype("float32")),
     "C2fixo": (("lat", "lon"), c2fixo.astype("float32")),
     "tem_soja_milho2": (("lat", "lon"), np.where(ok, g["K_s2_100"] > 0, np.nan).astype("float32")),  # célula com algum pixel
     "frac_valida": (("lat", "lon"), np.where(g["dentro"] > 0, g["valido"], np.nan).astype("float32")),
     "frac_irrigada": (("lat", "lon"), np.where(g["dentro"] > 0, g["irrigado"], np.nan).astype("float32"))}
    | {b: (("lat", "lon"), np.where(ok, g[b], np.nan).astype("float32")) for b in bandas if b.startswith(("A", "K_"))},
    coords={"mes": np.arange(1, 13), "lat": lat, "lon": lon},
    attrs={"descricao": "CAD C2 mensal com calendário de soja (T2b), sem irrigados (T2c)", "ano": ANO,
           "calendario": f"data/{ARQ_CAL.name}", "uf": UF, "segunda_safra": "Col. 11 second_crop == 41"})
arq = RAIZ / "data" / "processed" / f"cad_{UF.lower()}_1km_calendario.nc"
ds.to_netcdf(arq, encoding={v: {"zlib": True, "complevel": 4} for v in ds.data_vars})
log(f"{arq.name} salvo")
m = ds.C2cal.mean(("lat", "lon")).values
print(f"C2cal média {UF} por mês:", " ".join(f"{i + 1}:{v:.0f}" for i, v in enumerate(m)))
print("C2fixo média", float(ds.C2fixo.mean()), "| irrigada (fração média)", float(ds.frac_irrigada.mean()))
