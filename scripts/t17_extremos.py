"""T17 (1): extremos de DEF e EXC por pixel, 1961-2025, por cenário de CAD.

Por pixel de 0,01° e ano civil completo:
- DEF anual (mm) = soma de ETo − ETR (ETo bilinear do BR-DWGD, como no T7);
- EXCmax (mm) = maior EXC mensal do ano.
Níveis de retorno de 10 e 50 anos pela GEV ajustada por L-momentos (bhc_solo.extremos), com
mistura de zeros para a DEF; p95 empírico de 1961-2025; ano do máximo.

Uso: UF=PR python t17_extremos.py [cenário ...]   (padrão C1 C2 C3; aceita C2@ottoni etc.)
Saída: data/processed/extremos_<uf>_<cenário>.nc (séries anuais em int16 × 0,1 mm e mapas)
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr

from bhc_solo import dados, extremos
from bhc_solo.grade import Bilinear

UF = os.environ.get("UF", "PR").lower()
CENARIOS = tuple(sys.argv[1:]) or ("C1", "C2", "C3")
PERIODOS = (10, 50)
LINHAS = 100
RAIZ = Path(__file__).resolve().parents[1]
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:5.0f} s] {msg}", flush=True)


clima = xr.open_dataset(dados.caminho(f"clima_{UF}_mensal_brdwgd.nc"))
cad = xr.open_dataset(dados.caminho(f"cad_{UF}_1km.nc"))
tempo = clima.tempo.values
mes0 = int(clima.tempo.dt.month[0])
pula = (13 - mes0) % 12
anos = np.arange(int(clima.tempo.dt.year[pula]), int(clima.tempo.dt.year[pula]) + (len(tempo) - pula) // 12)

okc = np.isfinite(clima.P.isel(tempo=0).values)
jj, ii = np.nonzero(np.isfinite(cad.C2.values))
interp = Bilinear(clima.lat.values, clima.lon.values, okc, cad.lat.values[jj], cad.lon.values[ii])
jj, ii, interp = jj[interp.ok], ii[interp.ok], interp.subconjunto(interp.ok)
N, forma = jj.size, cad.C2.shape
faixas = []
for r0 in range(0, forma[0], LINHAS):
    p0, p1 = np.searchsorted(jj, r0), np.searchsorted(jj, r0 + LINHAS)
    if p1 > p0:
        faixas.append((r0, min(r0 + LINHAS, forma[0]), p0, p1))
log(f"{UF.upper()}: {N} pixels, anos {anos[0]}-{anos[-1]}")


def grade(v, dtype="float32", fill=np.nan):
    g = np.full(v.shape[:-1] + forma, fill, dtype)
    g[..., jj, ii] = v
    return g


for c in CENARIOS:
    nome = c.replace("@", "_")
    b = xr.open_dataset(dados.caminho(f"bhc_{UF}_{nome}.nc"))
    ser = {"DEF": np.full((len(anos), N), np.nan, "float32"), "EXCmax": np.full((len(anos), N), np.nan, "float32")}
    for r0, r1, p0, p1 in faixas:
        sl = slice(p0, p1)
        lj, li = jj[sl] - r0, ii[sl]

        def ler(v):
            return b[v].isel(lat=slice(r0, r1)).values[:, lj, li].astype("float32")

        d = interp(clima.ETo.values, sl) - ler("ETR")
        ser["DEF"][:, sl] = extremos.series_anuais(d, mes0, "soma")
        del d
        ser["EXCmax"][:, sl] = extremos.series_anuais(ler("EXC"), mes0, "max")
    log(f"{c}: séries anuais prontas")

    ds = xr.Dataset(coords={"ano": anos, "lat": cad.lat, "lon": cad.lon},
                    attrs={"uf": UF.upper(), "cenario": c, "periodo": f"{anos[0]}-{anos[-1]}",
                           "metodo": "GEV por L-momentos (Hosking), mistura de zeros; bhc_solo.extremos",
                           "DEF": "soma anual de ETo − ETR (mm)", "EXCmax": "maior EXC mensal do ano (mm)"})
    enc = {}
    for v, s in ser.items():
        q = np.where(np.isfinite(s), np.round(np.clip(s, 0, None) * 10), -32768).astype("int16")
        ds[f"{v}_ano"] = (("ano", "lat", "lon"), grade(q, "int16", -32768))
        ds[f"{v}_ano"].attrs["scale_factor"] = 0.1
        enc[f"{v}_ano"] = {"zlib": True, "complevel": 4, "_FillValue": -32768, "chunksizes": (len(anos), 100, 100)}
        niv, p0, (xi, alfa, k) = extremos.nivel_retorno(s, PERIODOS)
        for T, n in zip(PERIODOS, niv):
            ds[f"{v}_ret{T}"] = (("lat", "lon"), grade(n.astype("float32")))
        ds[f"{v}_media"] = (("lat", "lon"), grade(np.nanmean(s, 0).astype("float32")))
        ds[f"{v}_p95"] = (("lat", "lon"), grade(np.nanpercentile(s, 95, axis=0).astype("float32")))
        ds[f"{v}_gev_k"] = (("lat", "lon"), grade(k.astype("float32")))
        ds[f"{v}_ano_max"] = (("lat", "lon"), grade(anos[np.nanargmax(np.where(np.isfinite(s), s, -np.inf), 0)]
                                                    .astype("float32")))
        if v == "DEF":
            ds["DEF_p0"] = (("lat", "lon"), grade(p0.astype("float32")))
    for v in ds.data_vars:
        enc.setdefault(v, {"zlib": True, "complevel": 4})
    arq = RAIZ / "data" / "processed" / f"extremos_{UF}_{nome}.nc"
    ds.to_netcdf(arq, encoding=enc)
    msg = " | ".join(f"{v} média {float(ds[f'{v}_media'].mean()):.0f}, ret10 {float(ds[f'{v}_ret10'].mean()):.0f}, "
                     f"ret50 {float(ds[f'{v}_ret50'].mean()):.0f}" for v in ser)
    log(f"{arq.name} ({arq.stat().st_size / 1e6:.0f} MB): {msg}")
    del ser, ds
