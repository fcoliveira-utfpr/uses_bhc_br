"""T6: BHC sequencial (Thornthwaite & Mather) no Paraná, cenários C1, C2 e C3, 1961-01 a 2025-12.

Clima: BR-DWGD 0,1° (data/raw/clima_pr_mensal_brdwgd.nc), levado à grade de 0,01°
da CAD pelo vizinho mais próximo (sem interpolar P). CAD: data/processed/cad_pr_1km.nc.
Motor: agrometeorologiapy.sequential_water_balance_grid (conferido contra o oráculo).

Uso: python t6_bhc_pr.py [C1 C2 C3 ...]; "C2@zrmin" usa cad_pr_1km_zrmin.nc e grava
bhc_pr_C2_zrmin.nc (sensibilidade P-08).

Guarda ARM, ETR e EXC (DEF = ETo − ETR) em décimos de mm (uint16, até 6553,4 mm; zlib), um
arquivo por cenário: data/processed/bhc_pr_<C>.nc. Confere o fechamento de massa
(A-01): ΣP = ΣETR + ΣEXC + ΔARM em cada pixel.
"""
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr
from agrometeorologiapy.en.water_balance import sequential_water_balance_grid

from bhc_solo import dados

RAIZ = Path(__file__).resolve().parents[1]
CENARIOS = sys.argv[1:] or ["C1", "C2", "C3"]
NODATA = 65535
BLOCO = 20000  # pixels por chamada (memória: ~6 × 8 B × 780 meses por pixel)

cad = xr.open_dataset(dados.caminho("cad_pr_1km.nc"))
clima = xr.open_dataset(dados.caminho("clima_pr_mensal_brdwgd.nc"))
clima = clima.reindex(lat=cad.lat, lon=cad.lon, method="nearest", tolerance=0.06)

validos = np.isfinite(cad["C2"].values) & np.isfinite(clima["P"].isel(tempo=0).values)
jj, ii = np.nonzero(validos)
print(f"{jj.size} pixels válidos; {clima.sizes['tempo']} meses", flush=True)
P = clima["P"].values[:, jj, ii].astype("float64")
ETo = clima["ETo"].values[:, jj, ii].astype("float64")
T = P.shape[0]

for pedido in CENARIOS:
    t = time.time()
    c, _, var = pedido.partition("@")
    fonte_cad = cad if not var else xr.open_dataset(RAIZ / "data" / "processed" / f"cad_pr_1km_{var}.nc")
    awc = fonte_cad[c].values[jj, ii].astype("float64")
    saida = {v: np.full((T, jj.size), NODATA, "uint16") for v in ("ARM", "ETR", "EXC")}
    pior = 0.0
    for k in range(0, jj.size, BLOCO):
        s = slice(k, k + BLOCO)
        r = sequential_water_balance_grid(P[:, s], ETo[:, s], AWC=awc[s])
        arm0 = r["STO"][0] - r["dSTO"][0]
        res = (np.nansum(P[:, s], 0) - np.nansum(r["ETa"], 0) - np.nansum(r["SUR"], 0)
               - (r["STO"][-1] - arm0))
        pior = max(pior, float(np.nanmax(np.abs(res))))
        for v, chave in (("ARM", "STO"), ("ETR", "ETa"), ("EXC", "SUR")):
            x = np.round(r[chave] * 10.0)
            if np.nanmax(x) >= NODATA or np.nanmin(x) < 0:
                raise OverflowError(f"{c} {v}: fora de 0-6553,4 mm")
            saida[v][:, s] = np.where(np.isfinite(x), x, NODATA).astype("uint16")
    ds = xr.Dataset(coords={"tempo": clima.tempo, "lat": cad.lat, "lon": cad.lon},
                    attrs={"cenario": c, "metodo": "Thornthwaite & Mather (1955) sequencial mensal",
                           "motor": "agrometeorologiapy.sequential_water_balance_grid (spin-up 3 anos)",
                           "clima": "BR-DWGD (fonte do autor), vizinho mais próximo de 0,1° para 0,01°",
                           "cad": f"data/processed/cad_pr_1km{'_' + var if var else ''}.nc:{c}",
                           "massa_max_residuo_mm": pior})
    for v, arr in saida.items():
        grade = np.full((T,) + validos.shape, NODATA, "uint16")
        grade[:, jj, ii] = arr
        ds[v] = (("tempo", "lat", "lon"), grade)
        ds[v].attrs.update(unidade="mm", scale_factor=0.1)
    arq = RAIZ / "data" / "processed" / f"bhc_pr_{c}{'_' + var if var else ''}.nc"
    ds.to_netcdf(arq, encoding={v: {"zlib": True, "complevel": 4, "chunksizes": (60, 100, 100), "_FillValue": NODATA}
                                for v in ("ARM", "ETR", "EXC")})
    print(f"{pedido}: {arq.name} {arq.stat().st_size / 1e6:.0f} MB, {time.time() - t:.0f} s, "
          f"resíduo de massa máx {pior:.2e} mm", flush=True)
