"""T6: BHC sequencial (Thornthwaite & Mather) no Paraná, cenários C1, C2 e C3, 1961-01 a 2025-12.

Clima: BR-DWGD 0,1° (data/raw/clima_pr_mensal_brdwgd.nc), levado à grade de 0,01°
da CAD por interpolação bilinear de P e ETo (bhc_solo.grade; até 2026-12-11, vizinho mais próximo). CAD: data/processed/cad_pr_1km.nc.
Motor: agrometeorologiapy.sequential_water_balance_grid (conferido contra o oráculo).

Uso: python t6_bhc_pr.py [C1 C2 C3 ...]; "C2@zrmin" usa cad_pr_1km_zrmin.nc e grava
bhc_pr_C2_zrmin.nc (sensibilidade P-08). "C2cal" usa a CAD mensal do calendário de soja
(cad_pr_1km_calendario.nc, T2b/T2c) e "C2fixo" a mesma máscara com CAD fixa (referência).

Guarda ARM, ETR e EXC (DEF = ETo − ETR) em décimos de mm (uint16, até 6553,4 mm; zlib), um
arquivo por cenário: data/processed/bhc_pr_<C>.nc. Confere o fechamento de massa
(A-01): ΣP = ΣETR + ΣEXC + ΔARM em cada pixel.
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr
from agrometeorologiapy.en.water_balance import sequential_water_balance_grid

from bhc_solo import dados
from bhc_solo.grade import Bilinear

UF = os.environ.get("UF", "PR").lower()  # sigla da UF (io_gee.UFS)

RAIZ = Path(__file__).resolve().parents[1]
CENARIOS = sys.argv[1:] or ["C1", "C2", "C3"]
NODATA = 65535
BLOCO = 20000  # pixels por chamada (memória: ~6 × 8 B × 780 meses por pixel)

cad = xr.open_dataset(dados.caminho(f"cad_{UF}_1km.nc"))
clima = xr.open_dataset(dados.caminho(f"clima_{UF}_mensal_brdwgd.nc"))
jj, ii = np.nonzero(np.isfinite(cad["C2"].values))
interp = Bilinear(clima.lat.values, clima.lon.values, np.isfinite(clima["P"].isel(tempo=0).values),
                  cad.lat.values[jj], cad.lon.values[ii])
jj, ii, interp = jj[interp.ok], ii[interp.ok], interp.subconjunto(interp.ok)
validos = np.zeros(cad["C2"].shape, bool)
validos[jj, ii] = True
print(f"{jj.size} pixels válidos; {clima.sizes['tempo']} meses", flush=True)
P = interp(clima["P"].values)  # (T, N) float32: ~0,8 GB no RS
ETo = interp(clima["ETo"].values)
T = P.shape[0]

for pedido in CENARIOS:
    t = time.time()
    c, _, var = pedido.partition("@")
    if c in ("C2cal", "C2fixo"):
        fonte_cad = xr.open_dataset(RAIZ / "data" / "processed" / f"cad_{UF}_1km_calendario.nc")
        var = "calendario"
    else:
        fonte_cad = cad if not var else xr.open_dataset(RAIZ / "data" / "processed" / f"cad_{UF}_1km_{var}.nc")
    if c == "C2cal":  # CAD (T, N): mês do calendário de cada passo
        meses = clima.tempo.dt.month.values - 1
        awc = fonte_cad[c].values[:, jj, ii].astype("float64")[meses]
    else:
        awc = fonte_cad[c].values[jj, ii].astype("float64")
    saida = {v: np.full((T, jj.size), NODATA, "uint16") for v in ("ARM", "ETR", "EXC")}
    # Escala do uint16: 0,1 mm (máx 6553,4). ARM pode passar disso no C3 (rocha a > 60 m no RS): 0,2 mm.
    escala = {"ARM": 0.1 if np.nanmax(awc) * 10.0 < NODATA else 0.2, "ETR": 0.1, "EXC": 0.1}
    pior = 0.0
    for k in range(0, jj.size, BLOCO):
        s = slice(k, k + BLOCO)
        r = sequential_water_balance_grid(P[:, s], ETo[:, s], AWC=awc[..., s])
        arm0 = r["STO"][0] - r["dSTO"][0]
        res = (np.nansum(P[:, s], 0, dtype=float) - np.nansum(r["ETa"], 0) - np.nansum(r["SUR"], 0)
               - (r["STO"][-1] - arm0))
        pior = max(pior, float(np.nanmax(np.abs(res))))
        for v, chave in (("ARM", "STO"), ("ETR", "ETa"), ("EXC", "SUR")):
            x = np.round(r[chave] / escala[v])
            if np.nanmax(x) >= NODATA or np.nanmin(x) < 0:
                raise OverflowError(f"{c} {v}: fora de 0-{(NODATA - 1) * escala[v]:.1f} mm")
            saida[v][:, s] = np.where(np.isfinite(x), x, NODATA).astype("uint16")
    ds = xr.Dataset(coords={"tempo": clima.tempo, "lat": cad.lat, "lon": cad.lon},
                    attrs={"cenario": c, "metodo": "Thornthwaite & Mather (1955) sequencial mensal",
                           "motor": "agrometeorologiapy.sequential_water_balance_grid (spin-up 3 anos)",
                           "clima": "BR-DWGD (fonte do autor), interpolação bilinear de 0,1° para 0,01°",
                           "cad": f"data/processed/cad_{UF}_1km{'_' + var if var else ''}.nc:{c}",
                           "massa_max_residuo_mm": pior})
    for v in list(saida):
        grade = np.full((T,) + validos.shape, NODATA, "uint16")
        grade[:, jj, ii] = saida.pop(v)
        ds[v] = (("tempo", "lat", "lon"), grade)
        ds[v].attrs.update(unidade="mm", scale_factor=escala[v])
    arq = RAIZ / "data" / "processed" / (f"bhc_{UF}_{c}.nc" if c in ("C2cal", "C2fixo") else f"bhc_{UF}_{c}{'_' + var if var else ''}.nc")
    ds.to_netcdf(arq, encoding={v: {"zlib": True, "complevel": 4, "chunksizes": (60, 100, 100), "_FillValue": NODATA}
                                for v in ("ARM", "ETR", "EXC")})
    print(f"{pedido}: {arq.name} {arq.stat().st_size / 1e6:.0f} MB, {time.time() - t:.0f} s, "
          f"resíduo de massa máx {pior:.2e} mm", flush=True)
