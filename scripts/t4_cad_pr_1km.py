"""T4: CAD C1, C2 e C3 do Paraná na grade 0,01° (~1 km).

C2 é calculada a 30 m no GEE (cad_gee.cad_c2, cobertura de ANO) e agregada pela
média (plan.md §1: agregar a CAD, nunca a textura). C3 = CAD 0-100 cm + camada
90-100 cm estendida até a rocha (SoilGrids 2017 BDTICM, média na célula); é
cenário de controle. C1 = 100 mm onde C2 existe.

Uso: python t4_cad_pr_1km.py [ano] [min|tipico|max]  (z_raiz; P-08)
Saída: data/processed/cad_pr_1km.nc (tipico) ou cad_pr_1km_zr<cenario>.nc
"""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import ee
import numpy as np
import rasterio
import xarray as xr
from rasterio.warp import Resampling, reproject

from bhc_solo import cad_gee, io_gee

UF = os.environ.get("UF", "PR").lower()  # sigla da UF (io_gee.UFS)

ANO = int(sys.argv[1]) if len(sys.argv) > 1 else 2025
ZR = sys.argv[2] if len(sys.argv) > 2 else "tipico"
PASSO = 0.01
X0, Y0, X1, Y1 = io_gee.UFS[UF.upper()][1]
TILE = 30  # células por lado em cada pedido (100 estoura a memória do GEE)
RAIZ = Path(__file__).resolve().parents[1]

io_gee.inicializar()
pr = io_gee.limite(io_gee.UFS[UF.upper()][0])
base = cad_gee.cad_c2(ANO, cenario=ZR)
valido = base.select("C2").mask().gt(0).unmask(0).rename("frac")
proj30 = cad_gee._fracao("sand", "000_010").projection()  # 30 m nativo; unmask() perde a projeção
img = (ee.Image.cat([base.unmask(0).toFloat(), valido.toFloat()]).clip(pr)
       .setDefaultProjection(proj30)
       .reduceResolution(ee.Reducer.mean(), maxPixels=4096))
dentro = ee.Image(1).clip(pr).unmask(0).rename("dentro").toFloat()

nx, ny = round((X1 - X0) / PASSO), round((Y0 - Y1) / PASSO)
bandas = ["C2", "z_ef", "cad_0_100", "cad_090_100", "frac"]
saida = {b: np.full((ny, nx), np.nan, "float32") for b in bandas + ["dentro"]}
t = time.time()


def bloco(j0, i0):
    w, h = min(TILE, nx - i0), min(TILE, ny - j0)
    tr = [PASSO, 0, X0 + i0 * PASSO, 0, -PASSO, Y0 - j0 * PASSO]
    grade = {"dimensions": {"width": w, "height": h},
             "affineTransform": dict(zip(["scaleX", "shearX", "translateX", "shearY", "scaleY", "translateY"], tr)),
             "crsCode": "EPSG:4326"}
    expr = ee.Image.cat([img.reproject("EPSG:4326", tr), dentro])
    for tentativa in range(4):
        try:
            return j0, i0, h, w, ee.data.computePixels({"expression": expr, "fileFormat": "NUMPY_NDARRAY", "grid": grade})
        except ee.EEException as e:
            if tentativa == 3:
                raise
            print(f"bloco {j0},{i0}: {e}; nova tentativa", flush=True)
            time.sleep(5 * (tentativa + 1))


blocos = [(j0, i0) for j0 in range(0, ny, TILE) for i0 in range(0, nx, TILE)]
with ThreadPoolExecutor(max_workers=8) as ex:
    for n, fut in enumerate(as_completed([ex.submit(bloco, *b) for b in blocos]), 1):
        j0, i0, h, w, arr = fut.result()
        for b in bandas + ["dentro"]:
            saida[b][j0:j0 + h, i0:i0 + w] = arr[b]
        if n % 25 == 0 or n == len(blocos):
            print(f"{n}/{len(blocos)} blocos ({time.time() - t:.0f} s)", flush=True)

# Médias de C2 etc. incluíram zeros dos pixels mascarados: corrige pela fração válida.
frac = saida["frac"]
ok = (saida["dentro"] > 0) & (frac > 0)
for b in ["C2", "z_ef", "cad_0_100", "cad_090_100"]:
    saida[b] = np.where(ok, saida[b] / np.where(frac > 0, frac, 1), np.nan).astype("float32")
saida["frac"] = np.where(saida["dentro"] > 0, frac, np.nan).astype("float32")

# Profundidade até a rocha: média dos pixels de 250 m na célula de 0,01°.
dtb = np.full((ny, nx), np.nan, "float32")
with rasterio.open(RAIZ / "data" / "raw" / f"soilgrids2017_BDTICM_{UF}.tif") as f:
    reproject(rasterio.band(f, 1), dtb, src_nodata=f.nodata, dst_nodata=np.nan,
              dst_transform=rasterio.transform.from_origin(X0, Y0, PASSO, PASSO), dst_crs="EPSG:4326",
              resampling=Resampling.average)
dtb = np.where(ok, dtb, np.nan)
# Afloramento (C2 = 0 por z_ef = 0) segue com CAD 0 em C3.
c3 = saida["cad_0_100"] + saida["cad_090_100"] / 10.0 * np.maximum(dtb - 100.0, 0.0)
c3 = np.where(saida["z_ef"] == 0, 0.0, c3)
c1 = np.where(np.isfinite(saida["C2"]), 100.0, np.nan)

lon = X0 + PASSO * (np.arange(nx) + 0.5)
lat = Y0 - PASSO * (np.arange(ny) + 0.5)
ds = xr.Dataset(
    {"C1": (("lat", "lon"), c1.astype("float32")),
     "C2": (("lat", "lon"), saida["C2"]),
     "C3": (("lat", "lon"), c3.astype("float32")),
     "z_ef": (("lat", "lon"), saida["z_ef"]),
     "cad_0_100": (("lat", "lon"), saida["cad_0_100"]),
     "prof_rocha": (("lat", "lon"), dtb.astype("float32")),
     "frac_valida": (("lat", "lon"), saida["frac"])},
    coords={"lat": lat, "lon": lon},
    attrs={"descricao": "CAD (mm) C1/C2/C3, Paraná, grade 0,01°", "ano_cobertura": ANO, "z_raiz": ZR,
           "ptf": "Huf dos Reis et al. (2024), CC -10 kPa", "solo": "MapBiomas Solo Col. 4",
           "cobertura": "MapBiomas Col. 11", "rocha": "SoilGrids 2017 BDTICM", "crs": "EPSG:4326"})
for v in ("z_ef", "cad_0_100", "prof_rocha"):
    ds[v].attrs["unidade"] = "cm" if v != "cad_0_100" else "mm/m"
arq = RAIZ / "data" / "processed" / (f"cad_{UF}_1km.nc" if ZR == "tipico" else f"cad_{UF}_1km_zr{ZR}.nc")
ds.to_netcdf(arq, encoding={v: {"zlib": True, "complevel": 4} for v in ds.data_vars})
print(arq, f"{time.time() - t:.0f} s")
for v in ("C1", "C2", "C3", "z_ef"):
    a = ds[v].values
    a = a[np.isfinite(a)]
    print(v, a.size, np.percentile(a, [5, 25, 50, 75, 95]).round(0))
