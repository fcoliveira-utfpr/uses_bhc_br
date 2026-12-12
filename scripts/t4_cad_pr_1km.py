"""T4: CAD C1, C2 e C3 do Paraná na grade 0,01° (~1 km).

C2 é calculada a 30 m no GEE (cad_gee.cad_c2, cobertura de ANO) e agregada pela
média (plan.md §1: agregar a CAD, nunca a textura). C3 = CAD 0-100 cm + camada
90-100 cm estendida até a rocha (SoilGrids 2017 BDTICM, média na célula); é
cenário de controle. C1 = 100 mm onde C2 existe.

Uso: python t4_cad_pr_1km.py [ano] [min|tipico|max]  (z_raiz; P-08)
     VAR=ottoni (PTF de classe de Ottoni et al. 2018, CC −6 kPa) ou VAR=cc33 (Huf dos Reis, CC −33 kPa):
     incerteza da PTF e do potencial da CC (T12).
Saída: data/processed/cad_pr_1km.nc (tipico, 2025), cad_pr_1km_zr<cenario>.nc, cad_pr_1km_<VAR>.nc
       ou cad_pr_1km_ano<ANO>.nc (outro ano de cobertura, z_raiz típico)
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
VAR = os.environ.get("VAR", "")
PTF, CC = {"": ("huf", 10), "ottoni": ("ottoni", 6), "cc33": ("huf", 33)}[VAR]
DESCR_PTF = {"huf": "Huf dos Reis et al. (2024)", "ottoni": "Ottoni et al. (2018), classe textural"}[PTF]
PASSO = 0.01
X0, Y0, X1, Y1 = io_gee.UFS[UF.upper()][1]
TILE = 30  # células por lado em cada pedido (100 estoura a memória do GEE)
RAIZ = Path(__file__).resolve().parents[1]

io_gee.inicializar()
pr = io_gee.limite(io_gee.UFS[UF.upper()][0])
base = cad_gee.cad_c2(ANO, cc_kpa=CC, cenario=ZR, ptf=PTF)
if PTF == "ottoni":
    base = base.addBands(cad_gee.fracao_fallback_ottoni(CC).updateMask(base.select("C2").mask()))
valido = base.select("C2").mask().gt(0).unmask(0).rename("frac")
proj30 = cad_gee._fracao("sand", "000_010").projection()  # 30 m nativo; unmask() perde a projeção
img = (ee.Image.cat([base.unmask(0).toFloat(), valido.toFloat()]).clip(pr)
       .setDefaultProjection(proj30)
       .reduceResolution(ee.Reducer.mean(), maxPixels=4096))
dentro = ee.Image(1).clip(pr).unmask(0).rename("dentro").toFloat()

nx, ny = round((X1 - X0) / PASSO), round((Y0 - Y1) / PASSO)
bandas = ["C2", "z_ef", "cad_0_100", "cad_090_100"] + (["frac_fallback"] if PTF == "ottoni" else []) + ["frac"]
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
for b in [b for b in bandas if b != "frac"]:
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
           "ptf": f"{DESCR_PTF}, CC -{CC} kPa", "solo": "MapBiomas Solo Col. 4",
           "cobertura": "MapBiomas Col. 11", "rocha": "SoilGrids 2017 BDTICM", "crs": "EPSG:4326"})
for v in ("z_ef", "cad_0_100", "prof_rocha"):
    ds[v].attrs["unidade"] = "cm" if v != "cad_0_100" else "mm/m"
if PTF == "ottoni":
    ds["frac_fallback"] = (("lat", "lon"), saida["frac_fallback"])
    ds["frac_fallback"].attrs["descricao"] = "fração das camadas sem valor na tabela de Ottoni (usou Huf dos Reis)"
nome = f"cad_{UF}_1km.nc" if ZR == "tipico" else f"cad_{UF}_1km_zr{ZR}.nc"
if VAR:
    nome = f"cad_{UF}_1km_{VAR}.nc"
elif ANO != 2025 and ZR == "tipico":  # CAD de outro ano de cobertura (T15/P-07)
    nome = f"cad_{UF}_1km_ano{ANO}.nc"
arq = RAIZ / "data" / "processed" / nome
ds.to_netcdf(arq, encoding={v: {"zlib": True, "complevel": 4} for v in ds.data_vars})
print(arq, f"{time.time() - t:.0f} s")
for v in ("C1", "C2", "C3", "z_ef"):
    a = ds[v].values
    a = a[np.isfinite(a)]
    print(v, a.size, np.percentile(a, [5, 25, 50, 75, 95]).round(0))
