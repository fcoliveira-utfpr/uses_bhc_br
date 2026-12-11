"""T9: mapa da diferença CAD 0-100 cm nossa (MapBiomas Solo Col. 4 + Huf dos Reis 2024,
CC -10 kPa) menos CAD ANA/UFPR (2021), Paraná, grade 0,01°.

Saídas: outputs/rasters/t9_dif_cad_ana_pr.tif, outputs/figuras/t9_dif_cad_ana_pr.png
"""
from pathlib import Path

import ee
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from matplotlib.colors import LinearSegmentedColormap
from rasterio.transform import from_origin

from bhc_solo import cad_gee, io_gee

io_gee.inicializar()
RAIZ = Path(__file__).resolve().parents[1]
PASSO = 0.01

pr = io_gee.limite("Parana")
ana = ee.FeatureCollection("projects/fcoliveira/assets/AWC_br").filterBounds(pr).filter(ee.Filter.notNull(["AWC"]))
ana_img = ana.reduceToImage(["AWC"], ee.Reducer.first()).multiply(1000).rename("ana")
nossa = cad_gee.cad_0_100(10).rename("nossa")
img = ee.Image.cat([nossa, ana_img, nossa.subtract(ana_img).rename("dif")]).clip(pr)
# computePixels devolve 0 nos pixels mascarados: exporta a máscara como banda.
ok = img.select("dif").mask().gt(0).unmask(0).rename("ok").toFloat()
img = ee.Image.cat([img.unmask(0).toFloat(), ok])

x0, y0, x1, y1 = -54.70, -22.50, -48.00, -26.75
nx, ny = round((x1 - x0) / PASSO), round((y0 - y1) / PASSO)
arr = ee.data.computePixels({
    "expression": img,
    "fileFormat": "NUMPY_NDARRAY",
    "grid": {"dimensions": {"width": nx, "height": ny},
             "affineTransform": {"scaleX": PASSO, "shearX": 0, "translateX": x0,
                                 "shearY": 0, "scaleY": -PASSO, "translateY": y0},
             "crsCode": "EPSG:4326"},
})
dados = {b: np.where(arr["ok"] > 0, arr[b], np.nan).astype("float32") for b in ("nossa", "ana", "dif")}
dif = dados["dif"]

tif = RAIZ / "outputs" / "rasters" / "t9_dif_cad_ana_pr.tif"
with rasterio.open(tif, "w", driver="GTiff", width=nx, height=ny, count=3, dtype="float32", crs="EPSG:4326",
                   transform=from_origin(x0, y0, PASSO, PASSO), nodata=np.nan, compress="deflate") as f:
    for i, b in enumerate(("nossa", "ana", "dif"), 1):
        f.write(dados[b], i)
        f.set_band_description(i, b)

v = dif[np.isfinite(dif)]
print(f"pixels {v.size}; dif média {v.mean():.1f}, mediana {np.median(v):.1f}, p5/p95 {np.percentile(v,5):.0f}/{np.percentile(v,95):.0f} mm/m")
print(f"nossa média {np.nanmean(dados['nossa']):.0f}, ANA média {np.nanmean(dados['ana']):.0f} mm/m")

# Divergente: vermelho = nossa menor; cinza neutro em 0; azul = nossa maior.
cmap = LinearSegmentedColormap.from_list("dif", ["#b42b2c", "#ec4647", "#efefef", "#338ced", "#1757ac"])
cmap.set_bad("white")
lim = 80
fig, ax = plt.subplots(figsize=(7, 4.6), dpi=200)
im = ax.imshow(dif, cmap=cmap, vmin=-lim, vmax=lim, extent=(x0, x1, y1, y0), interpolation="nearest")
cb = fig.colorbar(im, ax=ax, shrink=0.8, extend="both")
cb.set_label("CAD nossa − ANA (mm/m)")
cb.outline.set_visible(False)
fig.suptitle("Diferença de CAD 0–100 cm: MapBiomas Solo + PTF (−10 kPa) menos ANA/UFPR, Paraná", x=0.02, ha="left",
             fontsize=9)
ax.text(0.01, 0.01, f"Grade 0,01°. Média {v.mean():+.0f} mm/m; p5/p95 {np.percentile(v,5):+.0f}/{np.percentile(v,95):+.0f}. "
        "ANA: 0–120 cm, um valor por polígono.", transform=ax.transAxes, fontsize=6.5, color="#555555")
ax.set_xlabel("Longitude"); ax.set_ylabel("Latitude")
for s in ax.spines.values():
    s.set_visible(False)
ax.tick_params(colors="#555555", labelsize=7)
fig.tight_layout()
png = RAIZ / "outputs" / "figuras" / "t9_dif_cad_ana_pr.png"
fig.savefig(png)
print(tif, png)
