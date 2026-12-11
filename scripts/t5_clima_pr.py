"""T5: P e ETo mensais do BR-DWGD (fonte do autor, 1961-01 a 2025-12) para o Paraná.

Saída: data/raw/clima_pr_mensal_brdwgd.nc
"""
import time
from pathlib import Path

from bhc_solo import io_gee

RAIZ = Path(__file__).resolve().parents[1]
saida = RAIZ / "data" / "raw" / "clima_pr_mensal_brdwgd.nc"

io_gee.inicializar()
pr = io_gee.limite("Parana")
t = time.time()
ds = io_gee.clima_mensal(pr, (1961, 1), (2025, 12), variaveis=("P", "ETo"), fonte="autor")
ds.attrs["periodo"] = "1961-01 a 2025-12"
ds.attrs["recorte"] = "Paraná (geoBoundaries ADM1), grade nativa 0,1°"
ds.to_netcdf(saida, encoding={v: {"zlib": True, "complevel": 4} for v in ds.data_vars})
print(f"{saida} ({saida.stat().st_size/1e6:.1f} MB) em {time.time()-t:.0f} s")
print(ds)
