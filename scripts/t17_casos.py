"""T17 (2): estudos de caso de DEF e EXC extremos, por cenário de CAD.

Para cada evento (UF, variável, janela de meses): soma da variável na janela por pixel, a mesma
janela em todos os anos 1961-2025 (posição do evento, 1 = recorde; percentil empírico), anomalia em
relação a 1991-2020 e ARM relativo (ARM/CAD) no mês anterior à janela. Cenários C1, C2 e C3.

As janelas são uma proposta inicial para o usuário revisar (lista EVENTOS).

Uso: UF=RS python t17_casos.py
Saídas: data/processed/t17_caso_<uf>_<id>.nc (mapas) e t17_casos_<uf>.csv (médias da UF)
"""
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from bhc_solo import dados
from bhc_solo.grade import Bilinear

# (uf, id, variável, início, fim, descrição)
EVENTOS = [
    ("rs", "cheia2024", "EXC", "2024-04", "2024-05", "cheias de abril e maio de 2024 no RS"),
    ("rs", "seca2011_12", "DEF", "2011-11", "2012-04", "estiagem 2011/12 no RS"),
    ("rs", "seca2021_22", "DEF", "2021-11", "2022-04", "estiagem 2021/22 no RS"),
    ("rs", "seca2022_23", "DEF", "2022-11", "2023-04", "estiagem 2022/23 no RS"),
    ("pr", "seca2020", "DEF", "2020-03", "2020-12", "estiagem de 2020 no PR"),
    ("pr", "seca2021", "DEF", "2021-03", "2021-10", "estiagem de 2021 no PR"),
    ("sc", "seca2019_20", "DEF", "2019-11", "2020-05", "estiagem 2019/20 em SC"),
    ("sc", "cheia2023", "EXC", "2023-09", "2023-11", "chuvas de setembro a novembro de 2023 em SC"),
]
UF = os.environ.get("UF", "PR").lower()
CENARIOS = ("C1", "C2", "C3")
LINHAS = 100
RAIZ = Path(__file__).resolve().parents[1]
P = RAIZ / "data" / "processed"
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:5.0f} s] {msg}", flush=True)


eventos = [e for e in EVENTOS if e[0] == UF]
clima = xr.open_dataset(dados.caminho(f"clima_{UF}_mensal_brdwgd.nc"))
cad = xr.open_dataset(dados.caminho(f"cad_{UF}_1km.nc"))
tempo = pd.DatetimeIndex(clima.tempo.values)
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


def janelas(ini, fim):
    """Índices de início de cada ano para a janela do mesmo mês e duração; ano do evento."""
    i_ev = tempo.get_loc(pd.Timestamp(ini + "-01"))
    dur = tempo.get_loc(pd.Timestamp(fim + "-01")) - i_ev + 1
    inicios = np.arange(i_ev % 12, len(tempo) - dur + 1, 12)
    return inicios, dur, int(np.nonzero(inicios == i_ev)[0][0])


def grade(v):
    g = np.full(forma, np.nan, "float32")
    g[jj, ii] = v
    return (("lat", "lon"), g)


linhas = []
res = {e[1]: xr.Dataset(coords={"lat": cad.lat, "lon": cad.lon}, attrs={"descricao": e[5], "variavel": e[2],
                                                                        "janela": f"{e[3]} a {e[4]}"})
       for e in eventos}
for c in CENARIOS:
    b = xr.open_dataset(dados.caminho(f"bhc_{UF}_{c}.nc"))
    capac = cad[c].values
    acum = {e[1]: {k: np.full(N, np.nan, "float32") for k in ("soma", "anom", "pos", "pct", "arm_rel")} for e in eventos}
    for r0, r1, p0, p1 in faixas:
        sl = slice(p0, p1)
        lj, li = jj[sl] - r0, ii[sl]

        def ler(v):
            return b[v].isel(lat=slice(r0, r1)).values[:, lj, li].astype("float32")

        mensal = {"EXC": ler("EXC"), "DEF": interp(clima.ETo.values, sl) - ler("ETR"), "ARM": ler("ARM")}
        cp = capac[jj[sl], ii[sl]]
        for _, eid, var, ini, fim, _ in eventos:
            inicios, dur, k_ev = janelas(ini, fim)
            somas = np.stack([mensal[var][s:s + dur].sum(0) for s in inicios])  # (anos, n)
            anos = tempo[inicios].year
            ref = (anos >= 1991) & (anos <= 2020)
            ev = somas[k_ev]
            a = acum[eid]
            a["soma"][sl] = ev
            a["anom"][sl] = ev - somas[ref].mean(0)
            a["pos"][sl] = 1 + (somas > ev).sum(0)
            a["pct"][sl] = 100 * (somas <= ev).mean(0)
            i_ant = inicios[k_ev] - 1
            with np.errstate(invalid="ignore", divide="ignore"):
                a["arm_rel"][sl] = np.where(cp > 0, mensal["ARM"][i_ant] / cp, np.nan)
        del mensal
    for _, eid, var, ini, fim, desc in eventos:
        a = acum[eid]
        for k, v in a.items():
            res[eid][f"{k}_{c}"] = grade(v)
        linhas.append({"uf": UF.upper(), "evento": eid, "variavel": var, "janela": f"{ini} a {fim}", "cenario": c,
                       "soma_mm": np.nanmean(a["soma"]), "anomalia_mm": np.nanmean(a["anom"]),
                       "percentil_medio": np.nanmean(a["pct"]), "frac_recorde": np.nanmean(a["pos"] == 1),
                       "arm_rel_antes": np.nanmean(a["arm_rel"])})
    log(f"{c} pronto")

for eid, ds in res.items():
    for v in ("soma", "anom"):
        ds[f"d{v}_C2_C1"] = ds[f"{v}_C2"] - ds[f"{v}_C1"]
        ds[f"d{v}_C3_C2"] = ds[f"{v}_C3"] - ds[f"{v}_C2"]
    ds.to_netcdf(P / f"t17_caso_{UF}_{eid}.nc", encoding={v: {"zlib": True, "complevel": 4} for v in ds.data_vars})
df = pd.DataFrame(linhas).round(3)
df.to_csv(P / f"t17_casos_{UF}.csv", index=False)
print(df.to_string(index=False))
