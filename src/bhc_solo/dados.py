"""Arquivos de dados guardados nas GitHub Releases do repositório.

`caminho("bhc_pr_C2.nc")` devolve o arquivo local em data/raw ou data/processed
e, se ele não existir, baixa da release antes.
"""

import urllib.request
from pathlib import Path

REPO = "fcoliveira-utfpr/uses_bhc_br"
# dados-sul-v0.2 (2026-12-11): PR, SC e RS com clima interpolado de forma bilinear (bhc_solo.grade).
# dados-pr-v0.1 (2026-12-10): só PR, clima pelo vizinho mais próximo (mantida para reprodutibilidade).
RELEASE = "dados-sul-v0.2"
RAIZ = Path(__file__).resolve().parents[2]

_UF = ("pr", "sc", "rs")
# arquivo -> pasta local
ARQUIVOS = {}
for _u in _UF:
    ARQUIVOS[f"clima_{_u}_mensal_brdwgd.nc"] = "data/raw"
    ARQUIVOS[f"soilgrids2017_BDTICM_{_u}.tif"] = "data/raw"
    for _n in (f"cad_{_u}_1km.nc", f"indices_clima_{_u}.nc", f"t7_resumo_{_u}.nc",
               *(f"bhc_{_u}_{c}.nc" for c in ("C1", "C2", "C3")), *(f"ssmi_{_u}_{c}.nc" for c in ("C1", "C2", "C3"))):
        ARQUIVOS[_n] = "data/processed"
for _n in ("cad_pr_1km_zrmin.nc", "cad_pr_1km_zrmax.nc", "cad_pr_1km_calendario.nc", "bhc_pr_C2_zrmin.nc",
           "bhc_pr_C2_zrmax.nc", "bhc_pr_C2cal.nc", "bhc_pr_C2fixo.nc", "p05_cad_ana_pr.csv",
           "a02_terraclimate_pontos.csv", "p08_resumo.csv", "t2b_comparacao_pr.csv"):
    ARQUIVOS[_n] = "data/processed"

__all__ = ["caminho", "url"]


def url(nome, release=RELEASE):
    return f"https://github.com/{REPO}/releases/download/{release}/{nome}"


def caminho(nome, release=RELEASE):
    """Caminho local do arquivo; baixa da release se faltar."""
    for pasta in ("data/raw", "data/processed"):
        if (RAIZ / pasta / nome).exists():
            return RAIZ / pasta / nome
    if nome not in ARQUIVOS:
        raise KeyError(f"{nome} não existe localmente nem está na lista da release.")
    local = RAIZ / ARQUIVOS[nome] / nome
    if not local.exists():
        local.parent.mkdir(parents=True, exist_ok=True)
        tmp = local.with_suffix(local.suffix + ".part")
        print(f"baixando {url(nome, release)}")
        urllib.request.urlretrieve(url(nome, release), tmp)
        tmp.rename(local)
    return local
