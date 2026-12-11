"""Arquivos de dados guardados nas GitHub Releases do repositório.

`caminho("bhc_pr_C2.nc")` devolve o arquivo local em data/raw ou data/processed
e, se ele não existir, baixa da release antes.
"""

import urllib.request
from pathlib import Path

REPO = "fcoliveira-utfpr/uses_bhc_br"
RELEASE = "dados-pr-v0.1"
RAIZ = Path(__file__).resolve().parents[2]

# arquivo -> pasta local
ARQUIVOS = {
    "clima_pr_mensal_brdwgd.nc": "data/raw",
    "soilgrids2017_BDTICM_pr.tif": "data/raw",
    "cad_pr_1km.nc": "data/processed",
    "bhc_pr_C1.nc": "data/processed",
    "bhc_pr_C2.nc": "data/processed",
    "bhc_pr_C3.nc": "data/processed",
    "p05_cad_ana_pr.csv": "data/processed",
    "cad_pr_1km_zrmin.nc": "data/processed",
    "cad_pr_1km_zrmax.nc": "data/processed",
    "bhc_pr_C2_zrmin.nc": "data/processed",
    "bhc_pr_C2_zrmax.nc": "data/processed",
    "indices_clima_pr.nc": "data/processed",
    "ssmi_pr_C1.nc": "data/processed",
    "ssmi_pr_C2.nc": "data/processed",
    "ssmi_pr_C3.nc": "data/processed",
    "t7_resumo_pr.nc": "data/processed",
    "a02_terraclimate_pontos.csv": "data/processed",
    "p08_resumo.csv": "data/processed",
}

__all__ = ["caminho", "url"]


def url(nome, release=RELEASE):
    return f"https://github.com/{REPO}/releases/download/{release}/{nome}"


def caminho(nome, release=RELEASE):
    """Caminho local do arquivo; baixa da release se faltar."""
    if nome not in ARQUIVOS:
        raise KeyError(f"{nome} não está na lista de arquivos da release.")
    local = RAIZ / ARQUIVOS[nome] / nome
    if not local.exists():
        local.parent.mkdir(parents=True, exist_ok=True)
        tmp = local.with_suffix(local.suffix + ".part")
        print(f"baixando {url(nome, release)}")
        urllib.request.urlretrieve(url(nome, release), tmp)
        tmp.rename(local)
    return local
