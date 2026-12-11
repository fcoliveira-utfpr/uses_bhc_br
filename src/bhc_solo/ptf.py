"""Funções de pedotransferência (PTF) para θcc, θpmp e densidade do solo.

Escolha (2026-12-10, plan.md §2.1): PTFs que usam só textura, porque o MapBiomas
Solo Col. 4 fornece apenas areia, silte e argila (%) nas 10 camadas de 0-100 cm.

Principal
---------
- Retenção: Huf dos Reis, Pires & Armindo (2024), Int. Soil Water Conserv. Res.
  12:855-867, doi:10.1016/j.iswcr.2024.01.001, Tabela 3 ("recalibrated", com
  dados UNSODA + HYBRAS):
    θ(h = 1,0 m ≈ -10 kPa)   PTF-R1 recalibrada (Rawls et al., 1982)
    θ(h = 3,3 m ≈ -33 kPa)   PTF-R2 recalibrada (Rawls et al., 1982)
    θ(h = 150 m = -1500 kPa) PTF-R4 recalibrada (Rawls et al., 1983) — a melhor
                              de θpmp no artigo; o termo de densidade é -0,001·ρb.
- Densidade: Huf dos Reis et al. (2024), Sci. Agric. 81:e20220255,
  doi:10.1590/1678-992X-2022-0255, Tabela 5, PTF-1 (areia e argila, %);
  3.050 amostras brasileiras, RMSE 0,17 g/cm³, R² 0,35 (validação cruzada).

Alternativas (incerteza)
------------------------
- Densidade: Benites et al. (2006), Embrapa Solos BPD 104, Tabela 5, modelo 7
  (só argila, g/kg).
- Retenção: PTF de classe de Ottoni et al. (2018) — `cad.ptf_classe_ottoni2018`.

Unidades: areia, silte, argila em %; ρb em g/cm³ (= kg/dm³); θ em cm³/cm³.
Os PDFs estão em pta/.
"""

import numpy as np

from .cad import normalizar_granulometria

__all__ = [
    "theta_10kpa_huf2024",
    "theta_33kpa_huf2024",
    "theta_1500kpa_huf2024",
    "densidade_huf2024",
    "densidade_benites2006_m7",
    "ptf_huf2024",
]


def _arr(*xs):
    return [np.asarray(x, dtype=float) for x in xs]


def theta_10kpa_huf2024(areia, argila):
    """θ(h = 1,0 m) — PTF-R1 recalibrada (Tabela 3): 0,379717 − 0,002157·Sa + 0,001553·Cl."""
    sa, cl = _arr(areia, argila)
    return 0.379717 - 0.002157 * sa + 0.001553 * cl


def theta_33kpa_huf2024(areia, argila):
    """θ(h = 3,3 m) — PTF-R2 recalibrada (Tabela 3): 0,3250728 − 0,002244·Sa + 0,0018446·Cl."""
    sa, cl = _arr(areia, argila)
    return 0.3250728 - 0.002244 * sa + 0.0018446 * cl


def theta_1500kpa_huf2024(areia, argila, densidade):
    """θ(h = 150 m) — PTF-R4 recalibrada (Tabela 3):
    0,0981397 − 0,0005522·Sa + 0,0039005·Cl − 0,001·ρb."""
    sa, cl, ds = _arr(areia, argila, densidade)
    return 0.0981397 - 0.0005522 * sa + 0.0039005 * cl - 0.001 * ds


def densidade_huf2024(areia, argila):
    """ρb (g/cm³) — PTF-1 (Tabela 5): 1,286 + 3,208e-3·Sa − 2,013e-3·Cl (Sa, Cl em %)."""
    sa, cl = _arr(areia, argila)
    return 1.286 + 3.208e-3 * sa - 2.013e-3 * cl


def densidade_benites2006_m7(argila):
    """ρb (g/cm³) — Benites et al. (2006), modelo 7: 1,5224 − 0,0005·argila (g/kg).

    Recebe argila em % e converte para g/kg.
    """
    (cl,) = _arr(argila)
    return 1.5224 - 0.0005 * (cl * 10.0)


def ptf_huf2024(areia, silte, argila, cc_kpa=10, densidade=None):
    """PTF principal no formato esperado por `bhc_solo.cad`: retorna (θcc, θpmp).

    Parâmetros
    ----------
    areia, silte, argila : % (silte não entra nas equações; mantido pela interface)
    cc_kpa : 10 (padrão, decidido em 2026-12-10) ou 33 — potencial da capacidade de campo (P-04).
    densidade : g/cm³; se None, usa `densidade_huf2024(areia, argila)`.

    As frações são normalizadas para somar 100 % (o MapBiomas arredonda: soma
    96-104); 0/0/0 (sem dado) vira NaN. θ é limitado a [0, 1] e θpmp ≤ θcc
    (a CAD da camada nunca é negativa).
    """
    sa, _, cl = normalizar_granulometria(areia, silte, argila)
    if cc_kpa == 33:
        cc = theta_33kpa_huf2024(sa, cl)
    elif cc_kpa == 10:
        cc = theta_10kpa_huf2024(sa, cl)
    else:
        raise ValueError("cc_kpa deve ser 33 ou 10.")
    ds = densidade_huf2024(sa, cl) if densidade is None else np.asarray(densidade, dtype=float)
    pmp = theta_1500kpa_huf2024(sa, cl, ds)
    cc = np.clip(cc, 0.0, 1.0)
    pmp = np.clip(pmp, 0.0, 1.0)
    pmp = np.minimum(pmp, cc)
    return cc, pmp
