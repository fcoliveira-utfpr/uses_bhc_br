"""Profundidade de raízes (z_raiz) por classe do MapBiomas (plan.md §2.2).

A tabela fica em data/zraiz_mapbiomas_col11.csv (códigos da Coleção 11).
Classes sem valor na tabela recebem NaN: a pesquisa (P-06) ainda não fechou.
"""

from pathlib import Path

import numpy as np
import pandas as pd

TABELA_PADRAO = Path(__file__).resolve().parents[2] / "data" / "zraiz_mapbiomas_col11.csv"

__all__ = ["carregar_tabela", "z_raiz_cm"]


def carregar_tabela(caminho=TABELA_PADRAO):
    tab = pd.read_csv(caminho)
    tab["zr_tipico_m"] = tab["zr_tipico_m"].fillna((tab["zr_min_m"] + tab["zr_max_m"]) / 2)
    return tab.set_index("codigo")


def z_raiz_cm(classes, cenario="tipico", tabela=None):
    """z_raiz (cm) para um array de códigos MapBiomas.

    cenario : 'min', 'tipico' ou 'max' (sensibilidade P-08). Classes não
    vegetadas ou sem valor na tabela dão NaN.
    """
    if cenario not in ("min", "tipico", "max"):
        raise ValueError("cenario deve ser 'min', 'tipico' ou 'max'.")
    tab = carregar_tabela() if tabela is None else tabela
    lut = np.full(256, np.nan)
    col = f"zr_{cenario}_m"
    for codigo, valor in tab[col].items():
        lut[int(codigo)] = valor * 100.0
    classes = np.asarray(classes)
    valido = (classes >= 0) & (classes < 256)
    return np.where(valido, lut[np.clip(classes, 0, 255).astype(int)], np.nan)
