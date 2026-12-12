"""Extremos por pixel (T17): GEV por L-momentos, vetorizada, com mistura de zeros.

Hosking (1990, J. R. Stat. Soc. B 52:105-124) e Hosking e Wallis (1997, Regional Frequency
Analysis): L-momentos amostrais pelos momentos ponderados por probabilidade b0, b1, b2 e a
aproximação de k a partir de t3. Convenção de sinal de Hosking (igual ao `c` de
scipy.stats.genextreme): k > 0 tem cauda superior limitada.

Séries com zeros (DEF anual nula em anos úmidos, comum em SC) usam a distribuição mista
F(x) = p0 + (1 − p0) G(x), com G a GEV ajustada só aos valores positivos.

As funções trabalham em colunas: x tem forma (n, N), uma série de n anos por pixel.
"""
import numpy as np
from scipy.special import gamma

__all__ = ["lmomentos", "gev_lmom", "quantil_gev", "nivel_retorno", "series_anuais"]

MIN_POSITIVOS = 10  # abaixo disso a GEV dos positivos não é ajustada (NaN)
_EPS_K = 1e-6


def lmomentos(x):
    """l1, l2, t3 de cada coluna, ignorando NaN (n pode variar entre colunas)."""
    x = np.asarray(x, float)
    s = np.sort(x, axis=0)  # NaN vão para o fim
    n = np.isfinite(s).sum(0).astype(float)
    i = np.arange(s.shape[0], dtype=float)[:, None]
    v = np.where(np.isfinite(s), s, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        b0 = v.sum(0) / n
        b1 = (i / (n - 1) * v).sum(0) / n
        b2 = (i * (i - 1) / ((n - 1) * (n - 2)) * v).sum(0) / n
        l1 = b0
        l2 = 2 * b1 - b0
        l3 = 6 * b2 - 6 * b1 + b0
        t3 = l3 / l2
    ruim = n < 3
    return tuple(np.where(ruim, np.nan, a) for a in (l1, l2, t3))


def gev_lmom(l1, l2, t3):
    """Parâmetros (xi, alfa, k) da GEV por L-momentos (Hosking et al., 1985, eq. 14)."""
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        c = 2.0 / (3.0 + t3) - np.log(2) / np.log(3)
        k = 7.8590 * c + 2.9554 * c ** 2
        gumbel = np.abs(k) < _EPS_K
        ks = np.where(gumbel, 1.0, k)
        g = gamma(1 + ks)
        alfa = np.where(gumbel, l2 / np.log(2), l2 * ks / ((1 - 2.0 ** (-ks)) * g))
        xi = np.where(gumbel, l1 - 0.5772156649 * alfa, l1 - alfa * (1 - g) / ks)
    return xi, alfa, np.where(gumbel, 0.0, k)


def quantil_gev(F, xi, alfa, k):
    """x(F) da GEV; F escalar ou do formato dos parâmetros."""
    F = np.asarray(F, float)
    y = -np.log(F)
    with np.errstate(invalid="ignore", divide="ignore"):
        ks = np.where(k == 0, 1.0, k)
        x = np.where(k == 0, xi - alfa * np.log(y), xi + alfa / ks * (1 - y ** ks))
    return x


def nivel_retorno(x, periodos, limiar_zero=0.0):
    """Níveis de retorno (mm) de cada coluna para os períodos T (anos).

    Distribuição mista: p0 = fração de anos com x ≤ limiar_zero; a GEV é ajustada aos positivos.
    Se 1 − 1/T ≤ p0 o nível é 0. Colunas com menos de MIN_POSITIVOS positivos dão NaN.
    Devolve (niveis (len(T), N), p0, (xi, alfa, k)).
    """
    x = np.asarray(x, float)
    validos = np.isfinite(x)
    pos = validos & (x > limiar_zero)
    n = validos.sum(0)
    npos = pos.sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        p0 = 1 - npos / n
    xi, alfa, k = gev_lmom(*lmomentos(np.where(pos, x, np.nan)))
    saida = []
    for T in np.atleast_1d(periodos):
        F = 1 - 1 / T
        with np.errstate(invalid="ignore", divide="ignore"):
            Fp = (F - p0) / (1 - p0)
        q = quantil_gev(np.clip(Fp, 1e-12, 1 - 1e-12), xi, alfa, k)
        q = np.where(Fp <= 0, 0.0, q)
        q = np.where((npos < MIN_POSITIVOS) & (Fp > 0), np.nan, q)
        saida.append(np.where(n > 0, q, np.nan))
    return np.array(saida), p0, (xi, alfa, k)


def series_anuais(mensal, mes0, reducao="soma"):
    """Agrega (T, N) mensal em (anos, N) por ano civil; só anos completos (12 meses).

    mes0 é o mês (1-12) do primeiro passo. reducao: 'soma' ou 'max'.
    """
    pula = (13 - mes0) % 12
    m = mensal[pula:]
    n_anos = m.shape[0] // 12
    m = m[: n_anos * 12].reshape((n_anos, 12) + m.shape[1:])
    return m.sum(1) if reducao == "soma" else m.max(1)
