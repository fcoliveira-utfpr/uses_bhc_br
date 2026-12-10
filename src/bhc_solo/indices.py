"""Índices padronizados e eventos por teoria de corridas (plan.md §4.3).

- SPI (McKee et al., 1993): gama com probabilidade de zero, ajuste por mês do calendário
  (estimador de Thom).
- SPEI (Vicente-Serrano et al., 2010): log-logística de 3 parâmetros por momentos
  ponderados por probabilidade (PWM), por mês do calendário.
- SSMI: padronização não paramétrica (posição de plotagem de Gringorten) do ARM ou
  ARM/CAD, por mês do calendário.
- Eventos (Yevjevich, 1967): corridas abaixo de um limiar com duração, severidade,
  intensidade e pico.

Arrays com o tempo no primeiro eixo, shape (T,) ou (T, N); o primeiro mês da série
é janeiro, salvo `mes_inicial`.
"""

import numpy as np
import pandas as pd
from scipy import special, stats

__all__ = ["acumular", "spi", "spei", "ssmi", "eventos", "resumo_eventos"]


def _2d(x):
    x = np.asarray(x, dtype=float)
    return (x[:, None], True) if x.ndim == 1 else (x, False)


def _meses_calendario(T, mes_inicial):
    return (np.arange(T) + mes_inicial - 1) % 12


def _mascara_calibracao(T, calibracao):
    if calibracao is None:
        return np.ones(T, dtype=bool)
    m = np.zeros(T, dtype=bool)
    m[calibracao[0]:calibracao[1]] = True
    return m


def acumular(x, k):
    """Soma móvel de k meses terminando em t (os k−1 primeiros meses ficam NaN)."""
    x, um = _2d(x)
    if k == 1:
        out = x.copy()
    else:
        c = np.cumsum(np.vstack([np.zeros((1, x.shape[1])), x]), axis=0)
        out = np.full_like(x, np.nan)
        out[k - 1:] = c[k:] - c[:-k]
    return out[:, 0] if um else out


def _norm_ppf(p):
    return stats.norm.ppf(np.clip(p, 1e-6, 1 - 1e-6))


def spi(P, k=3, mes_inicial=1, calibracao=None):
    """SPI-k. `calibracao` = (i0, i1) índices do período de ajuste (padrão: série toda)."""
    X, um = _2d(acumular(P, k))
    T, N = X.shape
    mes = _meses_calendario(T, mes_inicial)
    cal = _mascara_calibracao(T, calibracao)
    out = np.full((T, N), np.nan)
    for m in range(12):
        sel = mes == m
        amostra = np.where((sel & cal)[:, None], X, np.nan)
        n = np.sum(np.isfinite(amostra), axis=0)
        n0 = np.sum(amostra == 0, axis=0)
        q = np.where(n > 0, n0 / np.maximum(n, 1), np.nan)
        pos = np.where(amostra > 0, amostra, np.nan)
        with np.errstate(invalid="ignore", divide="ignore"):
            media = np.nanmean(pos, axis=0)
            A = np.log(media) - np.nanmean(np.log(pos), axis=0)
            alfa = (1 + np.sqrt(1 + 4 * A / 3)) / (4 * A)
            beta = media / alfa
            x = X[sel]
            G = special.gammainc(alfa, np.where(x > 0, x, 0) / beta)
            H = q + (1 - q) * G
        out[sel] = np.where(np.isfinite(x), _norm_ppf(H), np.nan)
    return out[:, 0] if um else out


def _pwm_loglogistica(amostra):
    """Parâmetros (alfa, beta, gama) da log-logística por PWM, por coluna (sem NaN)."""
    x = np.sort(amostra, axis=0)
    n = x.shape[0]
    F = (np.arange(1, n + 1) - 0.35) / n
    w0 = np.mean(x, axis=0)
    w1 = np.mean((1 - F)[:, None] * x, axis=0)
    w2 = np.mean(((1 - F) ** 2)[:, None] * x, axis=0)
    beta = (2 * w1 - w0) / (6 * w1 - w0 - 6 * w2)
    g = special.gamma(1 + 1 / beta) * special.gamma(1 - 1 / beta)
    alfa = (w0 - 2 * w1) * beta / g
    gama = w0 - alfa * g
    return alfa, beta, gama


def spei(P, ETP, k=3, mes_inicial=1, calibracao=None):
    """SPEI-k com o balanço climático D = P − ETP acumulado em k meses."""
    D, um = _2d(acumular(np.asarray(P, float) - np.asarray(ETP, float), k))
    T, N = D.shape
    mes = _meses_calendario(T, mes_inicial)
    cal = _mascara_calibracao(T, calibracao)
    out = np.full((T, N), np.nan)
    for m in range(12):
        sel = mes == m
        amostra = D[sel & cal]
        ok_col = np.all(np.isfinite(amostra), axis=0)
        alfa = np.full(N, np.nan)
        beta = np.full(N, np.nan)
        gama = np.full(N, np.nan)
        if ok_col.any():
            alfa[ok_col], beta[ok_col], gama[ok_col] = _pwm_loglogistica(amostra[:, ok_col])
        for j in np.where(~ok_col)[0]:
            a = amostra[:, j][np.isfinite(amostra[:, j])]
            if a.size >= 10:
                alfa[j], beta[j], gama[j] = (v[0] for v in _pwm_loglogistica(a[:, None]))
        x = D[sel]
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            F = 1.0 / (1.0 + (alfa / (x - gama)) ** beta)
        F = np.where(x <= gama, 0.0, F)
        out[sel] = np.where(np.isfinite(x) & np.isfinite(beta), _norm_ppf(F), np.nan)
    return out[:, 0] if um else out


def ssmi(ARM, mes_inicial=1, calibracao=None):
    """Índice padronizado de umidade do solo (não paramétrico, Gringorten).

    Aplicar ao ARM/CAD para comparar cenários de CAD. Empates (ex. solo cheio)
    recebem a posição média.
    """
    X, um = _2d(ARM)
    T, N = X.shape
    mes = _meses_calendario(T, mes_inicial)
    cal = _mascara_calibracao(T, calibracao)
    out = np.full((T, N), np.nan)
    for m in range(12):
        sel = np.where(mes == m)[0]
        ref = X[(mes == m) & cal]
        for j in range(N):
            r = ref[:, j][np.isfinite(ref[:, j])]
            if r.size < 10:
                continue
            r = np.sort(r)
            x = X[sel, j]
            menor = np.searchsorted(r, x, side="left")
            menor_igual = np.searchsorted(r, x, side="right")
            pos = (menor + menor_igual) / 2.0 + 0.5  # posição média entre empates
            p = (pos - 0.44) / (r.size + 0.12)
            out[sel, j] = np.where(np.isfinite(x), _norm_ppf(p), np.nan)
    return out[:, 0] if um else out


def eventos(serie, limiar=-1.0, min_duracao=1, datas=None):
    """Corridas com `serie` < `limiar` (teoria de corridas).

    Retorna DataFrame com inicio, fim (índices ou datas), duracao (meses),
    severidade = Σ (limiar − x), intensidade = severidade/duração e pico = min(x).
    NaN interrompe a corrida.
    """
    x = np.asarray(serie, dtype=float)
    abaixo = np.isfinite(x) & (x < limiar)
    d = np.diff(np.concatenate([[0], abaixo.astype(int), [0]]))
    inicios = np.where(d == 1)[0]
    fins = np.where(d == -1)[0] - 1
    linhas = []
    for i0, i1 in zip(inicios, fins):
        dur = i1 - i0 + 1
        if dur < min_duracao:
            continue
        trecho = x[i0:i1 + 1]
        sev = float(np.sum(limiar - trecho))
        linhas.append({
            "inicio": i0 if datas is None else datas[i0],
            "fim": i1 if datas is None else datas[i1],
            "duracao": int(dur),
            "severidade": sev,
            "intensidade": sev / dur,
            "pico": float(trecho.min()),
        })
    return pd.DataFrame(linhas, columns=["inicio", "fim", "duracao", "severidade", "intensidade", "pico"])


def resumo_eventos(X, limiar=-1.0, min_duracao=1):
    """Resumo por pixel de X (T, N): n de eventos por ano, duração, severidade e
    intensidade médias, e duração máxima."""
    X, um = _2d(X)
    T, N = X.shape
    anos = np.sum(np.isfinite(X), axis=0) / 12.0
    chaves = ("frequencia_ano", "duracao_media", "severidade_media", "intensidade_media", "duracao_max")
    out = {c: np.full(N, np.nan) for c in chaves}
    for j in range(N):
        ev = eventos(X[:, j], limiar, min_duracao)
        if anos[j] == 0:
            continue
        out["frequencia_ano"][j] = len(ev) / anos[j]
        if len(ev):
            out["duracao_media"][j] = ev["duracao"].mean()
            out["severidade_media"][j] = ev["severidade"].mean()
            out["intensidade_media"][j] = ev["intensidade"].mean()
            out["duracao_max"][j] = ev["duracao"].max()
        else:
            for c in chaves[1:]:
                out[c][j] = 0.0
    return {c: v[0] for c, v in out.items()} if um else out
