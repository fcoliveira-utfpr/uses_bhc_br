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


def ssmi(ARM, mes_inicial=1, calibracao=None, bloco=20000):
    """Índice padronizado de umidade do solo (não paramétrico, Gringorten).

    Aplicar ao ARM/CAD para comparar cenários de CAD. Empates (ex. solo cheio)
    recebem a posição média. Vetorizado nos pixels, em blocos de `bloco` colunas.
    """
    X, um = _2d(ARM)
    T, N = X.shape
    mes = _meses_calendario(T, mes_inicial)
    cal = _mascara_calibracao(T, calibracao)
    out = np.full((T, N), np.nan)
    for m in range(12):
        sel = mes == m
        for c0 in range(0, N, bloco):
            cs = slice(c0, c0 + bloco)
            ref = X[sel & cal, cs]                      # (n_ref, n)
            x = X[sel, cs]                              # (n_sel, n)
            n = np.isfinite(ref).sum(0).astype(float)   # NaN nas comparações conta como falso
            menor = (ref[:, None, :] < x[None, :, :]).sum(0)
            menor_igual = (ref[:, None, :] <= x[None, :, :]).sum(0)
            pos = (menor + menor_igual) / 2.0 + 0.5
            with np.errstate(invalid="ignore", divide="ignore"):
                p = (pos - 0.44) / (n + 0.12)
            z = _norm_ppf(p)
            out[sel, cs] = np.where(np.isfinite(x) & (n >= 10), z, np.nan)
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
    intensidade médias, e duração máxima.

    Mesmas regras de `eventos` (NaN interrompe a corrida), vetorizado nos pixels
    (laço só no tempo). Pixel sem evento: 0 nas médias; pixel sem dado: NaN.
    """
    X, um = _2d(X)
    T, N = X.shape
    anos = np.sum(np.isfinite(X), axis=0) / 12.0
    dur = np.zeros(N)
    sev = np.zeros(N)
    n_ev = np.zeros(N)
    soma_dur = np.zeros(N)
    soma_sev = np.zeros(N)
    soma_int = np.zeros(N)
    dur_max = np.zeros(N)

    def fechar(m):
        m = m & (dur >= max(min_duracao, 1))
        n_ev[m] += 1
        soma_dur[m] += dur[m]
        soma_sev[m] += sev[m]
        soma_int[m] += sev[m] / np.where(m, dur, 1)[m]
        np.maximum(dur_max, np.where(m, dur, 0), out=dur_max)

    for t in range(T):
        x = X[t]
        abaixo = np.isfinite(x) & (x < limiar)
        fechar(~abaixo & (dur > 0))
        dur[~abaixo] = 0.0
        sev[~abaixo] = 0.0
        dur[abaixo] += 1.0
        sev[abaixo] += limiar - x[abaixo]
    fechar(dur > 0)

    com = n_ev > 0
    div = np.where(com, n_ev, 1)
    out = {
        "frequencia_ano": np.where(anos > 0, n_ev / np.where(anos > 0, anos, 1), np.nan),
        "duracao_media": np.where(com, soma_dur / div, 0.0),
        "severidade_media": np.where(com, soma_sev / div, 0.0),
        "intensidade_media": np.where(com, soma_int / div, 0.0),
        "duracao_max": dur_max.copy(),
    }
    for c in ("duracao_media", "severidade_media", "intensidade_media", "duracao_max"):
        out[c][anos == 0] = np.nan
    return {c: v[0] for c, v in out.items()} if um else out
