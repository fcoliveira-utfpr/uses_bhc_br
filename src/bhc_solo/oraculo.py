"""Implementação de referência (oráculo) do BHC sequencial mensal.

Thornthwaite & Mather (1955), série histórica (não normal), vetorizada por
pixel, com CAD fixa ou variável no tempo. Serve para auditar a
`agrometeorologiapy` (plan.md, §4.0 e §4.2): código curto, independente e
testado, não otimizado para grade grande.
"""

import numpy as np

__all__ = ["bh_thornthwaite_mather_mensal"]


def _passo(arm_prev, p, etp, cad):
    """Um mês para N pixels. Retorna ARM, ETR, DEF, EXC (mm).

    Pixels com P, ETP ou CAD não finitos recebem NaN nas saídas do mês e
    mantêm o ARM anterior (a contabilidade continua no mês seguinte).
    """
    valido = np.isfinite(p) & np.isfinite(etp) & np.isfinite(cad) & np.isfinite(arm_prev)

    # CAD diminuiu (calendário de culturas): o excesso sai da zona radicular como EXC.
    transf = np.where(valido, np.maximum(arm_prev - cad, 0.0), 0.0)
    arm_ini = arm_prev - transf

    d = p - etp
    arm = np.full_like(arm_prev, np.nan)
    etr = np.full_like(arm_prev, np.nan)
    dfc = np.full_like(arm_prev, np.nan)
    exc = np.full_like(arm_prev, np.nan)

    sem_solo = valido & (cad <= 0.0)
    umido = valido & (cad > 0.0) & (d >= 0.0)
    seco = valido & (cad > 0.0) & (d < 0.0)

    soma = arm_ini[umido] + d[umido]
    arm[umido] = np.minimum(soma, cad[umido])
    exc[umido] = transf[umido] + np.maximum(soma - cad[umido], 0.0)
    etr[umido] = etp[umido]
    dfc[umido] = 0.0

    arm[seco] = arm_ini[seco] * np.exp(d[seco] / cad[seco])
    etr[seco] = p[seco] + (arm_ini[seco] - arm[seco])
    dfc[seco] = etp[seco] - etr[seco]
    exc[seco] = transf[seco]

    arm[sem_solo] = 0.0
    etr[sem_solo] = np.minimum(p[sem_solo], etp[sem_solo])
    exc[sem_solo] = transf[sem_solo] + np.maximum(d[sem_solo], 0.0)
    dfc[sem_solo] = np.maximum(-d[sem_solo], 0.0)

    arm_seguinte = np.where(valido, arm, arm_prev)
    return arm_seguinte, arm, etr, dfc, exc


def bh_thornthwaite_mather_mensal(P, ETP, CAD, arm_inicial=None, spinup_anos=3, tol=0.1, max_iter=20):
    """
    Balanço hídrico climatológico sequencial mensal (Thornthwaite & Mather, 1955).

    Parâmetros
    ----------
    P, ETP : array_like, shape (T,) ou (T, N)
        Precipitação e evapotranspiração potencial mensais (mm).
    CAD : float ou array_like, shape (), (N,) ou (T, N)
        Capacidade de água disponível (mm). (N,) = fixa no tempo; (T, N) =
        mensal (calendário de culturas). CAD = 0 é permitida (afloramento).
    arm_inicial : array_like (N,), opcional
        ARM no fim do mês anterior ao primeiro. Se dado, não há spin-up.
    spinup_anos : int
        Se `arm_inicial` é None: parte de ARM = CAD e repete os primeiros
        `spinup_anos` anos até o ARM do fim do trecho variar menos que `tol`.
    tol : float
        Tolerância (mm) da convergência do spin-up.
    max_iter : int
        Máximo de repetições do spin-up.

    Retorna
    -------
    dict de numpy.ndarray com o shape de P: ARM, ETR, DEF, EXC, ARM_rel, e
    ARM0 (N,): o armazenamento de partida usado (para o fechamento de massa).

    Notas
    -----
    Fechamento: Σ P = Σ ETR + Σ EXC + (ARM_final − ARM0), nos meses válidos.
    Quando a CAD cresce, o ARM é mantido (a camada nova entra seca).
    """
    P = np.asarray(P, dtype=np.float64)
    ETP = np.asarray(ETP, dtype=np.float64)
    escalar = P.ndim == 1
    if escalar:
        P, ETP = P[:, None], ETP[:, None]
    if P.shape != ETP.shape:
        raise ValueError("P e ETP devem ter o mesmo shape.")
    T, N = P.shape
    CAD = np.asarray(CAD, dtype=np.float64)
    if CAD.ndim == 2 and escalar and CAD.shape[0] == T and CAD.shape[1] != N:
        raise ValueError("CAD (T, N) incompatível com P.")
    if CAD.ndim == 1 and escalar and CAD.shape[0] == T:
        CAD = CAD[:, None]
    CAD = np.broadcast_to(CAD, (T, N)) if CAD.ndim < 2 else CAD
    if CAD.shape != (T, N):
        raise ValueError("CAD deve ter shape (), (N,) ou (T, N).")
    if np.any(CAD < 0):
        raise ValueError("CAD não pode ser negativa.")

    if arm_inicial is not None:
        arm = np.broadcast_to(np.asarray(arm_inicial, dtype=np.float64), (N,)).copy()
    else:
        n_spin = min(12 * spinup_anos, T)
        arm = np.where(np.isfinite(CAD[0]), CAD[0], np.nan).copy()
        for _ in range(max_iter):
            arm_ini = arm.copy()
            for t in range(n_spin):
                arm = _passo(arm, P[t], ETP[t], CAD[t])[0]
            if not np.any(np.abs(arm - arm_ini) >= tol):  # NaN conta como convergido
                break
    arm0 = arm.copy()

    ARM, ETR, DEF, EXC = (np.empty((T, N)) for _ in range(4))
    for t in range(T):
        arm, ARM[t], ETR[t], DEF[t], EXC[t] = _passo(arm, P[t], ETP[t], CAD[t])

    with np.errstate(divide="ignore", invalid="ignore"):
        ARM_rel = np.where(CAD > 0, ARM / CAD, np.where(np.isfinite(ARM), 0.0, np.nan))

    saida = {"ARM": ARM, "ETR": ETR, "DEF": DEF, "EXC": EXC, "ARM_rel": ARM_rel}
    if escalar:
        saida = {k: v[:, 0] for k, v in saida.items()}
        saida["ARM0"] = arm0[0]
    else:
        saida["ARM0"] = arm0
    return saida
