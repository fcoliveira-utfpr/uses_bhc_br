# plan.md — Balanço Hídrico Climatológico com CAD do Solo (MapBiomas) e Aplicações Hidrológicas, Ecológicas e Pedológicas

> Projeto GAMBI-TEC · UTFPR Santa Helena
> Versão do plano: 2026-12-09
> Status: planejamento — executar no VS Code, módulo a módulo

---

## 0. Ideia central

O balanço hídrico climatológico (BHC) de Thornthwaite & Mather é quase sempre rodado com **CAD fixa de 100 mm**. A proposta é rodar um **BHC mensal sequencial** (série histórica, não normais) com a CAD derivada das propriedades do solo do **MapBiomas Solo** (textura por camada + profundidade até a rocha), e usar um único "motor" de BHC para alimentar cinco aplicações:

| Nº | Aplicação | Saída do BHC usada | Validação com dados nacionais |
|----|-----------|--------------------|-------------------------------|
| 1 | Recarga de aquíferos | EXC, armazenamento abaixo da zona radicular | RIMAS/SGB, relatório SGB de recargas, CAMELS-BR (vazão de base), GRACE |
| 2 | Seca hidrológica e perenidade de rios | DEF, ARM, EXC, propagação | CAMELS-BR / CABra (vazões ANA) |
| 3 | Vegetação, ecologia e fogo | ETR × DEF (espaço de Stephenson), ARM antecedente | MapBiomas Fogo (Col. 4/5) + uso e cobertura MapBiomas |
| 4 | Lixiviação e fertilidade natural | EXC acumulado | SoilData (pH, V%, Al, CTC) |
| 5 | Escoamento, erosão e deslizamentos | ARM/CAD antecedente (saturação) | IDFTec, inventários de movimentos de massa, CAMELS-BR (cheias) |

Camada transversal: **Índice de Segurança Hídrica (ISH, ANA) e índices de risco climático do MapBiomas** (suscetibilidade a deslizamentos e a inundações, enxurradas e alagamentos). São usados para correlacionar e contextualizar as saídas do BHC (§9A).

Ferramenta: o BHC roda com a biblioteca **`agrometeorologiapy`** (módulo Thornthwaite-Mather). O projeto também audita e, se necessário, corrige a biblioteca (§4).

**Hipótese geral:** a CAD derivada do solo muda materialmente a caracterização de déficits, excedentes e eventos extremos em relação à CAD fixa. Essa diferença (o "tampão edáfico") explica melhor processos hidrológicos, ecológicos e pedológicos observados do que a CAD convencional.

---

## 1. Cenários de CAD

| Cenário | Definição | Papel no estudo |
|---|---|---|
| **C1** | CAD = 100 mm (fixa) | Convenção atual (referência) |
| **C2** | CAD = Σᵢ (θcc,ᵢ − θpmp,ᵢ) · Δzᵢ, integrando até z_ef = min(z_raiz da cultura/classe MapBiomas, profundidade até a rocha); mensal onde há sucessão de safras | Cenário fisicamente consistente (proposto) |
| **C3** | Mesma integral, mas até a profundidade total até a rocha | Teste de artefato: espera-se ETR superestimada e DEF suprimido em solos profundos |

Observações:
- Calcular θcc e θpmp **por camada** (a granulometria do MapBiomas Solo Col. 3 vem em camadas de 10 cm até 100 cm) e integrar. Abaixo de 100 cm, extrapolar a última camada (60–100 cm) e declarar isso como limitação.
- **Calcular a CAD na resolução nativa (30 m) e só depois agregar** para a grade de trabalho. A relação textura → θ não é linear, então agregar a textura antes distorce a CAD.
- No C3, registrar a distribuição da profundidade e se o produto tem teto ou classes (ver tarefa D-02).
- C3 é cenário de controle. Ele **não** deve ser usado como CAD de planta. O armazenamento abaixo das raízes entra no módulo de Recarga (§5) como um segundo reservatório.

---

## 2. A PESQUISAR (antes de fechar o método)

### 2.1 Métodos de cálculo de θcc e θpmp

Critério de escolha: desempenho em solos brasileiros intemperizados (oxídicos, microagregados), insumos disponíveis no MapBiomas (areia, silte, argila, COS e, se houver, densidade) e consistência entre camadas.

| Candidato | Tipo | Insumos | Observação |
|---|---|---|---|
| Tomasella, Hodnett & Rossato (2000) | PTF brasileira, parâmetros de van Genuchten | granulometria (+ MO, Ds em níveis superiores) | Clássica para o Brasil; vários níveis de insumo |
| Ottoni et al. (2018) — HYBRAS | Base + PTFs brasileiras | granulometria, Ds, MO | 445 perfis, 1075 amostras; compara PTFs brasileiras e temperadas |
| Barros & de Jong van Lier (2014) | PTFs brasileiras (revisão/ajuste) | granulometria, Ds | Citadas em Ottoni et al. (2018) |
| PTFs regionais do Sul: Costa et al. (2013, SC); PTFs do centro-sul do RS (Ciência e Agrotecnologia) | PTFs regionais | granulometria, MO, Ds | Bom para o recorte Sul; testar generalização |
| Di Raimo et al. (2022, Cerrado/MT) | PTF regional | granulometria (+ microporosidade) | Referência para o Cerrado |
| Saxton & Rawls (2006) | PTF temperada | areia, argila, MO | Linha de base internacional (esperado pior desempenho) |
| Mapa de TAW do Brasil (Vogel, 2025) | Produto pronto (PTF + SWAP + RF) | — | Usar como comparação/validação externa da CAD calculada |
| θ via van Genuchten com h_cc = −10 kPa vs −33 kPa | Definição de CC | — | **Decidir o potencial da CC**: −10 kPa costuma ser mais adequado em solos tropicais bem drenados; testar os dois |

Tarefas:
- [ ] P-01 Levantar PTFs brasileiras e regionais (Sul) e os insumos exigidos.
- [ ] P-02 Montar base de validação de θcc e θpmp medidos (HYBRAS, SoilData, se tiver retenção).
- [ ] P-03 Comparar PTFs (RMSE, viés, por classe textural e bioma) e escolher a principal e uma alternativa (para incerteza).
- [ ] P-04 Decidir o potencial da CC (−10 vs −33 kPa) e documentar.
- [ ] P-05 Comparar a CAD final (C2, até 1 m) com o mapa de TAW de Vogel (2025) e com Rico Gómez et al. (2023), onde houver sobreposição.

### 2.2 Bases de z_raiz

| Candidato | Tipo | Uso possível |
|---|---|---|
| FAO-56 (Allen et al., 1998), tabela de profundidade efetiva por cultura | Tabela por cultura | Classes agrícolas do MapBiomas (soja, milho, cana, café, pastagem) |
| Canadell et al. (1996); Schenk & Jackson (2002) | Sínteses globais de profundidade de raízes por bioma ou forma de vida | Formações naturais (floresta, savana, campo) |
| Fan et al. (2017) | Profundidade de absorção modelada (~1 km), com controle hidrológico | Mapa contínuo; atenção à crítica de Pierret & Lacombe (2018) |
| Wang-Erlandsson et al. (2016); Stocker et al. (2023) | Capacidade de armazenamento da zona radicular inferida de ET/déficit (S0) | Comparação: S0 "ecológico" × CAD "pedológica" |
| Literatura local de raízes profundas (Amazônia/Cerrado, ex. Nepstad et al., 1994) | Estudos de campo | Faixas plausíveis para floresta e cerrado |

**Abordagem adotada: z_raiz por cultura, não um valor geral para "agricultura".** Usar as classes agrícolas do MapBiomas (Coleção de uso e cobertura + módulo Agricultura) e atribuir a cada uma o z_raiz da cultura (FAO-56 e literatura nacional). Valores de partida, a confirmar na pesquisa:

| Classe MapBiomas (verificar códigos na coleção usada) | z_raiz efetivo de partida (m) | Fonte inicial | Observação |
|---|---|---|---|
| Soja | 0,6–1,0 (típico 0,8) | FAO-56; literatura nacional | Ciclo de verão (out–mar) |
| Milho (se houver classe) / 2ª safra | 0,6–1,0 (típico 0,8) | FAO-56 | Usar o produto "Uso agrícola – 2ª safra" para o calendário |
| Cana-de-açúcar | 1,0–1,5 (típico 1,2) | FAO-56 | Semiperene |
| Arroz | 0,3–0,5 | FAO-56 | Majoritariamente irrigado/inundado no Sul (ver máscara de irrigação) |
| Algodão | 0,8–1,2 | FAO-56 | |
| Café | 1,0–1,5 | FAO-56; literatura nacional | Perene |
| Citros | 1,0–1,5 | FAO-56 | Perene |
| Outras lavouras temporárias | 0,5–0,8 | FAO-56 (média de anuais) | Inclui trigo, feijão, mandioca etc. |
| Outras lavouras perenes | 1,0–1,5 | FAO-56 | |
| Silvicultura (eucalipto, pinus) | 2,0–4,0 | literatura florestal | Raízes profundas |
| Pastagem | 0,5–1,0 | FAO-56 (gramíneas) | Cruzar com o produto de vigor de pastagem (degradada × vigorosa) |
| Mosaico de usos | 0,8 | média ponderada | Classe mista |
| Formação florestal | ≥ 2,0 (sensibilidade até 4–8) | Canadell et al. (1996); Nepstad et al. (1994) | Em C2, limitada pela profundidade até a rocha |
| Formação savânica | ≥ 2,0 | Schenk & Jackson (2002) | |
| Formação campestre / campo alagado | 0,5–1,0 | Schenk & Jackson (2002) | |

**Calendário da sucessão de culturas (BHC mensal):** onde o produto de 2ª safra indicar sucessão (ex. soja → milho safrinha), o z_raiz varia ao longo do ano: soja nos meses de verão, milho na segunda safra e valor reduzido no pousio (ex. 0,3 m, ou o z da cobertura de inverno). A CAD passa a ser **mensal por pixel**. Isso exige que o motor do BHC aceite CAD variável no tempo; ao mudar a CAD, o ARM é recortado pela nova CAD (ver tarefa A-05).

**Irrigação:** pixels do produto "Sistemas de irrigação" do MapBiomas (pivôs etc.) ficam fora das análises de déficit (ou viram um estrato à parte), porque o BHC de sequeiro não representa a lâmina aplicada.

Tarefas:
- [ ] P-06 Montar a tabela z_raiz × classe do MapBiomas (códigos exatos da coleção usada), com fonte e faixa (mín, típico, máx) por cultura.
- [ ] P-07 Usar o uso anual (1985 em diante) para ter z_raiz variável no tempo, o que permite avaliar o efeito das conversões de uso no BHC.
- [ ] P-07b Montar o calendário mensal de z_raiz para as sucessões (1ª/2ª safra) a partir do produto de 2ª safra do MapBiomas e do calendário agrícola (Conab/ZARC).
- [ ] P-07c Aplicar a máscara de irrigação do MapBiomas.
- [ ] P-08 Rodar sensibilidade de C2 a z_raiz (mín, típico, máx).

---

## 3. Dados

| ID | Dado | Fonte | Uso | Observações |
|---|---|---|---|---|
| D-01 | Granulometria por camada (0–100 cm, camadas de 10 cm), textura, pedregosidade, COS (0–30 cm) | MapBiomas Solo (Col. 3; verificar Col. 4) | θcc e θpmp por camada, CAD | 30 m; plataforma, GEE e SoilData |
| D-02 | Profundidade do solo até a rocha | MapBiomas Solo Col. 4 | z_ef (C2), C3 | **Verificar**: unidade, contínuo × classes, teto, incerteza |
| D-03 | Uso e cobertura anual | MapBiomas Col. 9/10 | z_raiz, estratificação | 1985 em diante |
| D-04 | Precipitação e ETo (Penman-Monteith) diárias | BR-DWGD (Xavier et al., 2022), v3.2.3 | Forçante do BHC (agregar para mensal) | 0,1°; 1961-01-01 a 2024-03-20; GEE disponível |
| D-05 | Profundidade até a rocha global | SoilGrids DTB (Shangguan et al., 2017); Pelletier et al. (2016) | Comparação/controle de qualidade de D-02 | 250 m / 1 km |
| D-06 | Vazões diárias + atributos de bacias | CAMELS-BR (Chagas et al., 2020; atualização 2025); CABra (Almagro et al., 2021) | Validação (§5, §6, §9) | CAMELS-BR: 897 bacias, 65 atributos; vazões até 2025 |
| D-07 | Nível d'água em poços de monitoramento | RIMAS/SGB (RIMASWeb) | Validação da recarga (método WTF) | Cerca de 500 poços em 25 aquíferos (2025) |
| D-08 | Estimativas de recarga por aquífero | SGB (2025), relatório de avaliação das recargas nos aquíferos da RIMAS | Validação direta da recarga | Comparar ordem de grandeza e sazonalidade |
| D-09 | Poços (perfil, nível estático, qualidade) | SIAGAS/SGB | Apoio (nível, nitrato) | Qualidade heterogênea |
| D-10 | Água armazenada total (TWS) | GRACE / GRACE-FO | Validação de anomalias de armazenamento (escala grosseira) | ~300 km efetivos; só tendência e sazonalidade |
| D-11 | Área queimada mensal e anual, frequência, ano da última ocorrência | MapBiomas Fogo Col. 4 (1985–2024) / Col. 5 (1985–2025) | Aplicação 3 | Asset GEE em `projects/mapbiomas-public/assets/brazil/fire/...` |
| D-12 | Propriedades químicas pontuais (pH, V%, Al, CTC, MO) | SoilData / FEBR **+ BDSolos (Embrapa)** | Aplicação 4 | Filtrar por profundidade e ano de coleta; harmonizar unidades e métodos analíticos; remover duplicatas entre bases (perfis do BDSolos já incorporados ao SoilData) |
| D-13 | Curvas IDF municipais | IDFTec (próprio) | Aplicação 5 | |
| D-14 | Inventários de movimentos de massa e setorização de risco | SGB (setorização de riscos), CEMADEN, inventários de eventos (ex. RS 2024) | Aplicação 5 | Verificar disponibilidade e formato |
| D-15 | MDE | Copernicus GLO-30 / ANADEM | Declividade, área de contribuição (Aplicação 5) | |
| D-16 | Mapa de TAW do Brasil | Vogel (2025), tese USP | Validação externa da CAD | Verificar acesso ao raster |
| D-17 | Índice de Segurança Hídrica (ISH) | ANA, disponibilizado no MapBiomas (Risco Climático) | Correlação e contexto (§9A) | 5 classes (1 = menos seguro, 5 = mais seguro); dimensões: disponibilidade hídrica, infraestrutura e capacidade de abastecimento, pressão da demanda socioeconômica, vulnerabilidades ambientais e climáticas; **o dado exibido é a projeção da ANA para 2035**; metodologia no metadado do SNIRH (c349dc5a-0c01-4f14-9519-e3340fef2c66) |
| D-18 | Áreas urbanas suscetíveis a deslizamentos (beta) e a inundações, enxurradas e alagamentos (beta) | MapBiomas Risco Climático | Aplicação 5 e §9A | Só áreas urbanas; verificar asset GEE e período |
| D-19 | Agricultura: uso agrícola, uso agrícola 2ª safra, sistemas de irrigação, frequência anual e média de cultivos | MapBiomas Agricultura | z_raiz por cultura, calendário, máscara de irrigação (§2.2) | Verificar classes e período na coleção usada |
| D-20 | Superfície de água anual e mensal, tendência, tempo de permanência; módulo de bacias | MapBiomas Água | Aplicação 2 (seca hidrológica em lagos e reservatórios) | |
| D-21 | Pastagem: condição de vigor, idade | MapBiomas Pastagem | Ajuste do z_raiz de pastagem; estratificação na Aplicação 3 | |
| D-22 | Degradação: fragmentação, borda, frequência de distúrbio | MapBiomas Degradação | Covariáveis da Aplicação 3 | |

Tarefas:
- [ ] D-T1 Baixar a documentação da Col. 4 do MapBiomas Solo e fichar o produto de profundidade (D-02).
- [ ] D-T2 Montar o catálogo de assets GEE (`data/catalog.yaml`).
- [ ] D-T3 Definir recorte: **piloto no oeste do Paraná → Sul (PR, SC, RS) → Brasil** (opcional).
- [ ] D-T4 Definir a grade de trabalho. Sugestão: **1 km** (compromisso entre o clima a 0,1° e o solo a 30 m). Clima reamostrado para 1 km; CAD calculada a 30 m e agregada pela média.

---

## 4. Módulo A — Motor do BHC mensal (núcleo) com `agrometeorologiapy`

### 4.0 Estratégia: usar e auditar a biblioteca

O BHC de produção roda com a função de Thornthwaite-Mather da **`agrometeorologiapy`**. A implementação NumPy de §4.2 é o **oráculo de referência**: um código independente, curto e testado, usado para conferir a biblioteca. Se houver divergência, corrige-se a biblioteca (issue + PR com testes) e publica-se uma nova versão no PyPI.

Auditoria da biblioteca (tarefas):
- [ ] A-00a Ler o módulo de BH da `agrometeorologiapy` e documentar: é **normal** (climatológico, 12 meses) ou **sequencial** (série)? Qual equação usa no mês seco (exponencial de T&M, negativo acumulado tabelado, cossenoidal)? Como inicializa o ARM?
- [ ] A-00b Casos-teste comparando biblioteca × oráculo × planilha de Rolim & Sentelhas: (i) série úmida, (ii) série seca, (iii) CAD = 0, (iv) CAD muito alta (C3, ~10³ mm), (v) P = 0 por vários meses, (vi) NaN no meio da série.
- [ ] A-00c Testar fechamento de massa e invariância ao spin-up.
- [ ] A-00d Testar desempenho em grade (N ~ 10⁵–10⁶ pixels × 760 meses). Se a biblioteca for escalar (laço por ponto), adicionar uma API vetorizada (`numpy`/`numba`) mantendo a interface atual.
- [ ] A-00e Adicionar suporte a **CAD variável no tempo** (necessário para o calendário de z_raiz por cultura, §2.2).
- [ ] A-00f Escrever os testes como `pytest` dentro da própria biblioteca (cobertura dos casos-limite) e registrar no CHANGELOG. Isso também fortalece o histórico de desenvolvimento para a submissão ao JOSS.

### 4.1 Método

Thornthwaite & Mather (1955), sequencial mensal, com ETP = ETo Penman-Monteith (BR-DWGD). Para cada pixel e mês t:

- **Mês úmido** (P − ETP ≥ 0):
  ARMₜ = min(ARMₜ₋₁ + (P − ETP), CAD); EXCₜ = max(ARMₜ₋₁ + (P − ETP) − CAD, 0); ETRₜ = ETP; DEFₜ = 0
- **Mês seco** (P − ETP < 0):
  ARMₜ = ARMₜ₋₁ · exp((P − ETP)/CAD); ETRₜ = P + (ARMₜ₋₁ − ARMₜ); DEFₜ = ETP − ETRₜ; EXCₜ = 0
- **CAD = 0** (afloramento): ARM = 0; ETR = min(P, ETP); EXC = max(P − ETP, 0); DEF = max(ETP − P, 0)
- **Spin-up:** iniciar ARM = CAD e repetir os 3 primeiros anos até estabilizar (|ΔARM| < 0,1 mm).

Saídas mensais por cenário (C1, C2, C3): ARM, ETR, DEF, EXC, ARM/CAD (umidade relativa).

- **CAD variável no tempo** (calendário de culturas): se a CAD diminui de t−1 para t, o ARM é recortado à nova CAD e o excedente vai para EXC (água que sai da zona radicular). Se a CAD aumenta, o ARM é mantido (a nova camada entra seca; hipótese conservadora, a testar).

### 4.2 Implementação de referência — oráculo (NumPy, vetorizado por pixel, CAD fixa ou variável no tempo)

```python
import numpy as np


def bh_thornthwaite_mather_mensal(P, ETP, CAD, spinup_anos=3, tol=0.1, max_iter=20):
    """
    Balanço hídrico climatológico sequencial mensal (Thornthwaite & Mather, 1955).
    Oráculo de referência para auditar a agrometeorologiapy.

    Parâmetros
    ----------
    P, ETP : np.ndarray, shape (T, N)
        Precipitação e evapotranspiração potencial mensais (mm), T meses x N pixels.
    CAD : np.ndarray, shape (N,) ou (T, N)
        Capacidade de água disponível (mm). Shape (N,) = CAD fixa no tempo;
        shape (T, N) = CAD mensal (calendário de culturas). Aceita zeros.
    spinup_anos : int
        Número de anos iniciais repetidos para estabilizar o armazenamento.
    tol : float
        Tolerância (mm) para convergência do spin-up.
    max_iter : int
        Número máximo de repetições do spin-up.

    Retorna
    -------
    dict com arrays (T, N): ARM, ETR, DEF, EXC, ARM_rel
    """
    P = np.asarray(P, dtype=np.float64)
    ETP = np.asarray(ETP, dtype=np.float64)
    CAD = np.asarray(CAD, dtype=np.float64)
    T, N = P.shape
    if CAD.ndim == 1:
        CAD = np.broadcast_to(CAD, (T, N))
    if CAD.shape != (T, N):
        raise ValueError("CAD deve ter shape (N,) ou (T, N).")

    def _passo(arm_prev, p, etp, cad):
        # Ajuste à CAD do mês: se a CAD diminuiu, o excesso sai como EXC
        transf = np.maximum(arm_prev - cad, 0.0)
        arm_prev = arm_prev - transf

        d = p - etp
        arm = np.empty_like(arm_prev)
        etr = np.empty_like(arm_prev)
        dfc = np.zeros_like(arm_prev)
        exc = transf.copy()

        sem_solo = cad <= 0.0
        umido = (d >= 0.0) & ~sem_solo
        seco = (d < 0.0) & ~sem_solo

        # Mês úmido
        soma = arm_prev[umido] + d[umido]
        arm[umido] = np.minimum(soma, cad[umido])
        exc[umido] += np.maximum(soma - cad[umido], 0.0)
        etr[umido] = etp[umido]

        # Mês seco (decaimento exponencial)
        arm[seco] = arm_prev[seco] * np.exp(d[seco] / cad[seco])
        etr[seco] = p[seco] + (arm_prev[seco] - arm[seco])
        dfc[seco] = etp[seco] - etr[seco]

        # Sem solo (afloramento / CAD = 0)
        arm[sem_solo] = 0.0
        etr[sem_solo] = np.minimum(p[sem_solo], etp[sem_solo])
        exc[sem_solo] += np.maximum(d[sem_solo], 0.0)
        dfc[sem_solo] = np.maximum(-d[sem_solo], 0.0)

        return arm, etr, dfc, exc

    # Spin-up
    n_spin = min(12 * spinup_anos, T)
    arm = CAD[0].copy()
    for _ in range(max_iter):
        arm_ini = arm.copy()
        for t in range(n_spin):
            arm, _, _, _ = _passo(arm, P[t], ETP[t], CAD[t])
        if np.nanmax(np.abs(arm - arm_ini)) < tol:
            break

    # Rodada principal
    ARM = np.empty((T, N))
    ETR = np.empty((T, N))
    DEF = np.empty((T, N))
    EXC = np.empty((T, N))
    for t in range(T):
        arm, etr, dfc, exc = _passo(arm, P[t], ETP[t], CAD[t])
        ARM[t], ETR[t], DEF[t], EXC[t] = arm, etr, dfc, exc

    with np.errstate(divide="ignore", invalid="ignore"):
        ARM_rel = np.where(CAD > 0, ARM / CAD, 0.0)

    return {"ARM": ARM, "ETR": ETR, "DEF": DEF, "EXC": EXC, "ARM_rel": ARM_rel}
```

Verificações obrigatórias:
- [ ] A-01 Fechamento do balanço: Σ(P) = Σ(ETR) + Σ(EXC) + ΔARM (erro < 0,01 mm por pixel).
- [ ] A-02 Comparar C1 em pontos-teste com a planilha de Rolim & Sentelhas e com o TerraClimate (que usa a CAD de Wang-Erlandsson a 0,5°).
- [ ] A-03 Rodar a `agrometeorologiapy` e o oráculo nos mesmos dados (pontos do oeste do PR) e exigir diferença < 0,1 mm em ARM, ETR, DEF e EXC; se falhar, abrir issue e corrigir a biblioteca (§4.0).
- [ ] A-05 Testar o caso de CAD variável no tempo (calendário soja → milho 2ª safra → pousio) e conferir o fechamento de massa com o termo de transferência.
- [ ] A-04 Performance: com 1 km no Sul (~5,8×10⁵ km²) e 1961–2024 (~760 meses), processar em blocos (`xarray` + `dask` ou `numba`).

### 4.3 Caracterização de extremos e "tampão edáfico" (base comum)

- Índices padronizados: SPI e SPEI (1, 3, 6, 12 meses); índice padronizado de ARM (SSMI) para C1, C2 e C3.
- Eventos por teoria de corridas (Yevjevich, 1967): limiar em ARM/CAD (ex. < 0,5) ou SSMI < −1, com frequência, duração, severidade e intensidade.
- **Tampão edáfico:** diferença entre eventos meteorológicos (SPEI) e eventos no solo (SSMI, C2), mais a defasagem de propagação (correlação defasada, como em Feng et al., 2024).
- Comparação central: como frequência, duração e severidade mudam entre C1 → C2 → C3 (desenho inspirado na análise de sensibilidade "zona radicular fixa × baseada no solo" do artigo da HESS 25:2009, 2021).

Produtos: mapas de CAD (C2, C3), mapas de ΔDEF, ΔEXC e Δfrequência de eventos (C2 − C1), mapa de defasagem SPEI → SSMI.

---

## 5. Aplicação 1 — Recarga de aquíferos e água subterrânea

**Pergunta:** quanto da variabilidade espacial e temporal da recarga potencial é explicada pela CAD do solo e pela espessura do regolito, além do clima?

**Hipóteses:**
- H1.1 EXC(C2) reproduz melhor a sazonalidade e a magnitude da recarga observada (RIMAS/SGB) do que EXC(C1).
- H1.2 Em regolitos espessos, a recarga chega ao aquífero com atraso e amortecida; em solos rasos sobre basalto (Serra Geral), a resposta é rápida.

**Método:**
1. Recarga potencial = EXC mensal da zona radicular (C2).
2. **Segundo reservatório (regolito abaixo das raízes):** espessura = profundidade até a rocha − z_ef. Usar um reservatório linear S_reg com recarga Rₜ = k · S_reg,ₜ₋₁ e entrada EXCₜ, com k ligado à espessura (sensibilidade) e calibrado pela constante de recessão da vazão de base (CAMELS-BR).
3. Separação de escoamento: parte do EXC vira escoamento superficial. Opção simples: coeficiente por declividade e textura, ou SCS-CN mensal aproximado (como no método de recarga espacial de Santarosa et al., 2021).
4. Mapear a recarga média anual, a sazonalidade (mês de pico), os anos com recarga quase nula e as tendências (Mann-Kendall + Sen, com séries do BR-DWGD, não TerraClimate).

**Validação:**
- RIMAS: recarga observada pelo método de flutuação do nível (WTF; Healy & Cook, 2002) com rendimento específico da literatura → comparar com R mensal modelada (correlação, defasagem, viés).
- Relatório SGB (2025) de recargas nos aquíferos da RIMAS → comparação por aquífero.
- CAMELS-BR: vazão de base anual (filtro de Eckhardt, 2005) × recarga média da bacia.
- GRACE: anomalia de TWS × anomalia de (ARM + S_reg), na escala de grandes bacias.
- Estudos regionais: Guarani (Melo et al., 2015; Wendland et al., 2015; Santarosa et al., 2021) e Serra Geral (C. R. Géoscience, 2019).

**Produtos:** mapa de recarga potencial (C1 × C2), mapa de tempo de resposta, zonas críticas de recarga (alto EXC + solo arenoso/raso = alta recarga e alta vulnerabilidade).

Tarefas:
- [ ] R-01 Baixar poços RIMAS do Sul (Serra Geral, Guarani, Caiuá) com séries ≥ 5 anos.
- [ ] R-02 Implementar o método WTF e estimar a recarga observada.
- [ ] R-03 Implementar o reservatório do regolito e calibrar k com a recessão (CAMELS-BR).
- [ ] R-04 Comparar C1 × C2 × C3 contra a recarga observada.
- [ ] R-05 Mapa final de recarga potencial no Sul e conexão com o projeto Recursos Hídricos do Oeste do PR (Fase II).

**Artigo-alvo (sugestão):** Journal of Hydrology: Regional Studies ou Hydrogeology Journal.

---

## 6. Aplicação 2 — Seca hidrológica e perenidade de rios

**Pergunta:** a CAD do solo e a espessura do regolito explicam a resistência das bacias à seca hidrológica (vazões mínimas, vazão de base, duração das secas) melhor do que o clima sozinho?

**Hipóteses:**
- H2.1 Bacias com maior CAD média (C2) e regolito mais espesso têm maior BFI, Q90/Q95 específicas mais altas e secas hidrológicas mais curtas.
- H2.2 A defasagem SPEI → SSMI → EXC → vazão aumenta com a CAD e a espessura do regolito.

**Método:**
1. Agregar as saídas do BHC (C1, C2, C3) por bacia CAMELS-BR/CABra.
2. Assinaturas hidrológicas: BFI (Eckhardt, 2005), Q90/Q95 específicas, constante de recessão, sazonalidade.
3. Secas hidrológicas: limiar variável mensal (Q80 do mês), com duração, déficit e frequência (Van Loon, 2015; Tallaksen & Van Lanen, 2004).
4. Propagação: correlação defasada e tempo de resposta SPEI-n × SSMI × anomalia de vazão.
5. Modelos explicativos: regressão/RF + SHAP com variáveis climáticas (P, ETo, índice de aridez) × variáveis do BHC com solo (CAD C2, espessura do regolito, EXC médio). Comparar o ganho de explicação ao incluir o solo.
6. Contexto nacional: comparar padrões com Gesualdo et al. (secas compostas no Brasil) e com a tese de Chagas (2023).
7. **MapBiomas Água:** usar a superfície de água mensal e a tendência da superfície de água (lagos, reservatórios, várzeas) como segundo indicador de seca hidrológica, independente das vazões. Testar se a retração da superfície de água acompanha a defasagem SSMI → EXC → recarga, e se é mais rápida em bacias de CAD baixa e solo raso.

**Validação:** desempenho fora da amostra (validação cruzada espacial por região hidrográfica).

**Produtos:** mapa de "perenidade potencial" (resistência à seca hidrológica), ranking das bacias mais vulneráveis no Sul e relação com outorga e abastecimento.

Tarefas:
- [ ] H-01 Selecionar bacias CAMELS-BR do Sul com baixa intervenção humana (índice de perturbação).
- [ ] H-02 Calcular assinaturas e eventos de seca hidrológica.
- [ ] H-03 Agregar BHC (C1, C2, C3) por bacia e rodar os modelos explicativos.
- [ ] H-04 Análise de propagação (defasagens).

**Artigo-alvo (sugestão):** Hydrology and Earth System Sciences ou Journal of Hydrology.

---

## 7. Aplicação 3 — Vegetação, ecologia e fogo (MapBiomas Fogo)

**Perguntas:**
- 3a. O espaço ETR × DEF (Stephenson, 1990, 1998) calculado com CAD do solo (C2) discrimina melhor as formações naturais do MapBiomas (floresta, savana, campo) do que com CAD fixa (C1)?
- 3b. O déficit e a umidade do solo antecedentes (C2) explicam a área queimada, a frequência e a sazonalidade do fogo (MapBiomas Fogo), e onde essa relação é suprimida pela ocupação humana?
- 3c. As camadas do BHC podem servir de covariáveis auxiliares para mapeamento e treino (fogo e formações naturais)?

**Hipóteses:**
- H3.1 A CAD do solo melhora a separação de formações naturais no espaço ETR × DEF, sobretudo em ecótonos (Cerrado–Mata Atlântica, campos do Sul) e sobre solos rasos e arenosos.
- H3.2 O DEF acumulado da estação seca e o ARM/CAD dos meses anteriores (C2) explicam a área queimada anual melhor que a chuva ou o DEF(C1). A relação é mais forte em paisagens com pouca ocupação humana (consistente com o artigo da Communications Earth & Environment, 2024, sobre o Cerrado).
- H3.3 Áreas de baixa CAD (solos rasos/arenosos) têm maior frequência de fogo e menor tempo desde a última ocorrência, sob o mesmo clima.

**Método:**
1. **Espaço de Stephenson:** amostragem estratificada de pixels de formações naturais estáveis (MapBiomas, classe constante 1985–2024). Classificador (RF/LDA) com ETR e DEF de C1 × C2 × C3, comparando acurácia, kappa e importância. Diagrama ETR × DEF por formação.
2. **Fogo — modelo explicativo:** unidade = célula de 1 km × ano (ou mês). Resposta = fração queimada (MapBiomas Fogo, área queimada mensal e anual). Preditores:
   - DEF acumulado da estação seca, ARM/CAD dos meses −1 a −3, SPEI-3;
   - CAD (C2), textura, profundidade;
   - uso e cobertura, fração antrópica da paisagem, distância de estradas;
   - interação clima × ocupação humana.
   Modelo: GAM ou RF/XGBoost + SHAP, com validação cruzada espaço-temporal (blocos por ano e região).
3. **Frequência de fogo** (produto de frequência 1985–2024) × CAD e DEF médio, por bioma.
4. **Sazonalidade:** mês de pico do fogo (área queimada mensal) × mês de mínimo ARM/CAD.
5. **Apoio ao treino e mapeamento (3c):**
   - testar ARM/CAD e DEF mensais como covariáveis auxiliares de classificadores de área queimada, como camada de contexto ou probabilidade a priori, para reduzir comissão em meses úmidos;
   - estratificação de amostras de treino por regime hídrico do solo;
   - checagem de consistência: cicatrizes mapeadas em meses com ARM/CAD alto e DEF ≈ 0 viram candidatas a revisão (possíveis erros de comissão), a discutir com a equipe do MapBiomas Fogo.

**Validação:** métricas fora da amostra e comparação com a relação seca–área queimada por bioma da literatura.

**Produtos:** diagramas ETR × DEF por formação, mapa de "suscetibilidade hidroedáfica ao fogo" e nota técnica com proposta de covariáveis para o MapBiomas.

Tarefas:
- [ ] F-01 Extrair do GEE a área queimada mensal e anual, a frequência e o ano da última ocorrência (Col. 4/5) agregados a 1 km.
- [ ] F-02 Montar a máscara de formações naturais estáveis.
- [ ] F-03 Análise do espaço de Stephenson (C1 × C2 × C3).
- [ ] F-04 Modelo explicativo de área queimada com interação clima × ocupação humana.
- [ ] F-05 Protótipo de covariáveis do BHC para classificação de fogo (experimento controlado em um tile do Cerrado).

**Artigo-alvo (sugestão):** Fire Ecology, Agricultural and Forest Meteorology ou Remote Sensing of Environment (para a parte 3c).

---

## 8. Aplicação 4 — Lixiviação e fertilidade natural

**Pergunta:** o EXC acumulado (drenagem profunda) explica a química do solo (pH, V%, Al, CTC) melhor do que a chuva anual ou o P − ETP, e existe um **limiar** de EXC para a transição de solos eutróficos para distróficos/álicos no Sul?

Contexto: o EXC acumulado é drenagem profunda, ou seja, o motor da lixiviação de bases e do intemperismo. É a hipótese 1 do projeto de fertilidade do Sul, só que com uma variável física em vez da chuva anual: mais EXC ao longo do ano significa menos V%, mais Al e CTC dominada por argila de baixa atividade. Isso também vale para o risco de lixiviação de nitrato e de agroquímicos. Excesso concentrado em solo arenoso e raso é a pior combinação.

**Hipóteses:**
- H4.1 EXC médio anual (C2) tem relação não linear (com limiar) com pH e V%, em analogia ao limiar P = PET de Slessarev et al. (2016).
- H4.2 Com o mesmo EXC, solos arenosos e rasos (CAD baixa) têm menor V% e maior Al do que argilosos profundos.
- H4.3 O EXC com CAD do solo (C2) explica mais variância que o EXC(C1) e que a chuva anual.

**Método:**
1. Base pontual **SoilData/FEBR + BDSolos (Embrapa)** (0–20 cm e subsuperfície), estratificada por uso (nativo × agrícola) e ano de coleta, alinhando com o projeto de fertilidade. O BDSolos entra para ampliar os perfis com análise química completa (pH, SB, V%, Al, m%, CTC) e classificação SiBCS. É preciso deduplicar os perfis que já estão no SoilData e harmonizar métodos (pH em água × CaCl₂; extratores).
2. Preditores: EXC médio anual e EXC acumulado da série (C1, C2), P anual, P − ETP, índice hídrico de Thornthwaite, textura, profundidade, material de origem (geologia), relevo.
3. Modelos: regressão segmentada/GAM para detectar limiar; RF/XGBoost + SHAP para importância. Comparar EXC(C2) × EXC(C1) × P × (P − ETP).
4. **Risco de lixiviação (nitrato/agroquímicos):** índice = f(EXC sazonal, CAD, fração de areia, profundidade, uso agrícola). Para agroquímicos, combinar com GUS (Gustafson, 1989) de moléculas típicas de soja e milho. Validar qualitativamente com nitrato em poços (SIAGAS/RIMAS, onde houver).

**Cuidados:** a química atual reflete calagem e adubação. Por isso a estratificação nativo × agrícola é obrigatória; usar os nativos para a relação "natural".

**Produtos:** curva EXC × V% (e pH) com limiar, mapa de propensão natural à lixiviação no Sul e mapa de risco de lixiviação de nitrato e agroquímicos.

Tarefas:
- [ ] L-01 Extrair os pontos do SoilData e do BDSolos com pH, V%, Al e CTC no Sul; deduplicar, harmonizar métodos e fazer o controle de qualidade.
- [ ] L-02 Associar as saídas do BHC (C1, C2) aos pontos.
- [ ] L-03 Ajustar os modelos de limiar e importância.
- [ ] L-04 Construir o índice de risco de lixiviação e validar com nitrato em poços.
- [ ] L-05 Integrar ao projeto "controles climáticos e texturais da fertilidade natural dos solos do Sul".

**Artigo-alvo (sugestão):** Geoderma ou Geoderma Regional.

---

## 9. Aplicação 5 — Escoamento, erosão e deslizamentos

**Pergunta:** a umidade antecedente do solo (ARM/CAD), calculada com a CAD do solo, melhora a explicação de cheias, erosão e deslizamentos associados a chuvas extremas?

Contexto: um solo raso enche rápido. Chuva extrema (IDFTec) caindo sobre um solo com ARM perto da CAD gera escoamento por saturação. Os modelos de estabilidade de encosta usam justamente profundidade do solo e saturação. O balanço hídrico diário daria a condição antecedente: a mesma chuva de 80 mm é inofensiva com o solo seco e perigosa com ele cheio.

**Nota de escala temporal:** o núcleo do projeto é **mensal**. Aqui o mensal serve como **condição antecedente sazonal** (ARM/CAD do mês anterior ao evento). Para eventos individuais, prever uma extensão com **BHC diário** (BR-DWGD diário) neste módulo.

**Hipóteses:**
- H5.1 Os eventos de cheia e deslizamento concentram-se em meses com ARM/CAD(C2) alto. Isso é coerente com Chagas (2023): fora do Sul/Sudeste, as cheias se alinham ao pico de umidade do solo.
- H5.2 Solos rasos (profundidade até a rocha pequena) atingem saturação com menos chuva acumulada; o limiar de chuva crítica cai com a profundidade.

**Método:**
1. **Cheias:** sazonalidade das cheias (CAMELS-BR) × sazonalidade de ARM/CAD (C1 × C2) e × sazonalidade das chuvas intensas (IDFTec). Medir qual alinha melhor (estatística circular).
2. **Erosão:** fator K (Wischmeier & Smith, 1978) com textura e COS do MapBiomas × erosividade dos extremos (IDFTec) × probabilidade de solo saturado (ARM/CAD). Gerar um índice de risco de erosão por evento.
3. **Deslizamentos:** SHALSTAB (Montgomery & Dietrich, 1994) com espessura do solo do MapBiomas (em vez de espessura constante) e MDE. Chuva crítica por pixel comparada com a chuva dos eventos e a umidade antecedente (diário). Validar com inventários (SGB/CEMADEN; ex. eventos de 2024 no RS). Referência para espessura variável: Lanni et al. (2012).

4. **Comparação com o MapBiomas Risco Climático:** cruzar as áreas urbanas suscetíveis a deslizamentos (beta) e a inundações, enxurradas e alagamentos (beta) com (a) a chuva crítica do SHALSTAB com espessura MapBiomas, (b) a frequência de meses com ARM/CAD ≥ 0,9 (C2) e (c) a profundidade até a rocha. Medir concordância (AUC, tabelas de contingência). Divergências apontam onde o solo e a umidade antecedente acrescentam informação aos mapas de suscetibilidade.

**Produtos:** mapa de chuva crítica com espessura real do solo, calendário de risco (meses com ARM/CAD alto × chuvas extremas) e índice de risco de erosão por evento.

Tarefas:
- [ ] E-01 Levantar inventários de movimentos de massa no Sul (SGB, CEMADEN, artigos do evento de 2024 no RS).
- [ ] E-02 Implementar BHC diário (extensão do núcleo) para as áreas com inventário.
- [ ] E-03 Rodar SHALSTAB com espessura constante × espessura MapBiomas e comparar (AUC, curvas de sucesso).
- [ ] E-04 Análise de sazonalidade das cheias × ARM/CAD.
- [ ] E-05 Índice de risco de erosão por evento.

**Artigo-alvo (sugestão):** Natural Hazards and Earth System Sciences ou Landslides.

---

## 9A. Integração com o ISH (ANA) e os índices de risco climático do MapBiomas

**Pergunta:** os indicadores físicos do BHC com CAD do solo (recarga, resistência à seca no solo, perenidade, saturação antecedente) explicam a classe do ISH e a suscetibilidade mapeada? Onde eles divergem, o ISH estaria subestimando a vulnerabilidade de origem edáfica?

**Cuidados de interpretação:**
- O ISH exibido no MapBiomas é a **projeção da ANA para 2035** e mistura dimensões físicas e socioeconômicas (infraestrutura, demanda). A comparação é **estrutural (espacial)**, não temporal.
- Correlacionar sobretudo com as dimensões físicas (disponibilidade hídrica, vulnerabilidades ambientais e climáticas), se a ANA disponibilizar as dimensões separadas (verificar no metadado do SNIRH).
- Unidade de análise: a do ISH (verificar se é ottobacia ou município). Agregar as saídas do BHC nessa unidade.

**Método:**
1. Indicadores do BHC por unidade: CAD média (C2), DEF anual, frequência e duração de eventos de seca no solo (SSMI, C2), recarga potencial, defasagem SPEI → SSMI, fração de meses com ARM/CAD ≥ 0,9.
2. Associação com a classe do ISH (1–5): correlação de Spearman, regressão ordinal e RF + SHAP com variáveis do BHC × variáveis climáticas puras (P, ETo, aridez), para medir o ganho de explicação trazido pelo solo.
3. Contraste C1 × C2: verificar se o BHC com CAD fixa (C1) correlaciona com o ISH de forma diferente do BHC com CAD do solo (C2).
4. Mapa de discordância: unidades com ISH alto (seguro) mas tampão edáfico baixo (solo raso/arenoso, recarga baixa), candidatas a revisão de vulnerabilidade.
5. Cruzar com os mapas de suscetibilidade a deslizamentos e inundações (Aplicação 5) para identificar sobreposição de baixa segurança hídrica e alto risco hidrogeológico, como a própria página do ISH destaca.

Tarefas:
- [ ] I-01 Obter o ISH (plataforma MapBiomas, GEE ou SNIRH) e a documentação metodológica da ANA; identificar a unidade espacial e se as dimensões estão disponíveis separadamente.
- [ ] I-02 Agregar os indicadores do BHC (C1, C2) na unidade do ISH.
- [ ] I-03 Rodar as associações (Spearman, ordinal, RF + SHAP) e o mapa de discordância.
- [ ] I-04 Cruzar com os mapas de risco climático do MapBiomas.

---

## 10. Estrutura do repositório

```
bhc-solo/
├── plan.md
├── README.md
├── environment.yml
├── data/
│   ├── catalog.yaml            # assets GEE e fontes externas
│   ├── raw/                    # não versionar
│   └── processed/
├── src/bhc_solo/
│   ├── __init__.py
│   ├── io_gee.py               # extração GEE (BR-DWGD, MapBiomas Solo/Uso/Fogo)
│   ├── ptf.py                  # PTFs (Tomasella, HYBRAS, Saxton & Rawls, regionais)
│   ├── cad.py                  # CAD por camada, z_ef, cenários C1-C3, agregação 30 m → 1 km
│   ├── zraiz.py                # z_raiz por cultura MapBiomas + calendário 1ª/2ª safra + máscara de irrigação
│   ├── balanco.py              # wrapper da agrometeorologiapy (TM mensal) + diário (extensão)
│   ├── oraculo.py              # implementação de referência (§4.2) para auditoria
│   ├── ish_risco.py            # agregação por unidade do ISH, associações, mapa de discordância
│   ├── indices.py              # SPI, SPEI, SSMI, eventos (teoria de corridas)
│   ├── recarga.py              # reservatório do regolito, WTF
│   ├── hidrologia.py           # BFI, Q90/Q95, secas hidrológicas, propagação
│   ├── fogo.py                 # agregação MapBiomas Fogo, modelos
│   ├── lixiviacao.py           # limiar EXC × química, índice de risco
│   └── encostas.py             # SHALSTAB, fator K, erosividade
├── notebooks/
│   ├── 00_exploracao_dados.ipynb
│   ├── 01_ptf_comparacao.ipynb
│   ├── 02_cad_cenarios.ipynb
│   ├── 03_bhc_piloto_oeste_pr.ipynb
│   ├── 10_recarga.ipynb
│   ├── 20_seca_hidrologica.ipynb
│   ├── 30_fogo_vegetacao.ipynb
│   ├── 40_lixiviacao.ipynb
│   └── 50_encostas.ipynb
├── tests/
│   ├── test_balanco.py         # fechamento de massa, casos-limite (CAD=0, P=0, CAD variável)
│   └── test_agrometeorologiapy_vs_oraculo.py  # auditoria da biblioteca
└── outputs/
    ├── figuras/
    └── rasters/
```

---

## 11. Fases de execução (ordem, sem prazos)

1. **Fase 0 — Pesquisa e dados:** §2 (P-01 a P-08) e §3 (D-T1 a D-T4).
2. **Fase 1 — Núcleo:** auditoria e ajuste da `agrometeorologiapy` (A-00a a A-00f), CAD C1–C3 com z_raiz por cultura + BHC mensal no piloto (oeste do PR), com testes A-01 a A-05.
3. **Fase 2 — Extremos e tampão edáfico (§4.3):** primeiro artigo ("framework": CAD do solo × CAD fixa na caracterização de déficits e extremos).
4. **Fase 3 — Escala Sul:** rodar o BHC para PR, SC e RS.
5. **Fase 4 — Aplicações em paralelo:** 1 (Recarga) e 4 (Lixiviação) primeiro, por usarem diretamente a profundidade e o EXC; depois 2, 3, 5 e a integração com ISH e risco (§9A).
6. **Fase 5 — Extensão diária:** para o módulo 5 e, se útil, para a seca agrícola.

---

## 12. Riscos e cuidados

| Risco | Mitigação |
|---|---|
| Circularidade: mapas do MapBiomas Solo usam covariáveis climáticas | Nas aplicações em que o solo é **preditor** (1, 2, 3, 5) o risco é baixo. Em 4, usar dados **pontuais** (SoilData) como resposta, nunca mapas |
| Textura só até 100 cm | Extrapolar a última camada; sensibilidade; declarar limitação |
| Incerteza das PTFs | Rodar com PTF principal + alternativa; propagar a incerteza para CAD e DEF |
| Incompatibilidade de escala (clima 0,1° × solo 30 m) | Grade de 1 km; CAD agregada após o cálculo; declarar que a variabilidade climática é sub-resolvida |
| TerraClimate para tendências | Não usar TerraClimate para tendências (a própria documentação desaconselha); usar BR-DWGD |
| Química do solo afetada por manejo | Estratificar nativo × agrícola; usar ano de coleta |
| C3 é irrealista para plantas | Usar só como controle; armazenamento profundo entra no reservatório do regolito |
| BHC mensal não captura eventos | Extensão diária no módulo 5 |

---

## 13. Possíveis produtos e artigos

1. **Framework:** "Soil-informed water-holding capacity reshapes climatological water deficits and drought extremes in southern Brazil" (C1 × C2 × C3; tampão edáfico).
2. **Recarga:** recarga potencial com CAD do solo e reservatório do regolito validada com RIMAS.
3. **Seca hidrológica:** controles edáficos da perenidade dos rios (CAMELS-BR).
4. **Fogo e vegetação:** espaço ETR × DEF com CAD do solo e controles hidroedáficos do fogo (MapBiomas Fogo).
5. **Lixiviação:** limiar de EXC para a fertilidade natural dos solos do Sul.
6. **Encostas:** espessura real do solo e umidade antecedente na suscetibilidade a deslizamentos.
7. **Dados:** camadas de BHC (C1/C2/C3) para o Sul, publicadas como dataset (Zenodo/Mendeley Data) e na plataforma GAMBITEC Data.

---

## 14. Referências

### 14.1 Balanço hídrico, CAD e mapeamento

- Thornthwaite, C. W. (1948). An approach toward a rational classification of climate. *Geographical Review*, 38(1), 55–94. https://doi.org/10.2307/210739
- Thornthwaite, C. W.; Mather, J. R. (1955). *The water balance*. Publications in Climatology, 8(1). Drexel Institute of Technology.
- Allen, R. G.; Pereira, L. S.; Raes, D.; Smith, M. (1998). *Crop evapotranspiration: guidelines for computing crop water requirements*. FAO Irrigation and Drainage Paper 56.
- Sentelhas, P. C. (2008). Water deficit and water surplus maps for Brazil, based on FAO Penman-Monteith potential evapotranspiration. *Ambiente e Água*. https://consensus.app/papers/details/w:2c9f2b70-8689-48b3-befe-236ff3152a93/
- Castro, F. S. et al. (2016). Interpolation of water balance parameters considering different soil water holding capacity. *Nucleus*. https://consensus.app/papers/details/w:e540dd93-848f-4989-b0ce-aa46b42eab91/
- Rico Gómez, A. M. et al. (2023). Digital mapping of the soil available water capacity: tool for the resilience of agricultural systems to climate change. *Science of the Total Environment*. https://consensus.app/papers/details/w:bb29bc5a-4681-4eac-9810-7a00a3aa3cc1/
- Vogel, L. G. (2025). *The Brazilian Soil Available Water (TAW) acquired by remote sensing and machine learning techniques*. Tese, Universidade de São Paulo. https://consensus.app/papers/details/w:cb99cf24-219f-4260-a131-d7527388bc04/
- Vogel, L. G. et al. (2025). High-resolution digital mapping of soil water availability of Brazilian Northeast. INPE. https://consensus.app/papers/details/w:25db3aff-a678-4f55-9185-0db69df5a1c2/
- Aparecido, L. E. O. et al. (2021). Soil water seasonal and spatial variability in Northeast Brazil. *Environment, Development and Sustainability*. https://consensus.app/papers/details/w:ff396888-0279-4622-81d9-1f221e684e31/
- Ferreira, F. L. V. et al. (2023). Spatial–temporal variability of climatic water balance in the Brazilian Savannah region river basins. *Water*. https://consensus.app/papers/details/w:e6e67ddb-8941-40e0-83c6-9b70095e5610/
- Abatzoglou, J. T.; Dobrowski, S. Z.; Parks, S. A.; Hegewisch, K. C. (2018). TerraClimate, a high-resolution global dataset of monthly climate and climatic water balance from 1958–2015. *Scientific Data*, 5, 170191. https://doi.org/10.1038/sdata.2017.191
- Wang-Erlandsson, L. et al. (2016). Global root zone storage capacity from satellite-based evaporation. *Hydrology and Earth System Sciences*, 20, 1459–1481. https://doi.org/10.5194/hess-20-1459-2016
- Stocker, B. D. et al. (2023). Global patterns of water storage in the rooting zones of vegetation. *Nature Geoscience*, 16, 250–256. https://doi.org/10.1038/s41561-023-01125-2

### 14.2 Solo como controle da seca (agrícola × meteorológica)

- HESS (2021). Características de estresse de umidade do solo × capacidade de armazenamento da zona radicular (modelo TRAIN, 1 km, 1989–2018; sensibilidade zona radicular fixa × baseada no solo). *Hydrology and Earth System Sciences*, 25, 2009–2025. https://doi.org/10.5194/hess-25-2009-2021
- Łabędzki, L. et al. (2017). Impact of meteorological drought on crop water deficit and crop yield reduction in Polish agriculture. *Journal of Water and Land Development*. https://consensus.app/papers/details/w:a235aef4-1cc8-4528-941b-9a3c91ca5c00/
- Zhang, Y. et al. (2025). Studying the impacts of land use types and soil textures on agricultural drought in Ziya river basin using SWDI. *Scientific Reports*. https://consensus.app/papers/details/w:61721431-7ab2-41d7-b675-5e3b8eb8bbe4/
- Feng, K. et al. (2024). Propagation dynamics from meteorological to agricultural drought in Northwestern China: key influencing factors. *Agronomy*. https://consensus.app/papers/details/w:e5c35632-d49e-4816-9a45-de826f59e6c3/
- Samantaray, A. K. et al. (2025). Plant and soil characteristics as key predictors for future agricultural drought. *Environmental Research Letters*. https://consensus.app/papers/details/w:0c3e7bfe-8a14-40e3-91c4-338ac4b928ed/
- Lovino, M. A. et al. (2024). The prevalent life cycle of agricultural flash droughts. *npj Climate and Atmospheric Science*. https://consensus.app/papers/details/w:c3522b35-3dbb-4734-829e-8b5cd0b188b5/
- Sjulgård, H. et al. (2025). Earth observation reveals reduced winter wheat growth and the importance of plant available water during drought. *Biogeosciences*. https://consensus.app/papers/details/w:442bbe23-6276-4ab0-95c6-88ea431a61a4/
- Hoylman, Z. et al. (2024). Optimizing drought assessment for soil moisture deficits. *Water Resources Research*. https://consensus.app/papers/details/w:866185e0-3c8a-473a-a140-435ca5be9856/
- Narasimhan, B.; Srinivasan, R. (2005). Development and evaluation of Soil Moisture Deficit Index (SMDI) and Evapotranspiration Deficit Index (ETDI) for agricultural drought monitoring. *Agricultural and Forest Meteorology*.
- McKee, T. B.; Doesken, N. J.; Kleist, J. (1993). The relationship of drought frequency and duration to time scales. *8th Conference on Applied Climatology*, AMS.
- Vicente-Serrano, S. M.; Beguería, S.; López-Moreno, J. I. (2010). A multiscalar drought index sensitive to global warming: the SPEI. *Journal of Climate*, 23, 1696–1718.
- Yevjevich, V. (1967). *An objective approach to definitions and investigations of continental hydrologic droughts*. Hydrology Papers 23, Colorado State University.

### 14.3 PTFs (θcc, θpmp) e propriedades do solo

- Tomasella, J.; Hodnett, M. G.; Rossato, L. (2000). Pedotransfer functions for the estimation of soil water retention in Brazilian soils. *Soil Science Society of America Journal*, 64, 327–338.
- Ottoni, M. V. et al. (2018). Hydrophysical Database for Brazilian Soils (HYBRAS) and pedotransfer functions for water retention. *Vadose Zone Journal*.
- Barros, A. H. C.; de Jong van Lier, Q. (2014). Pedotransfer functions for Brazilian soils. In: *Application of Soil Physics in Environmental Analyses*. Springer.
- Costa, A. et al. (2013). Pedotransfer functions to estimate retention and availability of water in soils of the State of Santa Catarina, Brazil. *Revista Brasileira de Ciência do Solo*, 37(4), 889–910. https://doi.org/10.1590/S0100-06832013000400007
- Di Raimo, L. A. D. L. et al. (2022). Pedotransfer functions for predicting soil-water retention under Brazilian Cerrado. *Pesquisa Agropecuária Brasileira*, 57, e02474. https://doi.org/10.1590/S1678-3921.pab2022.v57.02474
- PTFs para diferentes classes de solo do centro-sul do Rio Grande do Sul. *Ciência e Agrotecnologia*. https://scielo.br/j/cagro/a/vLwjHS5kQ4GKVBTgd6FyjCQ/
- Saxton, K. E.; Rawls, W. J. (2006). Soil water characteristic estimates by texture and organic matter for hydrologic solutions. *Soil Science Society of America Journal*, 70, 1569–1578.
- van Genuchten, M. Th. (1980). A closed-form equation for predicting the hydraulic conductivity of unsaturated soils. *Soil Science Society of America Journal*, 44, 892–898.
- MapBiomas (2025). Factsheet MapBiomas Solo Coleção 3 (granulometria até 100 cm em camadas de 10 cm; pedregosidade; textura; COS). https://brasil.mapbiomas.org/wp-content/uploads/sites/4/2025/12/Factsheet_Solo_Colecao3_05.12_v2.pdf
- MapBiomas. ATBD MapBiomas Solo. https://doi.org/10.58053/MapBiomas/OUQCLO
- Shangguan, W.; Hengl, T.; Mendes de Jesus, J.; Yuan, H.; Dai, Y. (2017). Mapping the global depth to bedrock for land surface modeling. *Journal of Advances in Modeling Earth Systems*, 9(1), 65–88. https://doi.org/10.1002/2016MS000686
- Pelletier, J. D. et al. (2016). Global 1-km gridded thickness of soil, regolith, and sedimentary deposit layers. ORNL DAAC. https://doi.org/10.3334/ORNLDAAC/1304

### 14.4 Profundidade de raízes

- Fan, Y.; Miguez-Macho, G.; Jobbágy, E. G.; Jackson, R. B.; Otero-Casal, C. (2017). Hydrologic regulation of plant rooting depth. *PNAS*, 114(40), 10572–10577.
- Pierret, A.; Lacombe, G. (2018). Hydrologic regulation of plant rooting depth: breakthrough or observational conundrum? *PNAS*, 115(12), E2669–E2670. https://doi.org/10.1073/pnas.1801721115
- Canadell, J. et al. (1996). Maximum rooting depth of vegetation types at the global scale. *Oecologia*, 108, 583–595.
- Schenk, H. J.; Jackson, R. B. (2002). The global biogeography of roots. *Ecological Monographs*, 72(3), 311–328.
- Nepstad, D. C. et al. (1994). The role of deep roots in the hydrological and carbon cycles of Amazonian forests and pastures. *Nature*, 372, 666–669.

### 14.5 Clima (forçante)

- Xavier, A. C.; Scanlon, B. R.; King, C. W.; Alves, A. I. (2022). New improved Brazilian daily weather gridded data (1961–2020). *International Journal of Climatology*, 42(16), 8390–8404. https://doi.org/10.1002/joc.7731
- BR-DWGD — página e notas de versão (v3.2.3, até 2024-03-20). https://sites.google.com/site/alexandrecandidoxavierufes/brazilian-daily-weather-gridded-data

### 14.6 Recarga e água subterrânea

- Healy, R. W.; Cook, P. G. (2002). Using groundwater levels to estimate recharge. *Hydrogeology Journal*, 10, 91–109.
- Santarosa, L. V. et al. (2021). Assessment of groundwater recharge along the Guarani aquifer system outcrop zone in São Paulo State (Brazil). *Environmental Earth Sciences*, 80, 95. https://doi.org/10.1007/s12665-021-09382-3
- Melo, D. C. D. et al. (2015). Estimate of groundwater recharge based on water balance in the unsaturated soil zone. *Revista Brasileira de Ciência do Solo*, 39(5), 1335–1343.
- Wendland, E.; Gomes, L. H.; Troeger, U. (2015). Recharge contribution to the Guarani Aquifer System estimated from the water balance method in a representative watershed. *Anais da Academia Brasileira de Ciências*.
- Recarga em bacias sobre o Sistema Aquífero Serra Geral (Paraná) por diferentes métodos. *Comptes Rendus Géoscience* (2019). https://doi.org/10.1016/j.crte.2019.06.001
- Souza, E. et al. Spatial and temporal potential groundwater recharge: the case of the Doce River Basin, Brazil (BALSEQ). *Revista Brasileira de Ciência do Solo*. https://www.redalyc.org/journal/1802/180258915003/html/
- Genaro, D. T.; Cunha, V. (orgs.) (2025). *Avaliação das recargas de águas subterrâneas nos aquíferos acompanhados pela RIMAS*. Rio de Janeiro: SGB/CPRM. https://rigeo.sgb.gov.br/bitstream/doc/24609/4/avaliacao_recargas_aguas_subterraneas_RIMAS.pdf
- SGB. RIMASWeb — Rede Integrada de Monitoramento das Águas Subterrâneas. https://rimasweb.sgb.gov.br
- Landerer, F. W.; Swenson, S. C. (2012). Accuracy of scaled GRACE terrestrial water storage estimates. *Water Resources Research*, 48, W04531.

### 14.7 Seca hidrológica e hidrologia de bacias

- Chagas, V. B. P. et al. (2020). CAMELS-BR: hydrometeorological time series and landscape attributes for 897 catchments in Brazil. *Earth System Science Data*, 12, 2075–2096. https://doi.org/10.5194/essd-12-2075-2020 (dados: https://doi.org/10.5281/zenodo.3709337)
- Almagro, A. et al. (2021). CABra: a novel large-sample dataset for Brazilian catchments. *Hydrology and Earth System Sciences*, 25, 3105–3135. https://doi.org/10.5194/hess-25-3105-2021
- Chagas, V. B. P. (2023). *Hydrological extremes in Brazil: large-scale patterns, mechanisms, and change*. Tese de doutorado, TU Wien.
- Gesualdo, G. C.; Benso, M. R.; Mendiondo, E. M.; Brunner, M. I. Spatially compounding drought events in Brazil. *Water Resources Research*.
- Eckhardt, K. (2005). How to construct recursive digital filters for baseflow separation. *Hydrological Processes*, 19, 507–515.
- Van Loon, A. F. (2015). Hydrological drought explained. *WIREs Water*, 2, 359–392.
- Tallaksen, L. M.; Van Lanen, H. A. J. (eds.) (2004). *Hydrological Drought: Processes and Estimation Methods for Streamflow and Groundwater*. Elsevier.

### 14.8 Vegetação, ecologia e fogo

- Stephenson, N. L. (1990). Climatic control of vegetation distribution: the role of the water balance. *American Naturalist*, 135, 649–670. https://doi.org/10.1086/285067
- Stephenson, N. L. (1998). Actual evapotranspiration and deficit: biologically meaningful correlates of vegetation distribution across spatial scales. *Journal of Biogeography*, 25, 855–870. https://doi.org/10.1046/j.1365-2699.1998.00233.x
- Lutz, J. A.; van Wagtendonk, J. W.; Franklin, J. F. (2010). Climatic water deficit, tree species ranges, and climate change in Yosemite National Park. *Journal of Biogeography*.
- Abatzoglou, J. T.; Williams, A. P. (2016). Impact of anthropogenic climate change on wildfire across western US forests. *PNAS*, 113(42), 11770–11775.
- Human land occupation regulates the effect of the climate on the burned area of the Brazilian Cerrado (2024). *Communications Earth & Environment*. https://doi.org/10.1038/s43247-024-01521-5
- Dinâmica do fogo no Cerrado com MapBiomas Fogo Col. 2 (1985–2022) (2024). *Fire Ecology*. https://doi.org/10.1186/s42408-024-00298-4
- Spatial pattern of the seasonal drought/burned area relationship across Brazilian biomes: sensitivity to drought metrics and global remote-sensing fire products. *Climate* (MDPI). https://horizon.documentation.ird.fr/exl-doc/pleins_textes/divers17-10/010070803.pdf
- MapBiomas (2025). *RAF 2024: Relatório Anual do Fogo — Coleção 4 (1985 a 2024)*. https://doi.org/10.58053/MapBiomas/JKWSW7
- MapBiomas (2026). *RAF 2025: Relatório Anual do Fogo no Brasil — Coleção 5 (1985 a 2025)*. https://doi.org/10.58053/MapBiomas/4HQABO
- MapBiomas. Códigos de legenda MapBiomas Fogo Coleção 4 e 5 (subprodutos e assets GEE). https://brasil.mapbiomas.org/wp-content/uploads/sites/4/2026/05/CODIGO-DE-LEGENDA-FOGO-COLECAO-5.pdf

### 14.9 Lixiviação e fertilidade

- Slessarev, E. W. et al. (2016). Water balance creates a threshold in soil pH at the global scale. *Nature*, 540, 567–569. https://doi.org/10.1038/nature20139
- Gustafson, D. I. (1989). Groundwater ubiquity score: a simple method for assessing pesticide leachability. *Environmental Toxicology and Chemistry*, 8, 339–357.

### 14.10a Segurança hídrica, risco e bases do MapBiomas e da Embrapa

- ANA. Índice de Segurança Hídrica (ISH) — metadados e métodos de cálculo. SNIRH, registro c349dc5a-0c01-4f14-9519-e3340fef2c66.
- MapBiomas. Índice de Segurança Hídrica (Risco Climático). https://brasil.mapbiomas.org/iniciativas-e-produtos/risco-climatico/indice-de-seguranca-hidrica/
- MapBiomas. Risco Climático: áreas urbanas suscetíveis a deslizamentos (beta) e a inundações, enxurradas e alagamentos (beta). https://brasil.mapbiomas.org/iniciativas-e-produtos/metodologia-mapbiomas/visao-geral/
- MapBiomas. Agricultura: uso agrícola, 2ª safra, sistemas de irrigação, frequência de cultivos. https://brasil.mapbiomas.org/iniciativas-e-produtos/cobertura-e-uso-da-terra/agricultura/
- MapBiomas. Água: superfície de água anual e mensal, tendência, módulo de bacias. https://brasil.mapbiomas.org/iniciativas-e-produtos/agua/
- Embrapa. BDSolos — Sistema de Informação de Solos Brasileiros. https://www.bdsolos.cnptia.embrapa.br/
- Rolim, G. S.; Sentelhas, P. C.; Barbieri, V. (1998). Planilhas no ambiente Excel™ para os cálculos de balanços hídricos: normal, sequencial, de cultura e de produtividade real e potencial. *Revista Brasileira de Agrometeorologia*, 6(1), 133–137.
- Oliveira, F. C. `agrometeorologiapy` — biblioteca Python de agrometeorologia (PyPI). https://github.com/fcoliveira-utfpr/agrometeorologiapy

### 14.10 Escoamento, erosão e deslizamentos

- Montgomery, D. R.; Dietrich, W. E. (1994). A physically based model for the topographic control on shallow landsliding. *Water Resources Research*, 30(4), 1153–1171. https://doi.org/10.1029/93WR02979
- Borga, M. et al. (2002). Analysis of topographic and climatic control on rainfall-triggered shallow landsliding using a quasi-dynamic wetness index. *Journal of Hydrology*, 268, 56–71. https://doi.org/10.1016/S0022-1694(02)00118-X
- Lanni, C.; Borga, M.; Rigon, R.; Tarolli, P. (2012). Modelling shallow landslide susceptibility by means of a subsurface flow path connectivity index and estimates of soil depth spatial distribution. *Hydrology and Earth System Sciences*, 16, 3959–3971.
- Wischmeier, W. H.; Smith, D. D. (1978). *Predicting rainfall erosion losses: a guide to conservation planning*. USDA Agriculture Handbook 537.

---

## 15. Checklist de pendências a verificar

- [ ] Detalhes do produto de profundidade do MapBiomas Solo Col. 4 (unidade, classes, teto, incerteza).
- [ ] Se a Col. 4 também atualizou a granulometria por camadas (até 100 cm ou mais).
- [ ] Autores e anos completos das referências marcadas sem autor ou ano (HESS 2021; Comm. Earth Environ. 2024; Fire Ecology 2024; C. R. Géoscience 2019; Gesualdo et al.; Souza et al.).
- [ ] Busca bibliográfica fechada para confirmar a originalidade: BHC sequencial + CAD do MapBiomas (textura × profundidade) + extremos no Brasil.
- [ ] Acesso ao raster de TAW de Vogel (2025).
- [ ] Unidade espacial do ISH, disponibilidade das dimensões separadas e asset GEE (a página do MapBiomas não traz o ID do asset; downloads GeoTIFF estavam suspensos).
- [ ] Códigos e período das classes agrícolas do MapBiomas na coleção usada (existência de classe própria para milho; produto de 2ª safra).
- [ ] Período e asset dos mapas de suscetibilidade (beta) do MapBiomas Risco Climático.
