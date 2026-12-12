# RETOMAR — estado do projeto bhc-solo

> Ao voltar: rode `./retomar.sh` no terminal e/ou diga **"retomar"** ao Claude.
> O Claude lê este arquivo, confere o ambiente e continua da **próxima tarefa liberada**.
> Atualize este arquivo ao fim de cada sessão (o Claude faz isso quando pedir "salvar estado").

Última atualização: 2026-12-11

---

## 1. Onde estamos (feito)

| Item | Onde |
|---|---|
| Estrutura do repositório, `environment.yml`, `pyproject.toml` | raiz |
| Ambiente conda `bhc-solo` (Python 3.12, agrometeorologiapy 1.6.0 editável, Earth Engine ok) | `/opt/anaconda3/envs/bhc-solo` |
| Oráculo do BHC (§4.2) + testes de massa, CAD=0, NaN, spin-up, CAD variável | `src/bhc_solo/oraculo.py`, `tests/test_oraculo.py` |
| Auditoria da agrometeorologiapy: 2 bugs + BHC sequencial + CAD=0 corrigidos na v1.6.0 e conferidos | `tests/test_agrometeorologiapy_vs_oraculo.py` |
| CAD por camada, integração até z_ef, cenários C1-C3, agregação 30 m → 1 km | `src/bhc_solo/cad.py` |
| PTFs escolhidas (só textura): retenção e densidade de Huf dos Reis et al. (2024); alternativas Benites (2006) m7 e classe Ottoni (2018) | `src/bhc_solo/ptf.py`, PDFs em `pta/` |
| CAD no GEE (Col. 4, 10 camadas) | `src/bhc_solo/cad_gee.py` |
| z_raiz por classe MapBiomas Col. 11 (FAO-56 verificado; naturais pendentes) | `src/bhc_solo/zraiz.py`, `data/zraiz_mapbiomas_col11.csv` |
| SPI, SPEI, SSMI, eventos (teoria de corridas) | `src/bhc_solo/indices.py` |
| Extração P e ETo mensais BR-DWGD no GEE (com escala/offset corrigidos) | `src/bhc_solo/io_gee.py` |
| Catálogo de dados verificado no GEE | `data/catalog.yaml` |
| 1º resultado P-05: CAD nossa × CAD ANA/UFPR no PR | `scripts/p05_cad_ana_pr.py`, `data/processed/p05_cad_ana_pr.csv` |

**Testes:** 68 passando (`conda run -n bhc-solo pytest -q`).

### Achados que mudam o plan.md
- MapBiomas Solo Col. 4 **não tem profundidade até a rocha**; só pedregosidade 50/90 % com teto de 100 cm (~98 % do PR = 100). C3 precisa de fonte externa.
- IDs de assets da página do MapBiomas **não existem** no GEE; usar os de `catalog.yaml` (`..._psd_...`).
- BR-DWGD no GEE é v3.2.2: P até 2022-12, **ETo até 2020-07**; valores compactados (escala/offset).
- Uso e cobertura: já existe a **Coleção 11** (1985-2025).
- P-05: com CC a −33 kPa nossa CAD (72 mm/m) fica 40 mm/m abaixo da ANA (112); com −10 kPa, 116. **O potencial da CC é a decisão mais sensível.** Nossa CAD varia pouco (DP 11 vs 29 mm/m da ANA).

---

## 2. Tarefas encadeadas

Legenda: ✅ feito · ▶️ liberada (pode fazer agora) · ⏳ bloqueada (depende de algo) · 👤 depende do usuário

```
T1 Validação PTF com HYBRAS (P-02, P-03, P-04) ─────┐
T2 z_raiz completo (P-06, P-07b, P-07c) ────────────┤
T3 Profundidade até a rocha p/ C3 (D-05) ───────────┼──► T4 CAD C1/C2/C3 Paraná, grade 1 km ──┐
                                                    │                                         ├──► T6 BHC sequencial PR ──► T7 Extremos e tampão edáfico (§4.3) ──► Artigo 1
T5 Clima mensal PR (D-04) ──────────────────────────┘─────────────────────────────────────────┘          │
                                                                                                         └──► T8 Escala Sul/Brasil ──► Aplicações 1-5 e §9A
```

| ID | Tarefa | Status | Depende de | Saída |
|---|---|---|---|---|
| T1 | CC decidida pelo usuário: **−10 kPa** (padrão no código). Validação amostra a amostra no HYBRAS fica opcional (conferência) | ✅ decidido | — | `ptf.py`, `cad_gee.py` |
| T2a | z_raiz: FAO-56 nas lavouras; Canadell 1996 nas formações (campestre 15 m, decisão do usuário); proxies marcados no CSV: silvicultura 7 m, mosaico = pastagem, outras temporárias = milho, restinga arbórea = floresta, afloramento 0. Faltam 11 campo alagado (1 % do PR) e 48 (0,01 %) | ✅ (proxies a refinar) | — | `data/zraiz_mapbiomas_col11.csv` |
| T2b | Calendário mensal de z_raiz com 2ª safra (Col. 11 `second_crop`) e Conab/ZARC. PR feito (C2cal; DEF +12 mm/ano); SC/RS em T13 | ✅ PR | T2a | `src/bhc_solo/zraiz.py` |
| T2c | Máscara de irrigação (Col. 11 `irrigation_systems`): irrigados fora do C2cal/C2fixo (`frac_irrigada`) no PR | ✅ PR | — | `cad_gee.py` / `io_gee.py` |
| T3 | Profundidade até a rocha: SoilGrids 2017 BDTICM recortado no PR (`data/raw/soilgrids2017_BDTICM_pr.tif`, 250 m). Mediana 10 m, p5 5,4 m, p95 21 m; quase nunca < 2 m. C3 = 0-100 cm + camada 90-100 extrapolada até a rocha (CAD ~10³ mm, controle como no plano). Brasil: ~2,4 GB de leitura ou asset GEE (perguntar) | ✅ PR | — | `catalog.yaml` |
| T4 | CAD C1/C2/C3 do PR em 0,01° (cobertura 2025, C2 a 30 m agregada; C3 com BDTICM). C2 p5/p50/p95 87/116/135 mm; C3 614/1114/2023 mm (máx 5955) | ✅ | — | `scripts/t4_cad_pr_1km.py`, `data/processed/cad_pr_1km.nc` |
| T5 | P e ETo mensais do PR 1961-01 a 2025-12, fonte do autor (`io_gee.clima_mensal(fonte="autor")`); `scripts/t5_clima_pr.py`. Autor × sat-io: mesmo total, P diária r = 0,98 (diferença de versão) | ✅ (780 meses, 1849 px, sem falhas) | — | `data/raw/clima_pr_mensal_brdwgd.nc` |
| T6 | BHC sequencial C1-C3 no PR 1961-2025 (`scripts/t6_bhc_pr.py`): A-01 massa fecha (resíduo < 1e-9 mm). 1991-2020: P 1707, ETo 1206; ETR C1 1111 / C2 1116; EXC 596 / 591 mm/ano; C3: ETR 1186, EXC 526, ARM médio 1126 mm (artefato esperado: ETR alta, DEF suprimido). A-02 só com TerraClimate | ✅ | — | `data/processed/bhc_pr_C*.nc` |
| T7 | SPI/SPEI (k 1-12, 0,1°) e SSMI (ARM/CAD, 0,01°), calibração 1991-2020; eventos SSMI < −1 1961-2025; propagação SPEI→SSMI (`scripts/t7_indices_pr.py`, `t7_figuras.py`). Média PR: DEF C1 96 / C2 91 / C3 20; eventos/ano 1,00 / 0,99 / 0,72, duração 2,0 / 2,0 / 3,6 meses; propagação k mediana 1 / 1 / 3 meses (r 0,71). C2−C1: ΔDEF −4,7 (p5/p95 −15/+8), oeste (soja) + e noroeste (Caiuá) − | ✅ | — | `outputs/figuras/t7_*.png`, `data/processed/t7_resumo_pr.nc` |
| T8 | Escala Sul → Brasil; aplicações (recarga, seca hidrológica, fogo, lixiviação, encostas) e ISH | ⏳ | T7 | — |
| T9 | Mapa CAD nossa (−10 kPa) − ANA no PR: média −7, p5/p95 −41/+60 mm/m. Arenito Caiuá (NO) +60: com −10 kPa a PTF dá a areia 73 % (119 mm/m) quase a mesma CAD do Latossolo argiloso (123); ANA ~55 no Caiuá. Levar ao usuário | ✅ | — | `scripts/t9_mapa_cad_ana_pr.py`, `outputs/figuras/t9_dif_cad_ana_pr.png` |
| T10 | A-02 TerraClimate (8 pontos, 1991-2020): P BR-DWGD 0-11 % maior, ETo 2-9 %, ETR 3-12 %; r mensal ETR 0,9-1,0, DEF 0,5-0,8, ARM×soil 0,6-0,8 | ✅ | — | `scripts/a02_terraclimate.py` |
| T11 | P-08 sensibilidade a z_raiz (C2): CAD mediana 82/116/118 mm (mín/típ/máx); DEF 106/91/90 mm/ano; mín muda DEF > 10 mm em 59 % dos pixels (até +41); máx ≈ típico (teto de 1 m do solo). z_raiz pesa mais que C1×C2 | ✅ | — | `scripts/p08_sensibilidade_zraiz.py` |
| T12 | **Artigo 1 — incerteza da PTF e da CC** (redefinida em 2026-12-11 com o usuário: a densidade de Benites muda a CAD < 0,1 mm, pois entra com peso −0,001 no θpmp). Variantes do C2: (a) PTF de classe de Ottoni et al. (2018), CC −6 kPa, classes sem tabela (franco-siltosa, silte; areia franca a −6) caem na de Huf dos Reis (`frac_fallback`); (b) Huf dos Reis com CC −33 kPa. Propagadas a DEF, eventos e propagação (`./fila_t12.sh`). **Resultado** (CAD 0-100 mediana Huf10/Ottoni6/Huf33, mm: PR 118/100/75, SC 128/101/86, RS 138/119/90; fallback 0,4/0,5/0,7 %. DEF C2 mm/ano Huf10/Ottoni6/Huf33: PR 89,8/91,4/111,1; SC 29,5/33,6/38,1; RS 105,7/112,4/127,4. O potencial da CC pesa cerca de 2× a PTF; eventos SSMI um pouco mais frequentes e curtos; k mediano do RS cai de 2 para 1) | ✅ PR, SC, RS | — | `cad_gee.classe_textural`/`ptf_ottoni2018` (teste GEE×numpy), `t4` com `VAR`, `t7` com cenários `C2@<var>`, `t7_resumo_<uf>_ottoni_cc33.nc` |
| T13 | **Artigo 1 — calendário de soja no Sul:** T2b (C2cal × C2fixo) em SC e RS; PR deu +12 mm/ano de DEF, mais que C2−C1. Scripts t2b agora com `UF`; calendário próprio do Sul em `data/calendario_zraiz_{sc,rs}.csv` (soja out-dez → colheita mar-mai; 2ª safra = cereal de inverno, z 1,0 m jul-set) — **usuário validar o calendário**. **SC:** DEF 29,4→30,9 na UF e 36,3→40,1 nas células com soja (+1,5/+3,8 mm/ano; CAD média mensal só 121-126 mm, pouca soja). **RS:** DEF 105,2→116,4 na UF e 100,6→118,3 nas células com soja (+11,2/+17,7 mm/ano; nov-jan +3 a +6 mm/mês; CAD mensal 111-131 mm), maior que no PR | ✅ SC, RS | — | `t2b_cad_calendario_pr.py` e `t2b_comparacao.py` com `UF` |
| T14 | **Artigo 1 — P-05b:** comparar a CAD C2 com Vogel (2025, TAW) e Rico Gómez et al. (2023) onde houver sobreposição; primeiro localizar os dados | ▶️ | — | `scripts/p05b_cad_literatura.py` |
| T15 | **P-07:** z_raiz anual 1985-2025 (uso MapBiomas Col. 11 ano a ano) → CAD variável entre anos; efeito das conversões de uso no BHC | ⏳ CAD de 1985 e 2005 (PR, SC, RS) e PR a cada 5 anos prontas (`cad_<uf>_1km_ano<ano>.nc`). C2 2025−1985: PR −1,2 (p5 −4), SC −0,8, RS −2,3 mm (p5 −10; 5,8 % dos pixels com \|Δ\| > 10 mm): mudança de uso altera pouco a CAD com o teto de 1 m e a tabela de z_raiz. Falta `t6` com CAD variável (efeito provavelmente pequeno; decidir com o usuário se vale) | T12-T14 (prioridade) | `cad_gee.py`, `t6` com CAD (ano) |
| T16 | **Aplicação 1 — Recarga** (plan.md §5): recarga potencial com EXC e regolito (C3), validação com poços RIMAS/SGB (WTF) e recargas SGB 2025 | ⏳ | T12-T14 | `src/bhc_solo/recarga.py` |
| T17 | **Artigo 1 — extremos de DEF e EXC e parâmetros do solo** (pedido do usuário, 2026-12-11): (1) por pixel, 1961-2025, DEF anual e EXC mensal máximo do ano, níveis de retorno de 10 e 50 anos (GEV) e anos > p95, em C1/C2/C3; (2) estudos de caso: cheias de maio/2024 no RS (EXC, papel do ARM antecedente e da CAD), estiagens 2020-22 no PR, 2022/23 e 2011/12 no RS (DEF); (3) relação com CAD, argila/areia, classe textural, z_ef e rocha isolando o clima: pares de pixels na mesma célula de 0,1° (ex. Caiuá × Latossolo argiloso) e ΔDEF/ΔEXC entre cenários no evento; (4) 6 a 10 pontos com solos contrastantes, séries mensais P, ETo, ARM, DEF, EXC. Limitação: BHC mensal dá volume, não pico de cheia (extensão diária, plan.md Fase 5) | ✅ partes 1-3 (PR, SC, RS). Dentro da célula de 0,1° a CAD do C2 explica R² 0,48/0,39/0,69 (PR/SC/RS) da DEF ret10 (−0,72/−0,39/−0,73 mm por mm de CAD) e ~0 do EXCmax (≤ 0,01). DEF ret10 C1/C2/C3: PR 183/175/49, SC 80/69/12, RS 243/219/40. Casos: cheia 2024 RS recorde em 61 % do RS, percentil 97,6, ARM/CAD antes 0,79 (C1) a 0,97 (C3); seca 2022/23 RS recorde em 43 %; seca 2020 PR percentil 95; set-nov/2023 SC recorde em 76 % com ARM/CAD 0,99. Falta a parte (4) | T12 (PTF final), T13 | `src/bhc_solo/extremos.py` (GEV por L-momentos com mistura de zeros, testes), `t17_extremos.py` → `extremos_<uf>_<cen>.nc`, `t17_solo.py` (anomalia dentro da célula de 0,1°, C1 = só clima) → `t17_solo_<uf>.csv`, `t17_casos.py` (janelas em `EVENTOS`, **usuário revisar**) → `t17_casos_<uf>.csv`. Teste em SC: CAD explica R² 0,37 da DEF dentro da célula e ~0 do EXCmax; set-nov/2023 recorde em 76 % de SC com ARM/CAD 0,99 antes. Parte (4) (6 a 10 pontos) pede escolha do usuário |

**Fila (2026-12-10/11):** `./fila.sh` (retomável; log em `logs/fila/fila.log`). Resultados:
- T2b PR (A-05, `data/processed/t2b_comparacao_pr.csv`): calendário de soja eleva DEF de 91 para 103 mm/ano no PR e de 92 para 108 nas células com soja (ago, set, nov, dez +2 a +3 mm/mês). Pesa mais que C1×C2.
- SC completo: DEF C1 35 / C2 30 / C3 5; EXC 744/739/715 mm/ano; eventos SSMI/ano 1,11/1,08/0,94; propagação k mediana 1/1/1.
- RS completo: DEF C1 120 / C2 106 / C3 18; EXC 616/602/516 mm/ano; eventos SSMI/ano 1,05/1,01/0,70; duração 1,9/2,0/3,5 meses; propagação k mediana 1/2/6 (r 0,68/0,68/0,71). Rocha até 72 m. Correções em 2026-12-11: `t6_bhc_pr.py` grava ARM com 0,2 mm quando a CAD passa de 6553 mm (C3 do RS); `t7_indices_pr.py` processa em faixas de 100 linhas (o RS morria por RAM; validado no PR: idêntico, pico 2,7 GB).
- Disco: caches do pip e do Homebrew limpos em 2026-12-11 (aval do usuário).

**Clima interpolado (2026-12-11, decisão do usuário):** P e ETo levados de 0,1° a 0,01° por interpolação bilinear (`src/bhc_solo/grade.py`, testes em `tests/test_grade.py`; vizinho sem dado tem peso 0 e os demais são renormalizados). T6, T7, T2b e P-08 refeitos em PR, SC e RS (`./fila_interp.sh`). SPEI calculado a 0,1° e interpolado. Médias quase iguais às do vizinho mais próximo (DEF C2: PR 90,9→89,8; SC 30,0→29,5; RS 106,0→105,7); os mapas perdem os blocos de 10 km. Cuidado: `sum("tempo")` do xarray sem `min_count=1` transforma células NaN em 0.

**Figuras:** `scripts/figuras.py` (25 PNG em `outputs/figuras/`): por UF (entradas, climatologia, seca, dif_C2_C1, dif_C3_C2, propagacao), PR (t2b_calendario, p08_zraiz, sensibilidade, validacao), Sul (mosaico, ciclo_mensal, area_seca). Área urbana e água (0,7 % do PR, sem CAD) são preenchidas pelo vizinho só na figura, com nota de rodapé; os dados ficam como estão. `t7_figuras.py` e `t7_*.png` ficaram obsoletos (vizinho mais próximo). Sensibilidade do DEF no PR: C3−C2 −70, z_raiz mín +15, calendário +12, C2−C1 −5, z_raiz máx −1 mm/ano.

**Release:** `dados-sul-v0.2` (2026-12-11, pré-release, 44 arquivos, 4,0 GB: PR, SC, RS com clima interpolado); `bhc_solo.dados.RELEASE` aponta para ela. `dados-pr-v0.1` mantida (vizinho mais próximo).

**Fila noturna 2026-12-11/12:** `./fila_noite.sh` (retomável; log em `logs/fila_noite/fila.log`; confere o disco antes de cada etapa): T17 partes 1-3 nos três estados (C1, C2, C3, C2@ottoni, C2@cc33) → T13 em SC e RS → T15 CAD por ano. Ao voltar: conferir o log, tabelar T13 e T17, figuras de T12 e T17, e pedir ao usuário a revisão do calendário do Sul, das janelas dos eventos e a escolha dos pontos.

**Fila noturna concluída 2026-12-12 03:20** (exceto `rs_t13_bhc`, disco). **Disco (2026-12-12, aval do usuário):** apagadas as 42 cópias locais idênticas às da release `dados-sul-v0.2` (3,5 GB; `dados.caminho()` baixa de volta quando preciso). O espaço livre oscila (caiu a 0,5 GB durante a T13 do RS por outros programas do Mac).

**Próxima tarefa sugerida:** figuras da T12/T17; T14; parte (4) da T17 (pontos do usuário) — fecham o Artigo 1. Depois T15 (P-07) e T16 (recarga).

**Git:** branch `calendario-zraiz` mergeado em `main` em 2026-12-11 (`fcd2e0f`). Trabalho do Artigo 1 no branch `artigo1` (T12 em `be68e87`).

---

## 3. Decisões tomadas
- Pacote `bhc_solo`; ambiente `bhc-solo`; GEE `mapbiomas-brazil`; piloto Paraná, código para o Brasil.
- MapBiomas Solo Col. 4; PTFs Huf dos Reis et al. (2024) só textura; ρb pela PTF-1 (SoilGrids/SoilData só para conferir).
- agrometeorologiapy: Claude reporta e escreve o prompt; o usuário corrige em outra sessão.
- Conferência com a planilha Rolim & Sentelhas: retirada do projeto (usuário, 2026-12-10).

## 4. Pendências do usuário 👤
Nenhuma. Confirmados em 2026-12-11: MapBiomas Col. 11 para uso, 2ª safra e irrigação; dados nas GitHub Releases (lidos como raw via `dados.caminho()`); `pta/` fora do git (já no `.gitignore`).
