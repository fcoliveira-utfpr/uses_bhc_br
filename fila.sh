#!/usr/bin/env bash
# Fila de tarefas sem supervisão (≈ 3-4 h). Retomável: cada etapa concluída grava um
# marcador em logs/fila/feito/ e é pulada na próxima execução.
#   ./fila.sh            roda (ou retoma) a fila
#   tail -f logs/fila/fila.log   acompanha
# Etapas:
#   1. espera o T2b (CAD do calendário) terminar; BHC C2cal e C2fixo no PR; comparação (A-05)
#   2. Sul: para SC e RS — clima (T5), profundidade até a rocha, CAD (T4), BHC C1-C3 (T6), índices (T7)
# Espera o disco voltar a >= 3 GB (até 60 min) e tenta cada etapa 2 vezes. Uma etapa que falha pula as dependentes da mesma UF.

cd "$(dirname "$0")" || exit 1
PY=/opt/anaconda3/envs/bhc-solo/bin/python
GDAL=/opt/anaconda3/envs/bhc-solo/bin/gdal_translate
mkdir -p logs/fila/feito
LOG=logs/fila/fila.log
log() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

disco_ok() {  # espera até 60 min o disco voltar a ter >= 3 GB (swap e outros jobs oscilam)
  for i in $(seq 60); do
    livre=$(df -g / | awk 'NR==2{print $4}')
    [ "$livre" -ge 3 ] && return 0
    [ "$i" -eq 1 ] && log "disco com ${livre} GB livres; esperando"
    sleep 60
  done
  log "PARADO: disco abaixo de 3 GB por 60 min"; exit 2
}

etapa() {  # etapa <nome> <comando...>
  local nome=$1; shift
  if [ -f "logs/fila/feito/$nome" ]; then log "pula $nome (feito)"; return 0; fi
  disco_ok
  for tentativa in 1 2; do
    log "início $nome (tentativa $tentativa)"
    if "$@" >> "logs/fila/$nome.log" 2>&1; then
      touch "logs/fila/feito/$nome"; log "fim $nome"; return 0
    fi
    log "FALHOU $nome (ver logs/fila/$nome.log)"
    [ "$tentativa" -eq 1 ] && { sleep 300; disco_ok; }
  done
  return 1
}

log "=== fila iniciada ==="

# 1. calendário de soja (PR)
while pgrep -f t2b_cad_calendario_pr.py >/dev/null; do sleep 60; done
if [ ! -f data/processed/cad_pr_1km_calendario.nc ]; then
  etapa pr_t2b_cad $PY scripts/t2b_cad_calendario_pr.py 2025
fi
etapa pr_t6_calendario env UF=PR $PY scripts/t6_bhc_pr.py C2fixo C2cal &&
  etapa pr_t2b_comparacao $PY scripts/t2b_comparacao.py

# 2. Sul
for UF in SC RS; do
  uf=$(echo $UF | tr 'A-Z' 'a-z')
  caixa=$($PY -c "from bhc_solo.io_gee import UFS; x0,y0,x1,y1=UFS['$UF'][1]; print(x0-0.05, y0+0.05, x1+0.05, y1-0.05)")
  etapa ${uf}_t5_clima env UF=$UF $PY scripts/t5_clima_pr.py || continue
  etapa ${uf}_rocha $GDAL -q -projwin $caixa -co COMPRESS=DEFLATE -co TILED=YES \
    --config GDAL_HTTP_MAX_RETRY 5 --config GDAL_HTTP_RETRY_DELAY 10 \
    /vsicurl/https://files.isric.org/soilgrids/former/2017-03-10/data/BDTICM_M_250m_ll.tif \
    data/raw/soilgrids2017_BDTICM_${uf}.tif || continue
  etapa ${uf}_t4_cad env UF=$UF $PY scripts/t4_cad_pr_1km.py 2025 || continue
  etapa ${uf}_t6_bhc env UF=$UF $PY scripts/t6_bhc_pr.py C1 C2 C3 || continue
  etapa ${uf}_t7_indices env UF=$UF $PY scripts/t7_indices_pr.py
done

log "=== fila terminada ==="
grep -h "resíduo\|DEF\|EXC\|SSMI\|propaga\|ΔDEF" logs/fila/*.log | tail -30 >> "$LOG"
