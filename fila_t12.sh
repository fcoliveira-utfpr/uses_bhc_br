#!/usr/bin/env bash
# T12: incerteza da PTF (Ottoni et al. 2018, classe, −6 kPa) e do potencial da CC (−33 kPa) no C2, PR, SC e RS.
# Retomável: marcadores em logs/fila_t12/feito/. Log: logs/fila_t12/fila.log
cd "$(dirname "$0")" || exit 1
PY=/opt/anaconda3/envs/bhc-solo/bin/python
D=logs/fila_t12; mkdir -p $D/feito
log() { echo "[$(date '+%F %T')] $*" | tee -a $D/fila.log; }
etapa() {
  local nome=$1; shift
  [ -f $D/feito/$nome ] && { log "pula $nome"; return 0; }
  for t in 1 2; do
    log "início $nome (tentativa $t)"
    if "$@" >> $D/$nome.log 2>&1; then touch $D/feito/$nome; log "fim $nome"; return 0; fi
    log "FALHOU $nome"; sleep 120
  done
  return 1
}
log "=== início ==="
for UF in PR SC RS; do
  u=$(echo $UF | tr A-Z a-z)
  etapa ${u}_t4_ottoni env UF=$UF VAR=ottoni $PY scripts/t4_cad_pr_1km.py 2025 || continue
  etapa ${u}_t4_cc33 env UF=$UF VAR=cc33 $PY scripts/t4_cad_pr_1km.py 2025 || continue
  etapa ${u}_t6 env UF=$UF $PY scripts/t6_bhc_pr.py C2@ottoni C2@cc33 || continue
  etapa ${u}_t7 env UF=$UF $PY scripts/t7_indices_pr.py C2 C2@ottoni C2@cc33
done
log "=== fim ==="
