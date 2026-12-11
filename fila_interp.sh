#!/usr/bin/env bash
# Refaz T6/T7 (PR, SC, RS), T2b e P-08 com o clima interpolado de forma bilinear (bhc_solo.grade).
# Retomável: marcadores em logs/fila_interp/feito/. Log: logs/fila_interp/fila.log
cd "$(dirname "$0")" || exit 1
PY=/opt/anaconda3/envs/bhc-solo/bin/python
D=logs/fila_interp; mkdir -p $D/feito
log() { echo "[$(date '+%F %T')] $*" | tee -a $D/fila.log; }
etapa() {
  local nome=$1; shift
  [ -f $D/feito/$nome ] && { log "pula $nome"; return 0; }
  log "início $nome"
  if "$@" >> $D/$nome.log 2>&1; then touch $D/feito/$nome; log "fim $nome"; else log "FALHOU $nome"; return 1; fi
}
log "=== início ==="
etapa pr_t6 env UF=PR $PY scripts/t6_bhc_pr.py C1 C2 C3 C2cal C2fixo C2@zrmin C2@zrmax &&
  { etapa pr_t7 env UF=PR $PY scripts/t7_indices_pr.py; etapa pr_t2b $PY scripts/t2b_comparacao.py; etapa pr_p08 $PY scripts/p08_sensibilidade_zraiz.py; }
for UF in SC RS; do
  u=$(echo $UF | tr A-Z a-z)
  etapa ${u}_t6 env UF=$UF $PY scripts/t6_bhc_pr.py C1 C2 C3 && etapa ${u}_t7 env UF=$UF $PY scripts/t7_indices_pr.py
done
log "=== fim ==="
