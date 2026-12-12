#!/usr/bin/env bash
# Fila noturna 2026-12-11/12 (≈ 5 a 8 h): T17 (extremos), T13 (calendário da soja no Sul) e T15 (CAD por ano).
# Retomável: marcadores em logs/fila_noite/feito/. Log: logs/fila_noite/fila.log
cd "$(dirname "$0")" || exit 1
PY=/opt/anaconda3/envs/bhc-solo/bin/python
D=logs/fila_noite; mkdir -p $D/feito
log() { echo "[$(date '+%F %T')] $*" | tee -a $D/fila.log; }
livre_mb() { df -m . | awk 'NR==2 {print $4}'; }
etapa() {
  local nome=$1 min_mb=$2; shift 2
  [ -f $D/feito/$nome ] && { log "pula $nome"; return 0; }
  if [ "$(livre_mb)" -lt "$min_mb" ]; then log "SEM DISCO para $nome ($(livre_mb) MB < $min_mb MB)"; return 1; fi
  for t in 1 2; do
    log "início $nome (tentativa $t, $(livre_mb) MB livres)"
    if "$@" >> $D/$nome.log 2>&1; then touch $D/feito/$nome; log "fim $nome"; return 0; fi
    log "FALHOU $nome"; sleep 120
  done
  return 1
}
log "=== início ==="
# 1. T17: extremos por pixel (C1-C3 e variantes da T12), relação com o solo e estudos de caso
for UF in PR SC RS; do
  u=$(echo $UF | tr A-Z a-z)
  etapa ${u}_t17_extremos 300 env UF=$UF $PY scripts/t17_extremos.py C1 C2 C3 C2@ottoni C2@cc33
  etapa ${u}_t17_solo 50 env UF=$UF $PY scripts/t17_solo.py
  etapa ${u}_t17_casos 100 env UF=$UF $PY scripts/t17_casos.py
done
# 2. T13: calendário da soja em SC e RS (CAD mensal no GEE, BHC C2cal e C2fixo, comparação)
for UF in SC RS; do
  u=$(echo $UF | tr A-Z a-z)
  etapa ${u}_t13_cad 100 env UF=$UF $PY scripts/t2b_cad_calendario_pr.py 2025 || continue
  etapa ${u}_t13_bhc 1000 env UF=$UF $PY scripts/t6_bhc_pr.py C2cal C2fixo || continue
  etapa ${u}_t13_comparacao 50 env UF=$UF $PY scripts/t2b_comparacao.py
done
# 3. T15 (P-07), primeira parte: CAD C2 com a cobertura de outros anos (z_raiz típico)
for ANO in 1985 2005; do
  for UF in PR SC RS; do
    u=$(echo $UF | tr A-Z a-z)
    etapa ${u}_t15_cad_${ANO} 100 env UF=$UF $PY scripts/t4_cad_pr_1km.py $ANO
  done
done
for ANO in 1990 1995 2000 2010 2015 2020; do
  etapa pr_t15_cad_${ANO} 100 env UF=PR $PY scripts/t4_cad_pr_1km.py $ANO
done
log "=== fim ==="
