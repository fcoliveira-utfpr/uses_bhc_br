#!/bin/bash
# retomar.sh — confere o ambiente do bhc-solo e mostra onde o projeto parou.
# Uso:  ./retomar.sh          (checagens rápidas + testes)
#       ./retomar.sh --ee     (também testa a autenticação do Earth Engine)
# Depois, no Claude Code, diga: "retomar"

cd "$(dirname "$0")" || exit 1
CONDA=/opt/anaconda3/bin/conda
ENV=bhc-solo
PY=/opt/anaconda3/envs/$ENV/bin/python
ok()   { printf "  [ok]   %s\n" "$1"; }
aviso(){ printf "  [!!]   %s\n" "$1"; }

echo "== bhc-solo: retomar ($(date '+%Y-%m-%d %H:%M')) =="

echo "-- Ambiente"
if [ -x "$PY" ]; then
  ok "conda env $ENV ($($PY --version 2>&1))"
else
  aviso "env $ENV não existe. Recrie com:"
  echo "         $CONDA env create --solver=libmamba -f environment.yml"
  exit 1
fi
VER=$($PY -c "import agrometeorologiapy as a; print(getattr(a,'__version__','?'))" 2>/dev/null)
[ -n "$VER" ] && ok "agrometeorologiapy $VER (precisa >= 1.6.0)" || aviso "agrometeorologiapy não importa"

echo "-- Disco"
LIVRE_GB=$(df -g / | awk 'NR==2{print $4}')
if [ "${LIVRE_GB:-0}" -lt 3 ]; then aviso "só ${LIVRE_GB} GB livres (conda/dados podem falhar)"; else ok "${LIVRE_GB} GB livres"; fi

echo "-- Git"
git log --oneline -1 | sed 's/^/  /'
N=$(git status --porcelain | wc -l | tr -d ' ')
[ "$N" -gt 0 ] && aviso "$N arquivo(s) não commitados" || ok "árvore limpa"

if [ "$1" = "--ee" ]; then
  echo "-- Earth Engine"
  if $PY -c "import ee; ee.Initialize(project='mapbiomas-brazil')" 2>/dev/null; then
    ok "GEE autenticado (mapbiomas-brazil)"
  else
    aviso "GEE falhou: rode  earthengine authenticate"
  fi
fi

echo "-- Testes"
if $PY -m pytest -q 2>&1 | tail -1 | sed 's/^/  /'; then :; fi

echo "-- Próximas tarefas (RETOMAR.md)"
awk -F'|' '/^\| T[0-9]/ && $4 ~ /▶️|👤/ {printf "  %-4s %s %s\n", $2, $4, substr($3,1,90)}' RETOMAR.md
echo
echo "Ative com:  conda activate $ENV"
echo "No Claude Code, diga:  retomar"
