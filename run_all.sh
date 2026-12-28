#!/bin/sh
set -eu

DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
mkdir -p "$DIR/logs"

PY_PRIMARY="${PYTHON:-python3}"
PY_INDEP="${PYTHON_INDEP:-}"

if [ -z "$PY_INDEP" ]; then
  if "$PY_PRIMARY" -c "import mpmath" 2>/dev/null; then
    PY_INDEP="$PY_PRIMARY"
  elif [ -x "$DIR/../../../.venv/bin/python" ] && "$DIR/../../../.venv/bin/python" -c "import mpmath" 2>/dev/null; then
    PY_INDEP="$DIR/../../../.venv/bin/python"
  else
    PY_INDEP="$PY_PRIMARY"
  fi
fi

echo "== Running primary verification =="
"$PY_PRIMARY" -I "$DIR/verify_primary.py" > "$DIR/logs/verify_primary.log"
cat "$DIR/logs/verify_primary.log"

echo ""
echo "== Running independent interval-arithmetic verification =="
"$PY_INDEP" -I "$DIR/verify_independent.py" > "$DIR/logs/verify_independent.log"
cat "$DIR/logs/verify_independent.log"

echo ""
echo "ALL CHECKS PASSED."
