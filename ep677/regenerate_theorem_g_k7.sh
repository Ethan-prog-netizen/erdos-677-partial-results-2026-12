#!/usr/bin/env bash
# Standalone Theorem G Certificate Regenerator (Erdos Problem #677, Partial Results v1.2)
# Regenerates from scratch:
#   1. Eq. (54) integer GCD-grid bounds (verify/verify_eq54_gcd_grid.py)
#   2. Both independent searches below 2^65536 for k=7 (verify/medium.cpp & verify/medium_alt.cpp)
#      [or for k=5,6,8,9,10 via verify/outer.cpp & verify/outer_alt.cpp when --include-outer is passed]
#   3. Full E=151,000,000-bit linear-form witnesses (verify/seven.cpp + verify/forms.py) and
#      positive matrix-chain certificates covering [65536, 133000000] (verify/chain.cpp + verify/path.py)
#      for all 22 reduced k=7 ratios (or 7 reduced k=5 ratios with --k5, E=16,800,000).
#
# Usage:
#   ./regenerate_theorem_g_k7.sh                  # Full k=7 Theorem G regeneration (all 22 ratios)
#   ./regenerate_theorem_g_k7.sh --one 5 6          # Eq.(54) + both 2^65536 searches + k=7 ratio 6/5 (~6 min)
#   ./regenerate_theorem_g_k7.sh --k5               # Eq.(54) + all 7 k=5 Theorem G chains (~3.5 min)
#   ./regenerate_theorem_g_k7.sh --k5 --include-outer # Same plus full k=5,6,8,9,10 < 2^65537 searches
#   Options: -j <N> (parallel workers, default 1; ~1.5 GB RAM & ~400 MB disk per worker)
#            --strict-sha (require exact SHA-256 match against logs/large-matrices.sha256)
set -Eeuo pipefail
export LC_ALL=C.UTF-8 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE

cd -- "$(dirname -- "$0")"
ROOT=$PWD
PY=("${PYTHON:-python3}" -B)
CXX=${CXX:-g++}

MODE="all"
KDEG=7
ONE_A=""
ONE_B=""
JOBS=1
STRICT_SHA=0
INCLUDE_OUTER=0

while (( $# > 0 )); do
  case "$1" in
    --one)
      MODE="one"
      [[ $# -ge 3 ]] || { echo "Usage: --one <a> <b>" >&2; exit 2; }
      ONE_A=$2; ONE_B=$3; shift 3 ;;
    --k5)
      KDEG=5; shift ;;
    --include-outer)
      INCLUDE_OUTER=1; shift ;;
    --strict-sha)
      STRICT_SHA=1; shift ;;
    -j)
      [[ $# -ge 2 ]] || { echo "Usage: -j <workers>" >&2; exit 2; }
      JOBS=$2; shift 2 ;;
    -h|--help)
      sed -n '2,18p' "$0"; exit 0 ;;
    *)
      echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

TMP=$(mktemp -d "${TMPDIR:-/tmp}/thmg_regen.XXXXXXXX")
trap 'rm -rf -- "$TMP"' EXIT
T0=$(date +%s)

echo "=== Theorem G Certificate Regenerator (k=$KDEG, mode=$MODE, jobs=$JOBS) ==="
echo "[1/3] Integer check of eq. (54) gcd-grid inequalities..."
"${PY[@]}" verify/verify_eq54_gcd_grid.py

CFLAGS=(-std=c++20 -O3 -UNDEBUG)
EXTRA=()
E_BITS=151000000
FIVE_FLAG=()
LOG_DIR="$TMP/out"
mkdir -p "$LOG_DIR"

if [[ "$KDEG" -eq 5 ]]; then
  EXTRA=(-DQUINTIC)
  E_BITS=16800000
  FIVE_FLAG=(--five)
fi

echo "[2/3] Compiling seven.cpp and chain.cpp..."
"$CXX" "${CFLAGS[@]}" "${EXTRA[@]}" verify/seven.cpp -o "$TMP/seven" -lgmpxx -lgmp
"$CXX" "${CFLAGS[@]}" "${EXTRA[@]}" verify/chain.cpp -o "$TMP/chain" -lgmpxx -lgmp

if [[ "$KDEG" -eq 7 ]]; then
  echo "[2b/3] Compiling & running BOTH independent k=7 searches below 2^65536 (medium & medium_alt)..."
  for src in medium medium_alt; do
    "$CXX" "${CFLAGS[@]}" "verify/$src.cpp" -o "$TMP/$src" -lgmpxx -lgmp
    "$TMP/$src" | tee "$TMP/$src.log"
    diff -u <(sed '/^wall /d' "logs/$src.log") "$TMP/$src.log"
  done
elif [[ "$INCLUDE_OUTER" -eq 1 ]]; then
  echo "[2b/3] Compiling & running BOTH independent k=5,6,8,9,10 searches below 2^65537 (outer & outer_alt)..."
  for src in outer outer_alt; do
    "$CXX" "${CFLAGS[@]}" "verify/$src.cpp" -o "$TMP/$src" -lgmpxx -lgmp
    "$TMP/$src" | tee "$TMP/$src.log"
    diff -u <(sed '/^wall /d' "logs/$src.log") "$TMP/$src.log"
  done
else
  echo "[2b/3] Skipping outer/outer_alt (< 2^65537) for --k5 (pass --include-outer to run them too)."
fi

run_ratio() {
  local a=$1 b=$2
  local tag="r_${a}_${b}"
  local pair="$TMP/pair-${a}-${b}.bin"
  local path="$TMP/path-${a}-${b}.bin"
  local ts0 ts1
  ts0=$(date +%s)
  "$TMP/seven" "$a" "$b" "$E_BITS" "$pair"
  "${PY[@]}" verify/forms.py "$pair" --one "$a" "$b" "$E_BITS" "${FIVE_FLAG[@]}"
  "$TMP/chain" "$a" "$b" "$pair" "$path"
  "${PY[@]}" verify/path.py "$a" "$b" "$pair" "$path" "${FIVE_FLAG[@]}"
  local s_pair s_path e_pair e_path
  s_pair=$(sha256sum "$pair" | awk '{print $1}')
  s_path=$(sha256sum "$path" | awk '{print $1}')
  e_pair=$(awk -v t="${KDEG}/pair-${a}-${b}.bin" '$2==t{print $1}' logs/large-matrices.sha256)
  e_path=$(awk -v t="${KDEG}/path-${a}-${b}.bin" '$2==t{print $1}' logs/large-matrices.sha256)
  if [[ "$s_pair" == "$e_pair" && "$s_path" == "$e_path" ]]; then
    echo "RATIO $b/$a: SHA-256 MATCHES logs/large-matrices.sha256"
  elif [[ "$STRICT_SHA" -eq 1 ]]; then
    echo "FAIL: SHA-256 mismatch for $b/$a ($s_pair vs $e_pair; $s_path vs $e_path)" >&2
    rm -f -- "$pair" "$path"
    return 1
  else
    echo "NOTE: $b/$a mathematically certified; SHA-256 differs (alternate valid GMP half-gcd witness)"
  fi
  rm -f -- "$pair" "$path"
  ts1=$(date +%s)
  echo "RATIO $b/$a (${tag}): PASS in $((ts1 - ts0))s"
}
export -f run_ratio
export ROOT TMP CXX KDEG E_BITS STRICT_SHA
export PY_BIN="${PYTHON:-python3}"

echo "[3/3] Regenerating and independently certifying matrix-chain certificates (E=$E_BITS)..."
if [[ "$MODE" == "one" ]]; then
  run_ratio "$ONE_A" "$ONE_B"
else
  "${PY[@]}" verify/forms.py --list "${FIVE_FLAG[@]}" > "$TMP/ratios.txt"
  if [[ "$JOBS" -le 1 ]]; then
    while read -r a b; do
      run_ratio "$a" "$b"
    done < "$TMP/ratios.txt"
  else
    xargs -P "$JOBS" -n 2 bash -c '
      set -Eeuo pipefail
      a=$1; b=$2
      pair="$TMP/pair-${a}-${b}.bin"
      path="$TMP/path-${a}-${b}.bin"
      ts0=$(date +%s)
      ff=(); if [[ "$KDEG" -eq 5 ]]; then ff=(--five); fi
      "$TMP/seven" "$a" "$b" "$E_BITS" "$pair"
      "$PY_BIN" -B verify/forms.py "$pair" --one "$a" "$b" "$E_BITS" "${ff[@]}"
      "$TMP/chain" "$a" "$b" "$pair" "$path"
      "$PY_BIN" -B verify/path.py "$a" "$b" "$pair" "$path" "${ff[@]}"
      s_pair=$(sha256sum "$pair" | awk "{print \$1}")
      s_path=$(sha256sum "$path" | awk "{print \$1}")
      e_pair=$(awk -v t="${KDEG}/pair-${a}-${b}.bin" "\$2==t{print \$1}" logs/large-matrices.sha256)
      e_path=$(awk -v t="${KDEG}/path-${a}-${b}.bin" "\$2==t{print \$1}" logs/large-matrices.sha256)
      if [[ "$s_pair" == "$e_pair" && "$s_path" == "$e_path" ]]; then
        echo "RATIO $b/$a: SHA-256 MATCHES logs/large-matrices.sha256"
      elif [[ "$STRICT_SHA" -eq 1 ]]; then
        echo "FAIL: SHA-256 mismatch for $b/$a" >&2; rm -f -- "$pair" "$path"; exit 1
      else
        echo "NOTE: $b/$a mathematically certified; SHA-256 differs"
      fi
      rm -f -- "$pair" "$path"
      ts1=$(date +%s)
      echo "RATIO $b/$a: PASS in $((ts1 - ts0))s"
    ' _ < "$TMP/ratios.txt"
  fi
fi

T1=$(date +%s)
echo "=== ALL REQUESTED THEOREM G CHECKS PASSED in $((T1 - T0))s ==="
