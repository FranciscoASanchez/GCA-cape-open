#!/bin/bash
# Runs tpf (apps/tpf) on test/tpf/entradas and compares with test/tpf/referencia.
# Usage: ./corre_tpf.sh [executable]   (default ../../apps/tpf/tpf.x)
# PYTHON: Python interpreter (python3 on Linux, python on Windows; set by the makefile)
export LC_NUMERIC=C
PYTHON=${PYTHON:-python3}
aqui=$(cd "$(dirname "$0")"; pwd); exe=${1:-$aqui/../../apps/tpf/tpf.x}; exe=$(readlink -f "$exe")
tmp=$(mktemp -d); cp "$aqui"/../FOR01*.DAT "$tmp"
for f in "$aqui"/entradas/*.txt; do
  n=$(basename "$f" .txt); d="$tmp/$n"; mkdir "$d"; cp "$tmp"/FOR01*.DAT "$d"; cd "$d"
  t0=$(date +%s.%N); timeout 120 "$exe" "$f" > /dev/null 2>&1; rc=$?; t1=$(date +%s.%N)
  printf "%-20s rc=%-3s t=%6.3fs  " $n $rc $(awk -v a=$t0 -v b=$t1 'BEGIN{print b - a}')
  "$PYTHON" "$aqui/compara_tpf.py" output.*.txt "$aqui/referencia/$n.output.txt"
done
rm -rf "$tmp"
