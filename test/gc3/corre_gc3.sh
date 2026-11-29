#!/bin/bash
# Runs a GC3-like program (reads GCTHREE.DAT, writes datter.dat) on test/gc3/entradas and
# compares with test/gc3/referencia.
# Usage: ./corre_gc3.sh executable [arguments of the executable]
# PYTHON: Python interpreter (python3 on Linux, python on Windows; set by the makefile)
# EXCEPCIONES: if set, strict comparison with that exceptions file (compara_gc3.py --strict);
#   the script then exits with status 1 if any input fails
export LC_NUMERIC=C
PYTHON=${PYTHON:-python3}
aqui=$(cd "$(dirname "$0")"; pwd); exe=$(readlink -f "$1"); shift
tmp=$(mktemp -d); status=0
for f in "$aqui"/entradas/*.txt; do
  n=$(basename "$f" .txt); d="$tmp/$n"; mkdir "$d"; cp "$aqui"/../FOR01*.DAT "$d"; cp "$f" "$d/GCTHREE.DAT"; cd "$d"
  t0=$(date +%s.%N); timeout 60 "$exe" "$@" > /dev/null 2>&1; rc=$?; t1=$(date +%s.%N)
  printf "%-45.45s rc=%-3s t=%6.3fs  " $n $rc $(awk -v a=$t0 -v b=$t1 'BEGIN{print b - a}')
  if [ -n "$EXCEPCIONES" ]; then
    "$PYTHON" "$aqui/compara_gc3.py" datter.dat "$aqui/referencia/$n.datter.txt" --strict "$aqui/$EXCEPCIONES" || status=1
  else
    "$PYTHON" "$aqui/compara_gc3.py" datter.dat "$aqui/referencia/$n.datter.txt"
  fi
done
rm -rf "$tmp"
exit $status
