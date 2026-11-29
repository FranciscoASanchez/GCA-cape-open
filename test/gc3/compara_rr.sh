#!/bin/bash
# Runs the instrumented GC3 on test/gc3/entradas and compares the ported routines with
# its dumps (rr_vs_piton). Usage: ./compara_rr.sh (from test/gc3)
# X: extension of the executables (x on Linux, exe on Windows; set by the makefile)
X=${X:-x}
aqui=$(pwd)
tmp=$(mktemp -d)
for f in "$aqui"/entradas/*.txt; do
  n=$(basename "$f" .txt); d="$tmp/$n"; mkdir "$d"; cp "$aqui"/../FOR01*.DAT "$d"; cp "$f" "$d/GCTHREE.DAT"; cd "$d"
  timeout 60 "$aqui/build/gc3_instr.$X" > /dev/null 2>&1
  echo "$n"
  "$aqui/build/rr_vs_piton.$X" fort.77 | tr -d '\r'
  cd "$aqui"
done
rm -rf "$tmp"
