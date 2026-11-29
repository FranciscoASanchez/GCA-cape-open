#!/bin/bash
# Runs the instrumented GC3 on test/gc3/entradas and, for each input, a comparator that
# reads the model from GCTHREE.DAT and the dumps from fort.77.
# Usage: ./compara_dump.sh comparator [option] (from test/gc3; e.g. split_vs_dsub, stab_vs_gc3;
# the option is passed to the comparator)
# X: extension of the executables (x on Linux, exe on Windows; set by the makefile)
X=${X:-x}
aqui=$(pwd)
prog="$1"
tmp=$(mktemp -d)
for f in "$aqui"/entradas/*.txt; do
  n=$(basename "$f" .txt); d="$tmp/$n"; mkdir "$d"; cp "$aqui"/../FOR01*.DAT "$d"; cp "$f" "$d/GCTHREE.DAT"; cd "$d"
  timeout 60 "$aqui/build/gc3_instr.$X" > /dev/null 2>&1
  echo "$n"
  timeout 300 "$aqui/build/$prog.$X" GCTHREE.DAT fort.77 $2 | tr -d '\r'
  cd "$aqui"
done
rm -rf "$tmp"
