#!/bin/bash
# Runs barrido on every input of test/gc3/entradas, test/gc3/entradas_ciclo and test/barrido/sistemas.
# Usage: ./corre_barrido.sh executable [nT nP nrand]
# Exit status 1 if any check fails in any system.
aqui=$(cd "$(dirname "$0")"; pwd); exe=$(readlink -f "$1"); shift
mkdir -p "$aqui/build"
tmp=$(mktemp -d); status=0
for f in "$aqui"/../gc3/entradas/*.txt "$aqui"/../gc3/entradas_ciclo/*.txt "$aqui"/sistemas/*.txt; do
  n=$(basename "$f" .txt); d="$tmp/$n"; mkdir "$d"; cp "$aqui"/../FOR01*.DAT "$d"; cp "$f" "$d/GCTHREE.DAT"; cd "$d"
  printf "%-45.45s " $n
  line=$(timeout 1800 "$exe" GCTHREE.DAT "$@" | tr -d '\r'); echo "$line"
  case "$line" in *"info    0  mass    0  fug    0  stab    0  gibbs    0"*) ;; *) status=1 ;; esac
  case "$line" in *CHECK*) status=1 ;; esac
  [ -f barrido_fallas.txt ] && cp barrido_fallas.txt "$aqui/build/${n}_fallas.txt"
  cd "$aqui"
done
rm -rf "$tmp"
exit $status