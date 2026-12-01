#!/bin/bash
# Runs ph_test on the inputs of test/gc3 (each in a temporary directory with the group database);
# exit status 1 if any input fails the acceptance criteria of ph_test
# Usage: ./corre_ph.sh build/ph_test.x
X=${X:-x}
prog="$(pwd)/$1"
aqui=$(pwd)
tmp=$(mktemp -d)
status=0
for f in "$aqui"/../gc3/entradas/*.txt "$aqui"/../gc3/entradas_ciclo/*.txt; do
  n=$(basename "$f" .txt); d="$tmp/$n"; mkdir "$d"; cp "$aqui"/../FOR01*.DAT "$d"; cp "$f" "$d/GCTHREE.DAT"; cd "$d"
  echo "$n"
  "$prog" GCTHREE.DAT | tr -d '\r'
  if [ ${PIPESTATUS[0]} -ne 0 ]; then status=1; fi
  cd "$aqui"
done
rm -rf "$tmp"
if [ $status -ne 0 ]; then echo "ph_test: FAILED"; else echo "ph_test: OK"; fi
exit $status