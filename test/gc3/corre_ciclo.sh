#!/bin/bash
# Runs apps/gc3 on test/gc3/entradas_ciclo (inputs where GC3 enters an infinite loop) and checks
# that every point ends as stable (GCTHREE.SAL: "Points: N (converged N, ...").
# Usage: ./corre_ciclo.sh executable [arguments]
aqui=$(cd "$(dirname "$0")"; pwd); exe=$(readlink -f "$1"); shift
tmp=$(mktemp -d); status=0
for f in "$aqui"/entradas_ciclo/*.txt; do
  n=$(basename "$f" .txt); d="$tmp/$n"; mkdir "$d"; cp "$aqui"/../FOR01*.DAT "$d"; cp "$f" "$d/GCTHREE.DAT"; cd "$d"
  timeout 120 "$exe" "$@" > /dev/null 2>&1; rc=$?
  line=$(grep "^Points:" GCTHREE.SAL | tr -d '\r')
  np=$(echo "$line" | sed 's/^Points: \([0-9]*\).*/\1/'); nc=$(echo "$line" | sed 's/.*(converged \([0-9]*\).*/\1/')
  if [ "$rc" = 0 ] && [ -n "$np" ] && [ "$np" = "$nc" ]; then r=OK; else r=FAILS; status=1; fi
  printf "%-60.60s rc=%-3s %s  %s\n" $n $rc "$r" "$line"
  cd "$aqui"
done
rm -rf "$tmp"
exit $status
