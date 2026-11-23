#!/bin/bash
# Corre tpf (apps/tpf) sobre test/tpf/entradas y compara con test/tpf/referencia.
# Uso: ./corre_tpf.sh [ejecutable]   (por defecto ../../apps/tpf/tpf.x)
export LC_NUMERIC=C
aqui=$(cd $(dirname $0); pwd); exe=${1:-$aqui/../../apps/tpf/tpf.x}; exe=$(readlink -f $exe)
tmp=$(mktemp -d); cp $aqui/../FOR01*.DAT $tmp
for f in $aqui/entradas/*.txt; do
  n=$(basename $f .txt); d=$tmp/$n; mkdir $d; cp $tmp/FOR01*.DAT $d; cd $d
  t0=$(date +%s.%N); timeout 120 $exe $f > /dev/null 2>&1; rc=$?; t1=$(date +%s.%N)
  printf "%-20s rc=%-3s t=%6.3fs  " $n $rc $(echo "$t1 - $t0" | bc)
  python3 $aqui/compara_tpf.py output.*.txt $aqui/referencia/$n.output.txt
done
rm -rf $tmp
