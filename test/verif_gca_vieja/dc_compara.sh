#!/bin/bash
# Compara los d_c que reajusta el PARMOL viejo con los de gca_load_legacy (nuevo) para
# cada entrada de TPF de test/tpf/entradas, y la identidad del compuesto puro (viejo y
# nuevo con los mismos d_c). Uso: ./dc_compara.sh (desde test/verif_gca_vieja)
aqui=$(pwd); E=$aqui/../tpf/entradas
tmp=$(mktemp -d); cp $aqui/../FOR01*.DAT $tmp; cd $tmp
peor_dc=0
for f in $E/*.txt; do
  n=$(basename $f .txt)
  timeout 60 $aqui/dc_viejo.x "$f" 2>/dev/null | awk 'NF==2 && $2 ~ /E/' > v.txt
  timeout 60 $aqui/dc_nuevo.x "$f" > nn.txt 2>&1
  timeout 60 $aqui/puro_viejo_nuevo.x "$f" 2>/dev/null | awk '$1 ~ /^[0-9]+$/ && NF>=9' > p.txt
  paste v.txt nn.txt | awk -v n=$n -v pf=p.txt 'BEGIN{m=0;e=0;inf=0; while ((getline l < pf) > 0) {split(l,a); for (k=5;k<=6;k++) if (a[k]+0>dl) dl=a[k]+0; if (a[9]+0>eu) eu=a[9]+0}}
    {d=($2-$4); if (d<0) d=-d; r=d/$2; if (r>m) m=r; if ($9+0>e) e=$9+0; if ($10+0>inf) inf=$10}
    END{printf "%-20s NC=%-3d dc nuevo/viejo-1: %8.1e  Psat/Pfit-1: %8.1e  info: %d  |lnphi v-n|: %8.1e  Euler: %8.1e\n", n, NR, m, e, inf, dl, eu}'
done
cd $aqui; rm -rf $tmp
