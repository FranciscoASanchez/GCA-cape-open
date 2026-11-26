#!/bin/bash
# Compares the d_c refitted by the old PARMOL with those of gca_load_legacy (new) for
# each TPF input in test/tpf/entradas, and the identity of the pure compound (old and
# new with the same d_c). Usage: ./dc_compara.sh (from test/verif_gca_vieja)
# X: extension of the executables (x on Linux, exe on Windows; set by the makefile)
X=${X:-x}
aqui=$(pwd); E="$aqui/../tpf/entradas"
tmp=$(mktemp -d); cp "$aqui"/../FOR01*.DAT "$tmp"; cd "$tmp"
peor_dc=0
for f in "$E"/*.txt; do
  n=$(basename "$f" .txt)
  timeout 60 "$aqui/dc_viejo.$X" "$f" 2>/dev/null | tr -d '\r' | awk 'NF==2 && $2 ~ /E/' > v.txt
  timeout 60 "$aqui/dc_nuevo.$X" "$f" 2>&1 | tr -d '\r' > nn.txt
  timeout 60 "$aqui/puro_viejo_nuevo.$X" "$f" 2>/dev/null | tr -d '\r' | awk '$1 ~ /^[0-9]+$/ && NF>=9' > p.txt
  paste v.txt nn.txt | awk -v n=$n -v pf=p.txt 'BEGIN{m=0;e=0;inf=0; while ((getline l < pf) > 0) {split(l,a); for (k=5;k<=6;k++) if (a[k]+0>dl) dl=a[k]+0; if (a[9]+0>eu) eu=a[9]+0}}
    {d=($2-$4); if (d<0) d=-d; r=d/$2; if (r>m) m=r; if ($9+0>e) e=$9+0; if ($10+0>inf) inf=$10}
    END{printf "%-20s NC=%-3d dc nuevo/viejo-1: %8.1e  Psat/Pfit-1: %8.1e  info: %d  |lnphi v-n|: %8.1e  Euler: %8.1e\n", n, NR, m, e, inf, dl, eu}'
done
cd "$aqui"; rm -rf "$tmp"
