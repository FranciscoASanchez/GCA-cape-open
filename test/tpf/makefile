# Regresión de tpf (apps/tpf) contra las salidas de TPfractionFlash v0.5.3 (referencia/)
#   make          compila tpf (-O2) y compara las 19 entradas
#   make debug    lo mismo con tpf_dbg.x (-O0 -g -check bounds)
regresion:
	$(MAKE) -C ../../apps/tpf tpf.x
	./corre_tpf.sh ../../apps/tpf/tpf.x

debug:
	$(MAKE) -C ../../apps/tpf debug
	./corre_tpf.sh ../../apps/tpf/tpf_dbg.x
