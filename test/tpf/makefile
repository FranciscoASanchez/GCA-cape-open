# Regression of tpf (apps/tpf) against the outputs of TPfractionFlash v0.5.3 (referencia/)
#   make          builds tpf (-O2) and compares the 19 inputs
#   make debug    the same with tpf_dbg (-O0 -g -check bounds)
TOP = ../..
include $(TOP)/config.mk

regresion:
	$(MAKE) -C ../../apps/tpf tpf.$(X)
	PYTHON=$(PYTHON) ./corre_tpf.sh ../../apps/tpf/tpf.$(X)

debug:
	$(MAKE) -C ../../apps/tpf debug
	PYTHON=$(PYTHON) ./corre_tpf.sh ../../apps/tpf/tpf_dbg.$(X)
