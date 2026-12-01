# Regression of tpf (apps/tpf) against the outputs of TPfractionFlash v0.5.3 (referencia/)
#   make          builds tpf (-O2) and compares the 19 inputs
#   make debug    the same with tpf_dbg (-O0 -g -check bounds)
#   make sens     sensitivity of flash_beta (d xi/d z, d xi/d ln spec, d xi/d beta) against
#                 finite differences, on the first points of each input
#   make memoria  memory of flash_beta (flash_lv_memory): perturbations around each point and
#                 path through the points, against the flash without memory
TOP = ../..
include $(TOP)/config.mk
SRC = ../../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/linalg.f90 $(SRC)/flash_lv.f90
# Points per input file in "make sens"
NSENS = 6

regresion:
	$(MAKE) -C ../../apps/tpf tpf.$(X)
	PYTHON=$(PYTHON) ./corre_tpf.sh ../../apps/tpf/tpf.$(X)

debug:
	$(MAKE) -C ../../apps/tpf debug
	PYTHON=$(PYTHON) ./corre_tpf.sh ../../apps/tpf/tpf_dbg.$(X)

sens: sens_flash.$(X)
	@d=$$(mktemp -d); cp ../FOR01*.DAT $$d; cd $$d; \
	  for f in "$(CURDIR)"/entradas/*.txt; do "$(CURDIR)/sens_flash.$(X)" "$$f" $(NSENS) | tr -d '\r' | grep -E "^#|CHECK|failed"; done; \
	  cd "$(CURDIR)"; rm -rf $$d

sens_flash.$(X): $(FUENTES) sens_flash.f90
	mkdir -p mod_sens
	$(FC) $(OPT2) -traceback $(DIAG) $(call modules,mod_sens) $(call exe,sens_flash.$(X)) $(FUENTES) sens_flash.f90

memoria: memoria.$(X)
	@d=$$(mktemp -d); cp ../FOR01*.DAT $$d; cd $$d; \
	  for f in "$(CURDIR)"/entradas/*.txt; do "$(CURDIR)/memoria.$(X)" "$$f" | tr -d '\r'; done > salida.txt; \
	  cat salida.txt; r=0; if grep -q CHECK salida.txt; then r=1; echo "memoria: CHECK"; fi; \
	  cd "$(CURDIR)"; rm -rf $$d; exit $$r

memoria.$(X): $(FUENTES) memoria.f90
	mkdir -p mod_mem
	$(FC) $(OPT2) -traceback $(DIAG) $(call modules,mod_mem) $(call exe,memoria.$(X)) $(FUENTES) memoria.f90

clean:
	rm -rf mod_sens mod_mem $(CLEANFILES)
