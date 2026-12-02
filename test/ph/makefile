# (P, H) flash (flash_spec) on the inputs of test/gc3 (ph_test.f90): Cp against differences of H,
# PH from two starting temperatures, and a path with memory; the same for (P, S); llv_test.f90:
# PH and PS of a binary at its liquid-liquid-vapour temperature (narrow-boiling)
TOP = ../..
include $(TOP)/config.mk
SRC = ../../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/linalg.f90 \
          $(SRC)/multiphase_types.f90 $(SRC)/pure_solids.f90 $(SRC)/rr_multiphase.f90 $(SRC)/phase_split.f90 \
          $(SRC)/stability.f90 $(SRC)/multiflash.f90 $(SRC)/ideal_gas.f90 $(SRC)/enthalpy.f90 $(SRC)/flash_spec.f90

ph: build/ph_test.$(X) build/llv_test.$(X)
	X=$(X) ./corre_ph.sh build/ph_test.$(X)
	mkdir -p build/llv
	cp ../FOR01*.DAT build/llv
	cp ../gc3/entradas/MeOH_HC_eteres.txt build/llv/GCTHREE.DAT
	cd build/llv && ../llv_test.$(X) GCTHREE.DAT

build/ph_test.$(X): $(FUENTES) ph_test.f90
	mkdir -p build/mod
	$(FC) $(OPT2) $(DIAG) $(call modules,build/mod) $(call objdir,build/mod) $(call exe,build/ph_test.$(X)) $(FUENTES) ph_test.f90

build/llv_test.$(X): $(FUENTES) llv_test.f90
	mkdir -p build/modl
	$(FC) $(OPT2) $(DIAG) $(call modules,build/modl) $(call objdir,build/modl) $(call exe,build/llv_test.$(X)) $(FUENTES) llv_test.f90

clean:
	rm -rf build

.PHONY: ph clean