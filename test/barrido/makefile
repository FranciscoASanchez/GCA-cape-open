# Robustness sweep of the multiphase flash (barrido.f90) on the systems of test/gc3
#   make            builds barrido and runs it on test/gc3/entradas and entradas_ciclo
#   make ARGS="nT nP nrand"   grid size and random compositions of the stability check
#   make reducido   reduced grid (6 6 50), used by make pruebas: a target instead of ARGS="..." from
#                   the top makefile (quotes make GNU make run the recipe with the sh of Git, whose
#                   /usr/bin/link then hides the linker of Visual Studio)
# Failures of each system in build/<system>_fallas.txt
TOP = ../..
include $(TOP)/config.mk
SRC = ../../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/linalg.f90 \
          $(SRC)/multiphase_types.f90 $(SRC)/pure_solids.f90 $(SRC)/rr_multiphase.f90 $(SRC)/phase_split.f90 \
          $(SRC)/stability.f90 $(SRC)/multiflash.f90
ARGS = 12 12 100

barrido: build/barrido.$(X)
	X=$(X) ./corre_barrido.sh build/barrido.$(X) $(ARGS)

reducido: build/barrido.$(X)
	X=$(X) ./corre_barrido.sh build/barrido.$(X) 6 6 50

# Memory mode (multiflash_memory): every flash with the memory, checked and compared with the flash
# without memory; reduced grid in make pruebas, with the complete stability test (1) and with the
# automatic one (3: quick test, then the complete test of the same conditions, as at the converged
# state of a recycle loop)
memoria: build/barrido.$(X)
	X=$(X) ./corre_barrido.sh build/barrido.$(X) 6 6 50 0 1
	X=$(X) ./corre_barrido.sh build/barrido.$(X) 6 6 50 0 3

# Sensitivity of the split (memory mode 2): perturbations of 1e-5 around the points of a reduced grid,
# extrapolation against the exact flash
sensibilidad: build/barrido.$(X)
	X=$(X) ./corre_barrido.sh build/barrido.$(X) 4 4 10 0 4

build/barrido.$(X): $(FUENTES) barrido.f90
	mkdir -p build/mod
	$(FC) $(OPT2) $(DIAG) $(call modules,build/mod) $(call objdir,build/mod) $(call exe,build/barrido.$(X)) $(FUENTES) barrido.f90

clean:
	rm -rf build

.PHONY: barrido reducido memoria sensibilidad clean
