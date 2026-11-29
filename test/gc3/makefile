# Regression of the multiphase flash against GC3 1.5.3.1 (legacy program in ~/Dropbox/Fortran/GC3)
#
#   make           builds GC3 from the legacy sources (versions of the GC3 makefile) and runs
#                  the inputs of entradas/ against referencia/ (checks the reference on this machine)
#   make LEGACY=<path>   if the old programs are somewhere else (default in config.mk)
#
# entradas/: 31 GCA inputs that GC3 completes (copies of GC3/Archivos de entrada, with the
# solid flag added to the first line where missing, plus a VLLE case and a case with a pure
# solid; see origen.txt). entradas_ciclo/: 6 inputs
# where GC3 enters an infinite loop (stability says unstable, DSUB removes the added phase).
# referencia/: datter.dat of GC3 1.5.3.1 with GCA 1.13.6.2 (identical with the 8c patch).
TOP = ../..
include $(TOP)/config.mk
GC3SRC = $(LEGACY)/GC3/src
FUENTES_GC3 = GCA-v1.13.6.2.f90 CEOS-0.3.5.0.f90 thermopack-v0.4.1.f90 RKPR-v0.3.6.f90 PCSAFT-v0.8.0.F90 \
              sanchez-lacombe-v0.2.0.f90 MTCEOS-0.0.5.f90 SAFT-v0.2.0.f90 fugacityFromGF-v0.6.1.f90 \
              UNIFAC-v0.0.3.f90 NRTL-v0.2.0.f90 UNIQUACFAC_T-v0.2.0.f90 Hayden+OConnell-1.0.0.f90 PHUB-v0.1.0.f90 \
              GC3-1.5.3.1.f90

regresion: build/gc3_viejo.$(X)
	PYTHON=$(PYTHON) ./corre_gc3.sh build/gc3_viejo.$(X)

build/gc3_viejo.$(X): $(addprefix $(GC3SRC)/,$(FUENTES_GC3))
	mkdir -p build
	$(FC) $(OPT2) $(DIAG) $(call modules,build) $(call objdir,build) $(call exe,build/gc3_viejo.$(X)) $(addprefix $(GC3SRC)/,$(FUENTES_GC3))

# Ported routines against GC3, call by call (rr_vs_piton.f90): rr_multi vs PITON and the
# pure-solid fugacity vs SRKPUR, with the data dumped by an instrumented copy of GC3
SRC = ../../src
FUENTES_GC3_SIN_GC3 = $(filter-out GC3-1.5.3.1.f90,$(FUENTES_GC3))
NUEVOS_RR = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
            $(SRC)/fugacity.f90 $(SRC)/linalg.f90 $(SRC)/multiphase_types.f90 $(SRC)/pure_solids.f90 \
            $(SRC)/rr_multiphase.f90

rr: build/gc3_instr.$(X) build/rr_vs_piton.$(X)
	X=$(X) ./compara_rr.sh

build/GC3-instr.f90: $(GC3SRC)/GC3-1.5.3.1.f90 instrumenta_gc3.py
	mkdir -p build/instr
	$(PYTHON) instrumenta_gc3.py $(GC3SRC)/GC3-1.5.3.1.f90 build/GC3-instr.f90

build/gc3_instr.$(X): build/GC3-instr.f90 $(addprefix $(GC3SRC)/,$(FUENTES_GC3_SIN_GC3))
	mkdir -p build/instr
	$(FC) $(OPT2) $(DIAG) $(call modules,build/instr) $(call objdir,build/instr) $(call exe,build/gc3_instr.$(X)) $(addprefix $(GC3SRC)/,$(FUENTES_GC3_SIN_GC3)) build/GC3-instr.f90

# phase_properties vs NTOPI and split_ss_gdem vs DSUB (split_vs_dsub.f90), same procedure
NUEVOS_SPLIT = $(NUEVOS_RR) $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/phase_split.f90

split: build/gc3_instr.$(X) build/split_vs_dsub.$(X)
	X=$(X) ./compara_dump.sh split_vs_dsub

# Stability routines vs PURE, MURML(FSTAB) and ONEDIR (stab_vs_gc3.f90), same procedure
NUEVOS_STAB = $(NUEVOS_SPLIT) $(SRC)/stability.f90

stab: build/gc3_instr.$(X) build/stab_vs_gc3.$(X)
	X=$(X) ./compara_dump.sh stab_vs_gc3

# Same, with the d_c of GC3 (to separate the differences caused by finding 18)
stab_dc: build/gc3_instr.$(X) build/stab_vs_gc3.$(X)
	X=$(X) ./compara_dump.sh stab_vs_gc3 gc3dc

build/stab_vs_gc3.$(X): stab_vs_gc3.f90 $(NUEVOS_STAB)
	mkdir -p build/nuevo
	$(FC) $(OPT0) $(CHECKB) $(DIAG) $(call modules,build/nuevo) $(call objdir,build/nuevo) $(call exe,build/stab_vs_gc3.$(X)) $(NUEVOS_STAB) stab_vs_gc3.f90

# split_newton vs MURML(PHASN) (newton_vs_murml.f90), same procedure; newton_dc with the d_c of GC3
newton: build/gc3_instr.$(X) build/newton_vs_murml.$(X)
	X=$(X) ./compara_dump.sh newton_vs_murml

newton_dc: build/gc3_instr.$(X) build/newton_vs_murml.$(X)
	X=$(X) ./compara_dump.sh newton_vs_murml gc3dc

build/newton_vs_murml.$(X): newton_vs_murml.f90 $(NUEVOS_STAB)
	mkdir -p build/nuevo
	$(FC) $(OPT0) $(CHECKB) $(DIAG) $(call modules,build/nuevo) $(call objdir,build/nuevo) $(call exe,build/newton_vs_murml.$(X)) $(NUEVOS_STAB) newton_vs_murml.f90

# apps/gc3 (new program: flash_tp_multi, ideal gas, enthalpy) on the inputs, against referencia/,
# with the constants of GC3 (-gc3); strict: printed values within one unit of the last digit,
# except the points of excepciones.txt
nuevo:
	$(MAKE) -C ../../apps/gc3
	PYTHON=$(PYTHON) EXCEPCIONES=excepciones.txt ./corre_gc3.sh ../../apps/gc3/gc3.$(X) -gc3

# apps/gc3 on the inputs where GC3 enters an infinite loop: every point must end as stable
ciclo:
	$(MAKE) -C ../../apps/gc3
	X=$(X) ./corre_ciclo.sh ../../apps/gc3/gc3.$(X) -gc3

build/split_vs_dsub.$(X): split_vs_dsub.f90 $(NUEVOS_SPLIT)
	mkdir -p build/nuevo
	$(FC) $(OPT0) $(CHECKB) $(DIAG) $(call modules,build/nuevo) $(call objdir,build/nuevo) $(call exe,build/split_vs_dsub.$(X)) $(NUEVOS_SPLIT) split_vs_dsub.f90

build/rr_vs_piton.$(X): rr_vs_piton.f90 $(NUEVOS_RR)
	mkdir -p build/nuevo
	$(FC) $(OPT0) $(CHECKB) $(DIAG) $(call modules,build/nuevo) $(call objdir,build/nuevo) $(call exe,build/rr_vs_piton.$(X)) $(NUEVOS_RR) rr_vs_piton.f90

clean:
	rm -rf build
