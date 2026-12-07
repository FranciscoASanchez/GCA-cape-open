# capi: shared library of the GCA-EoS package with a C interface (src/capi.f90, gcaeos.h)
#   make        builds gcaeos.dll + gcaeos.lib (Windows) or libgcaeos.so (Linux)
#   make test   builds test_capi (C, only through gcaeos.h) and runs it on inputs of test/gc3
TOP = ..
include $(TOP)/config.mk
SRC = ../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/gca_database.f90 $(SRC)/linalg.f90 $(SRC)/flash_lv.f90 \
          $(SRC)/multiphase_types.f90 $(SRC)/pure_solids.f90 $(SRC)/rr_multiphase.f90 $(SRC)/phase_split.f90 \
          $(SRC)/stability.f90 $(SRC)/multiflash.f90 $(SRC)/ideal_gas.f90 $(SRC)/enthalpy.f90 $(SRC)/flash_spec.f90 \
          $(SRC)/capi.f90
IN = ../test/gc3/entradas
DATA = ../test/
ifeq ($(OS),Windows_NT)
  LIBFILE = gcaeos.dll
else
  LIBFILE = libgcaeos.so
endif

lib: $(LIBFILE)

$(LIBFILE): $(FUENTES)
	mkdir -p mod
	$(FC) $(OPT2) $(DIAG) $(SHARED) $(call modules,mod) $(call objdir,mod) $(call shlib,gcaeos) $(FUENTES)

test_capi.$(X): test_capi.c gcaeos.h $(LIBFILE)
	$(CC) $(CFLAGS) test_capi.c $(call clib,gcaeos) $(call cexe,test_capi.$(X))

# Cases: CO2 + EtOH + H2O at 313 K and 20 bar (CO2_EtOH_H2O_cas.txt: the input of test/gc3 with CAS numbers
# after the names, the one of water with a wrong check digit, to be ignored); a binary of MeOH_HC_eteres with two liquids at 1 atm
# (and its bubble and dew points); timko (8 compounds, five absent) near the critical point of CO2 (no
# vapour-fraction flashes: its bubble point at 100 bar is among three liquids);
# water with an absent compound (pure: bubble = dew)
test_threads.$(X): test_threads.c gcaeos.h $(LIBFILE)
	$(CC) $(CFLAGS) test_threads.c $(call clib,gcaeos) $(call cexe,test_threads.$(X))

test_db.$(X): test_db.c gcaeos.h $(LIBFILE)
	$(CC) $(CFLAGS) test_db.c $(call clib,gcaeos) $(call cexe,test_db.$(X))

# test_threads: 8 threads at once, each with its own instances (created twice), TP flashes and the dew
# and bubble points of their products; results identical to the sequential run
# test_db: the same system from a compound database (written by tools/legacy_to_db.py, compounds named
# by CAS and by name in other case): flashes and properties identical to those from the input file
test: test_capi.$(X) test_threads.$(X) test_db.$(X)
	$(PYTHON) ../tools/legacy_to_db.py CO2_EtOH_H2O_cas.txt > compounds_test.csv
	./test_db.$(X) CO2_EtOH_H2O_cas.txt compounds_test.csv $(DATA) "124-38-9; ETHANOL;h2o" 0.4 0.05 0.55
	./test_threads.$(X) CO2_EtOH_H2O_cas.txt $(DATA) 8 0.4 0.05 0.55
	./test_capi.$(X) CO2_EtOH_H2O_cas.txt $(DATA) 313.15 2e6 0.4 0.05 0.55
	./test_capi.$(X) $(IN)/MeOH_HC_eteres.txt $(DATA) 330 101325 0 0.4711 0 0 0 0 0.5289
	./test_capi.$(X) $(IN)/timko.txt $(DATA) 303.15 1e7 0 0.2658 0.7215 0 0 0 0 0.0127 novf
	./test_capi.$(X) $(IN)/H2O_1_DeNaph_decilnaftaleno.txt $(DATA) 500 2e6 0 1

clean:
	rm -rf mod $(CLEANFILES) *.dll *.lib *.exp *.so

.PHONY: lib test clean
