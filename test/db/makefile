# Compound database (src/gca_database.f90): for each input file, its compounds are written as a
# database with tools/legacy_to_db.py and the model read from it is compared with the model read from
# the input file (db_vs_input.f90: identical bit by bit; reverse order; absent compound)
TOP = ../..
include $(TOP)/config.mk
SRC = ../../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/gca_database.f90
# Inputs without own group parameters (they are not per compound and do not go to the database) and
# with the molar mass of every compound (required by the database; GC3 does not need it, so many of its
# inputs have M = 0): association 2B (EtOH, water), none, two compounds with omega > 0 and a saturation
# point, 1A (acetic acid)
CASOS = ../../capi/CO2_EtOH_H2O_cas.txt ../gc3/entradas/benceno_tolueno.txt ../gc3/entradas/trioxano_HC_C3H6O2.txt \
        ../tpf/entradas/dihexilamina_agua.txt ../tpf/entradas/HAc_nC6_1A.txt

db: build/db_vs_input.$(X)
	mkdir -p build/csv
	for f in $(CASOS); do \
	  b=build/csv/$$(basename $$f .txt).csv; \
	  $(PYTHON) ../../tools/legacy_to_db.py $$f > $$b || exit 1; \
	  echo "$$f"; \
	  ./build/db_vs_input.$(X) $$f $$b || exit 1; \
	done

build/db_vs_input.$(X): $(FUENTES) db_vs_input.f90
	mkdir -p build/mod
	$(FC) $(OPT2) $(DIAG) $(CHECKB) $(call modules,build/mod) $(call objdir,build/mod) $(call exe,build/db_vs_input.$(X)) $(FUENTES) db_vs_input.f90

clean:
	rm -rf build

.PHONY: db clean
