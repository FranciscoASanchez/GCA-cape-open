# tools: compound database build (build_compounds.py + fit_dc)
#   make compounds   builds pure-properties/compounds.csv from the author's spreadsheets (local, not in git)
TOP = ..
include $(TOP)/config.mk
SRC = ../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/gca_database.f90
PP = ../pure-properties

compounds: build/fit_dc.$(X)
	cd .. && $(PYTHON) tools/build_compounds.py check
	./build/fit_dc.$(X) $(PP)/build/fit_check.csv ../test/ $(PP)/build/fit_check.tsv
	cd .. && $(PYTHON) tools/build_compounds.py prepare
	./build/fit_dc.$(X) $(PP)/build/fit_db.csv ../test/ $(PP)/build/fit_out.tsv
	cd .. && $(PYTHON) tools/build_compounds.py merge

build/fit_dc.$(X): $(FUENTES) fit_dc.f90
	mkdir -p build/mod
	$(FC) $(OPT2) $(CHECKB) $(DIAG) $(call modules,build/mod) $(call objdir,build/mod) $(call exe,build/fit_dc.$(X)) $(FUENTES) fit_dc.f90

clean:
	rm -rf build

.PHONY: compounds clean
