# tools: compound database build (build_compounds.py + fit_dc)
#   make compounds   builds pure-properties/compounds.csv from the author's spreadsheets (local, not in git)
#   make grupos      data/FOR010.DAT ... FOR015.DAT (group databases of the compound database and of the
#                    CAPE-OPEN package) from the author's spreadsheet (ODS = path of GCA-EoS.ods); test/ keeps
#                    its own copy, frozen, for the regression tests
#   make burcat      pure-properties/ideal_gas_burcat.csv: Passut-Danner coefficients fitted to the Burcat
#                    database (BURCAT = path of BURCAT.THR, local download, not in git); then make compounds
TOP = ..
include $(TOP)/config.mk
SRC = ../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/gca_database.f90
PP = ../pure-properties

compounds: build/fit_dc.$(X)
	cd .. && $(PYTHON) tools/build_compounds.py check
	./build/fit_dc.$(X) $(PP)/build/fit_check.csv ../data/ $(PP)/build/fit_check.tsv
	cd .. && $(PYTHON) tools/build_compounds.py prepare
	./build/fit_dc.$(X) $(PP)/build/fit_db.csv ../data/ $(PP)/build/fit_out.tsv
	./build/fit_dc.$(X) $(PP)/build/fit_db300.csv ../data/ $(PP)/build/fit_out300.tsv
	cd .. && $(PYTHON) tools/build_compounds.py pair
	./build/fit_dc.$(X) $(PP)/build/fit_pair.csv ../data/ $(PP)/build/fit_pair_out.tsv
	./build/fit_dc.$(X) $(PP)/build/fit_pair300.csv ../data/ $(PP)/build/fit_pair300_out.tsv
	cd .. && $(PYTHON) tools/build_compounds.py merge

ODS ?= $(USERPROFILE)/Google Drive/GCA-EoS.ods
grupos:
	cd .. && $(PYTHON) tools/ods_to_for.py "$(ODS)" data

BURCAT ?= ../site-files-ideal_gas/5) BURCAT.THR.txt
burcat:
	cd .. && $(PYTHON) tools/burcat_to_pd.py "$(patsubst ../%,%,$(BURCAT))" pure-properties/compounds.csv pure-properties/ideal_gas_burcat.csv

build/fit_dc.$(X): $(FUENTES) fit_dc.f90
	mkdir -p build/mod
	$(FC) $(OPT2) $(CHECKB) $(DIAG) $(call modules,build/mod) $(call objdir,build/mod) $(call exe,build/fit_dc.$(X)) $(FUENTES) fit_dc.f90

clean:
	rm -rf build

.PHONY: compounds grupos burcat clean
