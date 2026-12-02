# gc3hs: multiphase (P, H) and (P, S) flashes with the GCA-EoS (input and output files of GC3)
#   make          builds gc3hs.x (gc3hs.exe on Windows) with -O2
#   make debug    builds gc3hs_dbg.x (-O0 -g -check bounds)
TOP = ../..
include $(TOP)/config.mk
SRC = ../../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/linalg.f90 \
          $(SRC)/multiphase_types.f90 $(SRC)/pure_solids.f90 $(SRC)/rr_multiphase.f90 $(SRC)/phase_split.f90 \
          $(SRC)/stability.f90 $(SRC)/multiflash.f90 $(SRC)/ideal_gas.f90 $(SRC)/enthalpy.f90 $(SRC)/flash_spec.f90

gc3hs.$(X): $(FUENTES) gc3hs.f90
	mkdir -p mod
	$(FC) $(OPT2) $(DIAG) $(call modules,mod) $(call objdir,mod) $(call exe,gc3hs.$(X)) $(FUENTES) gc3hs.f90

debug: gc3hs_dbg.$(X)
gc3hs_dbg.$(X): $(FUENTES) gc3hs.f90
	mkdir -p mod_dbg
	$(FC) $(OPT0) $(CHECKB) $(DIAG) $(call modules,mod_dbg) $(call objdir,mod_dbg) $(call exe,gc3hs_dbg.$(X)) $(FUENTES) gc3hs.f90

clean:
	rm -rf mod mod_dbg $(CLEANFILES)
