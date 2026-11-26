# tpf: L-V flash with vaporized fraction (TPfractionFlash input format)
#   make          builds tpf.x (tpf.exe on Windows) with -O2
#   make debug    builds tpf_dbg.x (-O0 -g -check bounds)
TOP = ../..
include $(TOP)/config.mk
SRC = ../../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/linalg.f90 $(SRC)/flash_lv.f90

tpf.$(X): $(FUENTES) tpf.f90
	mkdir -p mod
	$(FC) $(OPT2) $(DIAG) $(call modules,mod) $(call exe,tpf.$(X)) $(FUENTES) tpf.f90

debug: tpf_dbg.$(X)
tpf_dbg.$(X): $(FUENTES) tpf.f90
	mkdir -p mod_dbg
	$(FC) $(OPT0) $(CHECKB) $(DIAG) $(call modules,mod_dbg) $(call exe,tpf_dbg.$(X)) $(FUENTES) tpf.f90

clean:
	rm -rf mod mod_dbg $(CLEANFILES)
