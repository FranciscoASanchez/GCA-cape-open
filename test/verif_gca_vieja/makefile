# Verification of the old GCA (programs in ~/Dropbox/Fortran) against gca_model.
#
#   make                  builds and runs verif (old vs new vs finite differences) on A-D
#   make zmax             compares ZMAX with the new volume solver
#   make rendimiento      evaluations and time: ZMAX against the new solver (-O2)
#   make fug              ln phi and derivatives (src/fugacity.f90): old, finite differences and identities
#   make rendimiento_fug  time of GCEOS against lnphi_TP (-O2)
#   make dc               d_c refitted to (Tsat, Psat): old PARMOL against gca_load_legacy
#                         on the inputs of test/tpf (and ln phi of the pure compounds with the same d_c)
#   make LEGACY=<path>    if the old programs are somewhere else (default in config.mk)
#
# VIEJA: file of the old GCA to verify (by default 1.14.0.0 from TPfractionFlash, which
# already has the patch; with 1.13.6.2 the error of finding 8c is reproduced).
TOP     = ../..
include $(TOP)/config.mk
VIEJA  ?= $(LEGACY)/TPfractionFlash/src/GCA-v1.14.0.0.f90
SRC     = ../../src
FLAGS   = $(OPT0) $(FPE0) $(DIAG)
# Same without floating-point exceptions trapping (puro_viejo_nuevo)
FLAGS_NOFPE = $(OPT0) $(DIAG)

verif: verif.$(X)
	./verif.$(X) viejo_A.txt nuevo_A.txt puntos_A.txt
	./verif.$(X) viejo_B.txt nuevo_B.txt puntos_B.txt
	./verif.$(X) viejo_C.txt nuevo_C.txt puntos_C.txt
	./verif.$(X) viejo_D.txt nuevo_D.txt puntos_D.txt

zmax: zmax_vs_nuevo.$(X)
	./zmax_vs_nuevo.$(X) viejo_A.txt nuevo_A.txt 250 600 8 0.3 0.7
	./zmax_vs_nuevo.$(X) viejo_B.txt nuevo_B.txt 250 650 8 0.3 0.7
	./zmax_vs_nuevo.$(X) viejo_C.txt nuevo_C.txt 250 650 8 0.3 0.7
	./zmax_vs_nuevo.$(X) viejo_D.txt nuevo_D.txt 250 650 8 0.76 0.11 0.13

rendimiento: rendimiento_zmax.$(X)
	./rendimiento_zmax.$(X) viejo_A.txt nuevo_A.txt 250 600 8 0.3 0.7
	./rendimiento_zmax.$(X) viejo_B.txt nuevo_B.txt 250 650 8 0.3 0.7
	./rendimiento_zmax.$(X) viejo_C.txt nuevo_C.txt 250 650 8 0.3 0.7
	./rendimiento_zmax.$(X) viejo_D.txt nuevo_D.txt 250 650 8 0.76 0.11 0.13

rendimiento_fug: rendimiento_fug.$(X)
	./rendimiento_fug.$(X) viejo_A.txt nuevo_A.txt 250 600 8 0.3 0.7
	./rendimiento_fug.$(X) viejo_B.txt nuevo_B.txt 250 650 8 0.3 0.7
	./rendimiento_fug.$(X) viejo_C.txt nuevo_C.txt 250 650 8 0.3 0.7
	./rendimiento_fug.$(X) viejo_D.txt nuevo_D.txt 250 650 8 0.76 0.11 0.13

rendimiento_fug.$(X): gca_vieja_O2.$(O) rendimiento_fug.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 $(SRC)/fugacity.f90
	$(FC) $(OPT2) $(DIAG) $(call modules,.) $(call exe,rendimiento_fug.$(X)) $(SRC)/association.f90 $(SRC)/gca_model.f90 \
	  $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 $(SRC)/fugacity.f90 rendimiento_fug.f90 gca_vieja_O2.$(O) strlen_ext.f90

# To measure times, the old and the new code with the same optimization (-O2)
gca_vieja_O2.$(O): $(VIEJA)
	$(FC) $(OPT2) $(DIAG) $(call obj,gca_vieja_O2.$(O)) "$(VIEJA)"

rendimiento_zmax.$(X): gca_vieja_O2.$(O) rendimiento_zmax.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90
	$(FC) $(OPT2) $(DIAG) $(call modules,.) $(call exe,rendimiento_zmax.$(X)) \
	  $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 rendimiento_zmax.f90 gca_vieja_O2.$(O) strlen_ext.f90

gca_vieja.$(O): $(VIEJA)
	$(FC) $(FLAGS) $(call obj,gca_vieja.$(O)) "$(VIEJA)"

fug: verif_fug.$(X)
	./verif_fug.$(X) viejo_A.txt nuevo_A.txt puntos_A.txt
	./verif_fug.$(X) viejo_B.txt nuevo_B.txt puntos_B.txt
	./verif_fug.$(X) viejo_C.txt nuevo_C.txt puntos_C.txt
	./verif_fug.$(X) viejo_D.txt nuevo_D.txt puntos_D.txt

verif_fug.$(X): gca_vieja.$(O) verif_fug.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 $(SRC)/fugacity.f90
	$(FC) $(FLAGS) $(call modules,.) $(call exe,verif_fug.$(X)) $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 \
	  $(SRC)/volume_solver.f90 $(SRC)/fugacity.f90 verif_fug.f90 gca_vieja.$(O) strlen_ext.f90

verif.$(X): gca_vieja.$(O) verif.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90
	$(FC) $(FLAGS) $(call modules,.) $(call exe,verif.$(X)) $(SRC)/association.f90 $(SRC)/gca_model.f90 verif.f90 gca_vieja.$(O) strlen_ext.f90

zmax_vs_nuevo.$(X): gca_vieja.$(O) zmax_vs_nuevo.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90
	$(FC) $(OPT2) $(DIAG) $(call modules,.) $(call exe,zmax_vs_nuevo.$(X)) \
	  $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 zmax_vs_nuevo.f90 gca_vieja.$(O) strlen_ext.f90

clean:
	rm -f $(CLEANFILES) *.log

# Refit of d_c (TPF/GC3 input format). The old code with -O2: with -O0 it hangs on
# bio_oil2 (see CLAUDE.md, finding 14).
NUEVOS_DC = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
            $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90
dc: dc_viejo.$(X) dc_nuevo.$(X) puro_viejo_nuevo.$(X)
	X=$(X) ./dc_compara.sh

dc_viejo.$(X): gca_vieja_O2.$(O) dc_viejo.f90 strlen_ext.f90
	$(FC) $(OPT2) $(call exe,dc_viejo.$(X)) dc_viejo.f90 gca_vieja_O2.$(O) strlen_ext.f90

dc_nuevo.$(X): dc_nuevo.f90 $(NUEVOS_DC)
	$(FC) $(FLAGS) $(CHECKB) $(call modules,.) $(call exe,dc_nuevo.$(X)) $(NUEVOS_DC) dc_nuevo.f90

puro_viejo_nuevo.$(X): gca_vieja_O2.$(O) puro_viejo_nuevo.f90 strlen_ext.f90 $(NUEVOS_DC)
	$(FC) $(FLAGS_NOFPE) $(CHECKB) $(call modules,.) $(call exe,puro_viejo_nuevo.$(X)) $(NUEVOS_DC) puro_viejo_nuevo.f90 gca_vieja_O2.$(O) strlen_ext.f90

# Saturation pressure of pure compounds at low T (p^sat down to ~1e-19 bar): iterations and ln phi^sat
psat_baja: psat_baja.$(X)
	@d=$$(mktemp -d); cp ../FOR01*.DAT $$d; cd $$d; \
	  echo "n-C6"; "$(CURDIR)/psat_baja.$(X)" "$(CURDIR)/../tpf/entradas/HAc_nC6_1A.txt" 1 340 80 14; \
	  echo "AcOH"; "$(CURDIR)/psat_baja.$(X)" "$(CURDIR)/../tpf/entradas/HAc_nC6_1A.txt" 2 380 120 14; rm -rf $$d

psat_baja.$(X): psat_baja.f90 $(NUEVOS_DC)
	$(FC) $(FLAGS) $(CHECKB) $(call modules,.) $(call exe,psat_baja.$(X)) $(NUEVOS_DC) psat_baja.f90
