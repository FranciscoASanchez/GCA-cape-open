# Verificación de la GCA vieja (programas de ~/Dropbox/Fortran) contra gca_model.
#
#   make                  compila y corre verif (vieja vs nueva vs diferencias finitas) en A-D
#   make zmax             compara ZMAX con el solver de volumen nuevo
#   make rendimiento      evaluaciones y tiempo: ZMAX contra el solver nuevo (-O2)
#   make fug              ln phi y derivadas (src/fugacity.f90): vieja, diferencias finitas e identidades
#   make rendimiento_fug  tiempo de GCEOS contra lnphi_TP (-O2)
#   make dc               d_c reajustados a (Tsat, Psat): PARMOL viejo contra gca_load_legacy
#                         en las entradas de test/tpf (y ln phi de los puros con los mismos d_c)
#   make LEGACY=<ruta>    si los programas viejos están en otro lugar
#
# VIEJA: archivo de la GCA vieja a verificar (por defecto la 1.14.0.0 de TPfractionFlash,
# que ya tiene el parche; con la 1.13.6.2 se reproduce el error del hallazgo 8c).
LEGACY ?= $(HOME)/Dropbox/Fortran
VIEJA  ?= $(LEGACY)/TPfractionFlash/src/GCA-v1.14.0.0.f90
SRC     = ../../src
FC      = ifx
FLAGS   = -O0 -g -traceback -fpe0 -diag-disable=10448,5462,6717,8291,7712

verif: verif.x
	./verif.x viejo_A.txt nuevo_A.txt puntos_A.txt
	./verif.x viejo_B.txt nuevo_B.txt puntos_B.txt
	./verif.x viejo_C.txt nuevo_C.txt puntos_C.txt
	./verif.x viejo_D.txt nuevo_D.txt puntos_D.txt

zmax: zmax_vs_nuevo.x
	./zmax_vs_nuevo.x viejo_A.txt nuevo_A.txt 250 600 8 0.3 0.7
	./zmax_vs_nuevo.x viejo_B.txt nuevo_B.txt 250 650 8 0.3 0.7
	./zmax_vs_nuevo.x viejo_C.txt nuevo_C.txt 250 650 8 0.3 0.7
	./zmax_vs_nuevo.x viejo_D.txt nuevo_D.txt 250 650 8 0.76 0.11 0.13

rendimiento: rendimiento_zmax.x
	./rendimiento_zmax.x viejo_A.txt nuevo_A.txt 250 600 8 0.3 0.7
	./rendimiento_zmax.x viejo_B.txt nuevo_B.txt 250 650 8 0.3 0.7
	./rendimiento_zmax.x viejo_C.txt nuevo_C.txt 250 650 8 0.3 0.7
	./rendimiento_zmax.x viejo_D.txt nuevo_D.txt 250 650 8 0.76 0.11 0.13

rendimiento_fug: rendimiento_fug.x
	./rendimiento_fug.x viejo_A.txt nuevo_A.txt 250 600 8 0.3 0.7
	./rendimiento_fug.x viejo_B.txt nuevo_B.txt 250 650 8 0.3 0.7
	./rendimiento_fug.x viejo_C.txt nuevo_C.txt 250 650 8 0.3 0.7
	./rendimiento_fug.x viejo_D.txt nuevo_D.txt 250 650 8 0.76 0.11 0.13

rendimiento_fug.x: gca_vieja_O2.o rendimiento_fug.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 $(SRC)/fugacity.f90
	$(FC) -O2 -diag-disable=10448,5462,6717,8291,7712 -module . -o rendimiento_fug.x $(SRC)/association.f90 $(SRC)/gca_model.f90 \
	  $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 $(SRC)/fugacity.f90 rendimiento_fug.f90 gca_vieja_O2.o strlen_ext.f90

# Para medir tiempos, la vieja y la nueva con la misma optimización (-O2)
gca_vieja_O2.o: $(VIEJA)
	$(FC) -O2 -diag-disable=10448,5462,6717,8291,7712 -c -o gca_vieja_O2.o $(VIEJA)

rendimiento_zmax.x: gca_vieja_O2.o rendimiento_zmax.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90
	$(FC) -O2 -diag-disable=10448,5462,6717,8291,7712 -module . -o rendimiento_zmax.x \
	  $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 rendimiento_zmax.f90 gca_vieja_O2.o strlen_ext.f90

gca_vieja.o: $(VIEJA)
	$(FC) $(FLAGS) -c -o gca_vieja.o $(VIEJA)

fug: verif_fug.x
	./verif_fug.x viejo_A.txt nuevo_A.txt puntos_A.txt
	./verif_fug.x viejo_B.txt nuevo_B.txt puntos_B.txt
	./verif_fug.x viejo_C.txt nuevo_C.txt puntos_C.txt
	./verif_fug.x viejo_D.txt nuevo_D.txt puntos_D.txt

verif_fug.x: gca_vieja.o verif_fug.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 $(SRC)/fugacity.f90
	$(FC) $(FLAGS) -module . -o verif_fug.x $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 \
	  $(SRC)/volume_solver.f90 $(SRC)/fugacity.f90 verif_fug.f90 gca_vieja.o strlen_ext.f90

verif.x: gca_vieja.o verif.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90
	$(FC) $(FLAGS) -module . -o verif.x $(SRC)/association.f90 $(SRC)/gca_model.f90 verif.f90 gca_vieja.o strlen_ext.f90

zmax_vs_nuevo.x: gca_vieja.o zmax_vs_nuevo.f90 strlen_ext.f90 $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90
	$(FC) -O2 -diag-disable=10448,5462,6717,8291,7712 -module . -o zmax_vs_nuevo.x \
	  $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 zmax_vs_nuevo.f90 gca_vieja.o strlen_ext.f90

clean:
	rm -f *.x *.o *.mod *.log

# Reajuste de d_c (formato de entrada de TPF/GC3). La vieja con -O2: con -O0 se cuelga en
# bio_oil2 (ver CLAUDE.md, hallazgo 14).
NUEVOS_DC = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
            $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90
dc: dc_viejo.x dc_nuevo.x puro_viejo_nuevo.x
	./dc_compara.sh

dc_viejo.x: gca_vieja_O2.o dc_viejo.f90 strlen_ext.f90
	$(FC) -O2 -o dc_viejo.x dc_viejo.f90 gca_vieja_O2.o strlen_ext.f90

dc_nuevo.x: dc_nuevo.f90 $(NUEVOS_DC)
	$(FC) $(FLAGS) -check bounds -module . -o dc_nuevo.x $(NUEVOS_DC) dc_nuevo.f90

puro_viejo_nuevo.x: gca_vieja_O2.o puro_viejo_nuevo.f90 strlen_ext.f90 $(NUEVOS_DC)
	$(FC) $(subst -fpe0,,$(FLAGS)) -check bounds -module . -o puro_viejo_nuevo.x $(NUEVOS_DC) puro_viejo_nuevo.f90 gca_vieja_O2.o strlen_ext.f90

# Presión de saturación de puros a T bajas (p^sat hasta ~1e-19 bar): iteraciones y ln phi^sat
psat_baja: psat_baja.x
	@d=$$(mktemp -d); cp ../FOR01*.DAT $$d; cd $$d; \
	  echo "n-C6"; $(CURDIR)/psat_baja.x $(CURDIR)/../tpf/entradas/HAc_nC6_1A.txt 1 340 80 14; \
	  echo "AcOH"; $(CURDIR)/psat_baja.x $(CURDIR)/../tpf/entradas/HAc_nC6_1A.txt 2 380 120 14; rm -rf $$d

psat_baja.x: psat_baja.f90 $(NUEVOS_DC)
	$(FC) $(FLAGS) -check bounds -module . -o psat_baja.x $(NUEVOS_DC) psat_baja.f90
