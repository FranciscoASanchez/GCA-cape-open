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

clean:
	rm -rf build
