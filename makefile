# Entry point from the repository root (Linux and Windows; see config.mk)
#
#   make            builds apps/tpf (tpf.x / tpf.exe) and apps/gc3 (gc3.x / gc3.exe)
#   make pruebas    runs all the tests: test (GCA regression, derivatives, volume solver),
#                   test/verif_gca_vieja (old GCA vs new: verif, fug, zmax, dc) and test/tpf
#                   (regression against TPF and sensitivity of the flash) and test/gc3
#                   (legacy GC3 against its reference outputs, and apps/gc3 against them and on
#                   the inputs where GC3 loops), and test/barrido (robustness sweep of the
#                   multiphase flash with automatic checks; reduced grid, full: make -C test/barrido),
#                   test/ph (PH and PS flashes on the inputs of test/gc3), and capi (shared library
#                   with the C interface, tested from C)
#   make clean      removes build products in all directories
#
# Each directory can also be used on its own (make -C test, make -C test/tpf, ...).

all: tpf gc3

tpf:
	$(MAKE) -C apps/tpf

gc3:
	$(MAKE) -C apps/gc3

pruebas:
	$(MAKE) -C test todo
	$(MAKE) -C test/verif_gca_vieja verif fug zmax dc
	$(MAKE) -C test/tpf
	$(MAKE) -C test/tpf sens
	$(MAKE) -C test/tpf memoria
	$(MAKE) -C test/gc3
	$(MAKE) -C test/gc3 rr
	$(MAKE) -C test/gc3 nuevo
	$(MAKE) -C test/gc3 ciclo
	$(MAKE) -C test/barrido reducido
	$(MAKE) -C test/barrido memoria
	$(MAKE) -C test/barrido sensibilidad
	$(MAKE) -C test/ph
	$(MAKE) -C test/db
	$(MAKE) -C capi test

clean:
	$(MAKE) -C apps/tpf clean
	$(MAKE) -C apps/gc3 clean
	$(MAKE) -C test clean
	$(MAKE) -C test/verif_gca_vieja clean
	$(MAKE) -C test/gc3 clean
	$(MAKE) -C test/barrido clean
	$(MAKE) -C test/ph clean
	$(MAKE) -C test/db clean
	$(MAKE) -C capi clean

.PHONY: all tpf gc3 pruebas clean
