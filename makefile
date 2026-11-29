# Entry point from the repository root (Linux and Windows; see config.mk)
#
#   make            builds apps/tpf (tpf.x / tpf.exe)
#   make pruebas    runs all the tests: test (GCA regression, derivatives, volume solver),
#                   test/verif_gca_vieja (old GCA vs new: verif, fug, zmax, dc) and test/tpf
#                   (regression against TPF and sensitivity of the flash) and test/gc3
#                   (legacy GC3 against its reference outputs)
#   make clean      removes build products in all directories
#
# Each directory can also be used on its own (make -C test, make -C test/tpf, ...).

tpf:
	$(MAKE) -C apps/tpf

pruebas:
	$(MAKE) -C test todo
	$(MAKE) -C test/verif_gca_vieja verif fug zmax dc
	$(MAKE) -C test/tpf
	$(MAKE) -C test/tpf sens
	$(MAKE) -C test/gc3
	$(MAKE) -C test/gc3 rr

clean:
	$(MAKE) -C apps/tpf clean
	$(MAKE) -C test clean
	$(MAKE) -C test/verif_gca_vieja clean
	$(MAKE) -C test/gc3 clean

.PHONY: tpf pruebas clean
