# tpf: flash L-V con fracción vaporizada (formato de entrada de TPfractionFlash)
#   make          compila tpf.x (-O2)
#   make debug    compila tpf_dbg.x (-O0 -g -check bounds)
SRC = ../../src
FUENTES = $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 \
          $(SRC)/fugacity.f90 $(SRC)/saturation.f90 $(SRC)/gca_tools.f90 $(SRC)/linalg.f90 $(SRC)/flash_lv.f90
FC = ifx
DIAG = -diag-disable=10448,5462,6717,8291,7712

tpf.x: $(FUENTES) tpf.f90
	mkdir -p mod
	$(FC) -O2 $(DIAG) -module mod -o tpf.x $(FUENTES) tpf.f90

debug: tpf_dbg.x
tpf_dbg.x: $(FUENTES) tpf.f90
	mkdir -p mod_dbg
	$(FC) -O0 -g -traceback -check bounds $(DIAG) -module mod_dbg -o tpf_dbg.x $(FUENTES) tpf.f90

clean:
	rm -rf mod mod_dbg *.x
