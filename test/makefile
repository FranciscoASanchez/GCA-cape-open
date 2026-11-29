# Regression of gca_model against the reference from the original code (ref/gca_nueva)
#
#   make        builds and runs the regression (bit for bit, -O0) and the derivative checks
#   make clean  removes executables and outputs
#
# ArV3 is excluded from the bit-for-bit comparison: an error of the original in dFV3att
# was corrected in gca_model (see CLAUDE.md); ArV3 is validated by fd_gca.
#
TOP   = ..
include $(TOP)/config.mk
FLAGS = $(OPT0) $(CHECK) $(FPE0) $(DIAG)
REF   = ../ref/gca_nueva
SRC   = ../src

todo: regresion fd xs etapas vol

# Arn2 and ArTn: the original divides part of them by sum(n) (finding 19, corrected in
# gca_model); points 6 and 7 of input_assoc.txt have sum(n) = 1 + 2e-10, and the trace
# components amplify the difference in Arn2 (finding 8); point 4 of input_noassoc.txt has
# sum(n) = 1 + 1e-10. All other quantities: bit for bit.
TOL_N = Arn2:2e-8,ArTn:1e-10

regresion: regr_gca.$(X)
	./regr_gca.$(X) input_assoc.txt new_assoc.txt
	./regr_gca.$(X) input_noassoc.txt new_noassoc.txt
	./regr_gca.$(X) input_assoc.txt dos_assoc.txt input_noassoc.txt dos_noassoc.txt
	./regr_gca.$(X) input_noassoc.txt dos2_noassoc.txt input_assoc.txt dos2_assoc.txt
	$(PYTHON) compara.py regresion $(REF)/ref_assoc$(REFSUF).txt   new_assoc.txt 0 ArV3,$(TOL_N)
	$(PYTHON) compara.py regresion $(REF)/ref_noassoc$(REFSUF).txt new_noassoc.txt 0 ArV3,$(TOL_N)
	$(PYTHON) compara.py regresion $(REF)/ref_assoc$(REFSUF).txt   dos_assoc.txt 0 ArV3,$(TOL_N)
	$(PYTHON) compara.py regresion $(REF)/ref_noassoc$(REFSUF).txt dos_noassoc.txt 0 ArV3,$(TOL_N)
	$(PYTHON) compara.py regresion $(REF)/ref_assoc$(REFSUF).txt   dos2_assoc.txt 0 ArV3,$(TOL_N)
	$(PYTHON) compara.py regresion $(REF)/ref_noassoc$(REFSUF).txt dos2_noassoc.txt 0 ArV3,$(TOL_N)

fd: fd_gca.$(X)
	./fd_gca.$(X) input_assoc.txt   | grep -E "^#|REVISAR"
	./fd_gca.$(X) input_noassoc.txt | grep -E "^#|REVISAR"

# Analytic branches of Xs (NST = 2 symmetric, NST = 2 asymmetric, 1A): derivatives against
# finite differences and analytic vs numerical (OptiNewton). At the points with an
# associating component in trace amounts (n = 1e-10), ~1e-7 is expected in Arn2 (ill-conditioned).
xs: fd_gca.$(X) xs_compara.$(X)
	./fd_gca.$(X) input_2sim.txt  | grep -E "^#|REVISAR"
	./fd_gca.$(X) input_2asim.txt | grep -E "^#|REVISAR"
	./fd_gca.$(X) input_1A.txt    | grep -E "^#|REVISAR"
	./xs_compara.$(X) input_2sim.txt
	./xs_compara.$(X) input_2asim.txt
	./xs_compara.$(X) input_1A.txt

# Volume solver: T and P sweeps (1e-5 to 1e3 bar) with an independent check (fine sweep of
# P(eta)); covers isotherms A, B and C, general association, 2 sites and water.
vol: vol_barrido.$(X)
	./vol_barrido.$(X) vol_assoc.txt   250  650  9 | grep -E "^#|  "
	./vol_barrido.$(X) vol_agua.txt    280  900 12 | grep -E "^#|  "
	./vol_barrido.$(X) vol_noassoc.txt 1200 4000 8 | grep -E "^#|  "

vol_barrido.$(X): $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 vol_barrido.f90
	$(FC) $(OPT2) -traceback $(DIAG) $(call modules,.) $(call exe,vol_barrido.$(X)) \
	  $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 vol_barrido.f90

# Reuse of the V stage of gca_Ar through the work area (bit for bit)
etapas: etapas.$(X)
	for f in input_assoc.txt input_noassoc.txt input_2sim.txt input_2asim.txt input_1A.txt; do ./etapas.$(X) $$f | tr -d '\r\n'; echo; done

etapas.$(X): $(SRC)/association.f90 $(SRC)/gca_model.f90 etapas.f90
	$(FC) $(FLAGS) $(call modules,.) $(call exe,etapas.$(X)) $(SRC)/association.f90 $(SRC)/gca_model.f90 etapas.f90

# Time per call of gca_Ar (-O2): iDer = iTemp = 0 and 2, analytic and numerical Xs
tiempo: tiempo_gca.$(X)
	for f in input_noassoc.txt input_2sim.txt input_2asim.txt input_1A.txt input_assoc.txt; do ./tiempo_gca.$(X) $$f; done

tiempo_gca.$(X): $(SRC)/association.f90 $(SRC)/gca_model.f90 tiempo_gca.f90
	$(FC) $(OPT2) $(DIAG) $(call modules,.) $(call exe,tiempo_gca.$(X)) $(SRC)/association.f90 $(SRC)/gca_model.f90 tiempo_gca.f90

xs_compara.$(X): $(SRC)/association.f90 $(SRC)/gca_model.f90 xs_compara.f90
	$(FC) $(FLAGS) $(call modules,.) $(call exe,xs_compara.$(X)) $(SRC)/association.f90 $(SRC)/gca_model.f90 xs_compara.f90

regr_gca.$(X): $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 regr_gca.f90
	$(FC) $(FLAGS) $(call modules,.) $(call exe,regr_gca.$(X)) $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 regr_gca.f90

fd_gca.$(X): $(SRC)/association.f90 $(SRC)/gca_model.f90 fd_gca.f90
	$(FC) $(FLAGS) $(call modules,.) $(call exe,fd_gca.$(X)) $(SRC)/association.f90 $(SRC)/gca_model.f90 fd_gca.f90

clean:
	rm -f $(CLEANFILES) new_* dos_* dos2_* *.log
