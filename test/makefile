# Regresión de gca_model contra la referencia del original (ref/gca_nueva)
#
#   make        compila y corre la regresión (bit a bit, -O0) y la verificación de derivadas
#   make clean  borra ejecutables y salidas
#
# ArV3 se excluye de la comparación bit a bit: en gca_model se corrigió un error
# del original en dFV3att (ver CLAUDE.md); ArV3 se valida con fd_gca.
#
FC    = ifx
FLAGS = -O0 -g -traceback -check bounds,pointers,stack,shape -fpe0 -diag-disable=10448,5462,6717
REF   = ../ref/gca_nueva
SRC   = ../src

todo: regresion fd xs etapas vol

regresion: regr_gca.x
	./regr_gca.x input_assoc.txt new_assoc.txt
	./regr_gca.x input_noassoc.txt new_noassoc.txt
	./regr_gca.x input_assoc.txt dos_assoc.txt input_noassoc.txt dos_noassoc.txt
	./regr_gca.x input_noassoc.txt dos2_noassoc.txt input_assoc.txt dos2_assoc.txt
	python3 compara.py regresion $(REF)/ref_assoc.txt   new_assoc.txt 0 ArV3
	python3 compara.py regresion $(REF)/ref_noassoc.txt new_noassoc.txt 0 ArV3
	python3 compara.py regresion $(REF)/ref_assoc.txt   dos_assoc.txt 0 ArV3
	python3 compara.py regresion $(REF)/ref_noassoc.txt dos_noassoc.txt 0 ArV3
	python3 compara.py regresion $(REF)/ref_assoc.txt   dos2_assoc.txt 0 ArV3
	python3 compara.py regresion $(REF)/ref_noassoc.txt dos2_noassoc.txt 0 ArV3

fd: fd_gca.x
	./fd_gca.x input_assoc.txt   | grep -E "^#|REVISAR"
	./fd_gca.x input_noassoc.txt | grep -E "^#|REVISAR"

# Ramas analíticas de Xs (NST = 2 simétrico, NST = 2 asimétrico, 1A): derivadas contra
# diferencias finitas y comparación analítica vs numérica (OptiNewton). En los puntos con un
# componente asociativo en traza (n = 1e-10) se esperan ~1e-7 en Arn2 (mal condicionado).
xs: fd_gca.x xs_compara.x
	./fd_gca.x input_2sim.txt  | grep -E "^#|REVISAR"
	./fd_gca.x input_2asim.txt | grep -E "^#|REVISAR"
	./fd_gca.x input_1A.txt    | grep -E "^#|REVISAR"
	./xs_compara.x input_2sim.txt
	./xs_compara.x input_2asim.txt
	./xs_compara.x input_1A.txt

# Solver de volumen: barridos de T y P (1e-5 a 1e3 bar) con verificación independiente
# (barrido fino de P(eta)); cubre isotermas A, B y C, asociación general, 2 sitios y agua.
vol: vol_barrido.x
	./vol_barrido.x vol_assoc.txt   250  650  9 | grep -E "^#|  "
	./vol_barrido.x vol_agua.txt    280  900 12 | grep -E "^#|  "
	./vol_barrido.x vol_noassoc.txt 1200 4000 8 | grep -E "^#|  "

vol_barrido.x: $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 vol_barrido.f90
	$(FC) -O2 -g -traceback -diag-disable=10448,5462,6717 -module . -o vol_barrido.x \
	  $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 $(SRC)/volume_solver.f90 vol_barrido.f90

# Reutilización de la etapa V de gca_Ar mediante el área de trabajo (bit a bit)
etapas: etapas.x
	for f in input_assoc.txt input_noassoc.txt input_2sim.txt input_2asim.txt input_1A.txt; do ./etapas.x $$f | tr -d '\n'; echo; done

etapas.x: $(SRC)/association.f90 $(SRC)/gca_model.f90 etapas.f90
	$(FC) $(FLAGS) -module . -o etapas.x $(SRC)/association.f90 $(SRC)/gca_model.f90 etapas.f90

# Tiempo por llamada de gca_Ar (-O2): iDer = iTemp = 0 y 2, Xs analítica y numérica
tiempo: tiempo_gca.x
	for f in input_noassoc.txt input_2sim.txt input_2asim.txt input_1A.txt input_assoc.txt; do ./tiempo_gca.x $$f; done

tiempo_gca.x: $(SRC)/association.f90 $(SRC)/gca_model.f90 tiempo_gca.f90
	$(FC) -O2 -diag-disable=10448,5462,6717 -module . -o tiempo_gca.x $(SRC)/association.f90 $(SRC)/gca_model.f90 tiempo_gca.f90

xs_compara.x: $(SRC)/association.f90 $(SRC)/gca_model.f90 xs_compara.f90
	$(FC) $(FLAGS) -module . -o xs_compara.x $(SRC)/association.f90 $(SRC)/gca_model.f90 xs_compara.f90

regr_gca.x: $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 regr_gca.f90
	$(FC) $(FLAGS) -module . -o regr_gca.x $(SRC)/association.f90 $(SRC)/gca_model.f90 $(SRC)/thermo_models.f90 regr_gca.f90

fd_gca.x: $(SRC)/association.f90 $(SRC)/gca_model.f90 fd_gca.f90
	$(FC) $(FLAGS) -module . -o fd_gca.x $(SRC)/association.f90 $(SRC)/gca_model.f90 fd_gca.f90

clean:
	rm -f *.x *.mod new_* dos_* dos2_* *.log
