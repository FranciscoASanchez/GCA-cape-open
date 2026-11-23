!===============================================================================
!  gca_tools: rutinas específicas de la GCA-EOS que necesitan algoritmos (no caben
!  en gca_model, que está por debajo de los algoritmos).
!
!  - gca_fit_dc: reajusta el diámetro crítico d_c de un compuesto para reproducir una
!    presión de saturación (práctica habitual del autor).
!  - gca_load_legacy: carga un modelo con el formato de entrada de TPfractionFlash/GC3
!    y reajusta d_c como el PARMOL viejo.
!
!  Unidades: las del modelo para presiones de entrada (atm), bar para el cálculo.
!===============================================================================
module gca_tools

	use thermo_models, only: pr, thermo_model, MODEL_GCA
	use gca_model,     only: gca_read_legacy, gca_invalidate_cache
	use saturation,    only: psat_pure
	implicit none

	private
	public :: gca_fit_dc, gca_load_legacy, atm2bar

!	Conversión consistente con las constantes de la GCA (R = 82.05 atm cm3/(mol K) y
!	0.08314472 bar L/(mol K)): 1 atm = 1.013342 bar para el modelo
	real(pr), parameter :: atm2bar = 0.08314472_pr*1000/82.05_pr

contains

!-------------------------------------------------------------------------------
!
!	Reajusta model%gca%dc(i) para que la presión de saturación del compuesto i puro a
!	T sea Pfit [bar]. Newton en d_c sobre ln(Psat_calc/Pfit), derivada por diferencia
!	finita (paso relativo 1e-6), paso acotado a 5 % de d_c (como el PARMOL viejo).
!	info: 0 ok; 1 sin convergencia; 2 la presión de saturación no pudo calcularse.
!
subroutine gca_fit_dc (model, NC, i, T, Pfit, info, nIt)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, i
	real(pr), intent(in)              :: T, Pfit
	integer, intent(out)              :: info
	integer, intent(out), optional    :: nIt

	integer, parameter  :: maxIt = 50
	real(pr), parameter :: h = 1E-6_pr
	integer  :: it, inf
	real(pr) :: dc, P1, P2, f1, f2, del

	info = 1
	dc = model%gca%dc(i)
!	Estimación inicial de la presión: Antoine aproximada del modelo (en atm)
	P1 = exp(model%gca%HA(i) + model%gca%HB(i)/T)*atm2bar
	do it = 1, maxIt
	  call psat_con_dc (dc, P1, inf)
	  if (inf /= 0) then
	    info = 2
	    exit
	  endif
	  f1 = log(P1/Pfit)
	  if (abs(f1) < 1E-12_pr) then
	    info = 0
	    exit
	  endif
	  P2 = P1
	  call psat_con_dc (dc*(1 + h), P2, inf)
	  if (inf /= 0) then
	    info = 2
	    exit
	  endif
	  f2 = log(P2/Pfit)
	  del = -f1/((f2 - f1)/(dc*h))
	  if (abs(del) > 0.05_pr*dc) del = sign(0.05_pr*dc, del)
	  dc = dc + del
	  if (abs(del) < 1E-14_pr*dc) then
	    info = 0
	    exit
	  endif
	enddo
	call fija_dc (dc)
	if (present(nIt)) nIt = it

contains

	subroutine fija_dc (d)
		real(pr), intent(in) :: d
		model%gca%dc(i) = d
		call gca_invalidate_cache (model%gca)
	endsubroutine fija_dc

	subroutine psat_con_dc (d, P, inf)
		real(pr), intent(in)    :: d
		real(pr), intent(inout) :: P
		integer, intent(out)    :: inf
		call fija_dc (d)
		call psat_pure (model, NC, i, T, P, inf)
	endsubroutine psat_con_dc

endsubroutine gca_fit_dc
!-------------------------------------------------------------------------------
!
!	Carga un modelo GCA con el formato de TPfractionFlash/GC3 (después de la línea
!	"model NC", que lee quien llama) y reajusta d_c como el PARMOL viejo: para cada
!	compuesto con Tsat > 0.1 K u omega > 1e-8, a (Tsat, Psat) o, si Tsat = 0, a
!	(0.7 Tc, Pc 10^-(1+omega)). Escribe en outputFile la tabla de propiedades de los
!	compuestos puros (con d_c ya ajustado), con el mismo formato que el PARMOL viejo.
!	info: 0 ok; si algún ajuste falla, el índice del primer compuesto que falló.
!
subroutine gca_load_legacy (model, NC, inputFile, outputFile, info)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, inputFile, outputFile
	integer, intent(out)              :: info

	integer  :: i, inf
	real(pr) :: T, P

	model%id = MODEL_GCA
	call gca_read_legacy (model%gca, NC, inputFile, outputFile)
	info = 0
	do i = 1, NC
	  if (model%gca%Tsat(i) > 1.D-1 .or. model%gca%omega(i) > 1.D-8) then
	    T = model%gca%Tsat(i)
	    P = model%gca%Psat(i)
	    if (model%gca%Tsat(i) < 1.D-7) then
	      T = 0.7_pr*model%gca%TC(i)
	      P = model%gca%PC(i)*exp(-(1 + model%gca%omega(i))*2.3026_pr)
	    endif
	    call gca_fit_dc (model, NC, i, T, P*atm2bar, inf)
	    if (inf /= 0 .and. info == 0) info = i
	  endif
	enddo

	write (outputFile, 10)
	do i = 1, NC
	  write (outputFile, 11) model%gca%cName(i), model%gca%TC(i), model%gca%PC(i), model%gca%omega(i), &
	    model%gca%Tsat(i), model%gca%Psat(i), model%gca%dc(i), model%gca%MW(i), model%gca%Pen(i)
	enddo

10	FORMAT(//, X, 'Pure component properties', //, 3X, 'Compound', 6X, 'Tc(K)', 1X, 'Pc(atm)', 3X, 'omega', 2X, &
	       'Tsat(K)', 2X, 'Psat(atm)', 2X, 'dc(cm/mol^1/3)', 3X, "M(g/mol)", 3X, "c(cm3/mol)", /, 2X, 100("-"))
11	FORMAT(4X, A10, 1X, 2F7.1, 3X, F6.4, F9.2, 2X, F8.4, 5X, F8.4, 7X, F6.2, 8X, F6.2)

endsubroutine gca_load_legacy
!-------------------------------------------------------------------------------

endmodule gca_tools
