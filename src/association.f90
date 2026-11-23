!===============================================================================
!  association: asociación tipo Wertheim (SAFT), común a los modelos que la usen
!  (GCA-EOS hoy; PC-SAFT y CPA más adelante).
!
!  Por ahora contiene el área de trabajo y la continuación de las fracciones no
!  asociadas Xs entre evaluaciones sucesivas de un mismo cálculo (por ejemplo, las
!  iteraciones del solver de volumen). Más adelante: resolución de Xs (analítica y
!  numérica) y contribuciones asociativas a A^r y sus derivadas.
!
!  El área de trabajo NO es estado del modelo: es una variable local de quien llama
!  (solver, flash), se reinicia al empezar cada cálculo y se pasa explícitamente.
!===============================================================================
module association

	use iso_c_binding, only: c_double
	implicit none

	private
	public :: NSM, assoc_work, assoc_guess, assoc_store

	integer, parameter :: pr = c_double
	integer, parameter :: NSM = 24                 ! máximo de tipos de sitio

	type assoc_work
	  logical  :: valid = .false.                  ! .false. al declarar la variable (cada cálculo)
	  real(pr) :: V = 0                            ! volumen de la última evaluación
	  real(pr) :: n(30) = 0                        ! composición de la última evaluación
	  real(pr) :: T = 0                            ! temperatura de la última evaluación
	  real(pr) :: Xs(NSM) = 1, dXs_dV(NSM) = 0
	end type assoc_work

contains

!-------------------------------------------------------------------------------
!
!	Estimación de Xs a volumen V por continuación desde la última evaluación:
!	Xs + dXs/dV*(V - V_ant), acotada a (0, 1] (como en ZMAX). Solo si la evaluación
!	anterior es del mismo T y n y |V - V_ant|/V < 0.5; si no, usa = .false.
!
subroutine assoc_guess (work, NST, NC, T, V, n, Xs, usa)

	type(assoc_work), intent(in) :: work
	integer, intent(in)          :: NST, NC
	real(pr), intent(in)         :: T, V, n(NC)
	real(pr), intent(inout)      :: Xs(NST)
	logical, intent(out)         :: usa

	integer  :: i
	real(pr) :: x

	usa = .false.
	if (.not. work%valid) return
	if (work%T /= T .or. any(work%n(:NC) /= n(:NC))) return
	if (abs(V - work%V) > 0.5_pr*V) return
	do i = 1, NST
	  x = work%Xs(i) + work%dXs_dV(i)*(V - work%V)
	  if (x > 1) then
	    Xs(i) = 1
	  elseif (x <= 0) then
	    Xs(i) = work%Xs(i)/5
	  else
	    Xs(i) = x
	  endif
	enddo
	usa = .true.

endsubroutine assoc_guess
!-------------------------------------------------------------------------------
!	Guarda la última evaluación (Xs y dXs/dV en las unidades del modelo que llama).
subroutine assoc_store (work, NST, NC, T, V, n, Xs, dXs_dV)

	type(assoc_work), intent(inout) :: work
	integer, intent(in)             :: NST, NC
	real(pr), intent(in)            :: T, V, n(NC), Xs(NST), dXs_dV(NST)

	work%valid = .true.
	work%T = T
	work%V = V
	work%n(:NC) = n(:NC)
	work%Xs(:NST) = Xs(:NST)
	work%dXs_dV(:NST) = dXs_dV(:NST)

endsubroutine assoc_store
!-------------------------------------------------------------------------------

endmodule association
