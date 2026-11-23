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
	public :: NSM, assoc_work, assoc_work_reset, assoc_guess, assoc_store, Xs_analytic, assoc_hessian, small_inverse

	integer, parameter :: pr = c_double
	integer, parameter :: NSM = 24                 ! máximo de tipos de sitio

!	Sin valores por defecto a propósito: inicializar un tipo grande en cada declaración
!	cuesta tiempo (el compilador copia la plantilla entera). Se reinicia con
!	assoc_work_reset (o thermo_work_reset) al empezar cada cálculo.
	type assoc_work
	  logical  :: valid                            ! .false. tras el reinicio
	  real(pr) :: V                                ! volumen de la última evaluación
	  real(pr) :: n(30)                            ! composición de la última evaluación
	  real(pr) :: T                                ! temperatura de la última evaluación
	  real(pr) :: Xs(NSM), dXs_dV(NSM)
	end type assoc_work

contains

!-------------------------------------------------------------------------------
!	Reinicia el área de trabajo (al empezar un cálculo).
subroutine assoc_work_reset (work)
	type(assoc_work), intent(inout) :: work
	work%valid = .false.
endsubroutine assoc_work_reset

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
!
!	Fracciones no asociadas por solución analítica (Francisco, ZMAX de la GCA 1.13.x;
!	reformulada aquí para evitar cancelación).
!
!	NST = 1 (sitio 1A):   X = 2/(1 + sqrt(1 + 4a)),  a = s*Delta*rho.
!
!	NST = 2 sin autoasociación (solo Delta(1,2)): con a_i = s_i*Delta(1,2)*rho,
!	  X_1 = 1/(1 + a_2*X_2),  X_2 = 1/(1 + a_1*X_1).
!	  Para el sitio de MENOR s (a_min <= a_may):  a_min*X^2 + (1 + a_may - a_min)*X - 1 = 0,
!	  X_min = 2/(b + sqrt(b**2 + 4*a_min)),  b = 1 + a_may - a_min >= 1  (sin cancelación),
!	  y luego X_may = 1/(1 + a_min*X_min).
!	  (Resolver para el sitio mayoritario, como en ZMAX, da b < 0 en líquidos densos y
!	  pierde dígitos en b + sqrt(...).)
!
!	Unidades como en gca_Ar: s en mol, Delta en cm3/mol, rho = 1/V en 1/cm3.
!
subroutine Xs_analytic (NST, sm, Delta, rho, Xs)

	integer, intent(in)   :: NST
	real(pr), intent(in)  :: sm(NST), Delta(NST,NST), rho
	real(pr), intent(out) :: Xs(NST)

	integer  :: iMin, iMay
	real(pr) :: a, aMin, aMay, b

	if (NST == 1) then

	  a = sm(1)*max(Delta(1,1), 0.0_pr)*rho
	  Xs(1) = 2/(1 + sqrt(1 + 4*a))

	else

	  if (sm(1) <= sm(2)) then
	    iMin = 1; iMay = 2
	  else
	    iMin = 2; iMay = 1
	  endif
	  aMin = sm(iMin)*max(Delta(1,2), 0.0_pr)*rho
	  aMay = sm(iMay)*max(Delta(1,2), 0.0_pr)*rho
	  b = 1 + aMay - aMin
	  Xs(iMin) = 2/(b + sqrt(b*b + 4*aMin))
	  Xs(iMay) = 1/(1 + aMin*Xs(iMin))

	endif

endsubroutine Xs_analytic
!-------------------------------------------------------------------------------
!
!	Hessiano de la función Q de Michelsen respecto de X en la solución (el mismo que
!	arma Qfunction, con las mismas operaciones, pero sin calcular Q, ni el gradiente, ni
!	logaritmos, y sin modificar X):
!	   H(l,k) = -s_k s_l Delta_lk rho                     (Delta_lk > 0, s > 2 eps)
!	   H(k,k) = H(k,k) - (s_k + sum_l s_k s_l Delta_lk X_l rho)/X_k
!	Sitios en traza (s <= 2 eps): fila y columna de la identidad.
!
subroutine assoc_hessian (NST, X, sm, rho, Delta, H)

	integer, intent(in)   :: NST
	real(pr), intent(in)  :: X(NST), sm(NST), rho, Delta(NST,NST)
	real(pr), intent(out) :: H(NST,NST)

	real(pr), parameter :: macheps = epsilon(1.0_pr)
	integer  :: k, l
	real(pr) :: gk

	H = 0
	do k = 1, NST
	  if (sm(k) > 2*macheps) then
	    gk = 0
	    do l = 1, NST
	      if (Delta(l,k) > 0 .and. sm(l) > 2*macheps) then
	        H(l,k) = -sm(k)*sm(l)*Delta(l,k)*rho
	        gk = gk - H(l,k)*X(l)
	      endif
	    enddo
	    H(k,k) = H(k,k) - (sm(k) + gk)/X(k)
	    if (H(k,k) == 0) H(k,k) = 1E-20_pr
	  else
	    H(k,k) = 1
	  endif
	enddo

endsubroutine assoc_hessian
!-------------------------------------------------------------------------------
!	Inversa explícita de una matriz de 1x1 o 2x2 (regla de Cramer).
subroutine small_inverse (NST, H, Hinv)

	integer, intent(in)   :: NST
	real(pr), intent(in)  :: H(NST,NST)
	real(pr), intent(out) :: Hinv(NST,NST)

	real(pr) :: det

	if (NST == 1) then
	  Hinv(1,1) = 1/H(1,1)
	else
	  det = H(1,1)*H(2,2) - H(1,2)*H(2,1)
	  Hinv(1,1) =  H(2,2)/det
	  Hinv(2,2) =  H(1,1)/det
	  Hinv(1,2) = -H(1,2)/det
	  Hinv(2,1) = -H(2,1)/det
	endif

endsubroutine small_inverse
!-------------------------------------------------------------------------------

endmodule association
