!===============================================================================
!  saturation: puntos de saturación, agnóstico del modelo.
!
!  Hoy: presión de saturación de un componente puro. Más adelante: burbuja, rocío y
!  líquido-líquido de mezclas.
!
!  Unidades: T [K], P [bar].
!===============================================================================
module saturation

	use thermo_models, only: pr, thermo_model, thermo_work, thermo_work_reset
	use fugacity,      only: lnphi_TP
	implicit none

	private
	public :: psat_pure

contains

!-------------------------------------------------------------------------------
!
!	Presión de saturación del componente i puro a T: ln phi^L(T,P) = ln phi^V(T,P).
!
!	Newton en ln P con derivada exacta: para un puro, d ln phi/d ln P = Z - 1, así que
!	d(ln phi^L - ln phi^V)/d ln P = Z_L - Z_V. Paso acotado a |d ln P| <= 1 solo cerca del
!	crítico (Z_V - Z_L < 0.9); lejos, el paso completo equivale a p^sat = f^L(T,P)/phi^V.
!	Si a la P de la iteración no existe la raíz líquida (o la de vapor), P se aumenta
!	(o se reduce) y se sigue.
!
!	P (inout): estimación inicial (> 0) y resultado.
!	info: 0 convergió; 1 sin convergencia; 2 sin dos fases distintas (T >= Tc del modelo
!	      o solución trivial).
!	Z(2) (opcional): Z del vapor y del líquido en la solución.
!	nIt (opcional): número de iteraciones.
!
subroutine psat_pure (model, NC, i, T, P, info, Z, nIt)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, i
	real(pr), intent(in)              :: T
	real(pr), intent(inout)           :: P
	integer, intent(out)              :: info
	real(pr), intent(out), optional   :: Z(2)
	integer, intent(out), optional    :: nIt

	integer, parameter  :: maxIt = 100
	type(thermo_work) :: wV, wL
	integer  :: it, labV(2), labL(2), ICV, ICL, iGues
	real(pr) :: n(NC), lnphiV(NC), lnphiL(NC), ZV(2), ZL(2), f, dlnP, lnP

	call thermo_work_reset (wV)
	call thermo_work_reset (wL)
	n = 0
	n(i) = 1
	ZV = 0; ZL = 0
	iGues = 0
	info = 1
	lnP = log(P)
	do it = 1, maxIt

	  P = exp(lnP)
	  call lnphi_TP (model, NC, T, P, n, -1, iGues, ZV, labV, ICV, lnphiV, work = wV)
	  call lnphi_TP (model, NC, T, P, n, +1, iGues, ZL, labL, ICL, lnphiL, work = wL)
	  iGues = 1

!	  Fase inexistente a esta P: mover P hacia la región de dos raíces
	  if (ICV == -1 .and. ICL == 1) then
	    lnP = lnP - 0.5_pr                       ! no hay vapor: P demasiado alta
	    iGues = 0
	    cycle
	  elseif (ICL == -1 .and. ICV == 1) then
	    lnP = lnP + 0.5_pr                       ! no hay líquido: P demasiado baja
	    iGues = 0
	    cycle
	  elseif (abs(ZV(1) - ZL(2)) <= 1E-10_pr*ZV(1)) then
	    info = 2                                 ! una sola raíz: sin equilibrio L-V
	    exit
	  endif

	  f = lnphiL(i) - lnphiV(i)
	  dlnP = -f/(ZL(2) - ZV(1))
!	  Lejos del crítico (Z_V - Z_L > 0.9) el paso completo es seguro: con vapor casi ideal es
!	  ln P_nuevo = ln phi^L(T,P) + ln P - ln phi^V, es decir, p^sat = f^L(T,P)/phi^V salvo la
!	  corrección de Poynting, que se anula en la iteración siguiente (contracción ~ Z_L/Z_V).
!	  Así una p^sat de 1e-20 bar se alcanza en 2-3 iteraciones desde cualquier P con líquido.
!	  Cerca del crítico, el paso se acota a |d ln P| <= 1.
	  if (ZV(1) - ZL(2) < 0.9_pr .and. abs(dlnP) > 1) dlnP = sign(1.0_pr, dlnP)
	  lnP = lnP + dlnP
	  if (abs(f) < 1E-12_pr .or. abs(dlnP) < 1E-13_pr) then
	    P = exp(lnP)
	    info = 0
	    exit
	  endif

	enddo
	if (present(Z)) then
	  Z(1) = ZV(1); Z(2) = ZL(2)
	endif
	if (present(nIt)) nIt = it

endsubroutine psat_pure
!-------------------------------------------------------------------------------

endmodule saturation
