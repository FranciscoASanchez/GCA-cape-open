!===============================================================================
!  saturation: saturation points, model-agnostic.
!
!  Now: saturation pressure of a pure compound. Later: bubble, dew and liquid-liquid points
!  of mixtures.
!
!  Units: T [K], P [bar].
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
!	Saturation pressure of pure compound i at T: ln phi^L(T,P) = ln phi^V(T,P).
!
!	Newton in ln P with exact derivative: for a pure compound, d ln phi/d ln P = Z - 1, so
!	d(ln phi^L - ln phi^V)/d ln P = Z_L - Z_V. The step is limited to |d ln P| <= 1 only near
!	the critical point (Z_V - Z_L < 0.9); far from it, the full step is p^sat = f^L(T,P)/phi^V.
!	If the liquid (or vapor) root does not exist at the current P, P is increased (or
!	decreased) and the iteration goes on.
!
!	P (inout): initial guess (> 0) and result.
!	info: 0 converged; 1 not converged; 2 no two distinct phases (T >= Tc of the model,
!	      or trivial solution).
!	Z(2) (optional): Z of vapor and liquid at the solution.
!	nIt (optional): number of iterations.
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

!	  Missing phase at this P: move P towards the two-root region
	  if (ICV == -1 .and. ICL == 1) then
	    lnP = lnP - 0.5_pr                       ! no vapor: P too high
	    iGues = 0
	    cycle
	  elseif (ICL == -1 .and. ICV == 1) then
	    lnP = lnP + 0.5_pr                       ! no liquid: P too low
	    iGues = 0
	    cycle
	  elseif (abs(ZV(1) - ZL(2)) <= 1E-10_pr*ZV(1)) then
	    info = 2                                 ! single root: no L-V equilibrium
	    exit
	  endif

	  f = lnphiL(i) - lnphiV(i)
	  dlnP = -f/(ZL(2) - ZV(1))
!	  Far from the critical point (Z_V - Z_L > 0.9) the full step is safe: with a nearly ideal
!	  vapor it is ln P_new = ln phi^L(T,P) + ln P - ln phi^V, i.e., p^sat = f^L(T,P)/phi^V up to
!	  the Poynting correction, which vanishes at the next iteration (contraction ~ Z_L/Z_V).
!	  So a p^sat of 1e-20 bar is reached in 2-3 iterations from any P with a liquid root.
!	  Near the critical point, the step is limited to |d ln P| <= 1.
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
