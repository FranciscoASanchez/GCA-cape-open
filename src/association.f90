!===============================================================================
!  association: Wertheim-type (SAFT) association, common to the models that use it
!  (GCA-EOS now; PC-SAFT and CPA later).
!
!  For now it contains the work area and the continuation of the non-bonded fractions
!  Xs between successive evaluations of the same calculation (e.g., the iterations of
!  the volume solver), the analytical Xs and the Hessian for NST <= 2. Later: Xs solution
!  (analytical and numerical) and association contributions to A^r and its derivatives.
!
!  The work area is NOT state of the model: it is a local variable of the caller
!  (solver, flash), reset at the start of each calculation and passed explicitly.
!===============================================================================
module association

	use iso_c_binding, only: c_double
	implicit none

	private
	public :: NSM, assoc_work, assoc_work_reset, assoc_guess, assoc_store, Xs_analytic, assoc_hessian, small_inverse

	integer, parameter :: pr = c_double
	integer, parameter :: NSM = 24                 ! maximum number of site types
	integer, parameter :: NCA = 30                 ! maximum number of compounds (>= NCM of the models)
	integer, parameter :: NXH = 6                  ! evaluations kept for the continuation of Xs

!	No default values on purpose: initializing a large type in each declaration costs
!	time (the compiler copies the whole template). It is reset with assoc_work_reset (or
!	thermo_work_reset) at the start of each calculation.
!
!	History of the last NXH evaluations at the same T and n (the volume solver jumps between
!	branches and points of the isotherm, and with only the last evaluation 40 % of the solutions
!	of Xs started without continuation; with the history, the nearest one in ln V is used).
	type assoc_work
	  logical  :: valid                            ! .false. after reset
	  real(pr) :: T                                ! temperature of the stored evaluations
	  real(pr) :: n(NCA)                           ! composition of the stored evaluations
	  integer  :: nh                               ! number of stored evaluations (<= NXH)
	  integer  :: ih                               ! slot of the last one (circular)
	  real(pr) :: V(NXH)                           ! volume of each evaluation
	  real(pr) :: Xs(NSM,NXH), dXs_dV(NSM,NXH)
	end type assoc_work

contains

!-------------------------------------------------------------------------------
!	Resets the work area (at the start of a calculation).
subroutine assoc_work_reset (work)
	type(assoc_work), intent(inout) :: work
	work%valid = .false.
endsubroutine assoc_work_reset

!-------------------------------------------------------------------------------
!
!	Guess of Xs at volume V by continuation from the stored evaluation nearest in ln V:
!	Xs + dXs/dV*(V - V_k), bounded to (0, 1] (as in ZMAX). Only if the stored evaluations
!	have the same T and n and |V - V_k|/V < 0.5; otherwise, usa = .false.
!	(Extrapolating also in T and n from an evaluation at other T or n was tried, 2026-12-01:
!	in the multiphase flash those starts are ~2 % of the solutions of Xs and it saved nothing.)
!
subroutine assoc_guess (work, NST, NC, T, V, n, Xs, usa)

	type(assoc_work), intent(in) :: work
	integer, intent(in)          :: NST, NC
	real(pr), intent(in)         :: T, V, n(NC)
	real(pr), intent(inout)      :: Xs(NST)
	logical, intent(out)         :: usa

	integer  :: i, k, kn
	real(pr) :: x, d, dn

	usa = .false.
	if (.not. work%valid) return
	if (work%T /= T .or. any(work%n(:NC) /= n(:NC))) return
	kn = 0; dn = huge(1.0_pr)
	do k = 1, work%nh
	  d = abs(log(V/work%V(k)))
	  if (d < dn) then
	    dn = d; kn = k
	  endif
	enddo
	if (kn == 0) return
	if (abs(V - work%V(kn)) > 0.5_pr*V) return
	do i = 1, NST
	  x = work%Xs(i,kn) + work%dXs_dV(i,kn)*(V - work%V(kn))
	  if (x > 1) then
	    Xs(i) = 1
	  elseif (x <= 0) then
	    Xs(i) = work%Xs(i,kn)/5
	  else
	    Xs(i) = x
	  endif
	enddo
	usa = .true.

endsubroutine assoc_guess
!-------------------------------------------------------------------------------
!	Stores an evaluation (Xs and dXs/dV in the units of the calling model). A different T or
!	n starts the history again.
subroutine assoc_store (work, NST, NC, T, V, n, Xs, dXs_dV)

	type(assoc_work), intent(inout) :: work
	integer, intent(in)             :: NST, NC
	real(pr), intent(in)            :: T, V, n(NC), Xs(NST), dXs_dV(NST)

	if (NC > NCA) stop 'assoc_store: NC > NCA'
	if (.not. work%valid .or. work%T /= T .or. any(work%n(:NC) /= n(:NC))) then
	  work%valid = .true.
	  work%T = T
	  work%n(:NC) = n(:NC)
	  work%nh = 0
	  work%ih = 0
	endif
	work%ih = mod(work%ih, NXH) + 1
	work%nh = max(work%nh, work%ih)
	work%V(work%ih) = V
	work%Xs(:NST,work%ih) = Xs(:NST)
	work%dXs_dV(:NST,work%ih) = dXs_dV(:NST)

endsubroutine assoc_store
!-------------------------------------------------------------------------------
!
!	Non-bonded fractions from the analytical solution (Francisco, ZMAX of GCA 1.13.x;
!	reformulated here to avoid cancellation).
!
!	NST = 1 (1A site):   X = 2/(1 + sqrt(1 + 4a)),  a = s*Delta*rho.
!
!	NST = 2 without self-association (only Delta(1,2)): with a_i = s_i*Delta(1,2)*rho,
!	  X_1 = 1/(1 + a_2*X_2),  X_2 = 1/(1 + a_1*X_1).
!	  For the site with LOWER s (a_min <= a_may):  a_min*X^2 + (1 + a_may - a_min)*X - 1 = 0,
!	  X_min = 2/(b + sqrt(b**2 + 4*a_min)),  b = 1 + a_may - a_min >= 1  (no cancellation),
!	  and then X_may = 1/(1 + a_min*X_min).
!	  (Solving for the major site, as in ZMAX, gives b < 0 in dense liquids and loses
!	  digits in b + sqrt(...).)
!
!	Units as in gca_Ar: s in mol, Delta in cm3/mol, rho = 1/V in 1/cm3.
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
!	Hessian of Michelsen's Q function with respect to X at the solution (the same one
!	built by Qfunction, with the same operations, but without calculating Q, the gradient
!	or logarithms, and without modifying X):
!	   H(l,k) = -s_k s_l Delta_lk rho                     (Delta_lk > 0, s > 2 eps sum(s))
!	   H(k,k) = H(k,k) - (s_k + sum_l s_k s_l Delta_lk X_l rho)/X_k
!	Trace sites (s <= 2 eps sum(s)): row and column of the identity matrix.
!
subroutine assoc_hessian (NST, X, sm, rho, Delta, H)

	integer, intent(in)   :: NST
	real(pr), intent(in)  :: X(NST), sm(NST), rho, Delta(NST,NST)
	real(pr), intent(out) :: H(NST,NST)

	real(pr), parameter :: macheps = epsilon(1.0_pr)
	integer  :: k, l
	real(pr) :: gk, s_trace

	s_trace = 2*macheps*sum(sm(:NST))                ! relative to the total amount of sites
	H = 0
	do k = 1, NST
	  if (sm(k) > s_trace) then
	    gk = 0
	    do l = 1, NST
	      if (Delta(l,k) > 0 .and. sm(l) > s_trace) then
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
!	Explicit inverse of a 1x1 or 2x2 matrix (Cramer's rule).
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
