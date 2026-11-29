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

!	No default values on purpose: initializing a large type in each declaration costs
!	time (the compiler copies the whole template). It is reset with assoc_work_reset (or
!	thermo_work_reset) at the start of each calculation.
	type assoc_work
	  logical  :: valid                            ! .false. after reset
	  real(pr) :: V                                ! volume of the last evaluation
	  real(pr) :: n(30)                            ! composition of the last evaluation
	  real(pr) :: T                                ! temperature of the last evaluation
	  real(pr) :: Xs(NSM), dXs_dV(NSM)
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
!	Guess of Xs at volume V by continuation from the last evaluation:
!	Xs + dXs/dV*(V - V_old), bounded to (0, 1] (as in ZMAX). Only if the previous
!	evaluation has the same T and n and |V - V_old|/V < 0.5; otherwise, usa = .false.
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
!	Stores the last evaluation (Xs and dXs/dV in the units of the calling model).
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
