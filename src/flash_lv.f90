!===============================================================================
!  flash_lv: liquid-vapor flash at specified vapor fraction (beta) and temperature or
!  pressure, model-agnostic (port of TPfractionFlash v0.5.3).
!
!  Equations (see TPfractionFlash/Basic equations.pdf):
!     F_i     = ln K_i + ln phi_i^V - ln phi_i^L = 0,   i = 1..NC
!     F_NC+1  = sum(y - x) = 0
!  with x_i = z_i/(1 - beta + beta K_i), y_i = K_i x_i, and variables
!     xi = (ln K_1, ..., ln K_NC, ln T or ln P).
!  Newton-Raphson with analytical jacobian in the number-of-moles formulation (eqs. 18-19),
!  with "step correction" as in TPF (maximum step in ln T or ln P, anti-oscillation and
!  line search).
!
!  Special compounds (optional): permanent gases (vapor only, K -> inf), non-volatile heavy
!  compounds (liquid only, K -> 0) and trace compounds (negligible amount: K = phi^L/phi^V,
!  without their own isofugacity equation).
!
!  Differences with TPF: no I/O; no "stop" (T > max(Tc) with T specified returns an error
!  code); non-convergence, initialization errors and a thermodynamic failure at the initial
!  point are reported (TPF went on with undefined values); K of trace compounds is
!  computed with ln phi at the solution.
!
!  Units: T [K], P [bar].
!===============================================================================
module flash_lv

	use thermo_models, only: pr, thermo_model, thermo_work, thermo_work_reset, thermo_critical
	use fugacity,      only: lnphi_TP
	use linalg,        only: lu_factor, lu_solve
	implicit none

	private
	public :: flash_beta, FLASH_OK, FLASH_NO_CONV, FLASH_THERMO, FLASH_INIT, FLASH_T_SC

!	Exit codes (info)
	integer, parameter :: FLASH_OK      = 0   ! converged
	integer, parameter :: FLASH_NO_CONV = 1   ! not converged in maxIt iterations
	integer, parameter :: FLASH_THERMO  = 2   ! no VLE (both phases fail, or trivial solution,
	                                          ! even after cutting the step)
	integer, parameter :: FLASH_INIT    = 3   ! initialization found neither phase
	integer, parameter :: FLASH_T_SC    = 4   ! specified T larger than the largest Tc

	integer, parameter  :: V = 1, L = 2
	integer, parameter  :: maxIt = 50, max_alpha_iter = 10
	real(pr), parameter :: tolerance = 1.E-8_pr, delta_xi_NDim_max = 0.25_pr
	real(pr), parameter :: Kgas = 1E100_pr, Kheavy = 1E-100_pr

!	Results of the thermodynamic evaluations of both phases (to avoid passing 15 arguments)
	type phase_eval
	  real(pr), allocatable :: lnPhi(:,:), dlnPhi_dT(:,:), dlnPhi_dP(:,:), n_dlnPhi_dn(:,:,:), w(:,:)
	  real(pr)              :: Zv(2), Zl(2)
	  integer               :: IC(2)
	end type phase_eval

contains

!-------------------------------------------------------------------------------
!
!  This subroutine performs the flash calculation at specified vapor fraction and pressure or
!  temperature. It uses scaled variables (xi) for the solution procedure based on Newton-
!  Raphson method with "step correction".
!
!  The simple step correction simply checks 3 things:
!  * The thermodynamic package has succefully found the asked phase (L or V)
!  * The variable error is lower than 10*||F||_2. ||F||_2 is a minimum at solution, but this
!    procedure doesn't follow a minimization approach. However, such an increase in the error
!    may be due to an overjump in some variables different than T or P.
!  * Maximum jump is delta(xi[NDim]) = 0.25, in order to avoid overjumps in pressure or temperature.
!
!	spec = 'P': P specified, T is calculated;  'T': T specified, P is calculated.
!	T, P (inout): initial guess of the calculated variable, and result.
!	z(NC): feed (mole fractions); beta in [0,1].
!	K (out): equilibrium constants; x, y (out): compositions; Zf(2) (out): Z of vapor and liquid.
!	gas, heavy, trace (optional): special compounds (see the module header). If trace is not
!	present, compounds with z_i <= 0 are taken as trace (with z_i = 1/6.02e23).
!	nIter (optional): Newton iterations.
!
subroutine flash_beta (model, NC, spec, T, P, z, beta, K, x, y, Zf, info, gas, heavy, trace, nIter)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC
	character, intent(in)             :: spec
	real(pr), intent(inout)           :: T, P
	real(pr), intent(in)              :: z(NC), beta
	real(pr), intent(out)             :: K(NC), x(NC), y(NC), Zf(2)
	integer, intent(out)              :: info
	logical, intent(in), optional     :: gas(NC), heavy(NC), trace(NC)
	integer, intent(out), optional    :: nIter

	type(thermo_work) :: ws(2)
	type(phase_eval)  :: ev
	logical  :: gs(NC), hv(NC), tr(NC), error_thermo
	integer  :: NDim, i, j, iteration, alpha_iteration, guess, piv(NC+1), inf
	real(pr) :: feed(NC), xi(NC+1), xi_new(NC+1), delta_xi(NC+1), delta_xi_old(NC+1), F(NC+1)
	real(pr) :: jac(NC+1,NC+2), alpha, alpha_old, d, error, error_new, Pold

	gs = .false.; hv = .false.
	if (present(gas)) gs = gas
	if (present(heavy)) hv = heavy
!	A compound flagged both as gas and heavy is treated as a normal one (as in TPF)
	where (gs .and. hv)
	  gs = .false.; hv = .false.
	endwhere
	feed = z
	if (present(trace)) then
	  tr = trace
	else
!	  Zero amounts not allowed... perhaps thermo subroutines should be able to bypass zero
!	  amount components unless the user ask for "infinite dilution values". Here, only are
!	  omited in the evaluation of their isofugacity.
	  tr = z <= 0
	  where (tr) feed = 1/6.02E23_pr      ! 1 molecule per mole
	endif
	allocate (ev%lnPhi(NC,2), ev%dlnPhi_dT(NC,2), ev%dlnPhi_dP(NC,2), ev%n_dlnPhi_dn(NC,NC,2), ev%w(NC,2))
!	One work area per phase: Xs continuation and V-stage reuse between iterations
	call thermo_work_reset (ws(V))
	call thermo_work_reset (ws(L))
	ev%Zv = 0; ev%Zl = 0
	info = FLASH_OK
	error_thermo = .false.
	if (present(nIter)) nIter = 0

!	Initialization of K:
	guess = 0
	alpha_old = 1
	call initialization (inf)
	if (inf /= 0) then
	  info = inf
	  call set_output ()
	  return
	endif

!	Size of the problem
	NDim = NC + 1
	do j = NC, 1, -1
	  if (gs(j) .or. hv(j)) then
!	    Reduce the size of the problem for gas or heavy comp. introduced at the end, since
!	    we aren't interested in their isofugacity.
	    NDim = NDim - 1
	    if (gs(j)) K(j) = Kgas
	    if (hv(j)) K(j) = Kheavy
	  else
!	    The first comp. that distributes between V and L phases appeared. The size can't be
!	    reduced any more.
	    exit
	  endif
	enddo
	delta_xi = 0
	do i = 1, NDim - 1
	  if (gs(i)) K(i) = Kgas
	  if (hv(i)) K(i) = Kheavy
	  xi(i) = log(K(i))
	enddo
	if (spec == 'P') then
	  xi(NDim) = log(T)
	else
	  xi(NDim) = log(P)
	endif
!	First error evaluation before start convergence loop
	call Func (xi, F, error)
	if (error_thermo) then
	  info = FLASH_THERMO
	  call set_output ()
	  return
	endif

!	Convergence loop:
	do iteration = 1, maxIt + 1
	  if (present(nIter)) nIter = iteration - 1
!	  Solve Newton-Raphson equations: J·DXi = -f
	  delta_xi_old = delta_xi
	  call lu_factor (NDim, jac(:NDim,:NDim), piv(:NDim), inf)
	  if (error < tolerance) exit
	  if (iteration > maxIt) then
	    info = FLASH_NO_CONV
	    exit
	  endif
	  delta_xi(:NDim) = -F(:NDim)
	  call lu_solve (NDim, jac(:NDim,:NDim), piv(:NDim), delta_xi(:NDim))

!	  Cut step to avoid big jumps in pressure or temperature (which are the variables fed to
!	  the thermo package):
	  if (abs(delta_xi(NDim)) < delta_xi_NDim_max) then
	    alpha = 1
	  else
	    alpha = delta_xi_NDim_max/abs(delta_xi(NDim))
	  endif
!	  Trying to prevent oscilations... (cancelation of 2 consecutive steps)
	  d = norm2(delta_xi(:NDim)*alpha + delta_xi_old(:NDim)*alpha_old)/error
	  if (d < 0.1_pr) alpha = alpha/2

!	  Step may be shorted even more if there's a problem with the convergence, which is
!	  performed within this loop up to correct evaluation
	  alpha_iteration = 0
	  do
	    alpha_iteration = alpha_iteration + 1
	    do i = 1, NDim - 1
	      if (.not. gs(i) .and. .not. hv(i)) then
	        if (tr(i)) then
	          xi_new(i) = ev%lnPhi(i,L) - ev%lnPhi(i,V)
	        else
	          xi_new(i) = xi(i) + delta_xi(i)*alpha
	        endif
	        K(i) = exp(xi_new(i))
	      endif
	    enddo
	    xi_new(NDim) = xi(NDim) + delta_xi(NDim)*alpha
	    Pold = P
	    if (spec == 'T') then
	      P = exp(xi_new(NDim))
	    else
	      T = exp(xi_new(NDim))
	    endif
	    if ((iteration > 5 .or. error < 1) .and. .not. error_thermo) then
!	      Using previous values of Z as initial values for next step, but only after 5
!	      iterations or the error is already low.
	      guess = 2
	      if (spec == 'T') ev%Zl(2) = ev%Zl(2)*P/Pold
	    endif
	    call Func (xi_new, F, error_new)
	    if (.not. error_thermo .and. error_new < 10*error) then
!	      No problems have been found
	      xi(:NDim) = xi_new(:NDim)
	      error = error_new
	      alpha_old = alpha
	      exit
	    elseif (alpha_iteration > max_alpha_iter) then
!	      It was not possible to find a way to calculate fugacity coefficients
	      info = FLASH_THERMO
	      call set_output ()
	      return
	    endif
!	    Cut step in this situation. The decrease factor reduces one order of magnitude
!	    delta_xi after two alpha-steps
	    alpha = alpha/3.1622777_pr
!	    Tell the thermo package to initialize ZL and ZV only if a problem has occurred.
	    if (error_thermo) guess = 0
	  enddo

	enddo
!	Trace compounds: K from ln phi at the solution (TPF used ln phi of the previous
!	iteration, which depends on the convergence path)
	if (info == FLASH_OK) then
	  do i = 1, NDim - 1
	    if (tr(i) .and. .not. gs(i) .and. .not. hv(i)) K(i) = exp(ev%lnPhi(i,L) - ev%lnPhi(i,V))
	  enddo
	endif
	call set_output ()

contains

!	Output compositions and Z
	subroutine set_output ()
		x = ev%w(:,L); y = ev%w(:,V)
		Zf(V) = ev%Zv(V); Zf(L) = ev%Zl(L)
	endsubroutine set_output

!-------------------------------------------------------------------------------
!	x (w(:,L)) and y (w(:,V)) from K, beta and feed; den = 1 - beta + beta K
	subroutine molar_fractions (den)
		real(pr), intent(out) :: den(NC)
		integer :: i
		do i = 1, NC
		  if (tr(i)) then
		    den(i) = 1
		    ev%w(i,L) = feed(i); ev%w(i,V) = feed(i)
		  elseif (gs(i)) then
		    ev%w(i,V) = feed(i)/beta; ev%w(i,L) = 0
		    den(i) = 6.02E23_pr
		  elseif (hv(i)) then
		    ev%w(i,V) = 0
		    den(i) = 1 - beta
		    ev%w(i,L) = feed(i)/den(i)
		  else
		    den(i) = 1 - beta + beta*K(i)
		    ev%w(i,L) = feed(i)/den(i)
		    ev%w(i,V) = K(i)*ev%w(i,L)
		  endif
		enddo
	endsubroutine molar_fractions

!-------------------------------------------------------------------------------
!	ln phi of both phases (with all derivatives, or only d ln phi/dT for the initialization)
	subroutine phases (iGues, all_derivatives)
		integer, intent(in) :: iGues
		logical, intent(in) :: all_derivatives
		integer :: lab(2)
		if (all_derivatives) then
		  call lnphi_TP (model, NC, T, P, ev%w(:,L), +1, iGues, ev%Zl, lab, ev%IC(L), ev%lnPhi(:,L), &
		                 ev%dlnPhi_dT(:,L), ev%dlnPhi_dP(:,L), ev%n_dlnPhi_dn(:,:,L), work = ws(L))
		  call lnphi_TP (model, NC, T, P, ev%w(:,V), -1, iGues, ev%Zv, lab, ev%IC(V), ev%lnPhi(:,V), &
		                 ev%dlnPhi_dT(:,V), ev%dlnPhi_dP(:,V), ev%n_dlnPhi_dn(:,:,V), work = ws(V))
		else
		  call lnphi_TP (model, NC, T, P, ev%w(:,L), +1, iGues, ev%Zl, lab, ev%IC(L), ev%lnPhi(:,L), &
		                 ev%dlnPhi_dT(:,L), work = ws(L))
		  call lnphi_TP (model, NC, T, P, ev%w(:,V), -1, iGues, ev%Zv, lab, ev%IC(V), ev%lnPhi(:,V), &
		                 ev%dlnPhi_dT(:,V), work = ws(V))
		endif
	endsubroutine phases

!-------------------------------------------------------------------------------
!	Evaluation of the isofugacity condition and mole fraction sums, together with the
!	jacobian, molefractions and other variables. error = ||F||_2.
	subroutine Func (xi, F, error)
		real(pr), intent(in)  :: xi(NC+1)
		real(pr), intent(out) :: F(NC+1), error
		integer  :: i, j
		real(pr) :: den(NC), dxdxi(NC), dydxi(NC)

		call molar_fractions (den)
		call phases (guess, .true.)
		where (ev%lnPhi > 308) ev%lnPhi = 308
		if (ev%IC(L) /= 1 .and. ev%IC(V) /= 1 .or. abs(ev%Zv(V) - ev%Zl(L)) < 1E-6_pr) then
!		  Error during calculation of both phases (generally due to supercritical conditions),
!		  or trivial solution. If only one phase fails, the calculation goes on: it may
!		  recover at the next update.
		  error_thermo = .true.
		  return
		endif
		error_thermo = .false.
		do j = 1, NDim - 1
		  if (.not. gs(j) .and. .not. hv(j)) then
		    dxdxi(j) = -ev%w(j,V)*beta/den(j)
		    dydxi(j) = ev%w(j,V) + dxdxi(j)*K(j)
		    do i = 1, NDim - 1
		      if (.not. gs(i) .and. .not. hv(i)) then
!		        Jacobian based on number of moles derivatives (L*x(i) and V*y(i)), eqs. 18-19
		        jac(i,j) = ev%n_dlnPhi_dn(i,j,V)*dydxi(j) - ev%n_dlnPhi_dn(i,j,L)*dxdxi(j)
		      else
		        jac(i,j) = 0
		      endif
		    enddo
		    jac(j,j) = jac(j,j) + 1
!		    F(i) is evaluated only if the compound is present
		    if (tr(j)) then
		      F(j) = 0
		    else
		      F(j) = xi(j) + ev%lnPhi(j,V) - ev%lnPhi(j,L)          ! isofugacity
		    endif
!		    Column NDim: used in the system of eq. to solve present point;
!		    column NDim+1: used only for the sensitivity vector
		    if (spec == 'T') then
		      jac(j,NDim) = (ev%dlnPhi_dP(j,V) - ev%dlnPhi_dP(j,L))*P
		      jac(j,NDim+1) = (ev%dlnPhi_dT(j,V) - ev%dlnPhi_dT(j,L))*T
		    else
		      jac(j,NDim) = (ev%dlnPhi_dT(j,V) - ev%dlnPhi_dT(j,L))*T
		      jac(j,NDim+1) = (ev%dlnPhi_dP(j,V) - ev%dlnPhi_dP(j,L))*P
		    endif
		    jac(NDim,j) = dydxi(j) - dxdxi(j)
		  else
!		    All elements of F and J refering to this component are null
		    F(j) = 0
		    jac(:NDim,j) = 0
		    jac(j,j) = 1
		    jac(j,NDim) = 0
		    jac(j,NDim+1) = 0
		  endif
		enddo
		F(NDim) = sum(ev%w(:,V) - ev%w(:,L))                         ! mole fraction sums
		jac(NDim,NDim) = 0
		jac(NDim,NDim+1) = 0
		error = norm2(F(:NDim))
	endsubroutine Func

!-------------------------------------------------------------------------------
!	Initialization of K searching for both, L and V at P, T and feed: Wilson K and 4 direct
!	substitution steps, correcting P (T specified) or T (P specified, with ln K_ref = A + B/T
!	of a reference compound). Only if both phases show errors, an error code is returned.
	subroutine initialization (inf)
		integer, intent(out) :: inf
		integer  :: i, it, ref
		real(pr) :: Tc(NC), Pc(NC), omega(NC), den(NC), A, B, lnKR, Tmax, s, sumV, sumL

		inf = 0
		call thermo_critical (model, NC, Tc, Pc, omega)
		do i = 1, NC
		  if (gs(i)) then
		    K(i) = 6.02E23_pr
		  elseif (hv(i)) then
		    K(i) = 0
		  else
		    K(i) = exp(-log(P/Pc(i)) + 5.373_pr*(1 + omega(i))*(1 - Tc(i)/T))     ! Wilson
		  endif
		enddo
		Tmax = maxval(Tc)
		if (T > Tmax) then
		  if (spec == 'T') then
!		    The specified temperature is larger than the largest critical temperature
		    inf = FLASH_T_SC
		    return
		  else
		    T = 0.9_pr*Tmax
		  endif
		endif
		ref = 0
		if (spec == 'P') then
!		  Reference compound: the one with the largest feed fraction
		  ref = maxloc(feed, 1)
		  if (Tc(ref) < T) then
!		    The selected ref compound is SC at initial T. Try a different one: the one whose
!		    ln K is closest to the mean of the extreme values.
		    Tmax = log(maxval(K))
		    lnKR = (Tmax + log(minval(K)))/2
		    do i = 1, NC
		      s = abs(lnKR - log(K(i)))
		      if (s < Tmax) then
		        ref = i
		        Tmax = s
		      endif
		    enddo
		  endif
		endif
		call molar_fractions (den)
!		Start direct substitution
		B = 0
		do it = 1, 4
		  call phases (0, .false.)
		  if (ev%IC(L) < 0 .and. ev%IC(V) < 0) then
		    inf = FLASH_INIT
		    return
		  elseif (ev%IC(L) > 0 .and. ev%IC(V) < 0) then
		    ev%lnPhi(:,V) = 0
		  endif
		  if (it < 3 .and. spec == 'P') B = -T*T*(ev%dlnPhi_dT(ref,L) - ev%dlnPhi_dT(ref,V))   ! slope for ln(KR) = A + B/T
		  do i = 1, NC
		    if (gs(i)) then
		      K(i) = 6.02E23_pr
		    elseif (hv(i)) then
		      K(i) = 0
		    else
		      A = ev%lnPhi(i,L) - ev%lnPhi(i,V)
		      if (abs(A) > 308) A = sign(308.0_pr, A)
		      K(i) = exp(A)
		    endif
		  enddo
		  call molar_fractions (den)
		  sumV = log(sum(ev%w(:,V)))
		  sumL = -log(sum(ev%w(:,L)))
		  if (spec == 'T') then
		    P = exp(log(P) + sumV + sumL)
		  else
		    lnKR = log(K(ref))
		    A = lnKR - B/T                       ! intercept
		    lnKR = lnKR - (sumV + sumL)
		    T = B/(lnKR - A)
		  endif
		enddo
	endsubroutine initialization

endsubroutine flash_beta
!-------------------------------------------------------------------------------

endmodule flash_lv
