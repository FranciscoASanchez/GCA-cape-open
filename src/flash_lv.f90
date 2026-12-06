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

	use thermo_models, only: pr, NCM, thermo_model, thermo_work, thermo_work_reset, thermo_critical
	use fugacity,      only: lnphi_TP, volume_memory, Z_extrapolate
	use linalg,        only: lu_factor, lu_solve
	implicit none

	private
	public :: flash_beta, flash_lv_memory, FLASH_OK, FLASH_NO_CONV, FLASH_THERMO, FLASH_INIT, FLASH_T_SC

!	Exit codes (info)
	integer, parameter :: FLASH_OK      = 0   ! converged
	integer, parameter :: FLASH_NO_CONV = 1   ! not converged in maxIt iterations
	integer, parameter :: FLASH_THERMO  = 2   ! no VLE (both phases fail, or trivial solution,
	                                          ! even after cutting the step)
	integer, parameter :: FLASH_INIT    = 3   ! initialization found neither phase
	integer, parameter :: FLASH_T_SC    = 4   ! specified T larger than the largest Tc

	integer, parameter  :: V = 1, L = 2

!	Memory of the last solution and its sensitivity, for the estimate of the next flash (one per
!	stream, unit or thread, kept by the caller; no module state). Modes:
!	  0: always solve from the standard initialization;
!	  1: the extrapolation xi0 + sens*dtheta is the initialization (default; CAPE-OPEN);
!	  2: the extrapolation is returned if the change is small: criterion 1, max|dtheta| <=
!	     dtheta_max (no evaluation; for jacobians by finite differences); criterion 2 (default),
!	     ||F|| <= tol_accept at the extrapolated point (one evaluation of both phases). The base
!	     point of the memory is not moved by an accepted extrapolation, so that successive
!	     perturbations around it follow the same linear model (smooth finite differences).
!	dtheta = (z - z0, ln(spec variable/spec variable0), beta - beta0).
	type flash_lv_memory
	  integer  :: mode = 1
	  integer  :: criterion = 2
	  real(pr) :: dtheta_max = 1E-3_pr
	  real(pr) :: tol_accept = 1E-7_pr
	  logical  :: valid = .false.
	  character :: spec = ' '
	  integer  :: NC = 0
	  logical  :: gs(NCM) = .false., hv(NCM) = .false., tr(NCM) = .false.
	  real(pr) :: z(NCM) = 0, beta = 0, T = 0, P = 0
	  real(pr) :: xi(NCM+1) = 0                      ! ln K_i, ln of the calculated variable
	  real(pr) :: sens(NCM+1,NCM+2) = 0              ! d xi/d theta (see flash_beta)
	  type(volume_memory) :: vm(2)                   ! volume of each phase (V = 1, L = 2)
	  integer  :: n_solved = 0, n_from_memory = 0, n_extrapolated = 0, n_fallback = 0   ! counters
	end type flash_lv_memory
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
!	Flash at specified beta and T or P (see flash_beta_core for the arguments), with optional
!	memory of the last solution (mem, see flash_lv_memory). Without mem, it is flash_beta_core.
!	With mem, the start is the extrapolation of the stored solution with its sensitivity (mode
!	1), or the extrapolation itself is returned (mode 2); if the start from the memory fails,
!	the flash is repeated from the standard initialization. The memory is updated with every
!	solved flash (not with a returned extrapolation).
!
subroutine flash_beta (model, NC, spec, T, P, z, beta, K, x, y, Zf, info, gas, heavy, trace, nIter, tol, sens, mem)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC
	character, intent(in)             :: spec
	real(pr), intent(inout)           :: T, P
	real(pr), intent(in)              :: z(NC), beta
	real(pr), intent(out)             :: K(NC), x(NC), y(NC), Zf(2)
	integer, intent(out)              :: info
	logical, intent(in), optional     :: gas(NC), heavy(NC), trace(NC)
	integer, intent(out), optional    :: nIter
	real(pr), intent(in), optional    :: tol
	real(pr), intent(out), optional   :: sens(NC+1,NC+2)
	type(flash_lv_memory), intent(inout), optional :: mem

	type(volume_memory) :: vml(2)
	logical  :: gs(NC), hv(NC), tr(NC), usable, extrap
	integer  :: i, it
	real(pr) :: sl(NC+1,NC+2), dth(NC+2), xi_e(NC+1), feed(NC), T_in, P_in, tol1

	if (.not. present(mem)) then
	  call flash_beta_core (model, NC, spec, T, P, z, beta, K, x, y, Zf, info, gas, heavy, trace, nIter, tol, sens)
	  return
	endif
!	Special compounds, as in flash_beta_core
	gs = .false.; hv = .false.
	if (present(gas)) gs = gas
	if (present(heavy)) hv = heavy
	where (gs .and. hv)
	  gs = .false.; hv = .false.
	endwhere
	feed = z
	if (present(trace)) then
	  tr = trace
	else
	  tr = z <= 0
	  where (tr) feed = 1/6.02E23_pr
	endif
	usable = mem%valid .and. mem%mode > 0 .and. mem%NC == NC .and. mem%spec == spec
	if (usable) usable = all(mem%gs(:NC) .eqv. gs) .and. all(mem%hv(:NC) .eqv. hv) .and. all(mem%tr(:NC) .eqv. tr)
	extrap = .false.
	it = 0
	T_in = T; P_in = P
	vml = mem%vm
	if (usable) then
!	  Extrapolation of the stored solution: xi = xi0 + sens*dtheta
	  dth(:NC) = z - mem%z(:NC)
	  if (spec == 'P') then
	    dth(NC+1) = log(P/mem%P)
	  else
	    dth(NC+1) = log(T/mem%T)
	  endif
	  dth(NC+2) = beta - mem%beta
	  xi_e = mem%xi(:NC+1) + matmul(mem%sens(:NC+1,:NC+2), dth)
	  do i = 1, NC
	    K(i) = exp(xi_e(i))
	    if (gs(i)) K(i) = Kgas
	    if (hv(i)) K(i) = Kheavy
	  enddo
	  if (spec == 'P') then
	    T = exp(xi_e(NC+1))
	  else
	    P = exp(xi_e(NC+1))
	  endif
!	  A far extrapolation (e.g. from a bubble point to the dew point of another mixture, as the
!	  products of a flash in a simulator, which share the memory) can give a T or P out of range,
!	  even infinite, and the model returned NaN: then the memory is not used. The limit (a factor
!	  of e^0.5 in T or P, ln K finite) only discards starts that would be useless anyway.
	  if (.not. (abs(xi_e(NC+1) - mem%xi(NC+1)) <= 0.5_pr) .or. .not. all(abs(xi_e(:NC)) < 700)) then
	    usable = .false.
	    T = T_in; P = P_in
	  endif
	endif
	if (usable) then
	  if (mem%mode == 2 .and. mem%criterion == 1 .and. maxval(abs(dth)) <= mem%dtheta_max) then
!	    Small change: the extrapolation is returned without any evaluation
	    call fractions ()
	    Zf(V) = Z_extrapolate(mem%vm(V), NC, T, P, y/sum(y))
	    Zf(L) = Z_extrapolate(mem%vm(L), NC, T, P, x/sum(x))
	    if (present(sens)) sens = mem%sens(:NC+1,:NC+2)
	    if (present(nIter)) nIter = 0
	    info = FLASH_OK
	    mem%n_extrapolated = mem%n_extrapolated + 1
	    return
	  endif
	  tol1 = 0
	  if (mem%mode == 2 .and. mem%criterion == 2) tol1 = mem%tol_accept
	  call flash_beta_core (model, NC, spec, T, P, z, beta, K, x, y, Zf, info, gas, heavy, trace, it, tol, sl, &
	                        from_start = .true., vm_io = vml, tol_first = tol1)
	  if (info == FLASH_OK) then
!	    Mode 2 with criterion 2: zero Newton steps means the extrapolation was accepted
	    extrap = it == 0 .and. tol1 > 0
	    if (extrap) then
	      mem%n_extrapolated = mem%n_extrapolated + 1
	    else
	      mem%n_from_memory = mem%n_from_memory + 1
	    endif
	  else
	    mem%n_fallback = mem%n_fallback + 1
	    usable = .false.
	    T = T_in; P = P_in
	  endif
	endif
	if (.not. usable) then
	  vml(V)%ok = .false.; vml(L)%ok = .false.
	  call flash_beta_core (model, NC, spec, T, P, z, beta, K, x, y, Zf, info, gas, heavy, trace, it, tol, sl, &
	                        vm_io = vml)
	endif
	if (present(nIter)) nIter = it
	if (info /= FLASH_OK) return
	if (present(sens)) sens = sl
	if (extrap) return
!	Memory update with the solution
	mem%valid = .true.; mem%spec = spec; mem%NC = NC
	mem%gs(:NC) = gs; mem%hv(:NC) = hv; mem%tr(:NC) = tr
	mem%z(:NC) = z; mem%beta = beta; mem%T = T; mem%P = P
	mem%xi(:NC) = log(K)
	if (spec == 'P') then
	  mem%xi(NC+1) = log(T)
	else
	  mem%xi(NC+1) = log(P)
	endif
	mem%sens(:NC+1,:NC+2) = sl
	mem%vm = vml
	mem%n_solved = mem%n_solved + 1

contains

!	x and y from K, beta and the feed (as molar_fractions of flash_beta_core)
	subroutine fractions ()
		do i = 1, NC
		  if (tr(i)) then
		    x(i) = feed(i); y(i) = feed(i)
		  elseif (gs(i)) then
		    y(i) = feed(i)/beta; x(i) = 0
		  elseif (hv(i)) then
		    y(i) = 0; x(i) = feed(i)/(1 - beta)
		  else
		    x(i) = feed(i)/(1 - beta + beta*K(i)); y(i) = K(i)*x(i)
		  endif
		enddo
	endsubroutine fractions

endsubroutine flash_beta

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
!	tol (optional): tolerance on ||F||_2 (default 1e-8, as in TPF).
!	sens (optional, out): sensitivity of the solution, d xi/d theta, only if info = FLASH_OK.
!	  Rows 1..NC: ln K_i; row NC+1: ln T (spec = 'P') or ln P (spec = 'T').
!	  Columns 1..NC: z_j, each one with the others fixed (the solution does not change if z
!	  is multiplied by a constant, so sum_j z_j*sens(:,j) = 0); column NC+1: ln of the
!	  specified variable (ln P if spec = 'P', ln T if spec = 'T'); column NC+2: beta.
!	  It needs sum(z) = 1 (the jacobian uses n*d ln phi/dn as d ln phi/dx, i.e. sum(x) = 1).
!	  Rows of gas and heavy compounds are zero (K fixed); rows of trace compounds:
!	  d ln(phi^L/phi^V) at infinite dilution.
!
subroutine flash_beta_core (model, NC, spec, T, P, z, beta, K, x, y, Zf, info, gas, heavy, trace, nIter, tol, sens, &
                            from_start, vm_io, tol_first)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC
	character, intent(in)             :: spec
	real(pr), intent(inout)           :: T, P
	real(pr), intent(in)              :: z(NC), beta
	real(pr), intent(out)             :: K(NC), x(NC), y(NC), Zf(2)
	integer, intent(out)              :: info
	logical, intent(in), optional     :: gas(NC), heavy(NC), trace(NC)
	integer, intent(out), optional    :: nIter
	real(pr), intent(in), optional    :: tol
	real(pr), intent(out), optional   :: sens(NC+1,NC+2)
	logical, intent(in), optional     :: from_start   ! K (in) and T or P are the start: no initialization
	type(volume_memory), intent(inout), optional :: vm_io(2)  ! volume memories (start, and result)
	real(pr), intent(in), optional    :: tol_first    ! the start is accepted if ||F|| < tol_first

	type(thermo_work) :: ws(2)
	type(volume_memory) :: vmem(2)          ! volume of each phase, for the estimate of the next root
	type(phase_eval)  :: ev
	logical  :: gs(NC), hv(NC), tr(NC), error_thermo
	integer  :: NDim, i, j, iteration, alpha_iteration, guess, piv(NC+1), inf
	real(pr) :: feed(NC), xi(NC+1), xi_new(NC+1), delta_xi(NC+1), delta_xi_old(NC+1), F(NC+1)
	real(pr) :: jac(NC+1,NC+2), alpha, alpha_old, d, error, error_new, tolF, tol1
	logical  :: start_given

	tolF = tolerance
	if (present(tol)) tolF = tol
	tol1 = 0
	if (present(tol_first)) tol1 = tol_first
	start_given = .false.
	if (present(from_start)) start_given = from_start
	if (present(vm_io)) vmem = vm_io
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
	if (start_given) then
!	  Start given by the caller (extrapolation from a previous solution): volumes extrapolated
!	  from the memory of each phase from the first evaluation
	  if (vmem(V)%ok .and. vmem(L)%ok) guess = 2
	else
	  call initialization (inf)
	  if (inf /= 0) then
	    info = inf
	    call finish ()
	    return
	  endif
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
	  call finish ()
	  return
	endif

!	Convergence loop:
	do iteration = 1, maxIt + 1
	  if (present(nIter)) nIter = iteration - 1
!	  Solve Newton-Raphson equations: J·DXi = -f
	  delta_xi_old = delta_xi
	  call lu_factor (NDim, jac(:NDim,:NDim), piv(:NDim), inf)
	  if (error < tolF .or. (iteration == 1 .and. error < tol1)) exit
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
	    if (spec == 'T') then
	      P = exp(xi_new(NDim))
	    else
	      T = exp(xi_new(NDim))
	    endif
	    if (.not. error_thermo) then
!	      Volume of each phase extrapolated from the previous evaluation (to the new T or P
!	      and composition) as estimate of its root. TPF used the previous Z only after 5
!	      iterations or with a low error, scaling the liquid Z with P/Pold (constant V).
	      guess = 2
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
	      call finish ()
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
	  if (present(sens)) call sensitivity ()
	endif
	call finish ()

contains

!	Output compositions and Z, and volume memories
	subroutine finish ()
		call set_output ()
		if (present(vm_io)) vm_io = vmem
	endsubroutine finish

!-------------------------------------------------------------------------------
!	Sensitivity of the solution: d xi/d theta = -J^-1 dF/d theta, with the jacobian already
!	factored at the solution (one back substitution per column). The derivatives of F with
!	respect to theta come from those of x and y at fixed xi (ln K and ln T or ln P):
!	  x_k = z_k/(1 - beta + beta K_k),  y_k = K_k x_k   (gas: y_k = z_k/beta; heavy:
!	  x_k = z_k/(1 - beta); trace: x_k = y_k = z_k)
!	  dF_i/dtheta = sum_k [n dlnphi_i^V/dn_k dy_k/dtheta - n dlnphi_i^L/dn_k dx_k/dtheta]
!	  dF_NDim/dtheta = sum_k (dy_k/dtheta - dx_k/dtheta)
!	For the specified variable, dF/d ln(T or P) is column NDim+1 of the jacobian.
	subroutine sensitivity ()
		integer  :: i, j, m
		real(pr) :: dw_dz(NC,2), dw_db(NC,2), rhs(NC+1), den

!		dy_m/dz_m, dx_m/dz_m (dw/dz_j is zero for m /= j) and dy_m/dbeta, dx_m/dbeta
		do m = 1, NC
		  if (tr(m)) then
!		    x = y = z: a small amount of a trace compound enters both phases equally
		    dw_dz(m,:) = 1; dw_db(m,:) = 0
		  elseif (gs(m)) then
		    dw_dz(m,V) = 1/beta;  dw_dz(m,L) = 0
		    dw_db(m,V) = -ev%w(m,V)/beta;  dw_db(m,L) = 0
		  elseif (hv(m)) then
		    dw_dz(m,V) = 0;  dw_dz(m,L) = 1/(1 - beta)
		    dw_db(m,V) = 0;  dw_db(m,L) = ev%w(m,L)/(1 - beta)
		  else
		    den = 1 - beta + beta*K(m)
		    dw_dz(m,L) = 1/den;  dw_dz(m,V) = K(m)/den
		    dw_db(m,L) = -(ev%w(m,V) - ev%w(m,L))/den;  dw_db(m,V) = K(m)*dw_db(m,L)
		  endif
		enddo
		sens = 0
		do j = 1, NC + 2
		  rhs = 0
		  if (j <= NC) then
!		    feed z_j
		    do i = 1, NDim - 1
		      if (.not. gs(i) .and. .not. hv(i)) &
		        rhs(i) = -(ev%n_dlnPhi_dn(i,j,V)*dw_dz(j,V) - ev%n_dlnPhi_dn(i,j,L)*dw_dz(j,L))
		    enddo
		    rhs(NDim) = -(dw_dz(j,V) - dw_dz(j,L))
		  elseif (j == NC + 1) then
!		    ln of the specified variable
		    rhs(:NDim) = -jac(:NDim,NDim+1)
		  else
!		    beta
		    do i = 1, NDim - 1
		      if (.not. gs(i) .and. .not. hv(i)) &
		        rhs(i) = -sum(ev%n_dlnPhi_dn(i,:,V)*dw_db(:,V) - ev%n_dlnPhi_dn(i,:,L)*dw_db(:,L))
		    enddo
		    rhs(NDim) = -sum(dw_db(:,V) - dw_db(:,L))
		  endif
		  call lu_solve (NDim, jac(:NDim,:NDim), piv(:NDim), rhs(:NDim))
		  sens(:NDim-1,j) = rhs(:NDim-1)
		  sens(NC+1,j) = rhs(NDim)
		enddo
!		Gas and heavy compounds: K fixed
		do i = 1, NC
		  if (gs(i) .or. hv(i)) sens(i,:) = 0
		enddo
	endsubroutine sensitivity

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
!		  Trace compounds: x = y = z in both phases (their amount is fictitious, only to
!		  evaluate ln phi at infinite dilution; with y = K x it would be amplified by K or 1/K
!		  at bubble or dew points and could stop being negligible). K^inf is reported.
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
		                 ev%dlnPhi_dT(:,L), ev%dlnPhi_dP(:,L), ev%n_dlnPhi_dn(:,:,L), work = ws(L), vm = vmem(L))
		  call lnphi_TP (model, NC, T, P, ev%w(:,V), -1, iGues, ev%Zv, lab, ev%IC(V), ev%lnPhi(:,V), &
		                 ev%dlnPhi_dT(:,V), ev%dlnPhi_dP(:,V), ev%n_dlnPhi_dn(:,:,V), work = ws(V), vm = vmem(V))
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
		    if (tr(j)) then
!		      Trace compounds: x_j = y_j = z_j do not depend on K_j (TPF used the expressions
!		      below, wrong by z_j*(1 - beta + beta*K_j) in the mole fraction sum)
		      dxdxi(j) = 0
		      dydxi(j) = 0
		    else
		      dxdxi(j) = -ev%w(j,V)*beta/den(j)
		      dydxi(j) = ev%w(j,V) + dxdxi(j)*K(j)
		    endif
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
		integer  :: i, it
		real(pr) :: Tc(NC), Pc(NC), omega(NC), den(NC), A, B, Tmax, s, sumV, sumL, c, wsum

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
		  if (it < 3 .and. spec == 'P') then
!		    Slope for ln(K) = A + B/T, B = d ln K/d(1/T). TPF used that of one reference compound (the
!		    one with the largest feed fraction), which fails when T is set by other compounds: in the dew
!		    point of a vapour of CO2 with a little water and ethanol, B of CO2 (dissolved in the water-rich
!		    incipient liquid) is near zero or positive, and T went to 1e6 K or below zero. Now B is the
!		    average of B_i weighted with d(y_i - x_i)/d ln K_i = x_i y_i/z_i, so that the T step is the
!		    Newton step on sum(y) - sum(x) for a uniform shift of all ln K (the reference compound alone,
!		    when it is the only one that distributes).
		    B = 0; wsum = 0
		    do i = 1, NC
		      if (gs(i) .or. hv(i) .or. tr(i)) cycle
		      c = ev%w(i,L)*ev%w(i,V)/feed(i)
		      B = B - c*T*T*(ev%dlnPhi_dT(i,L) - ev%dlnPhi_dT(i,V))
		      wsum = wsum + c
		    enddo
		    if (wsum > 0) B = B/wsum
		  endif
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
!		    All ln K shifted by -(sumV + sumL) along ln K = A + B/T: 1/T_new = 1/T - (sumV + sumL)/B.
!		    Only with B < 0 (K increasing with T); the step is limited to 20 % in T.
		    if (B < 0) then
		      s = 1/T - (sumV + sumL)/B
		      if (s > 0) then
		        T = min(1.2_pr*T, max(T/1.2_pr, 1/s))
		      else
		        T = 1.2_pr*T
		      endif
		    endif
		  endif
		enddo
	endsubroutine initialization

endsubroutine flash_beta_core
!-------------------------------------------------------------------------------

endmodule flash_lv
