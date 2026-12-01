!===============================================================================
!  memoria: checks the memory of flash_beta (flash_lv_memory) on the points of a TPF input.
!
!  Usage: memoria input.txt [max_points]   (FOR01*.DAT in the current directory)
!
!  1. Perturbations around each point (base solved with the memory): step h in ln of the
!     specified variable, in beta and in each z_j (z renormalized), as a jacobian by finite
!     differences would do. Each perturbed flash is solved exactly (without memory,
!     ||F|| < 1e-12) and with the memory in mode 1 (extrapolation as start), mode 2 with
!     criterion 2 (residual) and mode 2 with criterion 1 (threshold on dtheta). Reported:
!     Newton iterations and max |xi - xi_exact| of each variant (xi = ln K of the compounds
!     that are not gas, heavy or trace, and ln T or ln P); the extrapolations should be
!     ~h^2 away from the exact solution.
!  2. Path: the points of the input in order, without memory and with the memory in mode 1
!     (as a simulator going through a sequence of states): iterations, time, fallbacks and
!     max |xi - xi_without_memory|.
!===============================================================================
program memoria

	use thermo_models, only: pr, thermo_model, atm2bar, MODEL_GCA
	use gca_tools,     only: gca_load_legacy
	use flash_lv
	implicit none

	integer, parameter  :: NPM = 400
	real(pr), parameter :: h = 1E-5_pr, tol_exact = 1E-12_pr
	type(thermo_model)    :: model
	type(flash_lv_memory) :: mem, mcopy
	character(256) :: input_name, arg
	character(80)  :: name
	character      :: spec, specs(NPM)
	integer  :: inputFile, logFile, imodel, NC, ng, nh, i, j, ios, info, maxPts, nPts, ip, k, it, np_base
	integer  :: it_exact, it_m1, it_m2b, it_m2a, n_pert, n_m2b_acc, n_m2a_acc, n_fail
	integer  :: it_path0, it_path1, n_path
	integer(8) :: c0, c1, rate, t_path0, t_path1
	integer, allocatable :: idx(:)
	real(pr) :: n(30), T, Patm, P, beta, Ntot, Tp, Pp, bp, err_m1, err_m2b, err_m2a, err_path
	real(pr) :: zs(30,NPM), Ts(NPM), Ps(NPM), betas(NPM)
	real(pr), allocatable :: feed(:), zp(:), xi_ex(:), xi(:)
	logical, allocatable  :: gas(:), heavy(:), trace(:), rows(:)

	call get_command_argument(1, input_name)
	maxPts = NPM
	if (command_argument_count() > 1) then
	  call get_command_argument(2, arg); read (arg, *) maxPts
	endif
	open (newunit = inputFile, file = trim(input_name), status = 'old')
	open (newunit = logFile, status = 'scratch')
	read (inputFile, '(A)') name
	read (inputFile, *) imodel, NC
	if (imodel /= MODEL_GCA) stop 'memoria: only the GCA (model 1)'
	call gca_load_legacy (model, NC, inputFile, logFile, info)
	allocate (feed(NC), zp(NC), xi_ex(NC+1), xi(NC+1), gas(NC), heavy(NC), trace(NC), rows(NC+1))
	gas = .false.; heavy = .false.
	read (inputFile, *) ng
	if (ng > 0) then
	  allocate (idx(ng)); read (inputFile, *) idx; gas(idx) = .true.; deallocate (idx)
	endif
	read (inputFile, *) nh
	if (nh > 0) then
	  allocate (idx(nh)); read (inputFile, *) idx
	  do i = 1, nh
	    if (gas(idx(i))) then
	      gas(idx(i)) = .false.
	    else
	      heavy(idx(i)) = .true.
	    endif
	  enddo
	endif
	nPts = 0
	do
	  read (inputFile, *, iostat = ios) n(:NC), T, Patm, beta, spec
	  Ntot = sum(n(:NC))
	  if (ios /= 0 .or. Patm <= 0 .or. T <= 0 .or. Ntot <= 0) exit
	  if (nPts >= min(maxPts, NPM)) exit
	  nPts = nPts + 1
	  zs(:NC,nPts) = n(:NC)/Ntot; Ts(nPts) = T; Ps(nPts) = Patm*atm2bar
	  betas(nPts) = min(max(beta, 0.0_pr), 1.0_pr); specs(nPts) = spec
	enddo
	call system_clock (count_rate = rate)

!	1. Perturbations around each point
	it_exact = 0; it_m1 = 0; it_m2b = 0; it_m2a = 0; n_pert = 0; n_m2b_acc = 0; n_m2a_acc = 0; n_fail = 0
	err_m1 = 0; err_m2b = 0; err_m2a = 0; np_base = 0
	do ip = 1, nPts
	  spec = specs(ip)
	  call set_feed (zs(:NC,ip))
	  T = Ts(ip); P = Ps(ip)
	  mem = flash_lv_memory()
	  call solve (mem, feed, betas(ip), T, P, xi, info, it, tol_exact)
	  if (info /= FLASH_OK) cycle
	  np_base = np_base + 1
	  rows(:NC) = .not. (gas .or. heavy .or. trace); rows(NC+1) = .true.
	  do k = 1, NC + 2
	    zp = feed; bp = betas(ip); Tp = T; Pp = P
	    if (k <= NC) then
	      if (trace(k) .or. gas(k) .or. heavy(k)) cycle
	      zp(k) = zp(k) + h*max(zp(k), 0.01_pr)
	      zp = zp/sum(zp)
	    elseif (k == NC + 1) then
	      if (spec == 'P') then
	        Pp = P*exp(h)
	      else
	        Tp = T*exp(h)
	      endif
	    else
	      bp = bp + h
	      if (bp > 1) bp = betas(ip) - h
	    endif
	    call exact (zp, bp, Tp, Pp, xi_ex, info, it)
	    if (info /= FLASH_OK) cycle
	    n_pert = n_pert + 1; it_exact = it_exact + it
	    call variant (1, 2, it_m1, err_m1, n_fail)
	    call variant (2, 2, it_m2b, err_m2b, n_fail, n_m2b_acc)
	    call variant (2, 1, it_m2a, err_m2a, n_fail, n_m2a_acc)
	  enddo
	enddo

!	2. Path through the points in order, without and with memory (mode 1)
	it_path0 = 0; it_path1 = 0; t_path0 = 0; t_path1 = 0; n_path = 0; err_path = 0
	mem = flash_lv_memory()
	do ip = 1, nPts
	  spec = specs(ip)
	  call set_feed (zs(:NC,ip))
	  T = Ts(ip); P = Ps(ip)
	  call system_clock (c0)
	  call exact (feed, betas(ip), T, P, xi_ex, info, it, 1E-8_pr)
	  call system_clock (c1)
	  if (info /= FLASH_OK) cycle
	  t_path0 = t_path0 + (c1 - c0); it_path0 = it_path0 + it
	  T = Ts(ip); P = Ps(ip)
	  call system_clock (c0)
	  call solve (mem, feed, betas(ip), T, P, xi, info, it, 1E-8_pr)
	  call system_clock (c1)
	  t_path1 = t_path1 + (c1 - c0); it_path1 = it_path1 + it
	  if (info /= FLASH_OK) then
	    n_fail = n_fail + 1
	    cycle
	  endif
	  n_path = n_path + 1
	  rows(:NC) = .not. (gas .or. heavy .or. trace); rows(NC+1) = .true.
	  err_path = max(err_path, maxval(abs(xi - xi_ex), mask = rows))
	enddo

	write (*, '(A20, " NC ", I2, " | pert. ", I5, "  iter exact/m1/m2b/m2a ", 4F5.2, "  err m1 ", ES8.1, &
	  & "  m2b ", ES8.1, " (acc ", I5, ")  m2a ", ES8.1, " (acc ", I5, ") | path ", I4, "  iter ", 2F5.2, &
	  & "  t ", 2F8.4, " s  err ", ES8.1, "  fallback ", I3, "  fail ", I3)') adjustl(name), NC, n_pert, &
	  real(it_exact, pr)/max(n_pert, 1), real(it_m1, pr)/max(n_pert, 1), real(it_m2b, pr)/max(n_pert, 1), &
	  real(it_m2a, pr)/max(n_pert, 1), err_m1, err_m2b, n_m2b_acc, err_m2a, n_m2a_acc, n_path, &
	  real(it_path0, pr)/max(n_path, 1), real(it_path1, pr)/max(n_path, 1), real(t_path0, pr)/rate, &
	  real(t_path1, pr)/rate, err_path, mem%n_fallback, n_fail
!	Acceptance: no failures nor fallbacks; mode 1 and path at the convergence tolerance of the
!	exact solution; mode 2 with criterion 2 within the order of tol_accept (criterion 1 has no
!	bound: it may accept a poor extrapolation, see the header)
	if (n_fail > 0 .or. mem%n_fallback > 0 .or. err_m1 > 1E-7_pr .or. err_path > 1E-7_pr .or. err_m2b > 1E-6_pr) then
	  write (*, '("  CHECK")')
	endif

contains

	subroutine set_feed (z)
		real(pr), intent(in) :: z(NC)
		feed = z
		trace = feed <= 0
		where (trace) feed = 1/6.02E23_pr
		feed = feed/sum(feed)
	endsubroutine set_feed

!	One variant with the memory of the base point (a copy, so that every perturbation starts
!	from the same base): Newton iterations and error against the exact solution
	subroutine variant (mode, crit, it_sum, err_max, nf, nacc)
		integer, intent(in)    :: mode, crit
		integer, intent(inout) :: it_sum, nf
		real(pr), intent(inout) :: err_max
		integer, intent(inout), optional :: nacc
		integer  :: inf, itv, n0
		real(pr) :: T1, P1, xiv(NC+1)
		mcopy = mem
		mcopy%mode = mode; mcopy%criterion = crit
		mcopy%dtheta_max = 10*h
		n0 = mcopy%n_extrapolated
		T1 = T; P1 = P
		if (spec == 'P') P1 = Pp
		if (spec == 'T') T1 = Tp
		call solve (mcopy, zp, bp, T1, P1, xiv, inf, itv, 1E-8_pr)
		if (inf /= FLASH_OK) then
		  nf = nf + 1
		  return
		endif
		it_sum = it_sum + itv
		err_max = max(err_max, maxval(abs(xiv - xi_ex), mask = rows))
		if (maxval(abs(xiv - xi_ex), mask = rows) > 1E-6_pr .and. command_argument_count() > 2) &
		  write (*, '("  large: point ", I4, " k ", I3, " mode ", 2I2, " T ", F8.2, " P ", ES10.3, " beta ", F7.4, " err ", ES9.2, " iter ", I3)') &
		  ip, k, mode, crit, T, P, bp, maxval(abs(xiv - xi_ex), mask = rows), itv
		if (present(nacc)) nacc = nacc + (mcopy%n_extrapolated - n0)
	endsubroutine variant

!	Flash with memory; xi = (ln K, ln T or ln P)
	subroutine solve (m, z, b, T1, P1, xiv, inf, itv, tl)
		type(flash_lv_memory), intent(inout) :: m
		real(pr), intent(in)    :: z(NC), b, tl
		real(pr), intent(inout) :: T1, P1
		real(pr), intent(out)   :: xiv(NC+1)
		integer, intent(out)    :: inf, itv
		real(pr) :: K(NC), x(NC), y(NC), Zf(2)
		call flash_beta (model, NC, spec, T1, P1, z, b, K, x, y, Zf, inf, gas, heavy, trace, nIter = itv, tol = tl, mem = m)
		call pack (K, T1, P1, xiv)
	endsubroutine solve

!	Flash without memory, from the given T and P as guess
	subroutine exact (z, b, T1, P1, xiv, inf, itv, tl)
		real(pr), intent(in)    :: z(NC), b
		real(pr), intent(inout) :: T1, P1
		real(pr), intent(out)   :: xiv(NC+1)
		integer, intent(out)    :: inf, itv
		real(pr), intent(in), optional :: tl
		real(pr) :: K(NC), x(NC), y(NC), Zf(2), tt
		tt = tol_exact
		if (present(tl)) tt = tl
		call flash_beta (model, NC, spec, T1, P1, z, b, K, x, y, Zf, inf, gas, heavy, trace, nIter = itv, tol = tt)
		call pack (K, T1, P1, xiv)
	endsubroutine exact

	subroutine pack (K, T1, P1, xiv)
		real(pr), intent(in)  :: K(NC), T1, P1
		real(pr), intent(out) :: xiv(NC+1)
		xiv(:NC) = log(K)
		if (spec == 'P') then
		  xiv(NC+1) = log(T1)
		else
		  xiv(NC+1) = log(P1)
		endif
	endsubroutine pack

endprogram memoria
