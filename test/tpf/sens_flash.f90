!===============================================================================
!  sens_flash: checks the sensitivity of flash_beta (d xi/d theta, xi = ln K, ln T or ln P;
!  theta = z_j, ln of the specified variable, beta) against finite differences of the
!  flash itself, on the points of a TPF input file.
!
!  Usage: sens_flash input.txt [max_points]   (FOR01*.DAT in the current directory)
!
!  Finite differences: centered with step h (relative to max(z_j, 0.01) for z_j; absolute
!  in ln T / ln P and beta); one-sided of 2nd order when the centered step would leave the
!  domain (z_j < h, beta < h or beta > 1 - h). The flash is converged to ||F|| < 1e-12 so
!  that the noise (~1e-12/h) stays below the truncation error (~h^2).
!  Also checks sum_j z_j d xi/d z_j = 0 (the solution does not depend on the scale of z).
!  Error of a column: max |FD - analytic| / max(max |analytic|, 1e-8).
!===============================================================================
program sens_flash

	use thermo_models, only: pr, thermo_model, atm2bar, MODEL_GCA
	use gca_tools,     only: gca_load_legacy
	use flash_lv
	implicit none

	real(pr), parameter :: h0 = 1E-4_pr, tol = 1E-12_pr
	type(thermo_model) :: model
	character(256)     :: input_name, arg
	character(80)      :: name
	character          :: spec
	integer  :: inputFile, logFile, imodel, NC, ng, nh, i, j, ios, info, maxPts, nPts, nFail
	integer, allocatable  :: idx(:)
	real(pr) :: n(30), T, Patm, P, beta, Ntot, worst, euler, worst_all, euler_all
	real(pr), allocatable :: feed(:), sens(:,:), fd(:,:), xi0(:), err(:)
	logical, allocatable  :: gas(:), heavy(:), trace(:)
	logical  :: verbose
	logical, allocatable  :: rows(:), cols(:), mask(:,:)
	real(pr) :: scale, errTr, worstTr

	call get_command_argument(1, input_name)
	maxPts = 1000
	if (command_argument_count() > 1) then
	  call get_command_argument(2, arg); read (arg, *) maxPts
	endif
	verbose = command_argument_count() > 2
	open (newunit = inputFile, file = trim(input_name), status = 'old')
	open (newunit = logFile, status = 'scratch')
	read (inputFile, '(A)') name
	read (inputFile, *) imodel, NC
	if (imodel /= MODEL_GCA) stop 'sens_flash: only the GCA (model 1)'
	call gca_load_legacy (model, NC, inputFile, logFile, info)
	allocate (feed(NC), sens(NC+1,NC+2), fd(NC+1,NC+2), xi0(NC+1), err(NC+2), gas(NC), heavy(NC), trace(NC), rows(NC+1), cols(NC+2), mask(NC+1,NC+2))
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

	write (*, '("# ", A, "   NC = ", I0, "   gas: ", I0, "   heavy: ", I0)') trim(adjustl(name)), NC, count(gas), count(heavy)
	write (*, '("#   T [K]    P [atm]   beta  spec | error per column: z (worst), ln spec, beta | sum z dxi/dz | trace rows")')
	nPts = 0; nFail = 0; worst_all = 0; euler_all = 0; worstTr = 0
	do
	  read (inputFile, *, iostat = ios) n(:NC), T, Patm, beta, spec
	  Ntot = sum(n(:NC))
	  if (ios /= 0 .or. Patm <= 0 .or. T <= 0 .or. Ntot <= 0) exit
	  if (nPts >= maxPts) exit
	  feed = n(:NC)/Ntot
	  trace = feed <= 0
	  where (trace) feed = 1/6.02E23_pr
	  feed = feed/sum(feed)
	  beta = min(max(beta, 0.0_pr), 1.0_pr)
	  P = Patm*atm2bar
	  call solve (feed, beta, T, P, xi0, info, sens)
	  if (info /= FLASH_OK) cycle
	  nPts = nPts + 1
!	  Columns z_j
	  do j = 1, NC
	    call derivative (j, max(feed(j), 0.01_pr)*h0, feed(j), 0.0_pr, huge(1.0_pr), fd(:,j))
	  enddo
!	  ln of the specified variable and beta
	  call derivative (NC+1, h0, 0.0_pr, -huge(1.0_pr), huge(1.0_pr), fd(:,NC+1))
	  call derivative (NC+2, h0, beta, 0.0_pr, 1.0_pr, fd(:,NC+2))
!	  Rows (d ln K at infinite dilution) and columns (d/dz) of trace compounds are reported
!	  apart ("trace rows"): the finite difference takes z_j from ~1e-24 to ~1e-6.
	  rows(:NC) = .not. trace; rows(NC+1) = .true.
	  cols(:NC) = .not. trace; cols(NC+1:) = .true.
	  mask = spread(rows, 2, NC+2) .and. spread(cols, 1, NC+1)
	  scale = maxval(abs(sens), mask = mask)
	  err = 0
	  do j = 1, NC + 2
	    if (cols(j)) err(j) = maxval(abs(fd(:,j) - sens(:,j)), mask = rows) &
	                          /max(maxval(abs(sens(:,j)), mask = rows), 1E-3_pr*scale)
	  enddo
	  errTr = 0
	  if (any(trace)) errTr = maxval(abs(fd - sens), mask = .not. mask)/max(1E-3_pr*scale, 1E-8_pr)
	  euler = maxval(abs(matmul(sens(:,:NC), feed)), mask = rows)/max(scale, 1E-8_pr)
	  worst = maxval(err)
	  worst_all = max(worst_all, worst); euler_all = max(euler_all, euler); worstTr = max(worstTr, errTr)
	  if (worst > 1E-5_pr) nFail = nFail + 1
	  write (*, '(F9.2, ES11.3, F7.3, 3X, A, 3X, 3ES10.2, 3X, ES9.2, 3X, ES9.2, A)') T, P/atm2bar, beta, spec, &
	    maxval(err(:NC)), err(NC+1), err(NC+2), euler, errTr, merge('  CHECK', '       ', worst > 1E-5_pr)
	  if (verbose) then
	    write (*, '("  z    = ", <NC>ES12.4)') feed
	    write (*, '("  xi   = ", <NC+1>ES12.4)') xi0
	    do i = 1, NC + 1
	      write (*, '("  sens ", I2, ":", <NC+2>ES12.4)') i, sens(i,:)
	      write (*, '("  fd   ", I2, ":", <NC+2>ES12.4)') i, fd(i,:)
	    enddo
	  endif
	enddo
	write (*, '("# points: ", I0, "   worst error: ", ES9.2, "   worst sum z dxi/dz: ", ES9.2, "   points > 1e-5: ", I0, &
	  & "   (trace rows: ", ES9.2, ")")') nPts, worst_all, euler_all, nFail, worstTr

contains

!	Flash at (z, beta, T, P) from the converged values of the base point; xi = (ln K, ln T or ln P)
	subroutine solve (z, b, T1, P1, xi, inf, s)
		real(pr), intent(in)    :: z(NC), b
		real(pr), intent(inout) :: T1, P1
		real(pr), intent(out)   :: xi(NC+1)
		integer, intent(out)    :: inf
		real(pr), intent(out), optional :: s(NC+1,NC+2)
		real(pr) :: K(NC), x(NC), y(NC), Zf(2)
		call flash_beta (model, NC, spec, T1, P1, z, b, K, x, y, Zf, inf, gas, heavy, trace, tol = tol, sens = s)
		xi(:NC) = log(K)
		where (gas .or. heavy) xi(:NC) = 0
		if (spec == 'P') then
		  xi(NC+1) = log(T1)
		else
		  xi(NC+1) = log(P1)
		endif
	endsubroutine solve

!	Finite-difference derivative of xi with respect to parameter j (z_j, ln spec, beta),
!	with value v in [lo, hi] and step h
	subroutine derivative (j, h, v, lo, hi, d)
		integer, intent(in)   :: j
		real(pr), intent(in)  :: h, v, lo, hi
		real(pr), intent(out) :: d(NC+1)
		real(pr) :: xp(NC+1), xm(NC+1), xp2(NC+1)
		if (v - h >= lo .and. v + h <= hi) then
		  call evaluate (j, h, xp); call evaluate (j, -h, xm)
		  d = (xp - xm)/(2*h)
		elseif (v - h < lo) then
		  call evaluate (j, h, xp); call evaluate (j, 2*h, xp2)
		  d = (-3*xi0 + 4*xp - xp2)/(2*h)
		else
		  call evaluate (j, -h, xp); call evaluate (j, -2*h, xp2)
		  d = (3*xi0 - 4*xp + xp2)/(2*h)
		endif
	endsubroutine derivative

	subroutine evaluate (j, dv, xi)
		integer, intent(in)   :: j
		real(pr), intent(in)  :: dv
		real(pr), intent(out) :: xi(NC+1)
		real(pr) :: z(NC), b, T1, P1
		integer  :: inf
		z = feed; b = beta; T1 = T; P1 = P
		if (j <= NC) then
		  z(j) = z(j) + dv            ! z not renormalized: derivative with the others fixed
		elseif (j == NC + 1) then
		  if (spec == 'P') then
		    P1 = P*exp(dv)
		  else
		    T1 = T*exp(dv)
		  endif
		else
		  b = beta + dv
		endif
		call solve (z, b, T1, P1, xi, inf)
		if (inf /= FLASH_OK) write (*, '("  flash failed (info = ", I0, ") in the finite differences, parameter ", I0)') inf, j
	endsubroutine evaluate

endprogram sens_flash
