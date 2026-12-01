!===============================================================================
!  barrido: robustness sweep of flash_tp_multi with automatic checks of the result.
!
!  For a system in the input format of GC3 (GCTHREE.DAT), takes up to 3 distinct feeds of its
!  points and runs the flash on a grid of T and P around the conditions of the input
!  (T from Tmin - 20 K to Tmax + 20 K, or +-40 K if all equal; P log-spaced from Pmin/3 to
!  3 Pmax). Each result is checked independently of the internals of the flash:
!    info    exit code MF_OK
!    mass    mass balance, max_i |sum_j beta_j y_ij - z_i| < 1e-10, and beta_j >= 0
!    fug     equal fugacities: |ln y_ij + ln phi_ij - ln f_i| < max(1e-6, 1e-8/z_i) in every fluid
!            phase (the convergence of the split: sum of squares of z_i (mu_ij - mu_iM) < 1e-16; ln phi
!            recalculated with lnphi_TP, root of lowest G) for y_ij > 1e-12, and
!            |ln phi_ss - ln f_i| < 1e-6 for the pure solids
!    stab    stability of the result without stability_test: tpd(w) = sum_i w_i (ln w_i +
!            ln phi_i(w) - ln f_i) >= -1e-7 for the pure components (present in the feed; the
!            absent ones keep their trace amount in every w), the feed and
!            nrand random compositions (fixed seed), and no pure solid (not present) with
!            ln phi_s < ln f - 1e-7
!    gibbs   G of the result (relative to the feed) <= 1e-10
!
!  Path mode (5th argument nsub > 0): instead of the grid, the polyline of the points of the
!  input (z, T, P interpolated) with nsub steps per segment; e.g. the feed paths that cross a
!  liquid-liquid region up to its plait point. Also reported: the smallest distance between two
!  fluid phases found, max_i |y_i1 - y_i2| (how close to a critical point the path got).
!
!  Memory mode (6th argument 1): each flash with a multiflash_memory (one per feed, in the order of
!  the grid: P increasing at each T; one for the whole path), checked as above, and compared with
!  the flash without memory: number of phases and max |ln f_i| difference (equal equilibria have
!  equal fugacities, whatever the order of the phases); times of both. Values 2 and 3: quick and
!  automatic stability test of the flashes started from the memory (multiflash_memory%stability 1, 2).
!  Value 4: sensitivity of the split (memory mode 2): at each point, perturbations of h = 1e-5 in
!  ln T, ln P and each z_k (renormalized); the extrapolation (criteria 1 and 2) against the exact
!  flash without memory: acceptances, max |d ln f| and different number of phases.
!
!  Usage: barrido GCTHREE.DAT [nT nP nrand [nsub [memory]]]   (defaults 12 12 100 0 0)
!  Output: one summary line on the screen; failures in barrido_fallas.txt.
!===============================================================================
program barrido

	use thermo_models,    only: pr, NCM, thermo_model, thermo_work, thermo_work_reset, atm2bar
	use gca_tools,        only: gca_load_legacy
	use fugacity,         only: lnphi_TP
	use multiphase_types, only: NFLM, KIND_SOLID, solid_data, phase_set, multiflash_options, MF_OK, multiflash_memory
	use multiflash,       only: flash_tp_multi
	use pure_solids,      only: pure_solid_lnphi
	implicit none

	integer, parameter :: NFEEDM = 3, NPTM = 5000
	type(thermo_model) :: model
	type(solid_data)   :: sol
	type(phase_set)    :: ps
	type(multiflash_options) :: op
	character(256) :: arg
	logical  :: has_solid, can(NCM), fail_info, fail_mass, fail_fug, fail_stab, fail_gibbs, new_feed
	integer  :: fug_i, fug_k                  ! component and phase of the largest fugacity error
	real(pr) :: fug_y                         ! its mole fraction
	real(pr) :: w_tpd(NCM)                    ! composition of the most negative tpd
	integer  :: u, ulog, uf, ios, imodel, NC, info, solid_flag, NSC, ids(NCM), i, j, k, m, it, ip, ncyc
	integer  :: nT, nP, nrand, nfeed, npts, nflash, nfail(5), nphases(0:8), seed_size, nsub, isub
	real(pr) :: dmin_phases, dist, tt
	integer, allocatable :: seed(:)
	real(pr) :: aux(NCM), zin(NCM,NPTM), Tin(NPTM), Pin(NPTM), feeds(NCM,NFEEDM), z(NCM)
	real(pr) :: Tmin, Tmax, Pmin, Pmax, T, Patm, P, err_mass, err_fug, tpd_min, G, t0, t1, worst(5)
	real(pr) :: lnphi_s(NCM)
	logical  :: use_mem
	type(multiflash_memory) :: mem
	type(phase_set) :: ps0
	integer  :: info0, n_dnf, imem, nf_quick, n_fixed
	integer  :: np4, nacc(2), nbad(2)
	real(pr) :: err4(2), hpert
	type(multiflash_memory) :: mcopy
	integer(8) :: c0, c1, crate, t_mem, t_nomem
	real(pr) :: dlnf

	call get_command_argument (1, arg)
	nT = 12; nP = 12; nrand = 100
	if (command_argument_count() >= 4) then
	  call get_command_argument (2, arg); read (arg, *) nT
	  call get_command_argument (3, arg); read (arg, *) nP
	  call get_command_argument (4, arg); read (arg, *) nrand
	  call get_command_argument (1, arg)
	endif
	nsub = 0
	if (command_argument_count() >= 5) then
	  call get_command_argument (5, arg); read (arg, *) nsub
	  call get_command_argument (1, arg)
	endif
	use_mem = .false.
	if (command_argument_count() >= 6) then
	  call get_command_argument (6, arg); read (arg, *) imem
	  use_mem = imem > 0
	  mem%stability = max(imem - 1, 0)          ! 1: complete test, 2: quick, 3: automatic
	  call get_command_argument (1, arg)
	endif
	hpert = 1E-5_pr
	if (command_argument_count() >= 7) then
	  call get_command_argument (7, arg); read (arg, *) hpert
	  call get_command_argument (1, arg)
	endif
	n_dnf = 0; n_fixed = 0; dlnf = 0; np4 = 0; nacc = 0; nbad = 0; err4 = 0; t_mem = 0; t_nomem = 0
	call system_clock (count_rate = crate)
	open (newunit = u, file = trim(arg), status = 'old')
	open (newunit = ulog, status = 'scratch')
	read (u, *) imodel, NC, solid_flag
	call gca_load_legacy (model, NC, u, ulog, info)
	sol%can_form = .false.; sol%Tfus = 1; sol%Ptr = 0; sol%dHfus = 0; sol%dvfus = 0; sol%ACp = 0; sol%BCp = 0
	has_solid = solid_flag > 0
	if (has_solid) then
	  read (u, *) NSC
	  read (u, *) ids(:NSC)
	  read (u, *) aux(:NSC); sol%Tfus(ids(:NSC)) = aux(:NSC)
	  read (u, *) aux(:NSC); sol%Ptr(ids(:NSC)) = aux(:NSC)*atm2bar
	  read (u, *) aux(:NSC); sol%dHfus(ids(:NSC)) = aux(:NSC)
	  read (u, *) aux(:NSC); sol%dvfus(ids(:NSC)) = aux(:NSC)/1000
	  read (u, *) aux(:NSC); sol%ACp(ids(:NSC)) = aux(:NSC)
	  read (u, *) aux(:NSC); sol%BCp(ids(:NSC)) = aux(:NSC)
	  sol%can_form(ids(:NSC)) = .true.
	endif
!	Points of the input: ranges of T and P, distinct feeds
	npts = 0
	do
	  read (u, *, iostat = ios) aux(:NC), T, Patm
	  if (ios /= 0) exit
	  if (sum(aux(:NC)) < 1E-10_pr) exit
	  if (T <= 0 .or. npts >= NPTM) cycle
	  npts = npts + 1
	  zin(:NC,npts) = aux(:NC)/sum(aux(:NC)); Tin(npts) = T; Pin(npts) = Patm
	enddo
	close (u)
	Tmin = minval(Tin(:npts)) - 20; Tmax = maxval(Tin(:npts)) + 20
	if (Tmax - Tmin < 41) then
	  Tmin = Tin(1) - 40; Tmax = Tin(1) + 40
	endif
	Tmin = max(Tmin, 150.0_pr)
	Pmin = minval(Pin(:npts))/3; Pmax = maxval(Pin(:npts))*3
	nfeed = 0
	do ip = 1, npts
	  new_feed = .true.
	  do k = 1, nfeed
	    if (maxval(abs(zin(:NC,ip) - feeds(:NC,k))) < 1E-6_pr) new_feed = .false.
	  enddo
	  if (new_feed .and. nfeed < NFEEDM) then
	    nfeed = nfeed + 1
	    feeds(:NC,nfeed) = zin(:NC,ip)
	  endif
	enddo
	call random_seed (size = seed_size)
	allocate (seed(seed_size)); seed = 12345
	call random_seed (put = seed)
	open (newunit = uf, file = 'barrido_fallas.txt', status = 'replace')
	write (uf, '("# failures: feed, T [K], P [atm], info, phases, mass error, fugacity error, min tpd, G, flags", &
	  & " (info mass fug stab gibbs); component, phase and mole fraction of the largest fugacity error; betas")')
	nflash = 0; nfail = 0; nphases = 0; worst = 0; dmin_phases = huge(1.0_pr)
	call cpu_time (t0)
	if (nsub > 0) then                       ! path mode
	  do ip = 1, npts - 1
	    do isub = 0, nsub - 1
	      tt = real(isub, pr)/nsub
	      z(:NC) = (1 - tt)*zin(:NC,ip) + tt*zin(:NC,ip+1)
	      T = (1 - tt)*Tin(ip) + tt*Tin(ip+1)
	      Patm = (1 - tt)*Pin(ip) + tt*Pin(ip+1)
	      call one_point (ip)
	    enddo
	  enddo
	  z(:NC) = zin(:NC,npts); T = Tin(npts); Patm = Pin(npts)
	  call one_point (npts)
	else
	do k = 1, nfeed
	  mem%valid = .false.                   ! a new memory for each feed (counters accumulated)
	  do it = 1, nT
	    T = Tmin + (Tmax - Tmin)*(it - 1)/max(nT - 1, 1)
	    do ip = 1, nP
	      Patm = Pmin*(Pmax/Pmin)**(real(ip - 1, pr)/max(nP - 1, 1))
	      z(:NC) = feeds(:NC,k)
	      call one_point (k)
	    enddo
	  enddo
	enddo
	endif
	call cpu_time (t1)
	write (*, '("flashes ", I5, "  phases 1/2/3/4+: ", 4I5, "  | failures: info ", I4, "  mass ", I4, "  fug ", I4, "  stab ", I4, &
	  & "  gibbs ", I4, "  | worst: mass ", ES8.1, "  fug ", ES8.1, "  tpd ", ES9.2, "  | ", F6.2, " ms/flash")') &
	  nflash, nphases(1), nphases(2), nphases(3), sum(nphases(4:)), nfail, worst(2), worst(3), -worst(4), 1000*(t1 - t0)/nflash
	if (imem == 4) write (*, '("    sensitivity: perturbations ", I6, "  | criterion 2: accepted ", I6, "  max |d ln f| ", ES8.1, &
	  & "  phases differ ", I4, "  | criterion 1: accepted ", I6, "  max |d ln f| ", ES8.1, "  phases differ ", I4)') &
	  np4, nacc(2), err4(2), nbad(2), nacc(1), err4(1), nbad(1)
	if (imem == 4) write (*, '("    sensitivity: time of the flashes with memory (criterion 2) / exact ", 2F8.3, " s")') &
	  real(t_mem, pr)/crate, real(t_nomem, pr)/crate
	if (imem == 4 .and. (nbad(2) > 0 .or. err4(2) > 1E-5_pr)) write (*, '("    sensitivity: CHECK (criterion 2)")')
	if (imem == 3) write (*, '("    automatic: number of phases changed by the complete test of the converged state ", I4)') n_fixed
	if (use_mem) write (*, '("    memory: quick tests ", I5, "  from memory ", I5, "  fallback ", I4, "  | vs. without memory: different number of phases ", I4, &
	  & "  max |d ln f| ", ES8.1, "  | time with/without ", 2F8.3, " s")') mem%n_quick, mem%n_from_memory, mem%n_fallback, n_dnf, dlnf, &
	  real(t_mem, pr)/crate, real(t_nomem, pr)/crate
	if (dmin_phases < huge(1.0_pr)) write (*, '("    smallest distance between two fluid phases: ", ES10.3)') dmin_phases

contains

	subroutine one_point (k)
		integer, intent(in) :: k
		integer :: j1, j2
	      P = Patm*atm2bar
	      if (imem == 4) then
	        call sens_point ()
	        return
	      endif
	      if (use_mem) then
	        call system_clock (c0)
	        if (has_solid) then
	          call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, sol, nCycles = ncyc, mem = mem)
	        else
	          call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, nCycles = ncyc, mem = mem)
	        endif
	        if (imem == 3) then
!	          Automatic mode: the same conditions again (the converged state of a recycle loop: no
!	          change since the memory), which gets the complete stability test; checked is this result
	          nf_quick = ps%NF
	          if (has_solid) then
	            call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, sol, nCycles = ncyc, mem = mem)
	          else
	            call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, nCycles = ncyc, mem = mem)
	          endif
	          if (ps%NF /= nf_quick) n_fixed = n_fixed + 1
	        endif
	        call system_clock (c1); t_mem = t_mem + (c1 - c0)
	        call system_clock (c0)
	        if (has_solid) then
	          call flash_tp_multi (model, NC, T, P, z(:NC), ps0, info0, op, sol)
	        else
	          call flash_tp_multi (model, NC, T, P, z(:NC), ps0, info0, op)
	        endif
	        call system_clock (c1); t_nomem = t_nomem + (c1 - c0)
	        if (info == MF_OK .and. info0 == MF_OK) then
	          if (ps%NF /= ps0%NF) then
	            n_dnf = n_dnf + 1
	            write (uf, '("   memory: different number of phases ", I2, " (without memory ", I2, ") at ", F9.2, ES12.4)') &
	              ps%NF, ps0%NF, T, Patm
	          else
	            dlnf = max(dlnf, maxval(abs(ps%lnf(:NC) - ps0%lnf(:NC))))
	          endif
	        endif
	      elseif (has_solid) then
	        call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, sol, nCycles = ncyc)
	      else
	        call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, nCycles = ncyc)
	      endif
	      nflash = nflash + 1
	      nphases(min(ps%NF, 8)) = nphases(min(ps%NF, 8)) + 1
	      call check ()
	      if (fail_info .or. fail_mass .or. fail_fug .or. fail_stab .or. fail_gibbs) then
	        write (uf, '(I2, F9.2, ES12.4, I3, I3, 4ES11.3, 1X, 5L1, I4, I3, ES11.3, "  beta ", 8ES11.3)') k, T, Patm, info, ps%NF, &
	          err_mass, err_fug, tpd_min, G, fail_info, fail_mass, fail_fug, fail_stab, fail_gibbs, fug_i, fug_k, fug_y, ps%beta(:ps%NF)
	        write (uf, '("   feed ", *(ES15.7))') z(:NC)
	        if (fail_stab) write (uf, '("   w(tpd min) ", *(ES15.7))') w_tpd(:NC)
	      endif
!		Smallest distance between two fluid phases (closeness to a critical point)
		do j1 = 1, ps%NF - 1
		  if (ps%kind(j1) == KIND_SOLID) cycle
		  do j2 = j1 + 1, ps%NF
		    if (ps%kind(j2) == KIND_SOLID) cycle
		    dist = maxval(abs(ps%y(:NC,j1) - ps%y(:NC,j2)))
		    dmin_phases = min(dmin_phases, dist)
		  enddo
		enddo
	endsubroutine one_point

!	Memory mode 2: solution with the memory (sensitivity), then perturbations
	subroutine sens_point ()
		integer  :: c, crit, n0, inf1, inf2
		real(pr) :: Tq, Pq, zq(NCM)
		type(phase_set) :: pe, px
		mem%mode = 2
		mem%valid = .false.
		if (has_solid) then
		  call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, sol, mem = mem)
		else
		  call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, mem = mem)
		endif
		nflash = nflash + 1
		nphases(min(ps%NF, 8)) = nphases(min(ps%NF, 8)) + 1
		if (info /= MF_OK .or. .not. mem%has_sens) return
		do c = 1, NC + 2
		  Tq = T; Pq = P; zq(:NC) = z(:NC)
		  if (c <= NC) then
		    if (z(c) <= 0) cycle
		    zq(c) = zq(c) + hpert*max(zq(c), 0.01_pr)
		    zq(:NC) = zq(:NC)/sum(zq(:NC))
		  elseif (c == NC + 1) then
		    Tq = T*exp(hpert)
		  else
		    Pq = P*exp(hpert)
		  endif
		  call system_clock (c0)
		  if (has_solid) then
		    call flash_tp_multi (model, NC, Tq, Pq, zq(:NC), px, inf1, op, sol)
		  else
		    call flash_tp_multi (model, NC, Tq, Pq, zq(:NC), px, inf1, op)
		  endif
		  call system_clock (c1); t_nomem = t_nomem + (c1 - c0)
		  if (inf1 /= MF_OK) cycle
		  np4 = np4 + 1
		  do crit = 1, 2
		    mcopy = mem
		    mcopy%criterion = crit
		    mcopy%dtheta_max = 10*hpert
		    n0 = mcopy%n_extrapolated
		    call system_clock (c0)
		    if (has_solid) then
		      call flash_tp_multi (model, NC, Tq, Pq, zq(:NC), pe, inf2, op, sol, mem = mcopy)
		    else
		      call flash_tp_multi (model, NC, Tq, Pq, zq(:NC), pe, inf2, op, mem = mcopy)
		    endif
		    call system_clock (c1)
		    if (crit == 2) t_mem = t_mem + (c1 - c0)
		    if (inf2 /= MF_OK .or. mcopy%n_extrapolated == n0) cycle
		    nacc(crit) = nacc(crit) + 1
		    if (pe%NF /= px%NF) then
		      nbad(crit) = nbad(crit) + 1
		    else
		      err4(crit) = max(err4(crit), maxval(abs(pe%lnf(:NC) - px%lnf(:NC))))
		      if (maxval(abs(pe%lnf(:NC) - px%lnf(:NC))) > 1E-4_pr .and. command_argument_count() >= 8) then
		        i = maxloc(abs(pe%lnf(:NC) - px%lnf(:NC)), 1)
		        write (*, '("  big: crit ", I1, " c ", I3, " T ", F8.2, " P ", ES10.3, " NF ", I2, " i ", I3, " z ", ES10.3, " lnf e/x ", 2ES14.6, " beta e ", 4ES10.2, " x ", 4ES10.2)') &
		          crit, c, T, P, pe%NF, i, z(i), pe%lnf(i), px%lnf(i), pe%beta(:pe%NF), px%beta(:px%NF)
		      endif
		    endif
		  enddo
		enddo
	endsubroutine sens_point

	subroutine check ()
		type(thermo_work) :: ws
		integer  :: kk, ii, nf_fluid, lab(2), IC, ns
		real(pr) :: zn(NCM), bal(NCM), lnphi(NCM), Zr(2), w(NCM), lnf(NCM), tpd, r(NCM)
!		Feed as normalized by the flash
		zn(:NC) = z(:NC) + 1E-20_pr; zn(:NC) = zn(:NC)/sum(zn(:NC))
		fail_info = info /= MF_OK
!		Mass balance
		bal = 0
		do kk = 1, ps%NF
		  bal(:NC) = bal(:NC) + ps%beta(kk)*ps%y(:NC,kk)
		enddo
		err_mass = maxval(abs(bal(:NC) - zn(:NC)))
		fail_mass = err_mass > 1E-10_pr .or. any(ps%beta(:ps%NF) < 0)
!		Equal fugacities, with ln phi recalculated; ln f from the last fluid phase as reference
		lnf(:NC) = ps%lnf(:NC)
		err_fug = 0; fug_i = 0; fug_k = 0; fug_y = 0
		G = -sum(zn(:NC)*(log(zn(:NC))))
		call feed_lnphi (zn, lnphi)
		G = G - sum(zn(:NC)*lnphi(:NC))
		do kk = 1, ps%NF
		  if (ps%kind(kk) == KIND_SOLID) then
		    ii = ps%solid_of(kk)
		    err_fug = max(err_fug, abs(ps%lnphi(ii,kk) - lnf(ii)))
		    G = G + ps%beta(kk)*ps%lnphi(ii,kk)
		    cycle
		  endif
		  call thermo_work_reset (ws)
		  Zr = 0
		  call lnphi_TP (model, NC, T, P, ps%y(:NC,kk), 0, 0, Zr, lab, IC, lnphi(:NC), work = ws)
		  do ii = 1, NC
		    if (ps%y(ii,kk) > 1E-12_pr) then
!		      Tolerance as the convergence of the split (sum of squares of z_i (mu_ij - mu_iM) below
!		      1e-16): |Delta mu_i| up to 1e-8/z_i
		      if (abs(log(ps%y(ii,kk)) + lnphi(ii) - lnf(ii))/max(1.0_pr, 1E-2_pr/zn(ii)) > err_fug) then
		        err_fug = abs(log(ps%y(ii,kk)) + lnphi(ii) - lnf(ii))/max(1.0_pr, 1E-2_pr/zn(ii))
		        fug_i = ii; fug_k = kk; fug_y = ps%y(ii,kk)
		      endif
		      G = G + ps%beta(kk)*ps%y(ii,kk)*(log(ps%y(ii,kk)) + lnphi(ii))
		    endif
		  enddo
		enddo
		fail_fug = err_fug > 1E-6_pr
		fail_gibbs = G > 1E-10_pr
!		Stability of the result: tpd at the pure components, the feed and random compositions
		tpd_min = huge(1.0_pr)
		do ii = 1, NC + 1 + nrand
		  if (ii <= NC) then
		    w(:NC) = 1E-12_pr; w(ii) = 1
		  elseif (ii == NC + 1) then
		    w(:NC) = zn(:NC)
		  else
		    call random_number (r(:NC))
		    w(:NC) = -log(max(r(:NC), 1E-300_pr))**3          ! spread towards the corners
		  endif
		  where (z(:NC) <= 0) w(:NC) = 0                      ! absent components stay as traces
		  if (sum(w(:NC)) <= 0) cycle
		  w(:NC) = w(:NC)/sum(w(:NC))
		  where (z(:NC) <= 0) w(:NC) = zn(:NC)
		  w(:NC) = w(:NC)/sum(w(:NC))
		  call thermo_work_reset (ws)
		  Zr = 0
		  call lnphi_TP (model, NC, T, P, w(:NC), 0, 0, Zr, lab, IC, lnphi(:NC), work = ws)
		  tpd = sum(w(:NC)*(log(w(:NC)) + lnphi(:NC) - lnf(:NC)))
		  if (tpd /= tpd) then                                ! NaN: a failure of the model evaluation
		    if (tpd_min == tpd_min) w_tpd(:NC) = w(:NC)
		    tpd_min = tpd
		    exit
		  endif
		  if (tpd < tpd_min) w_tpd(:NC) = w(:NC)
		  tpd_min = min(tpd_min, tpd)
		enddo
		fail_stab = tpd_min < -1E-7_pr .or. tpd_min /= tpd_min
		if (has_solid) then
		  call pure_solid_lnphi (model, NC, T, P, sol, lnphi_s(:NC), can(:NC), gc3_constants = .false.)
		  do ii = 1, NC
		    if (any(ps%solid_of(:ps%NF) == ii)) cycle      ! present: checked with the fugacities
		    if (can(ii) .and. lnphi_s(ii) < lnf(ii) - 1E-7_pr) then
		      fail_stab = .true.
		      tpd_min = min(tpd_min, lnphi_s(ii) - lnf(ii))
		    endif
		  enddo
		endif
		if (fail_info) nfail(1) = nfail(1) + 1
		if (fail_mass) nfail(2) = nfail(2) + 1
		if (fail_fug) nfail(3) = nfail(3) + 1
		if (fail_stab) nfail(4) = nfail(4) + 1
		if (fail_gibbs) nfail(5) = nfail(5) + 1
		worst(2) = max(worst(2), err_mass); worst(3) = max(worst(3), err_fug); worst(4) = max(worst(4), -tpd_min)
	endsubroutine check

	subroutine feed_lnphi (zz, lp)
		real(pr), intent(in)  :: zz(NCM)
		real(pr), intent(out) :: lp(NCM)
		type(thermo_work) :: ws2
		integer  :: lab(2), IC
		real(pr) :: Zr(2)
		call thermo_work_reset (ws2)
		Zr = 0
		call lnphi_TP (model, NC, T, P, zz(:NC), 0, 0, Zr, lab, IC, lp(:NC), work = ws2)
	endsubroutine feed_lnphi

endprogram barrido
