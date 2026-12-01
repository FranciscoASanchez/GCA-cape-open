!===============================================================================
!  ph_test: (P, H) flash (flash_spec) on the points of a GC3 input (GCTHREE.DAT format).
!  For each point (z, T, P):
!    - TP flash; H and Cp (ph_enthalpy, with the sensitivity of the split); Cp against central
!      differences of H between TP flashes at T(1 +- 1e-5) (when the phases do not change);
!    - PH flash with Hspec = H(T, P), from T0 = 1.15 T and T0 = 0.87 T (fresh memory): T, number
!      of phases, outer iterations and isothermal flashes;
!    - path: the points in order with one memory, each PH from the T of the previous result.
!  Usage: ph_test GCTHREE.DAT [-gc3]. Points with a jump of H at their T (MF_NARROW) counted apart.
!===============================================================================
program ph_test

	use thermo_models,    only: pr, NCM, thermo_model, atm2bar
	use gca_tools,        only: gca_load_legacy
	use multiphase_types, only: KIND_SOLID, solid_data, phase_set, multiflash_options, multiflash_memory, &
	                            MF_OK, MF_NARROW
	use multiflash,       only: flash_tp_multi
	use flash_spec,       only: flash_ph, ph_enthalpy
	implicit none

	type(thermo_model) :: model
	type(solid_data)   :: sol
	type(phase_set)    :: ps, ps1, ps2
	type(multiflash_options) :: op
	type(multiflash_memory)  :: mem, mpath, mem0
	character(512) :: arg
	character(40)  :: arg2
	logical  :: has_solid, gc3c
	integer  :: u, ulog, ios, imodel, NC, info, info1, info2, solid_flag, NSC, ids(NCM), npt, k, it, nfl, s
	integer  :: nCpChk, nPH, nFail, nNarrow, nPhDiff, itSum, flSum, itMax, nPath, itPath, flPath, nPathFail
	real(pr) :: z(NCM), T, Patm, P, aux(NCM), H, Cp, Hp, Hm, Cpfd, errCp, T0, Tres, errT, errTmax, errCpMax, Tprev
	real(pr) :: t0c, t1c, tTP, tPH, tPath, d1, d2, Hd
	real(pr), parameter :: hfd = 1E-5_pr, fac(2) = [1.15_pr, 0.87_pr]

	call get_command_argument (1, arg)
	gc3c = .false.
	if (command_argument_count() > 1) then
	  call get_command_argument (2, arg2)
	  gc3c = trim(arg2) == '-gc3'
	endif
	op%gc3_constants = gc3c
	open (newunit = u, file = trim(arg), status = 'old')
	open (newunit = ulog, status = 'scratch')
	read (u, *) imodel, NC, solid_flag
	call gca_load_legacy (model, NC, u, ulog, info)
	if (info /= 0) stop 'error reading the GCA data'
	if (all(model%gca%CpCoef(:6,:NC) == 0)) then
	  write (*, '("  no ideal-gas Cp data")')
	  stop
	endif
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

	npt = 0; nCpChk = 0; nPH = 0; nFail = 0; nNarrow = 0; nPhDiff = 0; itSum = 0; flSum = 0; itMax = 0
	nPath = 0; itPath = 0; flPath = 0; nPathFail = 0
	errTmax = 0; errCpMax = 0; tTP = 0; tPH = 0; tPath = 0
	Tprev = 0
	do
	  read (u, *, iostat = ios) z(:NC), T, Patm
	  if (ios /= 0) exit
	  if (sum(z(:NC)) < 1E-10_pr) exit
	  if (T <= 0) cycle
	  z(:NC) = z(:NC)/sum(z(:NC))
	  P = Patm*atm2bar
	  npt = npt + 1
!	  Reference TP flash, H and Cp (with the sensitivity: memory in mode 2)
	  call cpu_time (t0c)
	  call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, sol)
	  call cpu_time (t1c); tTP = tTP + (t1c - t0c)
	  if (info /= MF_OK) cycle
	  mem = mem0; mem%mode = 2
	  call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, sol, mem = mem)
	  call ph_enthalpy (model, NC, T, P, ps, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), H, Cp, sol, mem, gc3c)
!	  Cp against differences of H between TP flashes (same phases)
	  call flash_tp_multi (model, NC, T*(1 + hfd), P, z(:NC), ps1, info1, op, sol)
	  call flash_tp_multi (model, NC, T*(1 - hfd), P, z(:NC), ps2, info2, op, sol)
	  if (info1 == MF_OK .and. info2 == MF_OK .and. ps1%NF == ps%NF .and. ps2%NF == ps%NF) then
	    call ph_enthalpy (model, NC, T*(1 + hfd), P, ps1, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Hp, Hd, sol, &
	                      gc3_constants = gc3c)
	    call ph_enthalpy (model, NC, T*(1 - hfd), P, ps2, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Hm, Hd, sol, &
	                      gc3_constants = gc3c)
	    Cpfd = (Hp - Hm)/(2*hfd*T)
	    errCp = abs(Cp - Cpfd)/abs(Cpfd)
	    nCpChk = nCpChk + 1
	    errCpMax = max(errCpMax, errCp)
	    if (errCp > 1E-5_pr) write (*, '("    point ", I4, ": Cp ", ES14.6, " differences ", ES14.6, " (", I0, " phases)")') &
	      npt, Cp, Cpfd, ps%NF
	  endif
!	  PH flashes from two starting temperatures
	  do s = 1, 2
	    T0 = fac(s)*T
	    Tres = T0
	    mem = mem0
	    call cpu_time (t0c)
	    call flash_ph (model, NC, P, z(:NC), H, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Tres, ps1, info, op, sol, &
	                   mem = mem, nIter = it, nFlash = nfl, gc3_constants = gc3c)
	    call cpu_time (t1c); tPH = tPH + (t1c - t0c)
	    nPH = nPH + 1
	    if (info == MF_NARROW) then
	      nNarrow = nNarrow + 1
	      write (*, '("    point ", I4, ": narrow-boiling at T = ", F10.4, " (reference ", F10.4, ")")') npt, Tres, T
	      cycle
	    endif
	    if (info /= MF_OK) then
	      nFail = nFail + 1
	      write (*, '("    point ", I4, ": PH info ", I0, " from T0 = ", F9.3, " (T = ", F9.3, ", it ", I0, ")")') npt, info, T0, Tres, it
	      cycle
	    endif
	    errT = abs(Tres - T)/T
	    errTmax = max(errTmax, errT)
	    if (ps1%NF /= ps%NF) nPhDiff = nPhDiff + 1
	    if (errT > 1E-8_pr .or. ps1%NF /= ps%NF) &
	      write (*, '("    point ", I4, ": T ", F12.6, " reference ", F12.6, ", phases ", I0, " / ", I0, " (from ", F9.3, ")")') &
	        npt, Tres, T, ps1%NF, ps%NF, T0
	    itSum = itSum + it; flSum = flSum + nfl; itMax = max(itMax, it)
	  enddo
!	  Path: one memory, start from the previous result
	  Tres = T
	  if (Tprev > 0) Tres = Tprev
	  call cpu_time (t0c)
	  call flash_ph (model, NC, P, z(:NC), H, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Tres, ps1, info, op, sol, &
	                 mem = mpath, nIter = it, nFlash = nfl, gc3_constants = gc3c)
	  call cpu_time (t1c); tPath = tPath + (t1c - t0c)
	  nPath = nPath + 1
	  if (info == MF_OK) then
	    itPath = itPath + it; flPath = flPath + nfl
	    if (abs(Tres - T) > 1E-8_pr*T) nPathFail = nPathFail + 1
	    Tprev = Tres
	  elseif (info /= MF_NARROW) then
	    nPathFail = nPathFail + 1
	  endif
	enddo
	write (*, '("  points ", I4, "  Cp checked ", I4, " max rel. err ", ES9.2, " | PH ", I4, ": fail ", I3, " narrow ", I3, &
	  & " other phases ", I3, " max |dT|/T ", ES9.2, " it ", F5.2, " (max ", I2, ") flashes ", F5.2, &
	  & " | path: fail ", I3, " it ", F5.2, " flashes ", F5.2, " | time per point TP ", F8.2, " PH ", F8.2, " path ", F8.2, " ms")') &
	  npt, nCpChk, errCpMax, nPH, nFail, nNarrow, nPhDiff, errTmax, real(itSum)/max(1, nPH - nFail - nNarrow), itMax, &
	  real(flSum)/max(1, nPH - nFail - nNarrow), nPathFail, real(itPath)/max(1, nPath), real(flPath)/max(1, nPath), &
	  1E3*tTP/max(1, npt), 1E3*tPH/max(1, nPH), 1E3*tPath/max(1, nPath)
!	Acceptance (make pruebas): no failure, no narrow-boiling (none of these mixtures is), same
!	phases, T within 1e-7, Cp within 1e-3 of the differences
	if (nFail > 0 .or. nNarrow > 0 .or. nPhDiff > 0 .or. nPathFail > 0 .or. errTmax > 1E-7_pr .or. errCpMax > 1E-3_pr) then
	  write (*, '("  FAILED")')
	  error stop 1
	endif

endprogram ph_test
