!===============================================================================
!  stab_vs_gc3: compares the stability routines with GC3, call by call, with the data dumped
!  by the instrumented GC3 (fort.77, see instrumenta_gc3.py):
!    - trial_phases against PURE, starting from the state that PURE kept in its local
!      arrays (OLDY, LIST) at the entry of each call;
!    - tpd_minimize (alpha, trust region) against MURML with FSTAB (ln W, Murray): same
!      starting point; the minima should coincide (MURML stops after 10 iterations);
!    - tpd_eigen_search against ONEDIR (with gc3_start, the power iteration starts from the
!      last column as in GC3).
!
!  Usage: stab_vs_gc3 GCTHREE.DAT fort.77 [gc3dc]
!    gc3dc: use the d_c of GC3 (dumped with PURE_IN) instead of the refitted ones, to
!    separate the differences caused by finding 18.
!
!  MURML is called by GC3 with at most 10 iterations: the calls are classified as same minimum,
!  both at the trivial solution (|tm| < 1e-8 new, |tm| < 1e-5 GC3, which stopped before
!  converging), new minimum lower (GC3 stopped before converging) or new minimum higher.
!
!  ln phi comes from the new GCA (gca_model) and from the old one in GC3 (~1e-10), and the
!  d_c of compounds with very low Psat differ (finding 18).
!===============================================================================
program stab_vs_gc3

	use thermo_models,    only: pr, NCM, thermo_model, atm2bar
	use gca_model,        only: gca_invalidate_cache
	use gca_tools,        only: gca_load_legacy
	use multiphase_types, only: NFLM, trial_state, MF_OK
	use stability,        only: trial_phases, tpd_minimize, tpd_eigen_search
	implicit none

	character(256) :: arg_in, arg_dump, arg_dc, tag
	logical  :: use_gc3_dc, dc_set
	real(pr) :: DC(NCM)
	integer  :: nMurTriv, nMurLower, nMurNC, nPureNoise
	type(thermo_model) :: model
	type(trial_state)  :: ts
	integer  :: u, ulog, ud, ios, imodel, NC, info, N, NF, NFL, ISOL, i, nt, JPUR, NACT, nit
	integer  :: LIST(NCM+2), NOTRY(NCM), LIST_out(NCM+2)
	integer  :: nPure, nPureSame, nPureStatus, nMur, nMurSame, nOne, nOneSame
	real(pr) :: T, Patm, P, FR(NCM), ZZ(NCM), ZFRAC(NCM,NFLM+1), ZVAL(NFLM+1), OLDY(NCM,NCM), OLDY_out(NCM,NCM)
	real(pr) :: Y(NCM), YV1, yVal(NCM), FUN, RESV, YBEST(NCM)
	real(pr) :: w(NCM), tpd_screen, tm, Wm(NCM), lnW(NCM), tm_e
	real(pr) :: dPure, dPureW, dPureLnW, dMur, dMurW, dOne, dOneW, d1, d2

	call get_command_argument(1, arg_in)
	call get_command_argument(2, arg_dump)
	call get_command_argument(3, arg_dc)
	use_gc3_dc = trim(arg_dc) == 'gc3dc'
	dc_set = .false.
	nMurTriv = 0; nMurLower = 0; nMurNC = 0; nPureNoise = 0
	open (newunit = u, file = trim(arg_in), status = 'old')
	open (newunit = ulog, status = 'scratch')
	read (u, *) imodel, NC
	call gca_load_legacy (model, NC, u, ulog, info)
	close (u)
	open (newunit = ud, file = trim(arg_dump), status = 'old')
	nPure = 0; nPureSame = 0; nPureStatus = 0; nMur = 0; nMurSame = 0; nOne = 0; nOneSame = 0
	dPure = 0; dPureW = 0; dPureLnW = 0; dMur = 0; dMurW = 0; dOne = 0; dOneW = 0
	ts%status = 0; ts%lnW = 0; ts%U_old = 0
	do
	  read (ud, '(A)', iostat = ios) tag
	  if (ios /= 0) exit
	  select case (trim(tag))
	  case ('PURE_IN')
	    read (ud, *) N, NF, ISOL
	    read (ud, *) T, Patm
	    read (ud, *) FR(:N)
	    read (ud, *) ZZ(:N)
	    read (ud, *) ZFRAC(:N,:NF)
	    read (ud, *) ZVAL(:NF)
	    read (ud, *) OLDY(:N,:N)
	    read (ud, *) LIST(:N+2)
	    read (ud, *) NOTRY(:N)
	    read (ud, *) DC(:N)
	    if (use_gc3_dc .and. .not. dc_set) then
	      model%gca%dc(:N) = DC(:N)
	      call gca_invalidate_cache (model%gca)
	      dc_set = .true.
	    endif
	    call skip_to ('PURE_OUT')
	    read (ud, *) Y(:N)
	    read (ud, *) YV1
	    read (ud, *) JPUR
	    read (ud, *) LIST_out(:N+2)
	    read (ud, *) OLDY_out(:N,:N)
	    call compare_pure ()
	  case ('MURML_IN')
	    read (ud, *) N
	    read (ud, *) T, Patm
	    read (ud, *) FR(:N)
	    read (ud, *) yVal(:N)
	    w(:N) = exp(yVal(:N))/sum(exp(yVal(:N)))
	    call skip_to ('MURML_OUT')
	    read (ud, *) FUN
	    read (ud, *) yVal(:N)
	    read (ud, *) NACT
	    call compare_murml ()
	  case ('ONEDIR_IN')
	    read (ud, *) N, NF, ISOL
	    read (ud, *) T, Patm
	    read (ud, *) FR(:N)
	    read (ud, *) ZFRAC(:N,:NF)
	    call skip_to ('ONEDIR_OUT')
	    read (ud, *) RESV
	    read (ud, *) YBEST(:N)
	    call compare_onedir ()
	  end select
	enddo
	write (*, '("  PURE calls: ", I4, "  same result: ", I4, "  both inconclusive (|tpd| < 1e-9): ", I4, "  same trial status: ", I4, &
	  & "  | max diff: tpd ", ES8.1, "  w ", ES8.1, "  ln W (pure trials) ", ES8.1)') nPure, nPureSame, nPureNoise, nPureStatus, dPure, dPureW, dPureLnW
	write (*, '("  MURML(FSTAB) calls: ", I4, "  same minimum (|dtm| < 1e-8): ", I4, "  both trivial: ", I4, "  new lower: ", I4, &
	  & "  new higher: ", I4, "  | max diff (same): tm ", ES8.1, "  w ", ES8.1, "  | new not converged: ", I0)') &
	  nMur, nMurSame, nMurTriv, nMurLower, nMur - nMurSame - nMurTriv - nMurLower, dMur, dMurW, nMurNC
	write (*, '("  ONEDIR calls: ", I4, "  same result: ", I4, "  | max diff: tm ", ES8.1, "  ln W ", ES8.1)') nOne, nOneSame, dOne, dOneW

contains

!	Skips the records of the routines called inside (SRKPUR, etc.) up to the given tag
	subroutine skip_to (target)
		character(*), intent(in) :: target
		do
		  read (ud, '(A)') tag
		  if (trim(tag) == target) exit
		enddo
	endsubroutine skip_to

	subroutine compare_pure ()
		logical :: same
		nPure = nPure + 1
		P = Patm*atm2bar
		NFL = NF
		if (ISOL /= 0) NFL = NF - 1
		ts%lnW(:N,:N) = OLDY(:N,:N)
		ts%status(:N+2) = LIST(:N+2)
		ts%try_pure(:N) = NOTRY(:N) /= 0
		call trial_phases (model, N, T, P, ZZ(:N), FR(:N), NFL, ZFRAC(:N,:NFL), ZVAL(:NFL), ISOL /= 0, ts, w(:N), tpd_screen, 1.0_pr)
		nt = N + 1
		if (NF > 1) nt = N + 2
		d1 = abs(tpd_screen - YV1)
		d2 = maxval(abs(w(:N) - Y(:N)))
		same = d1 < 1E-6_pr .and. d2 < 1E-6_pr
		if (same) then
		  nPureSame = nPureSame + 1
		  dPure = max(dPure, d1); dPureW = max(dPureW, d2)
		elseif (abs(tpd_screen) < 1E-9_pr .and. abs(YV1) < 1E-9_pr) then
!		  Both inconclusive (|tpd| at the noise level of ln phi): the chosen trial phase may differ
		  nPureNoise = nPureNoise + 1
		else
		  write (*, '("    PURE call ", I4, ": tpd new ", ES12.4, "  GC3 ", ES12.4, "  max |dw| ", ES9.2, "  (NF ", I0, ", JPUR ", I0, &
		    & ", T = ", F7.2, ", P = ", G11.4, " atm)")') nPure, tpd_screen, YV1, d2, NF, JPUR, T, Patm
		endif
		if (all(ts%status(:nt) == LIST_out(:nt))) nPureStatus = nPureStatus + 1
		dPureLnW = max(dPureLnW, maxval(abs(ts%lnW(:N,:N) - OLDY_out(:N,:N)), mask = OLDY_out(:N,:N) > -60))
	endsubroutine compare_pure

	subroutine compare_murml ()
		nMur = nMur + 1
		P = Patm*atm2bar
		call tpd_minimize (model, N, T, P, FR(:N), w(:N), tm, Wm(:N), info, nit)
		d1 = abs(tm - FUN)
		d2 = maxval(abs(Wm(:N)/sum(Wm(:N)) - exp(yVal(:N))/sum(exp(yVal(:N)))))
		if (info /= MF_OK) then
		  nMurNC = nMurNC + 1
		  write (*, '("    MURML call ", I4, ": new not converged (", I0, " it.): tm ", ES14.6, "  GC3 ", ES14.6, "  (T = ", F7.2, ", P = ", G11.4, " atm)")') &
		    nMur, nit, tm, FUN, T, Patm
		endif
		if (d1 < 1E-8_pr) then
		  nMurSame = nMurSame + 1
		  dMur = max(dMur, d1); dMurW = max(dMurW, d2)
		elseif (abs(tm) < 1E-8_pr .and. abs(FUN) < 1E-5_pr) then
		  nMurTriv = nMurTriv + 1
		elseif (tm < FUN) then
		  nMurLower = nMurLower + 1
		  if (tm < -1E-5_pr .neqv. FUN < -1E-5_pr) write (*, '("    MURML call ", I4, ": tm new ", ES14.6, "  GC3 ", ES14.6, &
		    & "  (stability conclusion changes with the GC3 threshold -1e-5; T = ", F7.2, ", P = ", G11.4, " atm)")') nMur, tm, FUN, T, Patm
		else
		  write (*, '("    MURML call ", I4, ": tm new ", ES14.6, " (", I0, " it., info ", I0, ")  GC3 ", ES14.6, "  max |dw| ", ES9.2, &
		    & "  (T = ", F7.2, ", P = ", G11.4, " atm)")') nMur, tm, nit, info, FUN, d2, T, Patm
		endif
	endsubroutine compare_murml

	subroutine compare_onedir ()
		nOne = nOne + 1
		P = Patm*atm2bar
		NFL = NF
		if (ISOL /= 0) NFL = NF - 1
		call tpd_eigen_search (model, N, T, P, FR(:N), NFL, ZFRAC(:N,:NFL), tm_e, lnW(:N), gc3_start = .true.)
		d1 = abs(tm_e - RESV)
		d2 = 0
		if (RESV < 0 .and. tm_e < 0) d2 = maxval(abs(lnW(:N) - YBEST(:N)))
		if (d1 < 1E-8_pr .and. (RESV < 0 .eqv. tm_e < 0)) then
		  nOneSame = nOneSame + 1
		  dOne = max(dOne, d1); dOneW = max(dOneW, d2)
		else
		  write (*, '("    ONEDIR call ", I4, ": tm new ", ES14.6, "  GC3 ", ES14.6, "  (T = ", F7.2, ", P = ", G11.4, " atm)")') &
		    nOne, tm_e, RESV, T, Patm
		endif
	endsubroutine compare_onedir

endprogram stab_vs_gc3
