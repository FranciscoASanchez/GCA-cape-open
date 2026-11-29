!===============================================================================
!  split_vs_dsub: compares phase_properties with NTOPI and split_ss_gdem with DSUB, call
!  by call, with the data dumped by the instrumented GC3 (fort.77, see instrumenta_gc3.py).
!
!  Usage: split_vs_dsub GCTHREE.DAT fort.77
!
!  The model is loaded from the same input file (gca_load_legacy, with the refit of d_c as
!  PARMOL), so ln phi comes from the new GCA (gca_model) and the old one in GC3: they
!  agree to ~1e-10, which bounds the agreement of G, the norm and ln K.
!
!  NTOPI receives XVL(i,j) = n_ij/z_i; for an absent phase (SFAS = 0) PITON leaves
!  XVL = -alpha_ij/E_i, whose absolute value is the Rachford-Rice composition of the phase.
!  DSUB returns the best XVL found (its SFAS is not updated): the phase amounts are
!  recomputed as sum_i z_i XVL(i,j).
!===============================================================================
program split_vs_dsub

	use thermo_models,    only: pr, NCM, thermo_model, thermo_work, thermo_work_reset, atm2bar
	use gca_tools,        only: gca_load_legacy
	use fugacity,         only: lnphi_TP
	use multiphase_types, only: NFLM, MF_OK
	use phase_split,      only: phase_properties, split_ss_gdem
	implicit none

	character(256) :: arg_in, arg_dump, tag
	type(thermo_model) :: model
	type(thermo_work)  :: ws(NFLM), ws_feed
	integer  :: u, ulog, ud, ios, imodel, NC, info, N, NF, NFL, ISOL, i, j, NEWFS, IS(NCM), ISOLC(NCM)
	integer  :: indF(NFLM+1), labl(NFLM), NF_out, ISTAT_out, labz(2), ICz, nSS
	integer  :: nNt, nDs, nDsSame, nDsConv
	real(pr) :: T, Patm, P, GNUL, GLIM, z(NCM), XVL(NCM,NFLM+1), SFAS(NFLM+1), FUGAR(NCM)
	real(pr) :: GTOT, GNORM, VECT(NCM*NFLM), ZVAL(NFLM+1), GMIN
	real(pr) :: beta(NFLM), y(NCM,NFLM), lnphi(NCM,NFLM), Zf(NFLM), lnK(NCM,NFLM), lnK_s(NCM), beta_s(NCM)
	real(pr) :: G, gnorm_new, G0, lnphiz(NCM), Zz(2), n_ij
	real(pr) :: bD(NFLM), yD(NCM,NFLM), GD, gnD     ! result of split_ss_gdem for the current DSUB call
	integer  :: NFLD, infoD
	real(pr) :: eG, eN, eK, eZ, wG, wN, wK, wZ, dG, dy, db, wdG, wdy, wdb
	logical  :: can_solid(NCM), lab_ok

	call get_command_argument(1, arg_in)
	call get_command_argument(2, arg_dump)
	open (newunit = u, file = trim(arg_in), status = 'old')
	open (newunit = ulog, status = 'scratch')
	read (u, *) imodel, NC
	call gca_load_legacy (model, NC, u, ulog, info)
	close (u)
	open (newunit = ud, file = trim(arg_dump), status = 'old')
	nNt = 0; nDs = 0; nDsSame = 0; nDsConv = 0
	wG = 0; wN = 0; wK = 0; wZ = 0; wdG = 0; wdy = 0; wdb = 0
	lab_ok = .true.
	do
	  read (ud, '(A)', iostat = ios) tag
	  if (ios /= 0) exit
	  select case (trim(tag))
	  case ('NTOPI_IN')
	    call read_compare_ntopi ()
	  case ('DSUB_IN')
	    read (ud, *) N, NF, ISOL
	    read (ud, *) T, Patm, GNUL, GLIM
	    read (ud, *) z(:N)
	    read (ud, *) XVL(:N,:NF)
	    read (ud, *) SFAS(:NF)
	    read (ud, *) FUGAR(:N)
	    read (ud, *) IS(:N)
	    call start_dsub ()
	    read (ud, '(A)') tag
	    do while (trim(tag) /= 'DSUB_OUT')      ! NTOPI records inside DSUB are compared; PITON skipped
	      if (trim(tag) == 'NTOPI_IN') call read_compare_ntopi ()
	      read (ud, '(A)') tag
	    enddo
	    read (ud, *) NF_out, ISTAT_out
	    read (ud, *) GMIN, GNORM
	    read (ud, *) XVL(:N,:NF_out)
	    read (ud, *) SFAS(:NF_out)
	    read (ud, *) ZVAL(:NF_out)
	    read (ud, *) indF(:NF_out)
	    call compare_dsub ()
	  end select
	enddo
	write (*, '("  NTOPI calls: ", I5, "  | max diff: G ", ES8.1, "  norm ", ES8.1, "  ln K ", ES8.1, "  Z ", ES8.1, "  labels ", A)') &
	  nNt, wG, wN, wK, wZ, merge('equal    ', 'DIFFERENT', lab_ok)
	write (*, '("  DSUB calls: ", I4, "  same phases: ", I4, "  converged (GC3): ", I4, "  | max diff: G ", ES8.1, &
	  & "  beta ", ES8.1, "  y ", ES8.1)') nDs, nDsSame, nDsConv, wdG, wdb, wdy

contains

!	Reads an NTOPI record (after its NTOPI_IN tag) and compares it. Inside DSUB the DSUB
!	arrays (z, XVL...) are overwritten: the DSUB input is saved by start_dsub.
	subroutine read_compare_ntopi ()
		read (ud, *) N, NF, ISOL
		read (ud, *) T, Patm, GNUL
		read (ud, *) z(:N)
		read (ud, *) XVL(:N,:NF)
		read (ud, *) SFAS(:NF)
		read (ud, *) FUGAR(:N)
		read (ud, *) ISOLC(:N)
		read (ud, '(A)') tag
		if (trim(tag) /= 'NTOPI_OUT') stop 'split_vs_dsub: NTOPI_OUT expected'
		read (ud, *) NEWFS
		read (ud, *) GTOT, GNORM
		read (ud, *) VECT(:N*(NF-1))
		read (ud, *) SFAS(:NF)
		read (ud, *) ZVAL(:NF)
		read (ud, *) indF(:NF)
		read (ud, *) ISOLC(:N)
		call compare_ntopi ()
	endsubroutine read_compare_ntopi

!	G0 = sum z (ln z + ln phi(z)) with the new model (GNUL of GC3 uses the old one)
	subroutine feed_G0 ()
		call thermo_work_reset (ws_feed)
		Zz = 0
		call lnphi_TP (model, N, T, P, z(:N), 0, 0, Zz, labz, ICz, lnphiz(:N), work = ws_feed)
		G0 = sum(z(:N)*(log(z(:N)) + lnphiz(:N)))
	endsubroutine feed_G0

	subroutine compare_ntopi ()
		nNt = nNt + 1
		P = Patm*atm2bar
		call feed_G0 ()
		NFL = NF
		if (ISOL /= 0) NFL = NF - 1
		do j = 1, NFL
		  beta(j) = 0
		  do i = 1, N
		    n_ij = z(i)*XVL(i,j)
		    if (SFAS(j) > 0) beta(j) = beta(j) + n_ij
		    y(i,j) = abs(n_ij)
		  enddo
		  if (beta(j) > 0) y(:N,j) = y(:N,j)/beta(j)
		  call thermo_work_reset (ws(j))
		enddo
		beta_s(:N) = 0
		if (ISOL /= 0) then
		  where (ISOLC(:N) == 2) beta_s(:N) = z(:N)*XVL(:N,NF)
		  call phase_properties (model, N, T, P, G0, NFL, beta(:NFL), y(:N,:NFL), lnphi(:N,:NFL), Zf(:NFL), labl(:NFL), &
		                         G, gnorm_new, lnK(:N,:max(NFL-1,1)), ws(:NFL), info, z(:N), beta_s(:N), FUGAR(:N), lnK_s(:N))
		else
		  call phase_properties (model, N, T, P, G0, NFL, beta(:NFL), y(:N,:NFL), lnphi(:N,:NFL), Zf(:NFL), labl(:NFL), &
		                         G, gnorm_new, lnK(:N,:max(NFL-1,1)), ws(:NFL), info, z(:N))
		endif
		eG = abs(G - GTOT)
		eN = abs(sqrt(gnorm_new) - sqrt(GNORM))
		eK = 0
		do j = 1, NFL - 1
		  eK = max(eK, maxval(abs(lnK(:N,j) - VECT((j-1)*N+1:j*N))))
		enddo
		if (ISOL /= 0) then
		  do i = 1, N
		    if (ISOLC(i) /= 0) eK = max(eK, abs(lnK_s(i) - VECT((NFL-1)*N+i)))
		  enddo
		endif
		eZ = maxval(abs(Zf(:NFL) - ZVAL(:NFL))/ZVAL(:NFL))
		if (any(labl(:NFL) /= indF(:NFL))) lab_ok = .false.
		wG = max(wG, eG); wN = max(wN, eN); wK = max(wK, eK); wZ = max(wZ, eZ)
	endsubroutine compare_ntopi

	subroutine start_dsub ()
		nDs = nDs + 1
		P = Patm*atm2bar
		call feed_G0 ()
		NFL = NF
		if (ISOL /= 0) NFL = NF - 1
		do j = 1, NFL
		  beta(j) = SFAS(j)
		  y(:N,j) = z(:N)*XVL(:N,j)/SFAS(j)
		enddo
		can_solid(:N) = IS(:N) > 0
		NFLD = NFL; bD(:NFL) = beta(:NFL); yD(:N,:NFL) = y(:N,:NFL)
		call split_ss_gdem (model, N, T, P, z(:N), G0, NFLD, bD, yD(:N,:), infoD, GLIM, 4, 5, GD, gnD, &
		                    can_solid(:N), FUGAR(:N), beta_s(:N), nSS)
	endsubroutine start_dsub

	subroutine compare_dsub ()
		real(pr) :: bo(NFLM+1), yo(NCM,NFLM+1)
		integer  :: NFL_out
		if (GNORM < GLIM) nDsConv = nDsConv + 1
		NFL_out = NF_out
		if (ISTAT_out /= 0) NFL_out = NF_out - 1
		do j = 1, NFL_out
		  bo(j) = sum(z(:N)*XVL(:N,j))
		  yo(:N,j) = z(:N)*XVL(:N,j)/bo(j)
		enddo
		if (NFL_out /= NFLD) then
		  write (*, '("    DSUB call ", I4, ": fluid phases new ", I1, ", GC3 ", I1, "  G new ", ES14.6, "  GC3 ", ES14.6, &
		    & "  (T = ", F7.2, " K, P = ", G11.4, " atm)")') nDs, NFLD, NFL_out, GD, GMIN, T, Patm
		  return
		endif
		nDsSame = nDsSame + 1
		dG = abs(GD - GMIN)
		db = maxval(abs(bD(:NFLD) - bo(:NFLD)))
		dy = maxval(abs(yD(:N,:NFLD) - yo(:N,:NFLD)))
		if (max(dG, db, dy) > 1E-6_pr) write (*, '("    DSUB call ", I4, ": G new ", ES16.8, "  GC3 ", ES16.8, &
		  & "  max diff beta ", ES8.1, "  y ", ES8.1, "  (GC3 norm ", ES8.1, ", new ", ES8.1, ", new steps ", I0, ")")') nDs, GD, GMIN, db, dy, GNORM, gnD, nSS
		wdG = max(wdG, dG); wdb = max(wdb, db); wdy = max(wdy, dy)
	endsubroutine compare_dsub

endprogram split_vs_dsub
