!===============================================================================
!  newton_vs_murml: compares split_newton with MURML + PHASN of GC3 (second-order split),
!  call by call, with the data dumped by the instrumented GC3 (fort.77, records SPLIT_IN
!  and SPLIT_OUT; see instrumenta_gc3.py): same starting state (VBEST of DSUB), same
!  tolerances (EPSV, GLIM = 1e-16), same step limit (XLAM) and 10 iterations.
!
!  Usage: newton_vs_murml GCTHREE.DAT fort.77 [gc3dc]
!    gc3dc: use the d_c of GC3 (dumped with PURE_IN), to separate finding 18.
!
!  GC3 converged if XLAM is unchanged at the exit (MURML overwrites it with GPS/GLIM when it
!  stops at 10 iterations). The result of GC3 compared is VBEST/GMIN (the best state).
!===============================================================================
program newton_vs_murml

	use thermo_models,    only: pr, NCM, thermo_model, atm2bar
	use gca_model,        only: gca_invalidate_cache
	use gca_tools,        only: gca_load_legacy
	use multiphase_types, only: NFLM, MF_OK
	use phase_split,      only: split_newton
	implicit none

	character(256) :: arg_in, arg_dump, arg_dc, tag
	type(thermo_model) :: model
	logical  :: use_gc3_dc, dc_set, conv_gc3, sol_on(NCM)
	integer  :: u, ulog, ud, ios, imodel, NC, info, N, NF, ISTAT, NF2, ISTAT2, i, j, NFL, NFn, nit
	integer  :: ISOL(NCM), ISOL2(NCM), NTRY(NCM), LST(NCM+2), NFO
	integer  :: nCalls, nSame, nBothConv, nGC3NC, nNewNC, nDiffNF
	real(pr) :: T, Patm, P, GNUL, EPSV, XLAM, FUN, GMIN, T2, P2, GNUL2, EPSV2, XLAM2, FUN2, GMIN2
	real(pr) :: zz(NCM), SFAS(NFLM+1), VB(NCM*(NFLM+1)), XVL(NCM,NFLM+1), FUGAR(NCM), DC(NCM), rdum(NCM*NCM)
	real(pr) :: SFAS2(NFLM+1), VB2(NCM*(NFLM+1)), XVL2(NCM,NFLM+1), FUGAR2(NCM)
	real(pr) :: G0, beta(NFLM), y(NCM,NFLM), beta_s(NCM), G, g2, dG, dth, worst_G, worst_th

	call get_command_argument(1, arg_in)
	call get_command_argument(2, arg_dump)
	call get_command_argument(3, arg_dc)
	use_gc3_dc = trim(arg_dc) == 'gc3dc'
	dc_set = .false.
	open (newunit = u, file = trim(arg_in), status = 'old')
	open (newunit = ulog, status = 'scratch')
	read (u, *) imodel, NC
	call gca_load_legacy (model, NC, u, ulog, info)
	close (u)
	open (newunit = ud, file = trim(arg_dump), status = 'old')
	nCalls = 0; nSame = 0; nBothConv = 0; nGC3NC = 0; nNewNC = 0; nDiffNF = 0; worst_G = 0; worst_th = 0
	do
	  read (ud, '(A)', iostat = ios) tag
	  if (ios /= 0) exit
	  select case (trim(tag))
	  case ('PURE_IN')                         ! only for the d_c of GC3
	    read (ud, *) N, NF
!	    T P, FR, ZZ, ZFRAC, ZVAL, OLDY, LIST, NOTRY (list-directed integers may span lines)
	    read (ud, *) rdum(:2)
	    read (ud, *) rdum(:N)
	    read (ud, *) rdum(:N)
	    read (ud, *) rdum(:N*NF)
	    read (ud, *) rdum(:NF)
	    read (ud, *) rdum(:N*N)
	    read (ud, *) LST(:N+2)
	    read (ud, *) NTRY(:N)
	    read (ud, *) DC(:N)
	    if (use_gc3_dc .and. .not. dc_set) then
	      model%gca%dc(:N) = DC(:N)
	      call gca_invalidate_cache (model%gca)
	      dc_set = .true.
	    endif
	  case ('SPLIT_IN')
	    call read_split (N, NF, ISTAT, T, Patm, GNUL, EPSV, XLAM, FUN, GMIN, zz, SFAS, VB, XVL, ISOL, FUGAR)
	    do
	      read (ud, '(A)') tag
	      if (trim(tag) == 'SPLIT_OUT') exit
	    enddo
	    call read_split (N, NF2, ISTAT2, T2, P2, GNUL2, EPSV2, XLAM2, FUN2, GMIN2, zz, SFAS2, VB2, XVL2, ISOL2, FUGAR2)
	    call compare ()
	  end select
	enddo
	write (*, '("  MURML(PHASN) calls: ", I4, "  both converged: ", I4, "  same result: ", I4, "  GC3 not converged: ", I3, &
	  & "  new not converged: ", I3, "  different number of phases: ", I3, "  | max diff (same): G ", ES8.1, "  theta ", ES8.1)') &
	  nCalls, nBothConv, nSame, nGC3NC, nNewNC, nDiffNF, worst_G, worst_th

contains

	subroutine read_split (N_, NF_, IST_, T_, P_, GN_, EP_, XL_, FU_, GM_, z_, SF_, VB_, XV_, IS_, FG_)
		integer, intent(out)  :: N_, NF_, IST_, IS_(NCM)
		real(pr), intent(out) :: T_, P_, GN_, EP_, XL_, FU_, GM_, z_(NCM), SF_(NFLM+1), VB_(NCM*(NFLM+1)), XV_(NCM,NFLM+1), FG_(NCM)
		read (ud, *) N_, NF_, IST_
		read (ud, *) T_, P_, GN_, EP_, XL_, FU_, GM_
		read (ud, *) z_(:N_)
		read (ud, *) SF_(:NF_)
		read (ud, *) VB_(:N_*NF_)
		read (ud, *) XV_(:N_,:NF_)
		read (ud, *) IS_(:N_)
		read (ud, *) FG_(:N_)
	endsubroutine read_split

	subroutine compare ()
		real(pr) :: theta_new(NCM,NFLM+1), theta_gc3(NCM,NFLM+1)
		integer  :: k
		nCalls = nCalls + 1
		P = Patm*atm2bar
		G0 = GNUL + sum(zz(:N)*log(zz(:N)))
		NFL = NF - ISTAT                       ! fluid phases (GC3: the solids are the last phase)
		do j = 1, NFL
		  beta(j) = sum(VB((j-1)*N+1:j*N)*zz(:N))
		  y(:N,j) = VB((j-1)*N+1:j*N)*zz(:N)/beta(j)
		enddo
		NFn = NFL
		if (ISTAT == 1) then
		  sol_on(:N) = ISOL(:N) == 2
		  beta_s(:N) = VB((NF-1)*N+1:NF*N)*zz(:N)
		  call split_newton (model, N, T, P, zz(:N), G0, NFn, beta, y(:N,:), info, 1E-16_pr, 10, XLAM, EPSV, G, g2, &
		                     sol_on(:N), FUGAR(:N), beta_s(:N), nIter = nit)
		else
		  call split_newton (model, N, T, P, zz(:N), G0, NFn, beta, y(:N,:), info, 1E-16_pr, 10, XLAM, EPSV, G, g2, nIter = nit)
		endif
		conv_gc3 = XLAM2 == XLAM
		if (.not. conv_gc3) nGC3NC = nGC3NC + 1
		if (info /= MF_OK) nNewNC = nNewNC + 1
!		Compare the best states: theta of the fluid phases in the same order, and of the solids
		theta_new = 0; theta_gc3 = 0
		do j = 1, NFn
		  theta_new(:N,j) = beta(j)*y(:N,j)/zz(:N)
		enddo
		if (ISTAT == 1) theta_new(:N,NFn+1) = beta_s(:N)/zz(:N)
		NFO = NF2
		do j = 1, NF2
		  theta_gc3(:N,j) = VB2((j-1)*N+1:j*N)
		enddo
		k = NFn
		if (ISTAT == 1) k = NFn + 1
		if (k /= NF2) then
		  nDiffNF = nDiffNF + 1
		  write (*, '("    call ", I4, ": phases new ", I2, "  GC3 ", I2, "  G new ", ES14.6, "  GC3 ", ES14.6, "  (T = ", F7.2, &
		    & ", P = ", G11.4, " atm)")') nCalls, k, NF2, G, GMIN2, T, Patm
		  return
		endif
		dG = abs(G - GMIN2)
		dth = maxval(abs(theta_new(:N,:k) - theta_gc3(:N,:k)))
		if (conv_gc3 .and. info == MF_OK) then
		  nBothConv = nBothConv + 1
		  if (dG < 1E-9_pr .and. dth < 1E-6_pr) then
		    nSame = nSame + 1
		    worst_G = max(worst_G, dG); worst_th = max(worst_th, dth)
		  else
		    write (*, '("    call ", I4, ": both converged, |dG| ", ES9.2, "  |dtheta| ", ES9.2, "  (", I0, " it.; T = ", F7.2, &
		      & ", P = ", G11.4, " atm)")') nCalls, dG, dth, nit, T, Patm
		  endif
		else
		  write (*, '("    call ", I4, ": converged new ", L1, " (", I0, " it., g2 ", ES8.1, ")  GC3 ", L1, " (g2 ", ES8.1, &
		    & ")  G new - GC3 ", ES10.2, "  |dtheta| ", ES9.2, "  (T = ", F7.2, ", P = ", G11.4, " atm)")') &
		    nCalls, info == MF_OK, nit, g2, conv_gc3, XLAM2*1E-16_pr, G - GMIN2, dth, T, Patm
		endif
	endsubroutine compare

endprogram newton_vs_murml
