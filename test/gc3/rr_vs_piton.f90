!===============================================================================
!  rr_vs_piton: compares the ported routines with the dumps of the instrumented GC3
!  (fort.77, see instrumenta_gc3.py), call by call, with exactly the same data:
!    - rr_multi (rr_multiphase) against PITON: same K-factors, same initial beta;
!    - solid_lnphi_from_liquid and solid_possible (pure_solids) against SRKPUR, with the
!      ln phi of the pure liquid computed by GC3.
!
!  Usage: rr_vs_piton fort.77
!
!  PITON receives ln K_ij = ln phi_i,ref - ln phi_ij of NR fluid phases (reference phase NR)
!  and, if a solid phase is active (ISTAT > 0), ln phi_i,ref - ln phi_ss of the pure solids
!  in the block NR. Since only ratios matter, rr_multi is given ln phi_ij = -ln K_ij with
!  ln phi_i,ref = 0. PITON stops after 20 iterations or when max |d beta| < 1e-8, so beta
!  agrees only to that level; calls that PITON ended at 20 iterations are counted apart.
!===============================================================================
program rr_vs_piton

	use thermo_models,    only: pr, NCM, atm2bar
	use multiphase_types, only: NFLM, solid_data, MF_OK
	use rr_multiphase,    only: rr_multi
	use pure_solids,      only: R_J, solid_lnphi_from_liquid, solid_possible
	implicit none

	real(pr), parameter :: R1_GC3 = 8.314_pr, R2_GC3 = 82.05_pr   ! gas constants of GC3
	real(pr), parameter :: thr = 1E-12_pr                           ! "present" phase amount
	character(256) :: arg, tag
	integer  :: u, ios, N, NF, ISTAT, iter, i, j, NR, info, nit
	integer  :: IS_in(NCM), IS_out(NCM), ISOLC(NCM)
	integer  :: nCalls, nSame, nUnconv, nSolidCalls, worstCall, nSrk, nSrkCan, nCanDiff, nTrivial
	real(pr) :: z(NCM), beta_in(NFLM+1), beta_out(NFLM+1), VEC(NCM*(NFLM+1)), XVL(NCM,NFLM+1)
	real(pr) :: lnphi(NCM,NFLM), lnphi_s(NCM), beta(NFLM), y(NCM,NFLM), beta_s(NCM)
	real(pr) :: dbeta, dn, worst_beta, worst_n, worst_s, ds
	real(pr) :: T, Patm, FUGAR(NCM), lnphiL(NCM), props(6*NCM), d_exact, d_default, d1, d2
	logical  :: can_solid(NCM), same
	type(solid_data) :: sol

	call get_command_argument(1, arg)
	open (newunit = u, file = trim(arg), status = 'old')
	nCalls = 0; nSame = 0; nUnconv = 0; nSolidCalls = 0; worstCall = 0; nTrivial = 0
	worst_beta = 0; worst_n = 0; worst_s = 0
	nSrk = 0; nSrkCan = 0; nCanDiff = 0; d_exact = 0; d_default = 0
	do
	  read (u, '(A)', iostat = ios) tag
	  if (ios /= 0) exit
	  select case (trim(tag))
	  case ('PITON_IN')
	    read (u, *) N, NF, ISTAT
	    read (u, *) z(:N)
	    read (u, *) beta_in(:NF)
	    read (u, *) VEC(:N*NF)
	    read (u, *) IS_in(:N)
	    read (u, '(A)') tag
	    if (trim(tag) /= 'PITON_OUT') stop 'rr_vs_piton: PITON_OUT expected'
	    read (u, *) iter
	    read (u, *) beta_out(:NF)
	    read (u, *) XVL(:N,:NF)
	    read (u, *) IS_out(:N)
	    call compare_piton ()
	  case ('SRKPUR')
	    read (u, *) N
	    read (u, *) T, Patm
	    read (u, *) ISOLC(:N)
	    read (u, *) FUGAR(:N)
	    read (u, *) lnphiL(:N)
	    read (u, *) props(:6*N)
	    call compare_srkpur ()
	  end select
	enddo
	close (u)
	write (*, '("  PITON calls: ", I5, "  same phases: ", I5, "  trivial: ", I3, "  PITON at 20 it.: ", I4, "  with solids: ", I4, &
	  & "  | max diff (same phases, PITON converged): beta ", ES8.1, "  n/z ", ES8.1, "  solid ", ES8.1, "  (call ", I0, ")")') &
	  nCalls, nSame, nTrivial, nUnconv, nSolidCalls, worst_beta, worst_n, worst_s, worstCall
	if (nSrk > 0) write (*, '("  SRKPUR calls: ", I3, "  solids considered: ", I3, "  different can-form: ", I3, &
	  & "  | ln(f_S/P): GC3 constants ", ES8.1, "  R = ", F11.9, ": ", ES8.1)') nSrk, nSrkCan, nCanDiff, d_exact, R_J, d_default

contains

	subroutine compare_piton ()
		nCalls = nCalls + 1
		NR = NF
		if (ISTAT > 0) NR = NF - 1
		do j = 1, NR - 1
		  lnphi(:N,j) = -VEC((j-1)*N+1:j*N)
		enddo
		lnphi(:N,NR) = 0
		can_solid(:N) = .false.
		lnphi_s(:N) = 0
		if (ISTAT > 0) then
		  nSolidCalls = nSolidCalls + 1
		  can_solid(:N) = IS_in(:N) > 0
		  lnphi_s(:N) = -VEC((NR-1)*N+1:NR*N)
		endif
		beta(:NR) = beta_in(:NR)
		call rr_multi (N, NR, z(:N), lnphi(:N,:NR), beta(:NR), y(:N,:NR), info, can_solid(:N), lnphi_s(:N), &
		               beta_s(:N), nIter = nit)
!		Identical fluid phases (trivial solution, all |ln K| < 1e-8): Q does not change when
!		amount moves between them, so any split is a solution; not compared
		if (NR > 1) then
		  if (maxval(abs(VEC(:N*(NR-1)))) < 1E-8_pr .and. ISTAT == 0) then
		    nTrivial = nTrivial + 1
		    return
		  endif
		endif
		same = all((beta(:NR) > thr) .eqv. (beta_out(:NR) > thr))
		if (ISTAT > 0) same = same .and. all((beta_s(:N) > thr) .eqv. (IS_out(:N) == 2 .and. XVL(:N,NF) > 0))
		if (iter >= 20) nUnconv = nUnconv + 1
		if (.not. same) then
		  write (*, '("    call ", I5, ": different phases. beta new", <NR>ES11.3, "  PITON", <NR>ES11.3, &
		    & "  (PITON it. ", I0, ", info ", I0, ")  max |ln K| = ", ES9.2, "  beta in", <NR>ES11.3)') &
		    nCalls, beta(:NR), beta_out(:NR), iter, info, maxval(abs(VEC(:N*(NR-1)))), beta_in(:NR)
		  return
		endif
		nSame = nSame + 1
		if (iter >= 20) return
		dbeta = maxval(abs(beta(:NR) - beta_out(:NR)))
		dn = 0
		do j = 1, NR
		  if (beta_out(j) > thr) then
		    do i = 1, N
		      if (z(i) > 0) dn = max(dn, abs(beta(j)*y(i,j)/z(i) - XVL(i,j)))
		    enddo
		  endif
		enddo
		ds = 0
		if (ISTAT > 0) then
		  do i = 1, N
		    if (z(i) > 0 .and. beta_s(i) > thr) ds = max(ds, abs(beta_s(i)/z(i) - XVL(i,NF)))
		  enddo
		endif
		if (max(dbeta, dn, ds) > max(worst_beta, worst_n, worst_s)) worstCall = nCalls
		worst_beta = max(worst_beta, dbeta); worst_n = max(worst_n, dn); worst_s = max(worst_s, ds)
	endsubroutine compare_piton

	subroutine compare_srkpur ()
		nSrk = nSrk + 1
!		Solid data back to physical units (GC3 stores dH/(R Tm), dv/R2, A/R, B/R; P in atm)
		sol%can_form(:N) = props(1:N) > 1           ! GC3 default T_melt = 1 K: no solid data
		sol%Tfus(:N) = props(1:N)
		sol%dHfus(:N) = props(N+1:2*N)*R1_GC3*props(1:N)
		sol%dvfus(:N) = props(2*N+1:3*N)*R2_GC3/1000
		sol%Ptr(:N) = props(3*N+1:4*N)*atm2bar
		sol%ACp(:N) = props(4*N+1:5*N)*R1_GC3
		sol%BCp(:N) = props(5*N+1:6*N)*R1_GC3
		do i = 1, N
		  if (.not. sol%can_form(i)) cycle
!		  can-form flag: GC3 also drops a solid below 1 atm if the pure liquid root does not
!		  exist (not checked here)
		  if (solid_possible(T, Patm*atm2bar, sol, i, gc3_constants = .true.) .neqv. (ISOLC(i) == 1)) then
		    nCanDiff = nCanDiff + 1
		    write (*, '("    SRKPUR call ", I3, ", component ", I2, ": can form new ", L1, ", GC3 ", I1, "  (T = ", F7.2, " K, P = ", G11.4, " atm)")') &
		      nSrk, i, solid_possible(T, Patm*atm2bar, sol, i, gc3_constants = .true.), ISOLC(i), T, Patm
		  endif
		  if (ISOLC(i) /= 1) cycle
		  nSrkCan = nSrkCan + 1
		  d1 = abs(solid_lnphi_from_liquid(T, Patm*atm2bar, lnphiL(i), sol, i, gc3_constants = .true.) - FUGAR(i))
		  d2 = abs(solid_lnphi_from_liquid(T, Patm*atm2bar, lnphiL(i), sol, i) - FUGAR(i))
		  d_exact = max(d_exact, d1); d_default = max(d_default, d2)
		enddo
	endsubroutine compare_srkpur

endprogram rr_vs_piton
