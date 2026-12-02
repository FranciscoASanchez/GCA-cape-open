!===============================================================================
!  gc3hs: multiphase (P, H) and (P, S) flashes with the GCA-EoS (flash_ph, flash_ps), with the
!  input and output files of GC3 (as apps/gc3, which does the isothermal flash).
!
!  Input: GCTHREE.DAT as GC3 (see apps/gc3): first line "model NC solid", the GCA data in the
!    format of TPF/GC3 (with the ideal-gas Cp coefficients, required here), the block of pure
!    solids if solid = 1, and one line per point:
!       z(1..NC), X, P [atm], T0 [K]
!    X: specified enthalpy H [J/mol of feed] (spec H) or entropy S [J/(mol of feed K)] (spec S);
!    T0: initial estimate of T (<= 0: 300 K). The calculation stops at the end of the file or at
!    a feed of zero. The points are solved in order with one memory of the isothermal flash
!    (faster for a sequence of close points). References: H, the ideal-gas enthalpy of
!    Passut-Danner (its constant A); S, the pure ideal gases at T and 1 atm (its constant G).
!  Output:
!    datter.dat: as apps/gc3 (one line per phase, blocks of 6 lines per point); the T column is
!      the result of the flash.
!    GCTHREE.SAL: report of each point: T, H and S of the result, number of phases, iterations,
!      exit status.
!
!  Usage: gc3hs H|S [-gc3]
!    H (default) or S: the specified state function.
!    -gc3: gas constants and unit factors of GC3 in the enthalpies (as apps/gc3 -gc3).
!===============================================================================
program gc3hs

	use thermo_models,    only: pr, NCM, thermo_model, atm2bar
	use gca_tools,        only: gca_load_legacy
	use multiphase_types, only: KIND_SOLID, solid_data, phase_set, multiflash_options, multiflash_memory, &
	                            MF_OK, MF_NO_CONV, MF_CYCLE, MF_THERMO, MF_MAX_PHASES, MF_BAD_INPUT, MF_NARROW
	use pure_solids,      only: pure_solid_lnphi
	use ideal_gas,        only: ideal_gas_h
	use enthalpy,         only: fluid_enthalpy, solid_enthalpy
	use flash_spec,       only: flash_ph, flash_ps, ph_enthalpy, ps_entropy
	implicit none

	character(*), parameter :: VERSION = '1.0.0'
	character, parameter    :: TAB = achar(9)
	integer, parameter      :: LINES_PER_POINT = 6
	real(pr), parameter     :: R_ATM = 82.057366_pr      ! atm cm3/(mol K) (Peneloux term)
	real(pr), parameter     :: R_ATM_GC3 = 82.05_pr

	type(thermo_model) :: model
	type(solid_data)   :: sol
	type(phase_set)    :: ps
	type(multiflash_options) :: op
	type(multiflash_memory)  :: mem
	character(40) :: arg
	character     :: spec
	logical  :: has_solid, gc3c, can(NCM)
	integer  :: u, ulog, ud, us, ios, imodel, NC, info, solid_flag, NSC, ids(NCM), i, k, npoint, nlines, ia
	integer  :: nIter, nFlash, nNewton, count_info(0:6)
	real(pr) :: z(NCM), T, Patm, P, X, T0, aux(NCM), Hgi(NCM), H, Zout, R_pen, beta_sol, x_sol(NCM), lnphi_out(NCM)
	real(pr) :: lnphi_s(NCM), Zs(NCM), Hs, Htot, Stot, Cp

	spec = 'H'; gc3c = .false.
	do ia = 1, command_argument_count()
	  call get_command_argument (ia, arg)
	  select case (trim(arg))
	  case ('H', 'h'); spec = 'H'
	  case ('S', 's'); spec = 'S'
	  case ('-gc3');   gc3c = .true.
	  case default
	    write (*, '("Usage: gc3hs H|S [-gc3]")')
	    stop 1
	  end select
	enddo
	op%gc3_constants = gc3c
	R_pen = R_ATM
	if (gc3c) R_pen = R_ATM_GC3

	open (newunit = u, file = 'GCTHREE.DAT', status = 'old')
	open (newunit = us, file = 'GCTHREE.SAL', status = 'replace')
	open (newunit = ulog, status = 'scratch')
	read (u, *) imodel, NC, solid_flag
	write (us, '("GC3HS ", A, ": multiphase (P, ", A, ") flash with the GCA-EoS")') VERSION, spec
	if (gc3c) write (us, '("Gas constants and unit factors of GC3 (option -gc3)")')
	if (imodel /= 1) then
	  write (us, '("Model ", I0, " not available: only the GCA-EoS (model 1)")') imodel
	  stop 'only model 1 (GCA-EoS)'
	endif
	call gca_load_legacy (model, NC, u, us, info)
	if (info /= 0) then
	  write (us, '("Error reading the GCA data (info = ", I0, ")")') info
	  stop 'error reading the GCA data'
	endif
	if (all(model%gca%CpCoef(:6,:NC) == 0)) then
	  write (us, '("No ideal-gas Cp data: the (P, H) and (P, S) flashes need them")')
	  stop 'no ideal-gas Cp data'
	endif
!	Pure solids (block of INDATA of GC3; input units K, atm, J/mol, cm3/mol)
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

	open (newunit = ud, file = 'datter.dat', status = 'replace')
	call write_header ()
	npoint = 0
	count_info = 0
	mem%mode = 1
	do
	  read (u, *, iostat = ios) z(:NC), X, Patm, T0
	  if (ios /= 0) exit
	  if (sum(z(:NC)) < 1E-10_pr) exit
	  P = Patm*atm2bar
	  T = T0
	  if (T <= 0) T = 300
	  if (spec == 'H') then
	    if (has_solid) then
	      call flash_ph (model, NC, P, z(:NC), X, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), T, ps, info, op, sol, mem, &
	                     nIter, nFlash, gc3_constants = gc3c, nNewton = nNewton)
	    else
	      call flash_ph (model, NC, P, z(:NC), X, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), T, ps, info, op, mem = mem, &
	                     nIter = nIter, nFlash = nFlash, gc3_constants = gc3c, nNewton = nNewton)
	    endif
	  else
	    if (has_solid) then
	      call flash_ps (model, NC, P, z(:NC), X, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), T, ps, info, op, sol, mem, &
	                     nIter, nFlash, gc3_constants = gc3c, nNewton = nNewton)
	    else
	      call flash_ps (model, NC, P, z(:NC), X, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), T, ps, info, op, mem = mem, &
	                     nIter = nIter, nFlash = nFlash, gc3_constants = gc3c, nNewton = nNewton)
	    endif
	  endif
	  npoint = npoint + 1
	  if (info >= 0 .and. info <= 6) count_info(info) = count_info(info) + 1
	  write (us, '(/, "Point ", I0, ": ", A, " = ", G16.9, ", P = ", G12.6, " atm (", G12.6, " bar), T0 = ", F8.2, " K")') &
	    npoint, spec, X, Patm, P, T0
	  write (us, '("  feed: ", *(F11.8))') z(:NC)/sum(z(:NC))
	  write (us, '("  result: ", A, "; ", I0, " outer iteration(s), ", I0, " isothermal flash(es), ", I0, &
	    & " simultaneous Newton iteration(s)")') trim(info_text(info)), nIter, nFlash, nNewton
	  nlines = 0
	  if (ps%NF < 1 .or. (info /= MF_OK .and. info /= MF_NARROW)) then
	    do k = nlines + 1, LINES_PER_POINT
	      write (ud, *)
	    enddo
	    cycle
	  endif
!	  H and S of the result (J/mol of feed, J/(mol of feed K))
	  if (has_solid) then
	    call ph_enthalpy (model, NC, T, P, ps, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Htot, Cp, sol, &
	                      gc3_constants = gc3c)
	    call ps_entropy (model, NC, T, P, ps, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Stot, sol, gc3c)
	  else
	    call ph_enthalpy (model, NC, T, P, ps, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Htot, Cp, &
	                      gc3_constants = gc3c)
	    call ps_entropy (model, NC, T, P, ps, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Stot, gc3_constants = gc3c)
	  endif
	  write (us, '("  T = ", F12.6, " K, H = ", G16.9, " J/mol, S = ", G16.9, " J/(mol K), ", I0, " phase(s)")') &
	    T, Htot, Stot, ps%NF
	  write (us, '("  phase  type      fraction           Z      H(J/mol)   mole fractions")')
	  call ideal_gas_h (NC, T, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Hgi(:NC), gc3c)
!	  Fluid phases
	  beta_sol = 0
	  do k = 1, ps%NF
	    if (ps%kind(k) == KIND_SOLID) then
	      beta_sol = beta_sol + ps%beta(k)
	      cycle
	    endif
	    call fluid_enthalpy (model, NC, T, P, ps%y(:NC,k), 0, Hgi(:NC), H, gc3_constants = gc3c)
	    Zout = ps%Z(k) + dot_product(model%gca%Pen(:NC), ps%y(:NC,k))*Patm/R_pen/T
	    call write_phase (ps%kind(k), Zout, ps%beta(k), H, ps%y(:NC,k), ps%lnphi(:NC,k))
	    write (us, '(I7, I6, ES14.6, F12.7, F14.3, *(F11.8))') k, ps%kind(k), ps%beta(k), Zout, H, ps%y(:NC,k)
	  enddo
!	  Pure solids, grouped in one line as GC3
	  if (beta_sol > 0) then
	    call pure_solid_lnphi (model, NC, T, P, sol, lnphi_s(:NC), can(:NC), Zs(:NC), gc3_constants = gc3c)
	    x_sol = 0; lnphi_out = 0; H = 0
	    do k = 1, ps%NF
	      if (ps%kind(k) /= KIND_SOLID) cycle
	      i = ps%solid_of(k)
	      x_sol(i) = ps%beta(k)/beta_sol
	      lnphi_out(i) = ps%lnphi(i,k)
	      call solid_enthalpy (model, NC, T, P, sol, i, Hgi(:NC), Hs, gc3_constants = gc3c)
	      H = H + x_sol(i)*Hs
	      write (us, '(7X, "  pure solid ", A10, ": fraction ", ES14.6)') model%gca%cName(i), ps%beta(k)
	    enddo
	    Zout = dot_product(x_sol(:NC), Zs(:NC)) + dot_product(model%gca%Pen(:NC), x_sol(:NC))*Patm/R_pen/T
	    call write_phase (KIND_SOLID, Zout, beta_sol, H, x_sol(:NC), lnphi_out(:NC))
	  endif
	  do k = nlines + 1, LINES_PER_POINT
	    write (ud, *)
	  enddo
	enddo
	write (us, '(/, "Points: ", I0, "  (converged ", I0, ", not converged ", I0, ", cycle limit ", I0, &
	  & ", model failure ", I0, ", more phases than allowed ", I0, ", invalid input ", I0, ", narrow-boiling jump ", I0, ")")') &
	  npoint, count_info(MF_OK), count_info(MF_NO_CONV), count_info(MF_CYCLE), count_info(MF_THERMO), &
	  count_info(MF_MAX_PHASES), count_info(MF_BAD_INPUT), count_info(MF_NARROW)
	close (ud); close (us); close (u)

contains

!	Header of datter.dat (as GC3)
	subroutine write_header ()
		integer :: ii
		write (ud, '(/, 72("-"))')
		write (ud, *) 'Multiphase (P, ' // spec // ') flash program GC3HS, version ' // VERSION // ' (GCA-EoS)'
		write (ud, *)
		write (ud, '(/, 72("-"))')
		write (ud, '(A)', advance = 'no') 'Phases' // TAB // 'Z' // TAB // 'P(atm)' // TAB // 'T(K)' // TAB // 'Fract.' &
		  // TAB // 'H(J/mol)' // TAB // 'Mole_fraction'
		do ii = 1, NC + 1
		  write (ud, '(A)', advance = 'no') TAB
		enddo
		write (ud, '(A)') 'ln(fug.coef.)'
		write (ud, '(A)', advance = 'no') '-----' // TAB // '---------' // TAB // '----------' // TAB // '------' // TAB &
		  // '-----------' // TAB // '------------' // TAB
		do ii = 1, NC
		  write (ud, '(A10, A)', advance = 'no') model%gca%cName(ii), TAB
		enddo
		write (ud, '(A)', advance = 'no') '-' // TAB
		do ii = 1, NC
		  write (ud, '(A10, A)', advance = 'no') model%gca%cName(ii), TAB
		enddo
		write (ud, *)
	endsubroutine write_header

!	One phase line of datter.dat (format 171 of GC3)
	subroutine write_phase (typ, Zp, bp, Hp, xp, lp)
		integer, intent(in)  :: typ
		real(pr), intent(in) :: Zp, bp, Hp, xp(NC), lp(NC)
		integer :: ii
		write (ud, '(I2, A, F11.7, A, F12.6, A, F7.2, A, E11.4, A, F12.3)', advance = 'no') &
		  typ, TAB, Zp, TAB, Patm, TAB, T, TAB, bp, TAB, Hp
		do ii = 1, NC
		  write (ud, '(A, F10.8)', advance = 'no') TAB, xp(ii)
		enddo
		write (ud, '(A, I5)', advance = 'no') TAB, npoint
		do ii = 1, NC
		  write (ud, '(A, E12.5)', advance = 'no') TAB, lp(ii)
		enddo
		write (ud, '(A)') TAB
		nlines = nlines + 1
	endsubroutine write_phase

	character(40) function info_text (inf)
		integer, intent(in) :: inf
		select case (inf)
		case (MF_OK);         info_text = 'converged, stable'
		case (MF_NO_CONV);    info_text = 'NOT CONVERGED'
		case (MF_CYCLE);      info_text = 'CYCLE LIMIT (not verified stable)'
		case (MF_THERMO);     info_text = 'MODEL FAILURE'
		case (MF_MAX_PHASES); info_text = 'MORE PHASES THAN ALLOWED'
		case (MF_BAD_INPUT);  info_text = 'INVALID INPUT'
		case (MF_NARROW);     info_text = 'JUMP OF H/S AT ONE T (narrow-boiling)'
		case default;         info_text = '?'
		end select
	endfunction info_text

endprogram gc3hs
