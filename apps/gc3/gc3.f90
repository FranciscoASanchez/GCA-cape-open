!===============================================================================
!  gc3: isothermal multiphase flash with the GCA-EoS, with the input and output files of GC3
!  ("Multiphase P/T Flash program, version 3", Michelsen 1983; GC3 1.5.3.1 of the author),
!  on top of the new model and algorithms (flash_tp_multi; see docs/diseno_flash_multifasico.md).
!
!  Input: GCTHREE.DAT (as GC3): first line "model NC solid" (model = 1, GCA-EoS; solid = 1 if
!    the block of pure-solid data follows the compounds), the GCA data in the format of
!    TPF/GC3 (gca_load_legacy, with the refit of d_c to (Tsat, Psat)), the solid block
!    (number of solids; their indices; Tfus [K]; Ptr [atm]; dHfus [J/mol]; dvfus [cm3/mol];
!    A_Cp, B_Cp [J/(mol K)], [J/(mol K2)]), and one line per point: z(1..NC), T [K], P [atm]
!    (the calculation stops at the end of the file or at a feed of zero).
!  Output:
!    datter.dat: one line per phase, as GC3 (phase type, Z with the Peneloux correction, P
!      [atm], T [K], phase fraction, H [J/mol], mole fractions, point number, ln phi); the pure
!      solids in one line (relative amounts, total fraction, ln(f_S/P) of each solid component
!      and 0 for the others). Each point takes a block of 6 lines (its phases and blank
!      lines), so that the first phase of each point is always at the same distance.
!      Phase types: -1 vapour, +1 liquid, 0 fluid (supercritical isotherm), 2 pure solid
!      (GC3: the type of the root of lowest Gibbs energy, and 0 for the solids).
!    GCTHREE.SAL: report of the input and of each point (new format, not a copy of GC3).
!
!  Usage: gc3 [-gc3]
!    -gc3: gas constants and unit factors of GC3 (to reproduce its results); by default the
!    most precise values.
!===============================================================================
program gc3

	use thermo_models,    only: pr, NCM, thermo_model, atm2bar
	use gca_tools,        only: gca_load_legacy
	use multiphase_types, only: NFLM, NPM, KIND_SOLID, solid_data, phase_set, multiflash_options, &
	                            MF_OK, MF_NO_CONV, MF_CYCLE, MF_THERMO, MF_MAX_PHASES, MF_BAD_INPUT
	use multiflash,       only: flash_tp_multi
	use pure_solids,      only: pure_solid_lnphi
	use ideal_gas,        only: ideal_gas_h
	use enthalpy,         only: fluid_enthalpy, solid_enthalpy
	implicit none

	character(*), parameter :: VERSION = '2.0.0'
	character, parameter    :: TAB = achar(9)
	integer, parameter      :: LINES_PER_POINT = 6
	real(pr), parameter     :: R_ATM = 82.057366_pr      ! atm cm3/(mol K) (Peneloux term)
	real(pr), parameter     :: R_ATM_GC3 = 82.05_pr

	type(thermo_model) :: model
	type(solid_data)   :: sol
	type(phase_set)    :: ps
	type(multiflash_options) :: op
	character(40) :: arg
	logical  :: has_solid, gc3c, enthalpies, can(NCM)
	integer  :: u, ulog, ud, us, ios, imodel, NC, info, solid_flag, NSC, ids(NCM), i, k, npoint, ncyc, nlines
	integer  :: count_info(0:5)
	real(pr) :: z(NCM), T, Patm, P, aux(NCM), Hgi(NCM), H, Zout, R_pen, beta_sol, x(NCM), lnphi_out(NCM)
	real(pr) :: lnphi_s(NCM), Zs(NCM), Hs

	gc3c = .false.
	if (command_argument_count() > 0) then
	  call get_command_argument (1, arg)
	  gc3c = trim(arg) == '-gc3'
	endif
	op%gc3_constants = gc3c
	R_pen = R_ATM
	if (gc3c) R_pen = R_ATM_GC3

	open (newunit = u, file = 'GCTHREE.DAT', status = 'old')
	open (newunit = us, file = 'GCTHREE.SAL', status = 'replace')
	open (newunit = ulog, status = 'scratch')
	read (u, *) imodel, NC, solid_flag
	write (us, '("GC3 ", A, ": isothermal multiphase flash with the GCA-EoS (port of GC3 of Michelsen)")') VERSION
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
	enthalpies = any(model%gca%CpCoef(:6,:NC) /= 0)   ! as GC3 (iEntalp): H only with Cp data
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
	  write (us, '(/, "Pure solids:", /, "  compound    Tfus(K)  Ptr(atm)  dHfus(J/mol)  dvfus(cm3/mol)  ACp  BCp")')
	  do i = 1, NSC
	    k = ids(i)
	    write (us, '(2X, A10, F9.2, ES10.3, F14.1, F16.3, 2ES12.4)') model%gca%cName(k), sol%Tfus(k), sol%Ptr(k)/atm2bar, &
	      sol%dHfus(k), sol%dvfus(k)*1000, sol%ACp(k), sol%BCp(k)
	  enddo
	endif
	if (.not. enthalpies) write (us, '(/, "No ideal-gas Cp data: enthalpies not calculated (0 in datter.dat)")')

	open (newunit = ud, file = 'datter.dat', status = 'replace')
	call write_header ()
	npoint = 0
	count_info = 0
	do
	  read (u, *, iostat = ios) z(:NC), T, Patm
	  if (ios /= 0) exit
	  if (sum(z(:NC)) < 1E-10_pr) exit
	  if (T <= 0) cycle
	  P = Patm*atm2bar
	  if (has_solid) then
	    call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, sol, nCycles = ncyc)
	  else
	    call flash_tp_multi (model, NC, T, P, z(:NC), ps, info, op, nCycles = ncyc)
	  endif
	  npoint = npoint + 1
	  count_info(info) = count_info(info) + 1
	  Hgi = 0
	  if (enthalpies) call ideal_gas_h (NC, T, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Hgi(:NC), gc3c)
	  write (us, '(/, "Point ", I0, ": T = ", F8.2, " K, P = ", G12.6, " atm (", G12.6, " bar)")') npoint, T, Patm, P
	  write (us, '("  feed: ", *(F11.8))') z(:NC)/sum(z(:NC))
	  write (us, '("  result: ", I0, " phase(s), ", A, ", ", I0, " stability test(s)")') ps%NF, trim(info_text(info)), ncyc
	  write (us, '("  phase  type      fraction           Z      H(J/mol)   mole fractions")')
!	  Fluid phases
	  nlines = 0
	  beta_sol = 0
	  do k = 1, ps%NF
	    if (ps%kind(k) == KIND_SOLID) then
	      beta_sol = beta_sol + ps%beta(k)
	      cycle
	    endif
	    H = 0
	    if (enthalpies) call fluid_enthalpy (model, NC, T, P, ps%y(:NC,k), 0, Hgi(:NC), H, gc3_constants = gc3c)
	    Zout = ps%Z(k) + dot_product(model%gca%Pen(:NC), ps%y(:NC,k))*Patm/R_pen/T
	    call write_phase (ps%kind(k), Zout, ps%beta(k), H, ps%y(:NC,k), ps%lnphi(:NC,k))
	    write (us, '(I7, I6, ES14.6, F12.7, F14.3, *(F11.8))') k, ps%kind(k), ps%beta(k), Zout, H, ps%y(:NC,k)
	  enddo
!	  Pure solids, grouped in one line as GC3
	  if (beta_sol > 0) then
	    call pure_solid_lnphi (model, NC, T, P, sol, lnphi_s(:NC), can(:NC), Zs(:NC), gc3_constants = gc3c)
	    x = 0; lnphi_out = 0; H = 0
	    do k = 1, ps%NF
	      if (ps%kind(k) /= KIND_SOLID) cycle
	      i = ps%solid_of(k)
	      x(i) = ps%beta(k)/beta_sol
	      lnphi_out(i) = ps%lnphi(i,k)
	      Hs = 0                             ! without Cp data, no enthalpies (GC3 kept the fusion terms)
	      if (enthalpies) call solid_enthalpy (model, NC, T, P, sol, i, Hgi(:NC), Hs, gc3_constants = gc3c)
	      H = H + x(i)*Hs
	      write (us, '(7X, "  pure solid ", A10, ": fraction ", ES14.6)') model%gca%cName(i), ps%beta(k)
	    enddo
	    Zout = dot_product(x(:NC), Zs(:NC)) + dot_product(model%gca%Pen(:NC), x(:NC))*Patm/R_pen/T
	    call write_phase (KIND_SOLID, Zout, beta_sol, H, x(:NC), lnphi_out(:NC))
	  endif
	  do k = nlines + 1, LINES_PER_POINT
	    write (ud, *)
	  enddo
	enddo
	write (us, '(/, "Points: ", I0, "  (converged ", I0, ", split not converged ", I0, ", cycle limit ", I0, &
	  & ", model failure ", I0, ", more phases than allowed ", I0, ")")') npoint, count_info(MF_OK), count_info(MF_NO_CONV), &
	  count_info(MF_CYCLE), count_info(MF_THERMO), count_info(MF_MAX_PHASES)
	close (ud); close (us); close (u)

contains

!	Header of datter.dat (as GC3)
	subroutine write_header ()
		integer :: ii
		write (ud, '(/, 72("-"))')
		write (ud, *) 'Multiphase phase calculation program GC3, version ' // VERSION // ' (GCA-EoS)'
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
		case (MF_OK);         info_text = 'stable'
		case (MF_NO_CONV);    info_text = 'split not converged'
		case (MF_CYCLE);      info_text = 'CYCLE LIMIT (not verified stable)'
		case (MF_THERMO);     info_text = 'MODEL FAILURE'
		case (MF_MAX_PHASES); info_text = 'MORE PHASES THAN ALLOWED'
		case (MF_BAD_INPUT);  info_text = 'INVALID FEED (negative amount)'
		case default;         info_text = '?'
		end select
	endfunction info_text

endprogram gc3
