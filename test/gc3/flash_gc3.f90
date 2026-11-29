!===============================================================================
!  flash_gc3: runs flash_tp_multi on the points of a GC3 input (GCTHREE.DAT) and writes
!  datter.dat with the columns of GC3 (phase type, Z with the Peneloux correction, P [atm],
!  T, phase fraction, H (not calculated: 0), x_1..x_N, point number, ln phi_1..ln phi_N; a
!  blank line after each point), for test/gc3/corre_gc3.sh and compara_gc3.py. The pure
!  solids are written as GC3 does: one line with the solids grouped (relative amounts, total
!  fraction, ln(f_S/P) of the solid components and 0 for the others; Z of the group as GC3:
!  sum of x_i times the Z of the pure liquid i minus vfus P/(R T)).
!
!  Test program for step 4 of the multiphase flash; apps/gc3 (step 5) will replace it.
!  Uses the gas constants of GC3 in the fusion terms (to reproduce it).
!
!  Also writes flash_gc3.log: info and number of cycles of each point.
!  Usage: flash_gc3 [tol_tpd]
!===============================================================================
program flash_gc3

	use thermo_models,    only: pr, NCM, thermo_model, atm2bar
	use gca_tools,        only: gca_load_legacy
	use multiphase_types, only: NFLM, NPM, KIND_SOLID, solid_data, phase_set, multiflash_options
	use multiflash,       only: flash_tp_multi
	use pure_solids,      only: pure_solid_lnphi
	implicit none

	character, parameter :: TAB = achar(9)
	type(thermo_model) :: model
	type(solid_data) :: sol
	type(phase_set) :: ps
	type(multiflash_options) :: op
	integer  :: u, ulog, uo, ul, ios, imodel, NC, info, solid_flag, NSC, i, j, k, npoint, ncyc, ids(NCM)
	real(pr) :: aux(NCM), z(NCM), T, Patm, P, x(NCM), lnphi_out(NCM), Zout, beta_sol, Zs(NCM), lnphi_s(NCM)
	logical  :: has_solid, can(NCM)
	character(40) :: argtol

	open (newunit = u, file = 'GCTHREE.DAT', status = 'old')
	open (newunit = ulog, status = 'scratch')
	read (u, *) imodel, NC, solid_flag
	call gca_load_legacy (model, NC, u, ulog, info)
	sol%can_form = .false.; sol%Tfus = 1; sol%Ptr = 0; sol%dHfus = 0; sol%dvfus = 0; sol%ACp = 0; sol%BCp = 0
	has_solid = solid_flag > 0
	if (has_solid) then                      ! block of INDATA of GC3 (input units: K, atm, J/mol, cm3/mol)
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
	op%gc3_constants = .true.
!	Optional argument: tol_tpd (default of multiflash_options)
	if (command_argument_count() > 0) then
	  call get_command_argument (1, argtol)
	  read (argtol, *) op%tol_tpd
	endif
	open (newunit = uo, file = 'datter.dat', status = 'replace')
	open (newunit = ul, file = 'flash_gc3.log', status = 'replace')
	write (uo, '(A)') 'Phases' // TAB // 'Z' // TAB // 'P(atm)' // TAB // 'T(K)' // TAB // 'Fract.' // TAB // 'H(J/mol)'
	npoint = 0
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
	  write (ul, '(I5, F9.2, ES12.4, "  info ", I2, "  cycles ", I3, "  phases ", I2)') npoint, T, Patm, info, ncyc, ps%NF
!	  Fluid phases
	  beta_sol = 0
	  do k = 1, ps%NF
	    if (ps%kind(k) == KIND_SOLID) then
	      beta_sol = beta_sol + ps%beta(k)
	      cycle
	    endif
	    Zout = ps%Z(k) + dot_product(model%gca%Pen(:NC), ps%y(:NC,k))*Patm/82.05_pr/T
	    call write_phase (ps%kind(k), Zout, ps%beta(k), ps%y(:NC,k), ps%lnphi(:NC,k))
	  enddo
!	  Pure solids, grouped as GC3
	  if (beta_sol > 0) then
	    call pure_solid_lnphi (model, NC, T, P, sol, lnphi_s(:NC), can(:NC), Zs(:NC), gc3_constants = .true.)
	    x = 0; lnphi_out = 0
	    do k = 1, ps%NF
	      if (ps%kind(k) /= KIND_SOLID) cycle
	      i = ps%solid_of(k)
	      x(i) = ps%beta(k)/beta_sol
	      lnphi_out(i) = ps%lnphi(i,k)
	    enddo
	    Zout = dot_product(x(:NC), Zs(:NC)) + dot_product(model%gca%Pen(:NC), x(:NC))*Patm/82.05_pr/T
	    call write_phase (0, Zout, beta_sol, x(:NC), lnphi_out(:NC))
	  endif
	  write (uo, *)
	enddo
	close (uo); close (ul)

contains

	subroutine write_phase (typ, Zp, bp, xp, lp)
		integer, intent(in)  :: typ
		real(pr), intent(in) :: Zp, bp, xp(NC), lp(NC)
		integer :: ii
		write (uo, '(I2, A, ES18.10, A, ES18.10, A, F8.2, A, ES18.10, A, F4.1)', advance = 'no') &
		  typ, TAB, Zp, TAB, Patm, TAB, T, TAB, bp, TAB, 0.0
		do ii = 1, NC
		  write (uo, '(A, ES18.10)', advance = 'no') TAB, xp(ii)
		enddo
		write (uo, '(A, I5)', advance = 'no') TAB, npoint
		do ii = 1, NC
		  write (uo, '(A, ES18.10)', advance = 'no') TAB, lp(ii)
		enddo
		write (uo, '(A)') TAB
	endsubroutine write_phase

endprogram flash_gc3
