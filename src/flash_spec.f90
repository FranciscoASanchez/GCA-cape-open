!===============================================================================
!  flash_spec: flash calculations with state-function specifications other than (T, P),
!  on top of the multiphase isothermal flash (flash_tp_multi). For now (P, H).
!
!  Michelsen and Mollerup (2007), ch. 14, sec. 3 ("Maximizing Q"): the solution of the
!  (P, H) flash is the maximum with respect to T of
!     Q(T) = G_min(T)/T - H_spec/T   (in 1/T: dQ/d(1/T) = H - H_spec, d2Q/d(1/T)2 = -T^2 Cp < 0)
!  where G_min(T) comes from an isothermal flash (inner loop). The outer loop is then a
!  one-dimensional root of r(T) = H(T) - H_spec, monotone increasing (Cp > 0 of the
!  equilibrium system), with the derivative
!     dH/dT = sum_j Cp_j + sum_ij hbar_ij dn_ij/dT + sum_s (Cp_s n_s + h_s dn_s/dT)   (eq. 15)
!  where Cp_j is the heat capacity of fluid phase j at constant composition and the second
!  term is the change of the phase distribution with T, from the sensitivity of the split
!  (mode 2 of multiflash_memory, d ln n_ij/d ln T and d n_s/d ln T).
!
!  Outer loop: Newton in ln T (step limited to 0.2), safeguarded by the bracket of the root
!  (r < 0 below, r > 0 above; a step outside it is replaced by the geometric midpoint). The
!  inner flash starts from the memory of the previous one (never returns the extrapolated
!  solution: every flash ends with its stability test).
!
!  Narrow-boiling systems (pure compound, azeotrope, three phases of a binary): with P fixed
!  the equilibrium has no degree of freedom left and H(T) jumps at a single T. Then the
!  bracket closes on that T without converging H: info = MF_NARROW (the phase amounts at
!  that T follow from the energy balance, not from the TP flash; not solved yet).
!
!  Units: T [K], P [bar], H [J/mol of feed].
!===============================================================================
module flash_spec

	use thermo_models,    only: pr, NCM, thermo_model
	use multiphase_types, only: NFLM, KIND_SOLID, solid_data, phase_set, multiflash_options, multiflash_memory, &
	                            MF_OK, MF_NO_CONV, MF_NARROW, MF_BAD_INPUT
	use multiflash,       only: flash_tp_multi
	use ideal_gas,        only: ideal_gas_h
	use enthalpy,         only: fluid_partial_enthalpy, solid_enthalpy
	implicit none

	private
	public :: flash_ph, ph_enthalpy

	integer, parameter  :: maxIt = 50
	real(pr), parameter :: dlnT_max = 0.2_pr          ! largest Newton step in ln T
	real(pr), parameter :: hT = 1E-4_pr               ! relative step of the differences in T (Cp_j at fixed composition)
	real(pr), parameter :: jump_width = 1E-12_pr      ! bracket closed: (Thi - Tlo)/T below this
	real(pr), parameter :: jump_min = 1E-6_pr         ! ... with |H - Hspec|/(Cp T) above this: a jump of H

contains

!-------------------------------------------------------------------------------
!	(P, H) flash.
!	model, NC; P [bar]; z(NC): feed (normalized inside); Hspec [J/mol of feed].
!	MW(NC), cpcoef(7,NC): ideal-gas data (Passut-Danner, see ideal_gas).
!	T (inout): estimate [K] (> 0) and result. ps (out), info (out): as flash_tp_multi, or
!	  MF_NO_CONV (outer loop), MF_NARROW (see above).
!	opts, sol: as flash_tp_multi. mem (optional, inout): memory of the isothermal flash (used
!	  inside in mode 2 without returning extrapolations; mode and criterion of the caller restored).
!	nIter (out): outer iterations; nFlash (out): isothermal flashes.
!	tol: on |H - Hspec|/(Cp T), i.e. relative in T (default 1e-8: H carries the noise of the
!	  convergence of the split, ~1e-9 Cp T).
!	Tmin, Tmax: limits of T (default 50 and 5000 K).
!	gc3_constants: constants of GC3 in the enthalpies (to compare with it).
	subroutine flash_ph (model, NC, P, z, Hspec, MW, cpcoef, T, ps, info, opts, sol, mem, nIter, nFlash, tol, Tmin, &
	                     Tmax, gc3_constants)

		type(thermo_model), intent(inout)                :: model
		integer, intent(in)                              :: NC
		real(pr), intent(in)                             :: P, z(NC), Hspec, MW(NC), cpcoef(7,NC)
		real(pr), intent(inout)                          :: T
		type(phase_set), intent(out)                     :: ps
		integer, intent(out)                             :: info
		type(multiflash_options), intent(in), optional   :: opts
		type(solid_data), intent(in), optional           :: sol
		type(multiflash_memory), intent(inout), optional :: mem
		integer, intent(out), optional                   :: nIter, nFlash
		real(pr), intent(in), optional                   :: tol, Tmin, Tmax
		logical, intent(in), optional                    :: gc3_constants

		type(multiflash_memory) :: ml                    ! memory of the isothermal flash (mode 2)
		integer  :: it, nfl, mode_caller, crit_caller
		real(pr) :: H, Cp, r, tolr, Tlo, Thi, T_lo_lim, T_hi_lim, Tn, dlnT, dmax_caller, rabs(3)
		logical  :: have_lo, have_hi

		info = MF_BAD_INPUT
		if (present(nIter)) nIter = 0
		if (present(nFlash)) nFlash = 0
		if (T <= 0 .or. P <= 0) return
		tolr = 1E-8_pr
		if (present(tol)) tolr = tol
		T_lo_lim = 50; T_hi_lim = 5000
		if (present(Tmin)) T_lo_lim = Tmin
		if (present(Tmax)) T_hi_lim = Tmax
		T = min(max(T, T_lo_lim), T_hi_lim)
		mode_caller = ml%mode; crit_caller = ml%criterion; dmax_caller = ml%dtheta_max
		if (present(mem)) then
		  ml = mem
		  mode_caller = mem%mode; crit_caller = mem%criterion; dmax_caller = mem%dtheta_max
		endif
!		Mode 2 for the sensitivity of the split (Cp), but an extrapolation is never returned
!		(criterion 1 with a negative threshold): the steps of this loop are large, and from a
!		one-phase state the stored trial phases do not detect a phase that appears (an accepted
!		one-phase extrapolation inside a liquid-liquid region gave a wrong H and a false jump)
		ml%mode = 2; ml%criterion = 1; ml%dtheta_max = -1

		Tlo = T_lo_lim; Thi = T_hi_lim                   ! bracket of the root
		have_lo = .false.; have_hi = .false.             ! ends from evaluations (not the limits)
		rabs = huge(1.0_pr)                              ! |r| of the last three iterations
		nfl = 0
		info = MF_NO_CONV
		do it = 1, maxIt
		  if (present(nIter)) nIter = it
		  call flash_tp_multi (model, NC, T, P, z, ps, info, opts, sol, mem = ml)
		  nfl = nfl + 1
		  if (info /= MF_OK) exit
		  call ph_enthalpy (model, NC, T, P, ps, MW, cpcoef, H, Cp, sol, ml, gc3_constants)
		  r = H - Hspec
		  if (abs(r) <= tolr*Cp*T) exit
		  if (r < 0) then
		    Tlo = T; have_lo = .true.
		  else
		    Thi = T; have_hi = .true.
		  endif
		  info = MF_NO_CONV
		  dlnT = max(-dlnT_max, min(dlnT_max, -r/(Cp*T)))
		  Tn = T*exp(dlnT)
!		  Bisection (in ln T) if the step leaves the bracket, or if, with both ends of the bracket
!		  from evaluations, |r| did not halve in two iterations: Newton can oscillate between the
!		  two sides of a steep part of H(T) (e.g. vapour-liquid / liquid-liquid of CO2 near its
!		  critical point) with steps that barely stay inside
		  rabs(1) = rabs(2); rabs(2) = rabs(3); rabs(3) = abs(r)
		  if (.not. (Tn > Tlo .and. Tn < Thi)) then
		    Tn = sqrt(Tlo*Thi)
		  elseif (have_lo .and. have_hi .and. rabs(3) > 0.5_pr*rabs(1)) then
		    Tn = sqrt(Tlo*Thi)
		  endif
!		  Bracket closed: a jump of H at this T if the residual is significant (narrow-boiling),
!		  else the noise of H (convergence of the split) above tol: accepted
		  if (Thi - Tlo <= jump_width*T .or. Tn == T) then
		    if (abs(r) > jump_min*Cp*T) then
		      info = MF_NARROW
		    else
		      info = MF_OK
		    endif
		    exit
		  endif
		  T = Tn
		  if (it == maxIt) info = MF_NO_CONV
		enddo
		if (present(nFlash)) nFlash = nfl
		if (present(mem)) then
		  mem = ml
		  mem%mode = mode_caller; mem%criterion = crit_caller; mem%dtheta_max = dmax_caller
		endif

	endsubroutine flash_ph

!-------------------------------------------------------------------------------
!	Enthalpy H [J/mol of feed] of the phase set ps at T, P and its derivative along the
!	equilibrium, Cp = dH/dT at constant P and feed (eq. 15 above). The composition term uses
!	the sensitivity stored in mem (mode 2) when it corresponds to the phases of ps; without
!	it (or mem absent) Cp is that of the phases at constant composition (an underestimate).
	subroutine ph_enthalpy (model, NC, T, P, ps, MW, cpcoef, H, Cp, sol, mem, gc3_constants)

		type(thermo_model), intent(inout)              :: model
		integer, intent(in)                            :: NC
		real(pr), intent(in)                           :: T, P, MW(NC), cpcoef(7,NC)
		type(phase_set), intent(in)                    :: ps
		real(pr), intent(out)                          :: H, Cp
		type(solid_data), intent(in), optional         :: sol
		type(multiflash_memory), intent(in), optional  :: mem
		logical, intent(in), optional                  :: gc3_constants

		integer  :: k, j, i, IC, ICd, nflu, nsol
		logical  :: sens
		real(pr) :: dT, Hgi(NC), Hgp(NC), Hgm(NC), hbar(NC), hp(NC), hm(NC), hs, hsp, hsm

		dT = hT*T
		call ideal_gas_h (NC, T, MW, cpcoef, Hgi, gc3_constants)
		call ideal_gas_h (NC, T + dT, MW, cpcoef, Hgp, gc3_constants)
		call ideal_gas_h (NC, T - dT, MW, cpcoef, Hgm, gc3_constants)
!		Is the stored sensitivity that of these phases?
		nflu = count(ps%kind(:ps%NF) /= KIND_SOLID)
		nsol = ps%NF - nflu
		sens = .false.
		if (present(mem)) then
		  sens = mem%has_sens .and. mem%NF == nflu .and. count(mem%solid_on(:NC)) == nsol
		endif
		H = 0; Cp = 0
		j = 0
		do k = 1, ps%NF
		  if (ps%kind(k) == KIND_SOLID) then
		    i = ps%solid_of(k)
		    call solid_enthalpy (model, NC, T, P, sol, i, Hgi, hs, gc3_constants)
		    call solid_enthalpy (model, NC, T + dT, P, sol, i, Hgp, hsp, gc3_constants)
		    call solid_enthalpy (model, NC, T - dT, P, sol, i, Hgm, hsm, gc3_constants)
		    H = H + ps%beta(k)*hs
		    Cp = Cp + ps%beta(k)*(hsp - hsm)/(2*dT)
		    if (sens) Cp = Cp + hs*mem%dns(i,NC+1)/T
		  else
		    j = j + 1
		    call fluid_partial_enthalpy (model, NC, T, P, ps%y(:NC,k), 0, Hgi, hbar, IC, gc3_constants)
!		    Cp of the phase at constant composition, with the same root
		    ICd = IC
		    if (ICd /= -1 .and. ICd /= 1) ICd = 0
		    call fluid_partial_enthalpy (model, NC, T + dT, P, ps%y(:NC,k), ICd, Hgp, hp, IC, gc3_constants)
		    call fluid_partial_enthalpy (model, NC, T - dT, P, ps%y(:NC,k), ICd, Hgm, hm, IC, gc3_constants)
		    H = H + ps%beta(k)*dot_product(ps%y(:NC,k), hbar)
		    Cp = Cp + ps%beta(k)*dot_product(ps%y(:NC,k), hp - hm)/(2*dT)
		    if (sens) Cp = Cp + ps%beta(k)*sum(ps%y(:NC,k)*hbar*mem%dlnn(:NC,j,NC+1))/T
		  endif
		enddo

	endsubroutine ph_enthalpy

endmodule flash_spec
