!===============================================================================
!  flash_spec: flash calculations with state-function specifications other than (T, P),
!  on top of the multiphase isothermal flash (flash_tp_multi): (P, H) and (P, S). The (P, S) flash is the
!  same algorithm with S instead of H (described below for H; flash_ps).
!
!  Michelsen and Mollerup (2007), ch. 14. The solution of the (P, H) flash is the maximum
!  with respect to T of Q(T) = G_min(T)/T - H_spec/T (in 1/T: dQ/d(1/T) = H - H_spec,
!  d2Q/d(1/T)2 = -T^2 Cp < 0), where G_min(T) comes from an isothermal flash. Two stages, as
!  the isothermal flash (successive substitution, then second order):
!
!  1. Nested loop (sec. 3): one-dimensional root of r(T) = H(T) - H_spec, monotone increasing,
!     with an isothermal flash (with its stability test) at each T. Newton in ln T (step limited
!     to 0.2) with the derivative along the equilibrium
!        dH/dT = sum_j Cp_j + sum_ij hbar_ij dn_ij/dT + sum_s (Cp_s n_s + h_s dn_s/dT)   (eq. 15)
!     (Cp_j of fluid phase j at constant composition; the second term from the sensitivity of the
!     split, mode 2 of multiflash_memory), safeguarded by the bracket of the root (r < 0 below,
!     r > 0 above): a step outside it, or no halving of |r| in two iterations, is replaced by
!     the geometric midpoint.
!
!  2. Simultaneous Newton (sec. 4) in (ln n_ij, n_s, ln T) with the phase set fixed: equality
!     of chemical potentials, mass balances and the energy balance (ph_newton). After an
!     isothermal flash of stage 1 whose predicted step in T is below 5 % (farther, a phase that
!     appears or vanishes on the way makes it useless), from its phase set (again only when |r|
!     fell by a factor 10 since a failed attempt; at most 3 attempts); the result is accepted if it converges
!     with all the phases present and passes the stability test. Each iteration costs three
!     evaluations of ln phi per phase (no isothermal flash, one stability test at the end).
!
!  Narrow-boiling systems (pure compound, azeotrope, three phases of a binary): with P fixed
!  the equilibrium has no degree of freedom left, H(T) jumps at a single T, and the isothermal
!  flash never returns the phase set of the solution (the phases of both sides at once). The
!  nested loop alone would close the bracket on that T without converging H. When the two
!  ends of the bracket have different phase sets and the secant of H is much steeper than
!  their Cp, the simultaneous Newton starts from the combination of both states that satisfies
!  the energy balance (n = (1 - lambda) n_lo + lambda n_hi, the phases of both sides; the same
!  phase on both sides, by root and composition, merged). In the simultaneous Newton the
!  Jacobian is not singular there: for a pure compound, d(mu_V - mu_L)/dT = -dh_vap/RT^2 and the
!  energy balance gives the amounts. If that fails too, the bracket closes: info = MF_NARROW.
!
!  Units: T [K], P [bar], H [J/mol of feed].
!===============================================================================
module flash_spec

	use thermo_models,    only: pr, NCM, thermo_model
	use multiphase_types, only: NFLM, KIND_SOLID, solid_data, phase_set, multiflash_options, multiflash_memory, &
	                            trial_state, MF_OK, MF_NO_CONV, MF_NARROW, MF_BAD_INPUT
	use thermo_models,    only: thermo_subset
	use multiphase_types, only: solid_subset
	use multiflash,       only: flash_tp_multi_mem, expand_phase_set
	use ideal_gas,        only: ideal_gas_h, ideal_gas_s
	use enthalpy,         only: fluid_partial_enthalpy, solid_enthalpy, fluid_partial_entropy, partial_entropy, solid_entropy
	use pure_solids,      only: pure_solid_lnphi
	use stability,        only: stability_test
	use linalg,           only: lu_factor, lu_solve
	use fugacity,         only: lnphi_TP
	implicit none

	private
	public :: flash_ph, flash_ps, ph_enthalpy, ps_entropy, SPEC_H, SPEC_S

	integer, parameter  :: SPEC_H = 1, SPEC_S = 2      ! specified state function of the flash

	integer, parameter  :: maxIt = 50
	real(pr), parameter :: dlnT_max = 0.2_pr          ! largest Newton step in ln T (nested loop)
	real(pr), parameter :: hT = 1E-4_pr               ! relative step of the differences in T (Cp_j at fixed composition)
	real(pr), parameter :: jump_width = 1E-12_pr      ! bracket closed: (Thi - Tlo)/T below this
	real(pr), parameter :: jump_min = 1E-6_pr         ! ... with |H - Hspec|/(Cp T) above this: a jump of H
	integer, parameter  :: max_tries = 3              ! simultaneous Newton attempts from an isothermal flash
	real(pr), parameter :: newton_window = 0.05_pr    ! ... only if the predicted step |r|/(Cp T) is below this
	integer, parameter  :: max_jumps = 3              ! ... from the combination of the ends of the bracket
	real(pr), parameter :: jump_slope = 4             ! secant of H above this times max(Cp_lo, Cp_hi): a jump
	real(pr), parameter :: R_J = 8.314462618_pr       ! J/(mol K) (only to scale the energy balance)

contains

!-------------------------------------------------------------------------------
!	(P, H) flash.
!	model, NC; P [bar]; z(NC): feed (normalized inside); Hspec [J/mol of feed].
!	MW(NC), cpcoef(7,NC): ideal-gas data (Passut-Danner, see ideal_gas).
!	T (inout): estimate [K] (> 0) and result. ps (out), info (out): as flash_tp_multi, or
!	  MF_NO_CONV (outer loop), MF_NARROW (a jump of H that the simultaneous Newton did not solve).
!	opts, sol: as flash_tp_multi. mem (optional, inout): memory of the isothermal flash (used
!	  inside in mode 2 without returning extrapolations; mode and criterion of the caller restored;
!	  a result of the simultaneous Newton is stored as a solution, without sensitivity).
!	nIter (out): iterations of the nested loop; nFlash (out): isothermal flashes; nNewton (out):
!	  iterations of the simultaneous Newton (all attempts).
!	tol: on |H - Hspec|/(Cp T) in the nested loop, i.e. relative in T (default 1e-8: H carries the
!	  noise of the convergence of the split, ~1e-9 Cp T). The simultaneous Newton converges to
!	  ~1e-10 in ln T.
!	Tmin, Tmax: limits of T (default 50 and 5000 K).
!	gc3_constants: constants of GC3 in the enthalpies (to compare with it).
!	The components absent from the feed (z_i = 0) are removed from the calculation, as in
!	flash_tp_multi (result: y_ij = 0, ln phi at infinite dilution, lnf_i = -huge).
	subroutine flash_ph (model, NC, P, z, Hspec, MW, cpcoef, T, ps, info, opts, sol, mem, nIter, nFlash, tol, Tmin, &
	                     Tmax, gc3_constants, nNewton)

		type(thermo_model), intent(inout)                :: model
		integer, intent(in)                              :: NC
		real(pr), intent(in)                             :: P, z(NC), Hspec, MW(NC), cpcoef(7,NC)
		real(pr), intent(inout)                          :: T
		type(phase_set), intent(out)                     :: ps
		integer, intent(out)                             :: info
		type(multiflash_options), intent(in), optional   :: opts
		type(solid_data), intent(in), optional           :: sol
		type(multiflash_memory), intent(inout), optional :: mem
		integer, intent(out), optional                   :: nIter, nFlash, nNewton
		real(pr), intent(in), optional                   :: tol, Tmin, Tmax
		logical, intent(in), optional                    :: gc3_constants

		call flash_state (SPEC_H, model, NC, P, z, Hspec, MW, cpcoef, T, ps, info, opts, sol, mem, nIter, nFlash, tol, &
		                  Tmin, Tmax, gc3_constants, nNewton)

	endsubroutine flash_ph

!-------------------------------------------------------------------------------
!	(P, S) flash: as flash_ph, with the specified entropy Sspec [J/(mol of feed K)] (reference: the
!	pure ideal gases at T and 1 atm, see enthalpy and ideal_gas). The nested loop is the same (the
!	derivative along the equilibrium is dS/dT = Cp/T: at equilibrium sum hbar dn = T sum sbar dn),
!	and so is the simultaneous Newton with the entropy balance (S - Sspec)/R instead of the energy
!	balance (dS/d ln n_kj = n_kj sbar_kj, dS/d ln T = Cp at fixed composition).
!	tol: on |S - Sspec|/Cp (relative in T, default 1e-8).
	subroutine flash_ps (model, NC, P, z, Sspec, MW, cpcoef, T, ps, info, opts, sol, mem, nIter, nFlash, tol, Tmin, &
	                     Tmax, gc3_constants, nNewton)

		type(thermo_model), intent(inout)                :: model
		integer, intent(in)                              :: NC
		real(pr), intent(in)                             :: P, z(NC), Sspec, MW(NC), cpcoef(7,NC)
		real(pr), intent(inout)                          :: T
		type(phase_set), intent(out)                     :: ps
		integer, intent(out)                             :: info
		type(multiflash_options), intent(in), optional   :: opts
		type(solid_data), intent(in), optional           :: sol
		type(multiflash_memory), intent(inout), optional :: mem
		integer, intent(out), optional                   :: nIter, nFlash, nNewton
		real(pr), intent(in), optional                   :: tol, Tmin, Tmax
		logical, intent(in), optional                    :: gc3_constants

		call flash_state (SPEC_S, model, NC, P, z, Sspec, MW, cpcoef, T, ps, info, opts, sol, mem, nIter, nFlash, tol, &
		                  Tmin, Tmax, gc3_constants, nNewton)

	endsubroutine flash_ps

!-------------------------------------------------------------------------------
!	(P, H) or (P, S) flash (spec = SPEC_H, SPEC_S; Xspec: the specified H or S): removes the
!	components absent from the feed and calls flash_state_core
	subroutine flash_state (spec, model, NC, P, z, Xspec, MW, cpcoef, T, ps, info, opts, sol, mem, nIter, nFlash, tol, &
	                        Tmin, Tmax, gc3_constants, nNewton)

		integer, intent(in)                              :: spec
		type(thermo_model), intent(inout)                :: model
		integer, intent(in)                              :: NC
		real(pr), intent(in)                             :: P, z(NC), Xspec, MW(NC), cpcoef(7,NC)
		real(pr), intent(inout)                          :: T
		type(phase_set), intent(out)                     :: ps
		integer, intent(out)                             :: info
		type(multiflash_options), intent(in), optional   :: opts
		type(solid_data), intent(in), optional           :: sol
		type(multiflash_memory), intent(inout), optional :: mem
		integer, intent(out), optional                   :: nIter, nFlash, nNewton
		real(pr), intent(in), optional                   :: tol, Tmin, Tmax
		logical, intent(in), optional                    :: gc3_constants

		type(thermo_model) :: subm
		type(solid_data) :: subs
		type(phase_set) :: psr
		integer  :: comp(NC), NCs, i

		NCs = 0
		do i = 1, NC
		  if (z(i) > 0) then
		    NCs = NCs + 1; comp(NCs) = i
		  endif
		enddo
		if (NCs == NC .or. NCs == 0 .or. any(z < 0)) then
		  do i = 1, NC
		    comp(i) = i
		  enddo
		  call flash_state_core (spec, model, NC, P, z, Xspec, MW, cpcoef, T, ps, info, opts, sol, mem, nIter, nFlash, tol, &
		                         Tmin, Tmax, gc3_constants, nNewton, comp, NC)
		  return
		endif
		call thermo_subset (model, NCs, comp(:NCs), subm)
		if (present(sol)) then
		  call solid_subset (sol, NCs, comp(:NCs), subs)
		  call flash_state_core (spec, subm, NCs, P, z(comp(:NCs)), Xspec, MW(comp(:NCs)), cpcoef(:,comp(:NCs)), T, psr, &
		                         info, opts, subs, mem, nIter, nFlash, tol, Tmin, Tmax, gc3_constants, nNewton, comp(:NCs), NC)
		else
		  call flash_state_core (spec, subm, NCs, P, z(comp(:NCs)), Xspec, MW(comp(:NCs)), cpcoef(:,comp(:NCs)), T, psr, &
		                      info, opts, mem = mem, nIter = nIter, nFlash = nFlash, tol = tol, Tmin = Tmin, Tmax = Tmax, &
		                      gc3_constants = gc3_constants, nNewton = nNewton, comp = comp(:NCs), NC_full = NC)
		endif
		call expand_phase_set (model, NC, T, P, NCs, comp(:NCs), psr, ps)

	endsubroutine flash_state

!-------------------------------------------------------------------------------
!	(P, H) or (P, S) flash with all the components present (see flash_ph, flash_ps); X is H or S
!	(spec), Xspec its specified value; comp(NC), NC_full: the components in the numbering of the caller
!	(key of the memory, see flash_tp_multi_mem).
	subroutine flash_state_core (spec, model, NC, P, z, Xspec, MW, cpcoef, T, ps, info, opts, sol, mem, nIter, nFlash, &
	                             tol, Tmin, Tmax, gc3_constants, nNewton, comp, NC_full)

		integer, intent(in)                              :: spec
		type(thermo_model), intent(inout)                :: model
		integer, intent(in)                              :: NC, comp(NC), NC_full
		real(pr), intent(in)                             :: P, z(NC), Xspec, MW(NC), cpcoef(7,NC)
		real(pr), intent(inout)                          :: T
		type(phase_set), intent(out)                     :: ps
		integer, intent(out)                             :: info
		type(multiflash_options), intent(in), optional   :: opts
		type(solid_data), intent(in), optional           :: sol
		type(multiflash_memory), intent(inout), optional :: mem
		integer, intent(out), optional                   :: nIter, nFlash, nNewton
		real(pr), intent(in), optional                   :: tol, Tmin, Tmax
		logical, intent(in), optional                    :: gc3_constants

		type(multiflash_memory) :: ml                    ! memory of the isothermal flash (mode 2)
		type(multiflash_options) :: op
		type(phase_set) :: ps_lo, ps_hi, psn
		type(trial_state) :: ts
		integer  :: it, nfl, mode_caller, crit_caller, n_tries, n_jumps, nNew, itn, statn, NFn, rootn(NFLM)
		real(pr) :: H, Cp, S, X, dXdlnT, r, tolr, Tlo, Thi, T_lo_lim, T_hi_lim, Tn, dlnT, dmax_caller, rabs(3)
		real(pr) :: X_lo, X_hi, dXdT_lo, dXdT_hi, r_fail, T_hint, Tnew, lam, zc(NC), lnn(NC,NFLM), nsn(NC)
		logical  :: have_lo, have_hi, son(NC), newph, solved

		info = MF_BAD_INPUT
		if (present(nIter)) nIter = 0
		if (present(nFlash)) nFlash = 0
		if (present(nNewton)) nNewton = 0
		if (T <= 0 .or. P <= 0) return
		if (any(z < 0) .or. sum(z) <= 0) return
		if (present(opts)) op = opts
		tolr = 1E-8_pr
		if (present(tol)) tolr = tol
		T_lo_lim = 50; T_hi_lim = 5000
		if (present(Tmin)) T_lo_lim = Tmin
		if (present(Tmax)) T_hi_lim = Tmax
		T = min(max(T, T_lo_lim), T_hi_lim)
!		Feed as in flash_tp_multi_mem
		zc = z + 1E-20_pr
		zc = zc/sum(zc)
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
		X_lo = 0; X_hi = 0; dXdT_lo = 0; dXdT_hi = 0
		rabs = huge(1.0_pr)                              ! |r| of the last three iterations
		nfl = 0; nNew = 0; n_tries = 0; n_jumps = 0
		r_fail = huge(1.0_pr)
		info = MF_NO_CONV
		do it = 1, maxIt
		  if (present(nIter)) nIter = it
		  call flash_tp_multi_mem (model, NC, T, P, z, ps, info, opts, sol, mem = ml, comp = comp, NC_full = NC_full)
		  nfl = nfl + 1
		  if (info /= MF_OK) exit
		  call ph_enthalpy (model, NC, T, P, ps, MW, cpcoef, H, Cp, sol, ml, gc3_constants)
!		  State function X and dX/d ln T along the equilibrium: H, Cp T; or S, Cp
		  if (spec == SPEC_S) then
		    call ps_entropy (model, NC, T, P, ps, MW, cpcoef, S, sol, gc3_constants)
		    X = S; dXdlnT = Cp
		  else
		    X = H; dXdlnT = Cp*T
		  endif
		  r = X - Xspec
		  if (abs(r) <= tolr*dXdlnT) exit
		  if (r < 0) then
		    Tlo = T; have_lo = .true.
		    ps_lo = ps; X_lo = X; dXdT_lo = dXdlnT/T
		  else
		    Thi = T; have_hi = .true.
		    ps_hi = ps; X_hi = X; dXdT_hi = dXdlnT/T
		  endif
		  info = MF_NO_CONV
		  T_hint = 0
!		  Simultaneous Newton from the phase set of this flash
		  if (n_tries < max_tries .and. abs(r) < 0.1_pr*r_fail .and. abs(r) <= newton_window*dXdlnT) then
		    call from_phase_set (ps, NFn, rootn, lnn, son, nsn)
		    Tnew = T
		    call trial_start ()
		    call state_newton (spec, model, NC, P, zc, Xspec, MW, cpcoef, op, Tnew, NFn, rootn, lnn, son, nsn, psn, statn, &
		                       itn, ts, T_lo_lim, T_hi_lim, sol, gc3_constants)
		    nNew = nNew + itn
		    if (statn == 0) then
		      call accept_newton ()
		      exit
		    endif
		    n_tries = n_tries + 1
		    r_fail = abs(r)
!		    Converged with this phase set but unstable: the T found is still a good estimate
		    if (statn == 1) T_hint = Tnew
		  endif
!		  Jump of H between the ends of the bracket (narrow-boiling): simultaneous Newton from the
!		  combination of both states
		  if (have_lo .and. have_hi .and. n_jumps < max_jumps) then
		    if (X_hi - X_lo > jump_slope*max(dXdT_lo, dXdT_hi)*(Thi - Tlo)) then
		      lam = (Xspec - X_lo)/(X_hi - X_lo)
		      call combine (lam, NFn, rootn, lnn, son, nsn, newph)
		      if (newph) then
		        n_jumps = n_jumps + 1
		        Tnew = Tlo + lam*(Thi - Tlo)
		        call trial_start ()
		        call state_newton (spec, model, NC, P, zc, Xspec, MW, cpcoef, op, Tnew, NFn, rootn, lnn, son, nsn, psn, &
		                           statn, itn, ts, T_lo_lim, T_hi_lim, sol, gc3_constants)
		        nNew = nNew + itn
		        if (statn == 0) then
		          call accept_newton ()
		          exit
		        endif
		      endif
		    endif
		  endif
		  dlnT = max(-dlnT_max, min(dlnT_max, -r/dXdlnT))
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
		  if (T_hint > Tlo .and. T_hint < Thi) Tn = T_hint
!		  Bracket closed: a jump of H at this T if the residual is significant (narrow-boiling),
!		  else the noise of H (convergence of the split) above tol: accepted
		  if (Thi - Tlo <= jump_width*T .or. Tn == T) then
		    if (abs(r) > jump_min*dXdlnT) then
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
		if (present(nNewton)) nNewton = nNew
		if (present(mem)) then
		  mem = ml
		  mem%mode = mode_caller; mem%criterion = crit_caller; mem%dtheta_max = dmax_caller
		endif

	contains

!		Unknowns of the simultaneous Newton from a phase set (roots to be found at the first evaluation)
		subroutine from_phase_set (pss, NFo, roots, lno, son_o, ns_o)
			type(phase_set), intent(in) :: pss
			integer, intent(out)        :: NFo, roots(NFLM)
			real(pr), intent(out)       :: lno(NC,NFLM), ns_o(NC)
			logical, intent(out)        :: son_o(NC)
			integer :: k
			NFo = 0; roots = 0; lno = 0; son_o = .false.; ns_o = 0
			do k = 1, pss%NF
			  if (pss%kind(k) == KIND_SOLID) then
			    son_o(pss%solid_of(k)) = .true.
			    ns_o(pss%solid_of(k)) = pss%beta(k)
			  else
			    NFo = NFo + 1
			    lno(:,NFo) = log(max(pss%beta(k)*pss%y(:NC,k), 1E-300_pr))
			  endif
			enddo
		endsubroutine from_phase_set

!		Combination of the states at the ends of the bracket that satisfies the energy balance (to
!		first order): the amounts (1 - lam) n_lo + lam n_hi, with the fluid phases of both ends; a
!		phase present at both ends (same root, compositions within 0.1) is one phase. The root of
!		each phase is the one it had at its own end. newp: the combination has a phase (or a pure
!		solid) that one of the ends does not have.
		subroutine combine (lam_, NFo, roots, lno, son_o, ns_o, newp)
			real(pr), intent(in)  :: lam_
			integer, intent(out)  :: NFo, roots(NFLM)
			real(pr), intent(out) :: lno(NC,NFLM), ns_o(NC)
			logical, intent(out)  :: son_o(NC), newp
			integer  :: k, a, b, na, nb, rlo(NFLM), rhi(NFLM)
			real(pr) :: ylo(NC,NFLM), yhi(NC,NFLM), nlo(NC,NFLM), nhi(NC,NFLM), nsum(NC), slo(NC), shi(NC)
			logical  :: used(NFLM), sonlo(NC), sonhi(NC)
			call ends (ps_lo, Tlo, na, ylo, nlo, rlo, sonlo, slo)
			call ends (ps_hi, Thi, nb, yhi, nhi, rhi, sonhi, shi)
			NFo = 0; roots = 0; lno = 0; newp = .false.
			used = .false.
			do a = 1, na
			  NFo = NFo + 1
			  nsum = (1 - lam_)*nlo(:,a)
			  roots(NFo) = rlo(a)
			  do b = 1, nb
			    if (used(b)) cycle
			    if (rhi(b) == rlo(a) .and. maxval(abs(yhi(:,b) - ylo(:,a))) < 0.1_pr) then
			      nsum = nsum + lam_*nhi(:,b)
			      used(b) = .true.
			      exit
			    endif
			  enddo
			  lno(:,NFo) = log(max(nsum, 1E-300_pr))
			enddo
			do b = 1, nb
			  if (used(b)) cycle
			  if (NFo >= NFLM) return
			  NFo = NFo + 1
			  lno(:,NFo) = log(max(lam_*nhi(:,b), 1E-300_pr))
			  roots(NFo) = rhi(b)
			enddo
			ns_o = (1 - lam_)*slo + lam_*shi
			son_o = sonlo .or. sonhi
			do k = 1, NC
			  if (.not. son_o(k)) ns_o(k) = 0
			enddo
!			Phase rule: at fixed P, at most NC + 1 phases (fluids and solids). The ends of the bracket
!			are at different T, so a phase of one end may differ from the same phase at the other end by
!			more than the tolerance above (binary at its liquid-liquid-vapour T: two liquids below, liquid
!			and vapour above, the liquid 0.23 apart in mole fraction; four phases made the Jacobian
!			singular). The closest pair of fluid phases with the same root (any root if none) is merged
!			until the phase rule holds.
			do while (NFo + count(son_o) > NC + 1 .and. NFo > 1)
			  call merge_closest (NFo, roots, lno)
			enddo
			newp = NFo > na .or. NFo > nb .or. any(son_o .neqv. sonlo) .or. any(son_o .neqv. sonhi)
		endsubroutine combine

!		Merges the two closest fluid phases (largest difference of mole fractions; pairs with the same root
!		first): the amounts are added, the root is that of the larger phase
		subroutine merge_closest (NFo, roots, lno)
			integer, intent(inout)  :: NFo, roots(NFLM)
			real(pr), intent(inout) :: lno(NC,NFLM)
			integer  :: a, b, ia, ib, pass
			real(pr) :: yy(NC,NFLM), nn(NC,NFLM), dist, dmin
			do a = 1, NFo
			  nn(:,a) = exp(lno(:,a))
			  yy(:,a) = nn(:,a)/sum(nn(:,a))
			enddo
			ia = 0; ib = 0
			do pass = 1, 2
			  dmin = huge(1.0_pr)
			  do a = 1, NFo - 1
			    do b = a + 1, NFo
			      if (pass == 1 .and. roots(a) /= roots(b)) cycle
			      dist = maxval(abs(yy(:,a) - yy(:,b)))
			      if (dist < dmin) then
			        dmin = dist; ia = a; ib = b
			      endif
			    enddo
			  enddo
			  if (ia > 0) exit
			enddo
			if (sum(nn(:,ib)) > sum(nn(:,ia))) roots(ia) = roots(ib)
			lno(:,ia) = log(max(nn(:,ia) + nn(:,ib), 1E-300_pr))
			lno(:,ib:NFo-1) = lno(:,ib+1:NFo)
			roots(ib:NFo-1) = roots(ib+1:NFo)
			NFo = NFo - 1
		endsubroutine merge_closest

!		Fluid phases (compositions, amounts, roots at Te) and pure solids of the phase set at one end
		subroutine ends (pss, Te, nf_, y_, n_, r_, son_, ns_)
			type(phase_set), intent(in) :: pss
			real(pr), intent(in)        :: Te
			integer, intent(out)        :: nf_, r_(NFLM)
			real(pr), intent(out)       :: y_(NC,NFLM), n_(NC,NFLM), ns_(NC)
			logical, intent(out)        :: son_(NC)
			integer  :: k, ICr
			real(pr) :: h0(NC), hb0(NC)
			nf_ = 0; son_ = .false.; ns_ = 0; r_ = 0
			h0 = 0
			do k = 1, pss%NF
			  if (pss%kind(k) == KIND_SOLID) then
			    son_(pss%solid_of(k)) = .true.
			    ns_(pss%solid_of(k)) = pss%beta(k)
			  else
			    nf_ = nf_ + 1
			    y_(:,nf_) = pss%y(:NC,k)
			    n_(:,nf_) = pss%beta(k)*pss%y(:NC,k)
			    call fluid_partial_enthalpy (model, NC, Te, P, y_(:,nf_), 0, h0, hb0, ICr, gc3_constants)
			    r_(nf_) = ICr
			  endif
			enddo
		endsubroutine ends

!		Trial phases for the stability test of the result of the simultaneous Newton: those of the
!		last isothermal flash (as a flash started from the memory)
		subroutine trial_start ()
			if (ml%valid) then
			  ts = ml%ts
			else
			  ts%status = 0; ts%lnW = 0; ts%U_old = 0
			endif
			ts%try_pure(:NC) = op%pure_trials
			ts%reinit_pure = op%reinit_pure_trials
			ts%multistart = op%reinit_pure_trials
		endsubroutine trial_start

!		Result of the simultaneous Newton: returned and stored in the memory as a solution
!		(without sensitivity)
		subroutine accept_newton ()
			integer :: k, nflu
			T = Tnew
			ps = psn
			info = MF_OK
			ml%valid = .true.; ml%NC = NC; ml%T = T; ml%P = P
			ml%NC_full = NC_full; ml%comp(:NC) = comp
			ml%z(:NC) = zc
			nflu = 0
			ml%solid_on = .false.; ml%beta_s = 0
			do k = 1, ps%NF
			  if (ps%kind(k) == KIND_SOLID) then
			    ml%solid_on(ps%solid_of(k)) = .true.
			    ml%beta_s(ps%solid_of(k)) = ps%beta(k)
			  else
			    nflu = nflu + 1
			    ml%beta(nflu) = ps%beta(k); ml%y(:NC,nflu) = ps%y(:NC,k)
			    ml%label(nflu) = ps%kind(k)
			  endif
			enddo
			ml%NF = nflu
			ml%lnf(:NC) = ps%lnf(:NC)
			ml%ts = ts
			ml%has_sens = .false.
			ml%n_solved = ml%n_solved + 1
		endsubroutine accept_newton

	endsubroutine flash_state_core

!-------------------------------------------------------------------------------
!	Simultaneous Newton of the (P, H) flash with a fixed phase set (book ch. 14 sec. 4).
!	Unknowns: ln n_ij of every component in each of the NF fluid phases (n_ij = beta_j y_ij,
!	feed 1), n_s of each pure solid present, and ln T. Equations (as split_sensitivity, plus the
!	energy balance):
!	  mu_ij - mu_iM = 0, j = 1..NF-1 (M = NF),  mu_ij = ln y_ij + ln phi_ij(T, P, y_j)
!	  ln phi_s,i(T, P) - mu_iM = 0 for each pure solid present
!	  (sum_j n_ij + n_s,i - z_i)/z_i = 0
!	  (H - Hspec)/(R T0) = 0,  H = sum_ij n_ij hbar_ij + sum_s n_s h_s  (T0: the starting T; scaled with 1/T,
!	  the derivative in T gets -(H - Hspec)/(R T), which far from the solution (a latent heat, ~10 R T)
!	  reverses its sign)
!	with d mu_ij/d ln n_kj = delta_ik - y_kj + y_kj Phi_ik^j, d mu_ij/d ln T = T dln phi_ij/dT,
!	dH/d ln n_kj = n_kj hbar_kj, dH/d ln T = T (sum_ij n_ij dhbar_ij/dT + sum_s n_s dh_s/dT) (central
!	differences at fixed composition; those of ln phi_s as in split_sensitivity).
!	The step is scaled so that |d ln T| <= 0.1 and |d ln n| <= 2 (amounts above 1e-10, feed 1). Each
!	fluid phase keeps its root (root(j): -1 vapour-like, +1 liquid-like; 0: the one of lowest Gibbs
!	energy at the first evaluation); a root that disappears, a solid amount that becomes negative
!	or a phase that vanishes (beta < 1e-12) ends the iteration.
!	Converged when a full step changes ln T by <= 1e-10 and the ln n (non-trace) and n_s by
!	<= 1e-9; then each fluid phase must be in its root of lowest Gibbs energy, and the stability test
!	of the result (trial phases ts, inout). The iteration is abandoned
!	if the best residual norm (chemical potentials weighted by z_i) does not improve in 4 iterations.
!	status (out): 0 converged and stable (ps, T: the result); 1 converged but unstable (T: the
!	solution with this phase set); 2 failed. nIt (out): iterations.
	subroutine state_newton (spec, model, NC, P, z, Xspec, MW, cpcoef, op, T, NF, root, lnn, solid_on, ns, ps, status, nIt, &
	                         ts, T_lo_lim, T_hi_lim, sol, gc3_constants)

		integer, intent(in)                    :: spec
		type(thermo_model), intent(inout)      :: model
		integer, intent(in)                    :: NC, NF
		real(pr), intent(in)                   :: P, z(NC), Xspec, MW(NC), cpcoef(7,NC), T_lo_lim, T_hi_lim
		type(multiflash_options), intent(in)   :: op
		real(pr), intent(inout)                :: T, lnn(NC,NFLM), ns(NC)
		integer, intent(inout)                 :: root(NFLM)
		logical, intent(in)                    :: solid_on(NC)
		type(phase_set), intent(out)           :: ps
		integer, intent(out)                   :: status, nIt
		type(trial_state), intent(inout)       :: ts
		type(solid_data), intent(in), optional :: sol
		logical, intent(in), optional          :: gc3_constants

		integer, parameter  :: maxNewton = 30
		real(pr), parameter :: hs = 1E-5_pr            ! step of the differences of ln phi_s (in ln T)
		real(pr), parameter :: dlnT_newton = 0.1_pr    ! largest step in ln T
		real(pr), parameter :: dlnn_max = 2            ! largest step in ln n (non-trace amounts)
		integer  :: nsol, is(NC), nv, jT, it, i, j, k, r, IC, lab(NFLM), piv(NC*NFLM+NC+1), inf, kind_new, solid_new
		real(pr) :: A(NC*NFLM+NC+1,NC*NFLM+NC+1), F(NC*NFLM+NC+1), dx(NC*NFLM+NC+1), Fw(NC*NFLM+NC+1)
		real(pr) :: n(NC,NFLM), beta(NFLM), y(NC,NFLM), lnphi(NC,NFLM), dT(NC,NFLM), Phi(NC,NC,NFLM), hb(NC,NFLM)
		real(pr) :: cpb(NC,NFLM), Am(NC,NC,NFLM), mu(NC,NFLM), cZ(NFLM), Hgi(NC), Hgp(NC), Hgm(NC), hp(NC), hm(NC)
		real(pr) :: ls(NC), lsp(NC), lsm(NC), dls(NC), hsol(NC), hsp, hsm, H, Cpf, s, dTT, stepmax, dmax_nt, dmax_all
		real(pr) :: w(NC), tm_found, RT0, fn(3), Zr(2), lnphi_min(NC)
		real(pr) :: Sgi(NC), xb(NC,NFLM), xsol(NC), X, S_tot, scale, dXf
		integer  :: lab2(2), n_stall
		logical  :: can(NC), small, unstable, solids

		status = 2; nIt = 0
		if (NF < 1) return
		nsol = 0
		do i = 1, NC
		  if (solid_on(i)) then
		    nsol = nsol + 1; is(nsol) = i
		  else
		    ns(i) = 0
		  endif
		enddo
		if (nsol > 0 .and. .not. present(sol)) return
		nv = NC*NF + nsol + 1
		jT = nv
		small = .false.
		can = .false.; ls = 0; hsol = 0
		RT0 = R_J*T
		scale = RT0                                  ! scale of the balance of H, R T0; of S, R
		if (spec == SPEC_S) scale = R_J
		fn = huge(1.0_pr); n_stall = 0
		do it = 1, maxNewton
		  nIt = it
		  if (T < T_lo_lim .or. T > T_hi_lim) return
		  dTT = hT*T
		  call ideal_gas_h (NC, T, MW, cpcoef, Hgi, gc3_constants)
		  call ideal_gas_h (NC, T + dTT, MW, cpcoef, Hgp, gc3_constants)
		  call ideal_gas_h (NC, T - dTT, MW, cpcoef, Hgm, gc3_constants)
		  if (spec == SPEC_S) call ideal_gas_s (NC, T, MW, cpcoef, Sgi)
		  H = 0; Cpf = 0; S_tot = 0
!		  Fluid phases: ln phi and its derivatives, partial enthalpies and their derivative in T
		  do j = 1, NF
		    n(:,j) = exp(lnn(:,j))
		    beta(j) = sum(n(:,j))
		    y(:,j) = n(:,j)/beta(j)
		    call fluid_partial_enthalpy (model, NC, T, P, y(:,j), root(j), Hgi, hb(:,j), IC, gc3_constants, &
		                                 lnphi = lnphi(:,j), dlnphi_dT = dT(:,j), dlnphi_dn = Phi(:,:,j), cZ = cZ(j), &
		                                 lab = lab(j))
		    if (root(j) == 0) then
		      if (IC /= 1 .and. IC /= -1) return
		      root(j) = IC
		    elseif (IC /= 1) then
		      return                               ! the root of this phase does not exist at this T
		    endif
		    call fluid_partial_enthalpy (model, NC, T + dTT, P, y(:,j), root(j), Hgp, hp, IC, gc3_constants)
		    call fluid_partial_enthalpy (model, NC, T - dTT, P, y(:,j), root(j), Hgm, hm, IC, gc3_constants)
		    cpb(:,j) = (hp - hm)/(2*dTT)
		    H = H + sum(n(:,j)*hb(:,j))
		    Cpf = Cpf + sum(n(:,j)*cpb(:,j))
!		    (from ln n: a trace of a heavy compound in a vapour can be far below exp(-745), e.g. ln K of
!		    hundreds between liquid and vapour CO2 at 185 K; y underflows to 0, ln n does not)
		    mu(:,j) = lnn(:,j) - log(beta(j)) + lnphi(:,j)
		    xb(:,j) = hb(:,j)
		    if (spec == SPEC_S) then
		      call partial_entropy (NC, T, P, Sgi, lnn(:,j) - log(beta(j)), lnphi(:,j), dT(:,j), xb(:,j), gc3_constants)
		      S_tot = S_tot + sum(n(:,j)*xb(:,j))
		    endif
		    do k = 1, NC
		      do i = 1, NC
		        Am(i,k,j) = y(k,j)*(Phi(i,k,j) - 1)
		      enddo
		      Am(k,k,j) = Am(k,k,j) + 1
		    enddo
		  enddo
!		  Pure solids
		  if (nsol > 0) then
		    call pure_solid_lnphi (model, NC, T*exp(hs), P, sol, lsp, can, gc3_constants = op%gc3_constants)
		    call pure_solid_lnphi (model, NC, T*exp(-hs), P, sol, lsm, can, gc3_constants = op%gc3_constants)
		    dls = (lsp - lsm)/(2*hs)
		  endif
		  if (present(sol)) call pure_solid_lnphi (model, NC, T, P, sol, ls, can, gc3_constants = op%gc3_constants)
		  if (nsol > 0) then
		    do k = 1, nsol
		      i = is(k)
		      if (.not. can(i)) return
		      call solid_enthalpy (model, NC, T, P, sol, i, Hgi, hsol(i), gc3_constants)
		      call solid_enthalpy (model, NC, T + dTT, P, sol, i, Hgp, hsp, gc3_constants)
		      call solid_enthalpy (model, NC, T - dTT, P, sol, i, Hgm, hsm, gc3_constants)
		      H = H + ns(i)*hsol(i)
		      xsol(i) = hsol(i)
		      if (spec == SPEC_S) then
		        call solid_entropy (model, NC, T, P, sol, i, Sgi, xsol(i), gc3_constants)
		        S_tot = S_tot + ns(i)*xsol(i)
		      endif
		      Cpf = Cpf + ns(i)*(hsp - hsm)/(2*dTT)
		    enddo
		  endif
!		  Residuals
		  r = 0
		  do j = 1, NF - 1
		    do i = 1, NC
		      r = r + 1
		      F(r) = mu(i,j) - mu(i,NF)
		    enddo
		  enddo
		  do k = 1, nsol
		    r = r + 1
		    F(r) = ls(is(k)) - mu(is(k),NF)
		  enddo
		  do i = 1, NC
		    r = r + 1
		    F(r) = (sum(n(i,:NF)) + ns(i) - z(i))/z(i)
		  enddo
		  r = r + 1
!		  Balance of the state function X (H or S) and its derivative in ln T at fixed composition
		  if (spec == SPEC_S) then
		    X = S_tot; dXf = Cpf
		  else
		    X = H; dXf = T*Cpf
		  endif
		  F(r) = (X - Xspec)/scale
		  if (small) exit                          ! the last full step was negligible: converged
!		  No progress (the best residual norm not improved in 4 iterations; from the combination of the
!		  ends of the bracket the norm may rise in the first iterations): a different phase set, or a cycle
!		  (norm with the rows of chemical potentials weighted by z_i, as dmu_norm in flash_tp_multi: the
!		  residuals of the traces, ln phi of a heavy trace with a strong dependence on T, are not progress)
		  r = 0
		  do j = 1, NF - 1
		    do i = 1, NC
		      r = r + 1
		      Fw(r) = z(i)*F(r)
		    enddo
		  enddo
		  do k = 1, nsol
		    r = r + 1
		    Fw(r) = z(is(k))*F(r)
		  enddo
		  Fw(r+1:nv) = F(r+1:nv)
		  fn(3) = sqrt(sum(Fw(:nv)**2))
		  if (fn(3) < fn(1)) then
		    fn(1) = fn(3); n_stall = 0                ! fn(1): best residual norm
		  else
		    n_stall = n_stall + 1
		  endif
		  if (fn(3) > 1E-8_pr .and. n_stall >= 4) return
!		  Jacobian
		  A(:nv,:nv) = 0
		  r = 0
		  do j = 1, NF - 1
		    do i = 1, NC
		      r = r + 1
		      A(r,(j-1)*NC+1:j*NC) = Am(i,:,j)
		      A(r,(NF-1)*NC+1:NF*NC) = -Am(i,:,NF)
		      A(r,jT) = T*(dT(i,j) - dT(i,NF))
		    enddo
		  enddo
		  do k = 1, nsol
		    r = r + 1
		    i = is(k)
		    A(r,(NF-1)*NC+1:NF*NC) = -Am(i,:,NF)
		    A(r,jT) = dls(i) - T*dT(i,NF)
		  enddo
		  do i = 1, NC
		    r = r + 1
		    do j = 1, NF
		      A(r,(j-1)*NC+i) = n(i,j)/z(i)
		    enddo
		    do k = 1, nsol
		      if (is(k) == i) A(r,NC*NF+k) = 1/z(i)
		    enddo
		  enddo
		  r = r + 1
		  do j = 1, NF
		    A(r,(j-1)*NC+1:j*NC) = n(:,j)*xb(:,j)/scale
		  enddo
		  do k = 1, nsol
		    A(r,NC*NF+k) = xsol(is(k))/scale
		  enddo
		  A(r,jT) = dXf/scale
		  dx(:nv) = -F(:nv)
		  call lu_factor (nv, A(:nv,:nv), piv(:nv), inf)
		  if (inf /= 0) return
		  call lu_solve (nv, A(:nv,:nv), piv(:nv), dx(:nv))
		  if (any(dx(:nv) /= dx(:nv))) return      ! NaN
!		  Step
		  s = 1
		  if (abs(dx(jT)) > dlnT_newton) s = dlnT_newton/abs(dx(jT))
		  stepmax = 0; dmax_nt = 0
		  do j = 1, NF
		    do i = 1, NC
		      if (n(i,j) > 1E-10_pr) dmax_nt = max(dmax_nt, abs(dx((j-1)*NC+i)))   ! (absolute: a component
!		      almost absent from a phase, n ~ 1e-20, takes steps of hundreds in ln n)
		    enddo
		  enddo
		  if (s*dmax_nt > dlnn_max) s = dlnn_max/dmax_nt
		  do j = 1, NF
!		    (n_ij <= z_i: the steps of the traces are not scaled; with z ~ 1e-20 (absent components, before
!		    they were removed from the calculation) a step of +hundreds in ln n made one of them the main
!		    component of a phase)
		    lnn(:,j) = min(max(lnn(:,j) + s*dx((j-1)*NC+1:j*NC), -1E5_pr), log(z))
		    if (sum(exp(lnn(:,j))) < 1E-12_pr) return     ! the phase vanishes
		  enddo
		  do k = 1, nsol
		    ns(is(k)) = ns(is(k)) + s*dx(NC*NF+k)
		    if (ns(is(k)) <= 0) return                    ! the solid vanishes
		    dmax_nt = max(dmax_nt, abs(dx(NC*NF+k)))
		  enddo
		  T = T*exp(s*dx(jT))
		  dmax_all = maxval(abs(dx(:nv)))
		  small = s == 1 .and. abs(dx(jT)) <= 1E-10_pr .and. dmax_nt <= 1E-9_pr .and. dmax_all <= 1E-6_pr
		enddo
		if (.not. small) return
!		Converged: phase set of the result
		ps%NF = NF
		ps%kind = 0; ps%solid_of = 0; ps%beta = 0; ps%y = 0; ps%Z = 0; ps%lnphi = 0
		do j = 1, NF
		  ps%kind(j) = lab(j)
		  ps%beta(j) = beta(j)
		  ps%y(:NC,j) = y(:,j)
		  ps%Z(j) = cZ(j)
		  ps%lnphi(:NC,j) = lnphi(:,j)
		enddo
		do k = 1, nsol
		  i = is(k)
		  ps%NF = ps%NF + 1
		  ps%kind(ps%NF) = KIND_SOLID
		  ps%solid_of(ps%NF) = i
		  ps%beta(ps%NF) = ns(i)
		  ps%y(i,ps%NF) = 1
		  ps%lnphi(i,ps%NF) = ls(i)
		enddo
		ps%lnf(:NC) = mu(:,NF)
!		Each fluid phase in its root of lowest Gibbs energy: the iteration keeps the root of each phase,
!		and the stability test does not see the other root of the same composition (a trial phase that
!		reaches the composition of a phase is taken as the trivial solution). E.g. a pure compound
!		ended as liquid superheated above Tsat with H = Hspec. tpd of the composition of phase j with
!		the root of lowest Gibbs energy: sum_i y_ij (ln phi_ij(lowest) - ln phi_ij)
		status = 1
		do j = 1, NF
		  Zr = 0
		  call lnphi_TP (model, NC, T, P, y(:,j), 0, 0, Zr, lab2, IC, lnphi_min)
		  if (IC /= 1 .and. IC /= -1) return
		  if (IC /= root(j) .and. sum(y(:,j)*(lnphi_min - lnphi(:,j))) < -op%tol_tpd) return
		enddo
!		Stability test of the result (d = ln f of the last fluid phase), as flash_tp_multi
		solids = present(sol) .and. any(can(:NC))
		if (solids) then
		  call stability_test (model, NC, T, P, z, mu(:,NF), NF, y(:,:NF), cZ(:NF), nsol > 0, ts, op%tol_tpd, &
		                       op%tpd_shortcut, op%pure_P_factor, op%eigen_search, unstable, kind_new, w, solid_new, &
		                       tm_found, can .and. .not. solid_on, ls)
		else
		  call stability_test (model, NC, T, P, z, mu(:,NF), NF, y(:,:NF), cZ(:NF), .false., ts, op%tol_tpd, &
		                       op%tpd_shortcut, op%pure_P_factor, op%eigen_search, unstable, kind_new, w, solid_new, &
		                       tm_found)
		endif
		status = 0
		if (unstable) status = 1

	endsubroutine state_newton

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

		integer  :: k, j, i, IC, ICd, nflu, nsol, IC2, m, nm, jT, im(NC)
		logical  :: sens
		real(pr) :: dlnn_T(NC)
		real(pr) :: dT, Hgi(NC), Hgp(NC), Hgm(NC), hbar(NC), hp(NC), hm(NC), hs, hsp, hsm, cZk, cZ2, hb2(NC)

		dT = hT*T
		call ideal_gas_h (NC, T, MW, cpcoef, Hgi, gc3_constants)
		call ideal_gas_h (NC, T + dT, MW, cpcoef, Hgp, gc3_constants)
		call ideal_gas_h (NC, T - dT, MW, cpcoef, Hgm, gc3_constants)
!		Is the stored sensitivity that of these phases?
		nflu = count(ps%kind(:ps%NF) /= KIND_SOLID)
		nsol = ps%NF - nflu
		sens = .false.
		im = 0
		if (present(mem)) then
!		  Numbering of the memory: that of ps (mem%NC = NC), or that of a calculation without the
!		  components absent from the feed (mem%NC_full = NC; component m of the memory is comp(m) of ps)
		  nm = mem%NC
		  if (nm == NC) then
		    do i = 1, NC
		      im(i) = i
		    enddo
		    sens = .true.
		  elseif (mem%NC_full == NC .and. nm < NC) then
		    do m = 1, nm
		      im(mem%comp(m)) = m
		    enddo
		    sens = .true.
		  endif
		  sens = sens .and. mem%has_sens .and. mem%NF == nflu .and. count(mem%solid_on(:nm)) == nsol
		  jT = nm + 1                                   ! column of ln T in the sensitivity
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
		    if (sens) then
		      if (im(i) > 0) Cp = Cp + hs*mem%dns(im(i),jT)/T
		    endif
		  else
		    j = j + 1
!		    Root of the phase: the one of lowest Gibbs energy (that of a result of the isothermal flash),
!		    unless its Z differs from the Z of the phase (ps%Z), then the other one: at a narrow-boiling
!		    point the phases may have the same composition (pure compound: liquid and vapour at Tsat).
!		    Not by the label (ps%kind): at Tsat both phases have the same composition, and the label
!		    of a liquid in an isotherm of type B or C is not +1
		    call fluid_partial_enthalpy (model, NC, T, P, ps%y(:NC,k), 0, Hgi, hbar, IC, gc3_constants, cZ = cZk)
		    if (ps%Z(k) > 0 .and. abs(cZk/ps%Z(k) - 1) > 1E-6_pr .and. (IC == -1 .or. IC == 1)) then
		      call fluid_partial_enthalpy (model, NC, T, P, ps%y(:NC,k), -IC, Hgi, hb2, IC2, gc3_constants, cZ = cZ2)
		      if (IC2 == 1 .and. abs(cZ2/ps%Z(k) - 1) < abs(cZk/ps%Z(k) - 1)) then
		        hbar = hb2
		        IC = -IC
		      endif
		    endif
!		    Cp of the phase at constant composition, with the same root
		    ICd = IC
		    if (ICd /= -1 .and. ICd /= 1) ICd = 0
		    call fluid_partial_enthalpy (model, NC, T + dT, P, ps%y(:NC,k), ICd, Hgp, hp, IC, gc3_constants)
		    call fluid_partial_enthalpy (model, NC, T - dT, P, ps%y(:NC,k), ICd, Hgm, hm, IC, gc3_constants)
		    H = H + ps%beta(k)*dot_product(ps%y(:NC,k), hbar)
		    Cp = Cp + ps%beta(k)*dot_product(ps%y(:NC,k), hp - hm)/(2*dT)
		    if (sens) then
		      dlnn_T = 0
		      do i = 1, NC
		        if (im(i) > 0) dlnn_T(i) = mem%dlnn(im(i),j,jT)
		      enddo
		      Cp = Cp + ps%beta(k)*sum(ps%y(:NC,k)*hbar*dlnn_T)/T
		    endif
		  endif
		enddo

	endsubroutine ph_enthalpy

!-------------------------------------------------------------------------------
!	Entropy S [J/(mol of feed K)] of the phase set ps at T, P (reference: the pure ideal gases at T and
!	1 atm). The root of each fluid phase as in ph_enthalpy (by its Z). Its derivative along the
!	equilibrium is Cp/T (Cp from ph_enthalpy).
	subroutine ps_entropy (model, NC, T, P, ps, MW, cpcoef, S, sol, gc3_constants)

		type(thermo_model), intent(inout)              :: model
		integer, intent(in)                            :: NC
		real(pr), intent(in)                           :: T, P, MW(NC), cpcoef(7,NC)
		type(phase_set), intent(in)                    :: ps
		real(pr), intent(out)                          :: S
		type(solid_data), intent(in), optional         :: sol
		logical, intent(in), optional                  :: gc3_constants

		integer  :: k, i, IC, IC2
		real(pr) :: Sgi(NC), sbar(NC), sb2(NC), ss, cZk, cZ2

		call ideal_gas_s (NC, T, MW, cpcoef, Sgi)
		S = 0
		do k = 1, ps%NF
		  if (ps%kind(k) == KIND_SOLID) then
		    i = ps%solid_of(k)
		    call solid_entropy (model, NC, T, P, sol, i, Sgi, ss, gc3_constants)
		    S = S + ps%beta(k)*ss
		  else
		    call fluid_partial_entropy (model, NC, T, P, ps%y(:NC,k), 0, Sgi, sbar, IC, gc3_constants, cZ = cZk)
		    if (ps%Z(k) > 0 .and. abs(cZk/ps%Z(k) - 1) > 1E-6_pr .and. (IC == -1 .or. IC == 1)) then
		      call fluid_partial_entropy (model, NC, T, P, ps%y(:NC,k), -IC, Sgi, sb2, IC2, gc3_constants, cZ = cZ2)
		      if (IC2 == 1 .and. abs(cZ2/ps%Z(k) - 1) < abs(cZk/ps%Z(k) - 1)) sbar = sb2
		    endif
		    do i = 1, NC
		      if (ps%y(i,k) > 0) S = S + ps%beta(k)*ps%y(i,k)*sbar(i)
		    enddo
		  endif
		enddo

	endsubroutine ps_entropy
endmodule flash_spec
