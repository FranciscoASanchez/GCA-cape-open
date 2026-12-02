!===============================================================================
!  multiflash: isothermal multiphase flash (T, P, z) with an unknown number of phases.
!  Port of the main program of GC3 ("Multiphase P/T Flash program, version 3", Michelsen,
!  1983); Michelsen and Mollerup (2007), ch. 11.
!
!  Sequence (as GC3):
!    feed: d_i = ln z_i + ln phi_i(z), one phase
!    repeat:
!      stability test of the current phase set (stability_test; d = ln(f_i/P) of the
!        current equilibrium, book eq. 33)
!      stable: done
!      unstable: add the new phase (a fluid phase with amount 1e-16 and the composition of
!        the trial phase, as the first phase; or a pure solid), split by successive
!        substitution with GDEM (split_ss_gdem) and, if not converged, by the second-order
!        method (split_newton); d from the last fluid phase (OUT of GC3)
!
!  Protection against the infinite cycle of GC3 (the stability test proposes a phase that
!  the split removes, again and again): a limit of cycles (opts%max_cycles), and a memory of
!  the trial compositions (and pure solids) whose phase vanished in the split; if one of
!  them is proposed again, the calculation stops with MF_CYCLE and the current phase set.
!
!  Difference with GC3: the pure solids that may form are candidates in every split (see
!  phase_split); GC3 added them only when the stability test detected them.
!
!  Units: T [K], P [bar].
!===============================================================================
module multiflash

	use thermo_models,    only: pr, NCM, thermo_model, thermo_work, thermo_work_reset, thermo_subset
	use fugacity,         only: lnphi_TP, volume_memory, Z_extrapolate
	use linalg,           only: lu_factor, lu_solve
	use multiphase_types, only: NFLM, KIND_SOLID, solid_data, phase_set, multiflash_options, trial_state, multiflash_memory, &
	                            solid_subset, &
	                            MF_OK, MF_NO_CONV, MF_CYCLE, MF_THERMO, MF_MAX_PHASES, MF_BAD_INPUT
	use pure_solids,      only: pure_solid_lnphi
	use phase_split,      only: split_ss_gdem, split_newton
	use rr_multiphase,    only: rr_multi
	use stability,        only: stability_test
	implicit none

	private
	public :: flash_tp_multi, flash_tp_multi_mem, expand_phase_set

	integer, parameter :: NREJ = 10                 ! trial compositions remembered (cycle protection)

contains

!-------------------------------------------------------------------------------
!	Multiphase flash at (T, P, z) (arguments: see flash_tp_multi_core), with optional memory of
!	the last solution (mem, see multiflash_memory).
!	The components absent from the feed (z_i = 0) are removed from the calculation (a model with
!	the present ones, thermo_subset), as the trace components of the L-V flash: an absent
!	component carried as an artificial trace (GC3: z = 1e-20) only brings trouble (its pure
!	trial phase finds the supersaturation of the trace; far outside the range of the model its
!	ln phi at infinite dilution gave tm = -2e7 for a "phase" of the trace, overflows and NaN).
!	In the result, an absent component has y_ij = 0, ln phi_ij at infinite dilution in each
!	fluid phase and lnf_i = -huge (zero fugacity).
	subroutine flash_tp_multi (model, NC, T, P, z_feed, ps, info, opts, sol, nCycles, mem)

		type(thermo_model), intent(inout)              :: model
		integer, intent(in)                            :: NC
		real(pr), intent(in)                           :: T, P, z_feed(NC)
		type(phase_set), intent(out)                   :: ps
		integer, intent(out)                           :: info
		type(multiflash_options), intent(in), optional :: opts
		type(solid_data), intent(in), optional         :: sol
		integer, intent(out), optional                 :: nCycles
		type(multiflash_memory), intent(inout), optional :: mem

		type(thermo_model) :: subm
		type(solid_data) :: subs
		type(phase_set) :: psr
		integer  :: comp(NC), NCs, i

		if (any(z_feed(:NC) < 0) .or. sum(z_feed(:NC)) <= 0) then
		  info = MF_BAD_INPUT
		  ps%NF = 0
		  return
		endif
		NCs = 0
		do i = 1, NC
		  if (z_feed(i) > 0) then
		    NCs = NCs + 1; comp(NCs) = i
		  endif
		enddo
		if (NCs == NC) then
		  call flash_tp_multi_mem (model, NC, T, P, z_feed, ps, info, opts, sol, nCycles, mem, comp, NC)
		  return
		endif
		call thermo_subset (model, NCs, comp(:NCs), subm)
		if (present(sol)) then
		  call solid_subset (sol, NCs, comp(:NCs), subs)
		  call flash_tp_multi_mem (subm, NCs, T, P, z_feed(comp(:NCs)), psr, info, opts, subs, nCycles, mem, comp(:NCs), NC)
		else
		  call flash_tp_multi_mem (subm, NCs, T, P, z_feed(comp(:NCs)), psr, info, opts, nCycles = nCycles, mem = mem, &
		                           comp = comp(:NCs), NC_full = NC)
		endif
		call expand_phase_set (model, NC, T, P, NCs, comp(:NCs), psr, ps)

	endsubroutine flash_tp_multi

!-------------------------------------------------------------------------------
!	Result of a calculation with the components comp(1:NCs) of model (psr) in the NC components of
!	model (ps): an absent component has y_ij = 0, ln phi_ij at infinite dilution in each fluid
!	phase (one evaluation per fluid phase, with the root of the phase: its Z) and lnf_i = -huge.
	subroutine expand_phase_set (model, NC, T, P, NCs, comp, psr, ps)

		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, NCs, comp(NCs)
		real(pr), intent(in)              :: T, P
		type(phase_set), intent(in)       :: psr
		type(phase_set), intent(out)      :: ps

		integer  :: k, i, IC, IC2, lab(2)
		real(pr) :: Zr(2), Zr2(2), lnphi(NC), lnphi2(NC)
		logical  :: absent(NC)

		ps%NF = psr%NF; ps%kind = psr%kind; ps%beta = psr%beta; ps%Z = psr%Z
		ps%solid_of = 0; ps%y = 0; ps%lnphi = 0
		ps%lnf = -huge(1.0_pr)
		absent = .true.; absent(comp) = .false.
		ps%lnf(comp) = psr%lnf(:NCs)
		do k = 1, psr%NF
		  ps%y(comp,k) = psr%y(:NCs,k)
		  ps%lnphi(comp,k) = psr%lnphi(:NCs,k)
		  if (psr%kind(k) == KIND_SOLID) then
		    ps%solid_of(k) = comp(psr%solid_of(k))
		    cycle
		  endif
!		  Root of lowest Gibbs energy, unless its Z is not that of the phase (e.g. a pure compound at
!		  its boiling point: liquid and vapour of the same composition), then the other one
		  Zr = 0
		  call lnphi_TP (model, NC, T, P, ps%y(:NC,k), 0, 0, Zr, lab, IC, lnphi)
		  if ((IC == 1 .or. IC == -1) .and. psr%Z(k) > 0) then
		    if (abs(Zr(1 + (IC + 1)/2)/psr%Z(k) - 1) > 1E-6_pr) then
		      Zr2 = 0
		      call lnphi_TP (model, NC, T, P, ps%y(:NC,k), -IC, 0, Zr2, lab, IC2, lnphi2)
		      if (IC2 == 1) lnphi = lnphi2
		    endif
		  endif
		  do i = 1, NC
		    if (absent(i)) ps%lnphi(i,k) = lnphi(i)
		  enddo
		enddo

	endsubroutine expand_phase_set

!-------------------------------------------------------------------------------
!	Multiphase flash with all the components present (z_feed > 0), with the optional memory: without
!	mem, it is flash_tp_multi_core. With mem in mode 2, first the extrapolation of the stored
!	solution (see try_extrapolation); in modes 1 and 2, the calculation starts from the stored
!	phase set; if that start does not end with MF_OK, the flash is repeated from the feed. The
!	memory is updated with every solution (and its sensitivity calculated in mode 2), not with a
!	returned extrapolation. comp(NC): the components in the numbering of the caller (NC_full
!	components; the absent ones of its feed removed): the key of the memory (a stored solution
!	with other components present is not used).
	subroutine flash_tp_multi_mem (model, NC, T, P, z_feed, ps, info, opts, sol, nCycles, mem, comp, NC_full)

		type(thermo_model), intent(inout)              :: model
		integer, intent(in)                            :: NC, comp(NC), NC_full
		real(pr), intent(in)                           :: T, P, z_feed(NC)
		type(phase_set), intent(out)                   :: ps
		integer, intent(out)                           :: info
		type(multiflash_options), intent(in), optional :: opts
		type(solid_data), intent(in), optional         :: sol
		integer, intent(out), optional                 :: nCycles
		type(multiflash_memory), intent(inout), optional :: mem

		type(multiflash_options) :: op
		logical  :: usable, quick, accepted
		integer  :: k, nflu
		real(pr) :: change, zc(NC)

		if (.not. present(mem)) then
		  call flash_tp_multi_core (model, NC, T, P, z_feed, ps, info, opts, sol, nCycles)
		  return
		endif
		if (present(opts)) op = opts
		if (any(z_feed(:NC) < 0) .or. sum(z_feed(:NC)) <= 0) then
		  call flash_tp_multi_core (model, NC, T, P, z_feed, ps, info, opts, sol, nCycles)
		  return
		endif
!		Feed as in flash_tp_multi_core
		zc = z_feed(:NC) + 1E-20_pr
		zc = zc/sum(zc)
		usable = mem%valid .and. mem%mode >= 1 .and. mem%NC == NC .and. mem%NC_full == NC_full
		if (usable) usable = all(mem%comp(:NC) == comp(:NC))
		if (usable .and. mem%mode == 2 .and. mem%has_sens) then
		  call try_extrapolation (model, NC, T, P, zc, mem, op, ps, accepted, sol)
		  if (accepted) then
		    info = MF_OK
		    if (present(nCycles)) nCycles = 0
		    mem%n_extrapolated = mem%n_extrapolated + 1
		    return
		  endif
		endif
		if (usable) then
!		  Quick stability test (see multiflash_memory%stability)
		  change = max(abs(log(T/mem%T)), abs(log(P/mem%P)), maxval(abs(zc - mem%z(:NC))))
		  quick = mem%stability == 1 .or. (mem%stability == 2 .and. change > mem%dtheta_full)
		  if (quick) mem%n_quick = mem%n_quick + 1
		  call flash_tp_multi_core (model, NC, T, P, z_feed, ps, info, opts, sol, nCycles, mem, from_memory = .true., &
		                            quick = quick)
		  if (info == MF_OK) then
		    mem%n_from_memory = mem%n_from_memory + 1
		  else
		    mem%n_fallback = mem%n_fallback + 1
		    usable = .false.
		  endif
		endif
		if (.not. usable) call flash_tp_multi_core (model, NC, T, P, z_feed, ps, info, opts, sol, nCycles, mem, &
		                                            from_memory = .false.)
		if (info /= MF_OK) return
!		Memory update: fluid phases first in ps, then one phase per pure solid
		mem%valid = .true.; mem%NC = NC; mem%T = T; mem%P = P
		mem%NC_full = NC_full; mem%comp(:NC) = comp(:NC)
		mem%z(:NC) = zc
		nflu = 0
		mem%solid_on = .false.; mem%beta_s = 0
		do k = 1, ps%NF
		  if (ps%kind(k) == KIND_SOLID) then
		    mem%solid_on(ps%solid_of(k)) = .true.
		    mem%beta_s(ps%solid_of(k)) = ps%beta(k)
		  else
		    nflu = nflu + 1
		    mem%beta(nflu) = ps%beta(k); mem%y(:NC,nflu) = ps%y(:NC,k)
		    mem%label(nflu) = ps%kind(k)
		  endif
		enddo
		mem%NF = nflu
		mem%lnf(:NC) = ps%lnf(:NC)
		mem%n_solved = mem%n_solved + 1
		mem%has_sens = .false.
		if (mem%mode == 2) call split_sensitivity (model, NC, T, P, mem, op, sol)

	endsubroutine flash_tp_multi_mem

!-------------------------------------------------------------------------------
!	Sensitivity of the phase split at the stored solution (mem): d ln n_ij/d theta, d n_s/d theta
!	and d ln f_i/d theta, theta = (z_1..z_NC, ln T, ln P), with the number of phases fixed.
!	Unknowns: d ln n_kj of every component in every fluid phase (n_kj = beta_j y_kj, total feed 1)
!	and d n_s of every pure solid present. Equations (differentiated):
!	  mu_ij = mu_iM,  j = 1..M-1 (M: last fluid phase),  mu_ij = ln y_ij + ln phi_ij(T, P, y_j)
!	  ln phi_s,i(T, P) = mu_iM  for every pure solid i present
!	  sum_j n_ij + n_s,i = z_i  (scaled by 1/z_i)
!	with d mu_ij/d ln n_kj = delta_ik - y_kj + y_kj Phi_ik^j (Phi^j = n d ln phi/dn of phase j) and
!	d mu_ij/d ln T = T d ln phi_ij/dT, d/d ln P = P d ln phi_ij/dP (from lnphi_TP); the derivatives
!	of ln phi_s by central differences of pure_solid_lnphi. Each fluid phase is evaluated with its
!	root of lowest Gibbs energy (also its volume memory is stored). mem%has_sens on success.
	subroutine split_sensitivity (model, NC, T, P, mem, op, sol)

		type(thermo_model), intent(inout)      :: model
		integer, intent(in)                    :: NC
		real(pr), intent(in)                   :: T, P
		type(multiflash_memory), intent(inout) :: mem
		type(multiflash_options), intent(in)   :: op
		type(solid_data), intent(in), optional :: sol

		real(pr), parameter :: hs = 1E-5_pr      ! step of the differences of ln phi_s (in ln T, ln P)
		integer  :: NF, ns, nv, i, j, k, c, r, IC, lab(2), is(NC), piv(NC*mem%NF + NC), inf
		real(pr) :: A(NC*mem%NF + NC, NC*mem%NF + NC), B(NC*mem%NF + NC, NC+2)
		real(pr) :: Phi(NC,NC,NFLM), dT(NC,NFLM), dP(NC,NFLM), lnphi(NC), Zr(2), n(NC,NFLM), Am(NC,NC,NFLM)
		real(pr) :: lsTp(NC), lsTm(NC), lsPp(NC), lsPm(NC), dls_dlnT(NC), dls_dlnP(NC)
		logical  :: can(NC)

		NF = mem%NF
		mem%has_sens = .false.
		if (NF < 1) return
!		Fluid phases at the solution: derivatives of ln phi, root, volume memory
		do j = 1, NF
		  Zr = 0
		  call lnphi_TP (model, NC, T, P, mem%y(:NC,j), 0, 0, Zr, lab, IC, lnphi, dlnphi_dT = dT(:,j), &
		                 dlnphi_dP = dP(:,j), dlnphi_dn = Phi(:,:,j), vm = mem%vm(j))
		  if (IC /= 1 .and. IC /= -1) return
		  mem%root(j) = IC
		  n(:,j) = mem%beta(j)*mem%y(:NC,j)
		  do k = 1, NC
		    do i = 1, NC
		      Am(i,k,j) = mem%y(k,j)*(Phi(i,k,j) - 1)
		    enddo
		    Am(k,k,j) = Am(k,k,j) + 1
		  enddo
		enddo
!		Pure solids present
		ns = 0
		do i = 1, NC
		  if (mem%solid_on(i)) then
		    ns = ns + 1; is(ns) = i
		  endif
		enddo
		dls_dlnT = 0; dls_dlnP = 0
		if (ns > 0) then
		  if (.not. present(sol)) return
		  call pure_solid_lnphi (model, NC, T*exp(hs), P, sol, lsTp, can, gc3_constants = op%gc3_constants)
		  call pure_solid_lnphi (model, NC, T*exp(-hs), P, sol, lsTm, can, gc3_constants = op%gc3_constants)
		  call pure_solid_lnphi (model, NC, T, P*exp(hs), sol, lsPp, can, gc3_constants = op%gc3_constants)
		  call pure_solid_lnphi (model, NC, T, P*exp(-hs), sol, lsPm, can, gc3_constants = op%gc3_constants)
		  dls_dlnT = (lsTp - lsTm)/(2*hs); dls_dlnP = (lsPp - lsPm)/(2*hs)
		endif
		nv = NC*NF + ns
		A = 0; B = 0
		r = 0
!		Equal chemical potentials of the fluid phases
		do j = 1, NF - 1
		  do i = 1, NC
		    r = r + 1
		    A(r,(j-1)*NC+1:j*NC) = Am(i,:,j)
		    A(r,(NF-1)*NC+1:NF*NC) = -Am(i,:,NF)
		    B(r,NC+1) = -T*(dT(i,j) - dT(i,NF))
		    B(r,NC+2) = -P*(dP(i,j) - dP(i,NF))
		  enddo
		enddo
!		Pure solids: ln phi_s = mu of the last fluid phase
		do k = 1, ns
		  r = r + 1
		  i = is(k)
		  A(r,(NF-1)*NC+1:NF*NC) = -Am(i,:,NF)
		  B(r,NC+1) = -(dls_dlnT(i) - T*dT(i,NF))
		  B(r,NC+2) = -(dls_dlnP(i) - P*dP(i,NF))
		enddo
!		Mass balances, scaled by 1/z_i
		do i = 1, NC
		  r = r + 1
		  do j = 1, NF
		    A(r,(j-1)*NC+i) = n(i,j)/mem%z(i)
		  enddo
		  do k = 1, ns
		    if (is(k) == i) A(r,NC*NF+k) = 1/mem%z(i)
		  enddo
		  B(r,i) = 1/mem%z(i)
		enddo
		call lu_factor (nv, A(:nv,:nv), piv(:nv), inf)
		if (inf /= 0) return
		do c = 1, NC + 2
		  call lu_solve (nv, A(:nv,:nv), piv(:nv), B(:nv,c))
		enddo
		mem%dlnn = 0; mem%dns = 0; mem%dlnf = 0
		do c = 1, NC + 2
		  do j = 1, NF
		    mem%dlnn(:NC,j,c) = B((j-1)*NC+1:j*NC,c)
		  enddo
		  do k = 1, ns
		    mem%dns(is(k),c) = B(NC*NF+k,c)
		  enddo
!		  d ln f_i = d mu_iM: explicit dependence on T, P plus the change of the composition of phase M
		  do i = 1, NC
		    mem%dlnf(i,c) = sum(Am(i,:,NF)*B((NF-1)*NC+1:NF*NC,c))
		    if (c == NC + 1) mem%dlnf(i,c) = mem%dlnf(i,c) + T*dT(i,NF)
		    if (c == NC + 2) mem%dlnf(i,c) = mem%dlnf(i,c) + P*dP(i,NF)
		  enddo
		enddo
		mem%has_sens = .true.

	endsubroutine split_sensitivity

!-------------------------------------------------------------------------------
!	Extrapolation of the stored solution to (T, P, z) with its sensitivity (mode 2 of the memory).
!	The state is accepted (accepted = .true., ps the extrapolated state) if: criterion 1,
!	max|dtheta| <= dtheta_max (ps with the extrapolated ln f; ln phi = ln f - ln y, Z extrapolated
!	from the volume memories); criterion 2, sum_ij (z_i dmu_ij)^2 <= tol_accept, with mu evaluated at
!	the extrapolated state (each fluid phase with its stored root; ps with these properties), and
!	tpd >= -tol_tpd for the stored trial phases (those not within 1e-4 of a phase of the result),
!	with d = ln f of the last fluid phase. A pure solid whose amount becomes negative, or a change of
!	ln n beyond 0.5 for a non-trace amount, rejects the extrapolation.
	subroutine try_extrapolation (model, NC, T, P, z, mem, op, ps, accepted, sol)

		type(thermo_model), intent(inout)      :: model
		integer, intent(in)                    :: NC
		real(pr), intent(in)                   :: T, P, z(NC)
		type(multiflash_memory), intent(inout) :: mem
		type(multiflash_options), intent(in)   :: op
		type(phase_set), intent(out)           :: ps
		logical, intent(out)                   :: accepted
		type(solid_data), intent(in), optional :: sol

		integer  :: NF, i, j, k, kt, IC, lab(2), iTyp, nt, jd
		real(pr) :: dth(NC+2), dln(NC), nij(NC,NFLM), ns(NC), beta(NFLM), y(NC,NFLM), lnf(NC), lnphi(NC,NFLM)
		real(pr) :: Zr(2), cZ(NFLM), mu(NC,NFLM), res, lnphi_s(NC), w(NC), lnphi_w(NC), tpd, dmin
		type(volume_memory) :: vmj
		logical  :: can(NC)

		accepted = .false.
		NF = mem%NF
!		Change of the feed in ln z_k (z_k d/dz_k times d ln z_k): ln f_i and ln n_ij go as ln z_i, and
!		linear in z the extrapolation of a minor component is poor (a change of 10 % in z_i of 1e-5
!		gave 4.7e-3 in ln f_i, invisible to the residual of criterion 2: common to all the phases)
		dth(:NC) = mem%z(:NC)*log(z/mem%z(:NC))
		dth(NC+1) = log(T/mem%T)
		dth(NC+2) = log(P/mem%P)
!		Extrapolated amounts
		do j = 1, NF
		  dln = matmul(mem%dlnn(:NC,j,:NC+2), dth)
		  do i = 1, NC
		    if (abs(dln(i)) > 0.5_pr .and. mem%beta(j)*mem%y(i,j) > 1E-12_pr) return
		  enddo
		  nij(:,j) = mem%beta(j)*mem%y(:NC,j)*exp(max(min(dln, 50.0_pr), -50.0_pr))
		enddo
		ns = 0
		do i = 1, NC
		  if (mem%solid_on(i)) then
		    ns(i) = mem%beta_s(i) + sum(mem%dns(i,:NC+2)*dth)
		    if (ns(i) <= 0) return
		  endif
		enddo
!		Exact mass balance: the amount of each component in its dependent phase (the one with most of
!		it, as in PHASN) from the balance. The extrapolation satisfies the balance only to first
!		order; near a critical point an equilibrium of a slightly different feed has a quite
!		different ln f (4.7e-3 for a change of 1e-4 next to a plait point), and only the residual
!		of the chemical potentials is checked
		do i = 1, NC
		  jd = maxloc(mem%beta(:NF)*mem%y(i,:NF), 1)
		  nij(i,jd) = z(i) - ns(i) - (sum(nij(i,:NF)) - nij(i,jd))
		  if (nij(i,jd) <= 0) return
		enddo
		do j = 1, NF
		  beta(j) = sum(nij(:,j))
		  y(:,j) = nij(:,j)/beta(j)
		enddo
		lnf = mem%lnf(:NC) + matmul(mem%dlnf(:NC,:NC+2), dth)
		if (mem%criterion == 1) then
		  if (maxval(abs(dth)) > mem%dtheta_max) return
		  do j = 1, NF
		    lnphi(:,j) = lnf - log(y(:,j))
		    cZ(j) = Z_extrapolate(mem%vm(j), NC, T, P, y(:,j))
		  enddo
		  call fill ()
		  accepted = .true.
		  return
		endif
!		Criterion 2: residual of the equilibrium at the extrapolated state
		do j = 1, NF
		  vmj = mem%vm(j)
		  Zr = 0
		  iTyp = mem%root(j)
		  call lnphi_TP (model, NC, T, P, y(:,j), iTyp, 1, Zr, lab, IC, lnphi(:,j), vm = vmj)
		  if (IC /= 1) return                    ! the root of the phase does not exist any more
		  cZ(j) = Zr(1 + (iTyp + 1)/2)
		  mu(:,j) = log(y(:,j)) + lnphi(:,j)
		enddo
		res = 0
		do i = 1, NC
		  do j = 1, NF - 1
		    if (nij(i,j) >= 1E-15_pr) res = res + (z(i)*(mu(i,j) - mu(i,NF)))**2
		  enddo
		enddo
		if (any(mem%solid_on(:NC))) then
		  if (.not. present(sol)) return
		  call pure_solid_lnphi (model, NC, T, P, sol, lnphi_s, can, gc3_constants = op%gc3_constants)
		  do i = 1, NC
		    if (mem%solid_on(i)) then
		      if (.not. can(i)) return
		      res = res + (z(i)*(lnphi_s(i) - mu(i,NF)))**2
		    endif
		  enddo
		endif
		if (.not. (res <= mem%tol_accept)) return
		lnf = mu(:,NF)
!		Appearance of a new phase: tpd of the stored trial phases with the new ln f
		nt = NC + 1
		if (NF > 1 .or. any(mem%solid_on(:NC))) nt = NC + 2
		do kt = 1, nt
		  if (kt <= NC) then
		    if (.not. mem%ts%try_pure(kt)) cycle
		  endif
		  if (all(mem%ts%lnW(kt,:NC) == 0)) cycle
		  w = exp(max(mem%ts%lnW(kt,:NC) - maxval(mem%ts%lnW(kt,:NC)), -80.0_pr))
		  w = w/sum(w)
		  dmin = huge(1.0_pr)
		  do j = 1, NF
		    dmin = min(dmin, maxval(abs(w - y(:,j))))
		  enddo
		  if (dmin < 1E-4_pr) cycle
		  iTyp = +1
		  if (kt == nt) iTyp = -1
		  Zr = 0
		  k = 1 + (iTyp + 1)/2
		  Zr(k) = mem%ts%Z(kt)
		  call lnphi_TP (model, NC, T, P, w, iTyp, merge(1, 0, mem%ts%Z(kt) > 0), Zr, lab, IC, lnphi_w)
		  tpd = sum(w*(log(w) + lnphi_w - lnf))
		  if (tpd < -op%tol_tpd) return
		enddo
		call fill ()
		accepted = .true.

	contains

		subroutine fill ()
			integer :: kk
			ps%NF = NF
			ps%kind = 0; ps%solid_of = 0; ps%beta = 0; ps%y = 0; ps%Z = 0; ps%lnphi = 0
			do kk = 1, NF
			  ps%kind(kk) = mem%label(kk)
			  ps%beta(kk) = beta(kk)
			  ps%y(:NC,kk) = y(:,kk)
			  ps%Z(kk) = cZ(kk)
			  ps%lnphi(:NC,kk) = lnphi(:,kk)
			enddo
			do kk = 1, NC
			  if (.not. mem%solid_on(kk)) cycle
			  ps%NF = ps%NF + 1
			  ps%kind(ps%NF) = KIND_SOLID
			  ps%solid_of(ps%NF) = kk
			  ps%beta(ps%NF) = ns(kk)
			  ps%y(kk,ps%NF) = 1
			  ps%lnphi(kk,ps%NF) = lnf(kk)
			enddo
			ps%lnf(:NC) = lnf
		endsubroutine fill

	endsubroutine try_extrapolation
!-------------------------------------------------------------------------------
!	z_feed(NC): feed, all amounts positive (normalized here; 1e-20 is added, as GC3).
!	ps (out): phase set of the result: fluid phases first, then one phase per pure solid.
!	info (out): MF_OK, MF_BAD_INPUT (a negative amount, or all zero: ps%NF = 0), MF_CYCLE (cycle limit, or a vanished phase proposed again: ps is the
!	  current phase set), MF_MAX_PHASES (a new phase would exceed NFLM: ps is the current
!	  phase set, not stable), MF_THERMO, MF_NO_CONV (the stability test found stable a phase set
!	  whose split did not converge, even after two more second-order splits); a split not
!	  converged does not stop the calculation (as GC3), the stability test of the next cycle decides.
!	opts (optional): options (defaults of multiflash_options). sol (optional): pure-solid data.
!	nCycles (optional, out): stability tests performed.
	subroutine flash_tp_multi_core (model, NC, T, P, z_feed, ps, info, opts, sol, nCycles, mem, from_memory, quick)

		type(thermo_model), intent(inout)              :: model
		integer, intent(in)                            :: NC
		real(pr), intent(in)                           :: T, P, z_feed(NC)
		type(phase_set), intent(out)                   :: ps
		integer, intent(out)                           :: info
		type(multiflash_options), intent(in), optional :: opts
		type(solid_data), intent(in), optional         :: sol
		integer, intent(out), optional                 :: nCycles
		type(multiflash_memory), intent(inout), optional :: mem   ! start (from_memory) and trial phases (out)
		logical, intent(in), optional                  :: from_memory
		logical, intent(in), optional                  :: quick   ! quick stability test (see multiflash_memory)

		type(multiflash_options) :: op
		logical  :: start_mem
		integer  :: lab_feed                     ! label of the feed as a single phase
		real(pr) :: cZ_feed                     ! and its Z
		real(pr) :: glim_split                   ! tolerance of the split (op%glim; tighter from the memory)
		type(trial_state) :: ts
		type(thermo_work) :: wsf
		logical  :: solids, can_solid(NCM), solid_on(NCM), solid_rejected(NCM), unstable, repeated
		integer  :: NF, NF_before, i, j, k, cyc, kind_new, solid_new, IC, lab(2), kr, infs, n_rejected, nphases
		integer  :: label(NFLM)
		real(pr) :: z(NCM), lnphi_z(NCM), Zr(2), d(NCM), G0, G, gnorm, eps_trace, step_max
		real(pr) :: G_prev                       ! G of the previous equilibrium (0: the feed)
		real(pr), parameter :: dG_progress = 1E-12_pr   ! decrease of G that counts as progress of the split
		real(pr) :: beta(NFLM), y(NCM,NFLM), lnphi(NCM,NFLM), Zf(NFLM)
		real(pr) :: lnphi_s(NCM), beta_s(NCM), w(NCM), tm_found, tm_min
		real(pr) :: w_rejected(NCM,NREJ)        ! trial compositions whose phase vanished
		real(pr) :: beta_save(NFLM), y_save(NCM,NFLM), beta_s_save(NCM), beta_new
		logical  :: solid_on_save(NCM)
		integer  :: NF_save, j_donor
		integer  :: n_more                       ! extra second-order splits of a stable, unconverged state

		if (present(opts)) op = opts
		glim_split = op%glim
		start_mem = .false.
		if (present(mem) .and. present(from_memory)) start_mem = from_memory
		info = MF_OK
		if (any(z_feed(:NC) < 0) .or. sum(z_feed(:NC)) <= 0) then
		  info = MF_BAD_INPUT
		  ps%NF = 0
		  return
		endif
		z(:NC) = z_feed(:NC) + 1E-20_pr         ! as GC3 (flash_tp_multi removes the components with zero amount)
		z(:NC) = z(:NC)/sum(z(:NC))
!		Feed: one phase, root of lowest Gibbs energy
		call thermo_work_reset (wsf)
		Zr = 0
		call lnphi_TP (model, NC, T, P, z(:NC), 0, 0, Zr, lab, IC, lnphi_z(:NC), work = wsf)
		kr = max(1, min(2, 1 + (IC + 1)/2))
		NF = 1
		cZ_feed = Zr(kr); lab_feed = lab(kr)
		beta(1) = 1; y(:NC,1) = z(:NC); lnphi(:NC,1) = lnphi_z(:NC); Zf(1) = Zr(kr); label(1) = lab(kr)
		d(:NC) = log(z(:NC)) + lnphi_z(:NC)     ! d(i) as in p. 232 of the book
		G0 = sum(z(:NC)*d(:NC))
		gnorm = 0; n_more = 0
		solid_on = .false.; solid_rejected = .false.; beta_s = 0; lnphi_s = 0; can_solid = .false.
		if (IC /= 1 .and. IC /= -1) then
		  info = MF_THERMO
		  call fill_result ()
		  return
		endif
!		Pure solids that may form at (T, P)
		solids = present(sol)
		if (solids) call pure_solid_lnphi (model, NC, T, P, sol, lnphi_s(:NC), can_solid(:NC), gc3_constants = op%gc3_constants)
		solids = solids .and. any(can_solid(:NC))
!		Memory of the trial phases of the stability analysis for this point
		if (start_mem) then
		  ts = mem%ts                           ! trial phases of the previous solution (estimates of Z)
		else
		  ts%status = 0; ts%lnW = 0; ts%U_old = 0
		endif
		ts%try_pure(:NC) = op%pure_trials
		ts%reinit_pure = op%reinit_pure_trials
		ts%multistart = op%reinit_pure_trials
		if (present(quick)) then
		  if (quick) then
		    ts%multistart = .false.; op%eigen_search = .false.
		  endif
		endif
		n_rejected = 0
		G_prev = 0
		eps_trace = 1E-4_pr
!		Start from the phase set of a previous solution (multiflash_memory, mode 1): split at the new
!		(T, P, z) from the stored phases; then the usual cycle, whose stability test confirms the
!		result. If the split fails, does not converge, or does not lower G below that of the feed
!		alone (e.g. the phases merged), the start is the feed, as without memory.
		if (start_mem) then
		  NF = mem%NF
		  beta(:NF) = mem%beta(:NF); y(:NC,:NF) = mem%y(:NC,:NF)
		  solid_on(:NC) = mem%solid_on(:NC) .and. can_solid(:NC)
		  beta_s(:NC) = merge(mem%beta_s(:NC), 0.0_pr, solid_on(:NC))
!		  Mass balance of the new feed: Rachford-Rice with the K-factors of the stored phases
!		  (ln phi_ij = -ln y_ij relative to a common fugacity, and ln phi_s = 0 for the stored
!		  solids). Without it, the split started from the stored state, which is the equilibrium
!		  of another feed: its G, evaluated against the new feed, is spuriously low, every
!		  substitution step that restores the balance "increased G" and was undone, and the
!		  stored state was returned as the result (2026-12-01, found with the PH flash)
		  if (NF > 1 .or. any(solid_on(:NC))) then
		    do j = 1, NF
		      lnphi(:NC,j) = -log(max(y(:NC,j), tiny(1.0_pr)))
		    enddo
		    w(:NC) = 0
		    call rr_multi (NC, NF, z(:NC), lnphi(:NC,:NF), beta(:NF), y(:NC,:NF), infs, solid_on(:NC), w(:NC), beta_s(:NC))
		    solid_on(:NC) = beta_s(:NC) > 0
		  endif
		  if (NF > 1 .or. any(solid_on(:NC))) then
!		    Tighter tolerance: from a close start the successive substitution converges and stops just
!		    below glim, whereas from the feed the split usually ends with Newton steps (quadratic,
!		    far below glim); with glim*1e-4 the results have the accuracy of those without memory
		    glim_split = 1E-4_pr*op%glim
		    call split_phases ()
		    glim_split = op%glim
		    if (infs /= MF_THERMO) call merge_identical ()
		    if (infs == MF_THERMO .or. G > -dG_progress) then
		      call feed_state ()
		    elseif (dmu_norm() >= 1E4_pr*op%glim) then
!		      (a split not converged from the memory start is not trusted: the stability test of an
!		      unconverged state may find it stable, and the flash would end with it)
		      call feed_state ()
		    else
		      d(:NC) = log(y(:NC,NF)) + lnphi(:NC,NF)
		      G_prev = G
		    endif
		  else
		    call feed_state ()
		  endif
		endif
		do cyc = 1, op%max_cycles + 1
		  if (cyc > op%max_cycles) then
		    info = MF_CYCLE
		    exit
		  endif
		  if (present(nCycles)) nCycles = cyc
!		  Stability analysis of the current phase set (the pure solids already present are part of
!		  the equilibrium: their test is not repeated; the remaining difference between their
!		  fugacity and that of the fluid phases is the convergence of the split, ~1e-8, larger than
!		  tol_tpd, and they were proposed again and again)
		  if (solids) then
		    call stability_test (model, NC, T, P, z(:NC), d(:NC), NF, y(:NC,:NF), Zf(:NF), any(solid_on(:NC)), ts, &
		                         op%tol_tpd, op%tpd_shortcut, op%pure_P_factor, op%eigen_search, unstable, kind_new, &
		                         w(:NC), solid_new, tm_found, can_solid(:NC) .and. .not. solid_on(:NC), lnphi_s(:NC), &
		                         tm_minimized = tm_min)
		  else
		    call stability_test (model, NC, T, P, z(:NC), d(:NC), NF, y(:NC,:NF), Zf(:NF), .false., ts, &
		                         op%tol_tpd, op%tpd_shortcut, op%pure_P_factor, op%eigen_search, unstable, kind_new, &
		                         w(:NC), solid_new, tm_found, tm_minimized = tm_min)
		  endif
		  if (.not. unstable) then
!		    Stable, but the last split did not converge (GC3 ended here: the stability test of an
!		    unconverged state can find it stable, and the result had chemical potential differences
!		    up to ~1e-3 in a small phase): the split goes on with the second-order method and the
!		    stability test is repeated; MF_NO_CONV after two attempts. Measured on the result itself
!		    (dmu_norm: the gnorm returned by split_newton is that of the start of its last iteration,
!		    in its own variables), with threshold 1e4*glim (z_i dmu_i ~ 1e-6; the case found had ~5e-8)
		    if (dmu_norm() < 1E4_pr*op%glim .or. (NF <= 1 .and. .not. any(solid_on(:NC)))) exit
		    if (n_more >= 2) then
		      info = MF_NO_CONV
		      exit
		    endif
		    n_more = n_more + 1
		    call newton_more ()
		    if (infs == MF_THERMO) then
		      info = MF_THERMO
		      exit
		    endif
		    call merge_identical ()
		    d(:NC) = log(y(:NC,NF)) + lnphi(:NC,NF)
		    G_prev = min(G_prev, G)
		    cycle
		  endif
!		  Tolerance of the trace components of the split (EPSV of GC3), from the minimization of tm
		  eps_trace = 1E-4_pr
		  if (tm_min /= 0 .and. abs(tm_min) < 0.01_pr) eps_trace = 1E-3_pr*sqrt(abs(tm_min))
!		  Add the new phase (the state before is kept for the retry below)
		  NF_before = NF
		  NF_save = NF; beta_save = beta; y_save = y; beta_s_save = beta_s; solid_on_save = solid_on
		  if (kind_new == 1) then
		    repeated = .false.
		    do j = 1, min(n_rejected, NREJ)
		      if (maxval(abs(w(:NC) - w_rejected(:NC,j))) < 1E-4_pr) repeated = .true.
		    enddo
		    if (repeated) then
		      info = MF_CYCLE
		      exit
		    endif
!		    Up to NFLM fluid phases, plus the pure solids (GC3 allowed 4 phases counting the group of
!		    solids as one)
		    if (NF >= NFLM) then
		      info = MF_MAX_PHASES
		      exit
		    endif
		    do j = NF, 1, -1
		      beta(j+1) = beta(j); y(:NC,j+1) = y(:NC,j)
		    enddo
		    beta(1) = 1E-16_pr
		    y(:NC,1) = w(:NC)
		    NF = NF + 1
		  else
		    if (solid_rejected(solid_new)) then
		      info = MF_CYCLE
		      exit
		    endif
		    solid_on(solid_new) = .true.
		  endif
!		  Phase split: successive substitution with GDEM, then second order if not converged
		  call split_phases ()
		  if (infs == MF_THERMO) then
		    info = MF_THERMO
		    exit
		  endif
		  call merge_identical ()
		  eps_trace = 1E-4_pr
!		  The split did not lower G although tm < 0 (the added phase vanished): the K-factors of the
!		  trial phase can put
!		  the feed beyond it (the first Rachford-Rice gives all the feed to one phase) and the
!		  successive substitution returns to the trivial solution (another infinite cycle of GC3).
!		  Retry once from a state that satisfies the mass balance: a small amount of the trial
!		  phase taken from the phase that can give the most (G ~ beta tm < 0), with the
!		  second-order method.
		  if (kind_new == 1 .and. G >= G_prev - dG_progress .and. tm_found < -op%tol_tpd) then
		    NF = NF_save; beta = beta_save; y = y_save; beta_s = beta_s_save; solid_on = solid_on_save
!		    Donor phase: the one that allows the largest amount of the new phase
		    j_donor = 1; beta_new = 0
		    do j = 1, NF
		      if (0.5_pr*minval(beta(j)*y(:NC,j)/w(:NC)) > beta_new) then
		        beta_new = 0.5_pr*minval(beta(j)*y(:NC,j)/w(:NC)); j_donor = j
		      endif
		    enddo
		    y(:NC,j_donor) = (beta(j_donor)*y(:NC,j_donor) - beta_new*w(:NC))/(beta(j_donor) - beta_new)
		    beta(j_donor) = beta(j_donor) - beta_new
		    do j = NF, 1, -1
		      beta(j+1) = beta(j); y(:NC,j+1) = y(:NC,j)
		    enddo
		    beta(1) = beta_new
		    y(:NC,1) = w(:NC)
		    NF = NF + 1
		    nphases = NF
		    if (any(solid_on(:NC))) nphases = NF + 1
		    step_max = 0.2_pr
		    if (nphases == 2) step_max = 0.5_pr
		    if (any(solid_on(:NC))) then
		      call split_newton (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, op%glim, 3*op%newton_iter, &
		                         step_max, 1E-4_pr, G, gnorm, solid_on(:NC), lnphi_s(:NC), beta_s(:NC), &
		                         lnphi = lnphi(:NC,:), Zf = Zf, label = label)
		      solid_on(:NC) = beta_s(:NC) > 0
		    else
		      call split_newton (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, op%glim, 3*op%newton_iter, &
		                         step_max, 1E-4_pr, G, gnorm, lnphi = lnphi(:NC,:), Zf = Zf, label = label)
		    endif
		    if (infs == MF_THERMO) then
		      info = MF_THERMO
		      exit
		    endif
		    call merge_identical ()
		  endif
!		  The added phase did not lead to a lower G (the split returned to the previous state):
!		  remember it. Progress is judged by G and not by the number of phases: the split may keep
!		  the new phase and remove another one (e.g. liquid-liquid replacing vapour-liquid)
		  if (kind_new == 1 .and. G >= G_prev - dG_progress) then
		    n_rejected = n_rejected + 1
		    w_rejected(:NC,1 + mod(n_rejected - 1, NREJ)) = w(:NC)
		  elseif (kind_new == 2) then
		    if (.not. solid_on(solid_new)) solid_rejected(solid_new) = .true.   ! (solid_new = 0 if kind_new /= 2)
		  endif
!		  Fugacities of the equilibrium: those of the last fluid phase (OUT of GC3)
		  d(:NC) = log(y(:NC,NF)) + lnphi(:NC,NF)
		  G_prev = min(G_prev, G)
		enddo
		call fill_result ()
		if (present(mem)) mem%ts = ts
!		A result with NaN (overflow in the model or in the split) is not a solution
		if (info == MF_OK) then
		  if (any(.not. (abs(ps%beta(:ps%NF)) <= huge(1.0_pr))) .or. any(.not. (abs(ps%lnf(:NC)) <= huge(1.0_pr))) .or. &
		      any(.not. (abs(ps%y(:NC,:ps%NF)) <= huge(1.0_pr)))) info = MF_THERMO
		endif

	contains

!		Phase split of the current phase set: successive substitution with GDEM, then second
!		order if not converged. infs (out of the host): MF_THERMO if the model failed.
		subroutine split_phases ()
			if (solids) then
			  call split_ss_gdem (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, glim_split, op%gdem_cycles, &
			                      op%gdem_steps, G, gnorm, can_solid(:NC), lnphi_s(:NC), beta_s(:NC), &
			                      lnphi = lnphi(:NC,:), Zf = Zf, label = label)
			  solid_on(:NC) = beta_s(:NC) > 0
			else
			  call split_ss_gdem (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, glim_split, op%gdem_cycles, &
			                      op%gdem_steps, G, gnorm, lnphi = lnphi(:NC,:), Zf = Zf, label = label)
			endif
			if (infs == MF_THERMO) return
			if (gnorm >= glim_split) then
			  nphases = NF + count(solid_on(:NC))
			  if (any(solid_on(:NC))) nphases = NF + 1
			  step_max = 0.2_pr
			  if (nphases == 2) step_max = 0.5_pr
			  if (any(solid_on(:NC))) then
			    call split_newton (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, glim_split, op%newton_iter, &
			                       step_max, eps_trace, G, gnorm, solid_on(:NC), lnphi_s(:NC), beta_s(:NC), &
			                       lnphi = lnphi(:NC,:), Zf = Zf, label = label)
			    solid_on(:NC) = beta_s(:NC) > 0
			  else
			    call split_newton (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, glim_split, op%newton_iter, &
			                       step_max, eps_trace, G, gnorm, lnphi = lnphi(:NC,:), Zf = Zf, label = label)
			  endif
			endif
		endsubroutine split_phases

!		More iterations of the second-order split from the current phase set (a split that did not
!		converge). infs (out of the host).
		subroutine newton_more ()
			nphases = NF
			if (any(solid_on(:NC))) nphases = NF + 1
			step_max = 0.2_pr
			if (nphases == 2) step_max = 0.5_pr
			if (any(solid_on(:NC))) then
			  call split_newton (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, op%glim, 3*op%newton_iter, &
			                     step_max, eps_trace, G, gnorm, solid_on(:NC), lnphi_s(:NC), beta_s(:NC), &
			                     lnphi = lnphi(:NC,:), Zf = Zf, label = label)
			  solid_on(:NC) = beta_s(:NC) > 0
			else
			  call split_newton (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, op%glim, 3*op%newton_iter, &
			                     step_max, eps_trace, G, gnorm, lnphi = lnphi(:NC,:), Zf = Zf, label = label)
			endif
		endsubroutine newton_more

!		Convergence of the current phase set measured on the result: sum of (z_i dmu_ij)^2 of every
!		fluid phase and pure solid against the last fluid phase (amounts of a component in a phase
!		below 1e-15 excluded, as n_trace in phase_properties)
		real(pr) function dmu_norm ()
			integer  :: i1, j1
			real(pr) :: mu_ref
			dmu_norm = 0
			do i1 = 1, NC
			  if (.not. (y(i1,NF) > 0)) cycle
			  mu_ref = log(y(i1,NF)) + lnphi(i1,NF)
			  do j1 = 1, NF - 1
			    if (beta(j1)*y(i1,j1) >= 1E-15_pr) dmu_norm = dmu_norm + (z(i1)*(log(y(i1,j1)) + lnphi(i1,j1) - mu_ref))**2
			  enddo
			  if (solid_on(i1)) dmu_norm = dmu_norm + (z(i1)*(lnphi_s(i1) - mu_ref))**2
			enddo
		endfunction dmu_norm

!		The feed as the only phase (start without memory)
		subroutine feed_state ()
			NF = 1
			beta(1) = 1; y(:NC,1) = z(:NC); lnphi(:NC,1) = lnphi_z(:NC); Zf(1) = cZ_feed; label(1) = lab_feed
			d(:NC) = log(z(:NC)) + lnphi_z(:NC)
			solid_on = .false.; beta_s = 0
			G = 0; G_prev = 0; gnorm = 0
		endsubroutine feed_state

!		Two fluid phases with the same composition are one phase (e.g. a phase added with
!		amount 1e-16 that the split did not move: GC3 printed such pairs as two phases); and a
!		fluid phase with beta < 1e-12 has vanished (a phase added with 1e-16 that the split did
!		not move: the convergence norm ignores amounts below 1e-15, so the split ends
!		"converged" with it, and such dead phases accumulated cycle after cycle up to NFLM)
		subroutine merge_identical ()
			integer :: j1, j2
			do j1 = NF, 1, -1
			  if (NF <= 1) exit
			  if (beta(j1) >= 1E-12_pr) cycle
			  beta(j1:NF-1) = beta(j1+1:NF); y(:NC,j1:NF-1) = y(:NC,j1+1:NF)
			  lnphi(:NC,j1:NF-1) = lnphi(:NC,j1+1:NF); Zf(j1:NF-1) = Zf(j1+1:NF); label(j1:NF-1) = label(j1+1:NF)
			  NF = NF - 1
			enddo
			do j1 = NF - 1, 1, -1
			  do j2 = NF, j1 + 1, -1
			    if (maxval(abs(y(:NC,j1) - y(:NC,j2))) < 1E-8_pr) then
			      beta(j1) = beta(j1) + beta(j2)
			      beta(j2:NF-1) = beta(j2+1:NF); y(:NC,j2:NF-1) = y(:NC,j2+1:NF)
			      lnphi(:NC,j2:NF-1) = lnphi(:NC,j2+1:NF); Zf(j2:NF-1) = Zf(j2+1:NF); label(j2:NF-1) = label(j2+1:NF)
			      NF = NF - 1
			    endif
			  enddo
			enddo
		endsubroutine merge_identical

		subroutine fill_result ()
			ps%NF = NF
			ps%kind = 0; ps%solid_of = 0; ps%beta = 0; ps%y = 0; ps%Z = 0; ps%lnphi = 0
			do k = 1, NF
			  ps%kind(k) = label(k)
			  ps%beta(k) = beta(k)
			  ps%y(:NC,k) = y(:NC,k)
			  ps%Z(k) = Zf(k)
			  ps%lnphi(:NC,k) = lnphi(:NC,k)
			enddo
			do i = 1, NC
			  if (.not. solid_on(i)) cycle
			  ps%NF = ps%NF + 1
			  k = ps%NF
			  ps%kind(k) = KIND_SOLID
			  ps%solid_of(k) = i
			  ps%beta(k) = beta_s(i)
			  ps%y(i,k) = 1
			  ps%lnphi(i,k) = lnphi_s(i)
			enddo
			ps%lnf(:NC) = d(:NC)
		endsubroutine fill_result

	endsubroutine flash_tp_multi_core

endmodule multiflash
