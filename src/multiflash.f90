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

	use thermo_models,    only: pr, NCM, thermo_model, thermo_work, thermo_work_reset
	use fugacity,         only: lnphi_TP
	use multiphase_types, only: NFLM, KIND_SOLID, solid_data, phase_set, multiflash_options, trial_state, &
	                            MF_OK, MF_CYCLE, MF_THERMO, MF_MAX_PHASES, MF_BAD_INPUT
	use pure_solids,      only: pure_solid_lnphi
	use phase_split,      only: split_ss_gdem, split_newton
	use stability,        only: stability_test
	implicit none

	private
	public :: flash_tp_multi

	integer, parameter :: NREJ = 10                 ! trial compositions remembered (cycle protection)

contains

!-------------------------------------------------------------------------------
!	z_feed(NC): feed (normalized here; a zero amount is replaced by 1e-20, as GC3).
!	ps (out): phase set of the result: fluid phases first, then one phase per pure solid.
!	info (out): MF_OK, MF_BAD_INPUT (a negative amount, or all zero: ps%NF = 0), MF_CYCLE (cycle limit, or a vanished phase proposed again: ps is the
!	  current phase set), MF_MAX_PHASES (a new phase would exceed NFLM: ps is the current
!	  phase set, not stable), MF_THERMO; a split not converged does not stop the calculation
!	  (as GC3), the stability test of the next cycle decides.
!	opts (optional): options (defaults of multiflash_options). sol (optional): pure-solid data.
!	nCycles (optional, out): stability tests performed.
	subroutine flash_tp_multi (model, NC, T, P, z_feed, ps, info, opts, sol, nCycles)

		type(thermo_model), intent(inout)              :: model
		integer, intent(in)                            :: NC
		real(pr), intent(in)                           :: T, P, z_feed(NC)
		type(phase_set), intent(out)                   :: ps
		integer, intent(out)                           :: info
		type(multiflash_options), intent(in), optional :: opts
		type(solid_data), intent(in), optional         :: sol
		integer, intent(out), optional                 :: nCycles

		type(multiflash_options) :: op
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

		if (present(opts)) op = opts
		info = MF_OK
		if (any(z_feed(:NC) < 0) .or. sum(z_feed(:NC)) <= 0) then
		  info = MF_BAD_INPUT
		  ps%NF = 0
		  return
		endif
		z(:NC) = z_feed(:NC) + 1E-20_pr         ! zero mole fraction not permitted (log terms)
		z(:NC) = z(:NC)/sum(z(:NC))
!		Feed: one phase, root of lowest Gibbs energy
		call thermo_work_reset (wsf)
		Zr = 0
		call lnphi_TP (model, NC, T, P, z(:NC), 0, 0, Zr, lab, IC, lnphi_z(:NC), work = wsf)
		kr = max(1, min(2, 1 + (IC + 1)/2))
		NF = 1
		beta(1) = 1; y(:NC,1) = z(:NC); lnphi(:NC,1) = lnphi_z(:NC); Zf(1) = Zr(kr); label(1) = lab(kr)
		d(:NC) = log(z(:NC)) + lnphi_z(:NC)     ! d(i) as in p. 232 of the book
		G0 = sum(z(:NC)*d(:NC))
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
		ts%status = 0; ts%lnW = 0; ts%U_old = 0
		ts%try_pure(:NC) = op%pure_trials
		ts%reinit_pure = op%reinit_pure_trials
		ts%multistart = op%reinit_pure_trials
!		A component absent from the feed (zero amount, replaced by 1e-20) cannot form a phase of its
!		own: its pure trial phase only finds the supersaturation of that artificial trace (e.g. a
!		heavy compound with a solubility of 1e-21 in a vapour), a phase with beta ~ 1e-21 that is
!		removed and proposed again, cycle after cycle (NOTRY of GC3)
		where (z_feed(:NC) <= 0) ts%try_pure(:NC) = .false.
		n_rejected = 0
		G_prev = 0
		eps_trace = 1E-4_pr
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
		  if (.not. unstable) exit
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
		  if (solids) then
		    call split_ss_gdem (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, op%glim, op%gdem_cycles, &
		                        op%gdem_steps, G, gnorm, can_solid(:NC), lnphi_s(:NC), beta_s(:NC), &
		                        lnphi = lnphi(:NC,:), Zf = Zf, label = label)
		    solid_on(:NC) = beta_s(:NC) > 0
		  else
		    call split_ss_gdem (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, op%glim, op%gdem_cycles, &
		                        op%gdem_steps, G, gnorm, lnphi = lnphi(:NC,:), Zf = Zf, label = label)
		  endif
		  if (infs == MF_THERMO) then
		    info = MF_THERMO
		    exit
		  endif
		  if (gnorm >= op%glim) then
		    nphases = NF + count(solid_on(:NC))
		    if (any(solid_on(:NC))) nphases = NF + 1
		    step_max = 0.2_pr
		    if (nphases == 2) step_max = 0.5_pr
		    if (any(solid_on(:NC))) then
		      call split_newton (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, op%glim, op%newton_iter, &
		                         step_max, eps_trace, G, gnorm, solid_on(:NC), lnphi_s(:NC), beta_s(:NC), &
		                         lnphi = lnphi(:NC,:), Zf = Zf, label = label)
		      solid_on(:NC) = beta_s(:NC) > 0
		    else
		      call split_newton (model, NC, T, P, z(:NC), G0, NF, beta, y(:NC,:), infs, op%glim, op%newton_iter, &
		                         step_max, eps_trace, G, gnorm, lnphi = lnphi(:NC,:), Zf = Zf, label = label)
		    endif
		    if (infs == MF_THERMO) then
		      info = MF_THERMO
		      exit
		    endif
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
		  elseif (kind_new == 2 .and. .not. solid_on(solid_new)) then
		    solid_rejected(solid_new) = .true.
		  endif
!		  Fugacities of the equilibrium: those of the last fluid phase (OUT of GC3)
		  d(:NC) = log(y(:NC,NF)) + lnphi(:NC,NF)
		  G_prev = min(G_prev, G)
		enddo
		call fill_result ()

	contains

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

	endsubroutine flash_tp_multi

endmodule multiflash
