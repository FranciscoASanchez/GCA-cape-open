!===============================================================================
!  phase_split: phase split for a given set of phases (port of NTOPI and DSUB of GC3).
!
!  phase_properties (NTOPI): ln phi of every phase, Gibbs energy of the split, convergence
!    norm and new ln K-factors.
!  split_ss_gdem (DSUB): successive substitution on ln K, accelerated with the general
!    dominant eigenvalue method of order 2 (Crowe and Nishio 1975; Michelsen and Mollerup
!    2007, ch. 11 sec. 3: "about 3 acceleration cycles, each consisting of 5 successive
!    substitution steps", with a mandatory check of the decrease of G after each
!    extrapolation). Each substitution step is a multiphase Rachford-Rice (rr_multi) at
!    fixed fugacity coefficients followed by phase_properties.
!
!  split_newton (MURML + PHASN): second-order minimization of the Gibbs energy of the split
!    in theta_ij = n_ij/z_i with one dependent phase per component (Michelsen 1982b; book
!    ch. 11 sec. 4), with the modified Cholesky factorization of Gill and Murray.
!
!  Notation (book ch. 11): fluid phases j = 1..NF, the last one (NF) is the reference phase
!  of the K-factors, ln K_ij = ln phi_i,NF - ln phi_ij; y_ij mole fractions; beta_j amounts
!  per mol of feed; pure solids s with amounts beta_s and ln phi_ss = ln(f_S/P).
!
!  Difference with GC3 (same equilibrium, different path): the pure solids that may form are
!  candidates in every Rachford-Rice (book sec. 2), so a solid appears when its amount
!  becomes positive; GC3 added a solid phase only when NTOPI detected it near convergence
!  (norm < 1e-8) and then restarted DSUB.
!
!  Units: T [K], P [bar].
!===============================================================================
module phase_split

	use thermo_models,    only: pr, NCM, thermo_model, thermo_work, thermo_work_reset
	use fugacity,         only: lnphi_TP, lnphi_root
	use multiphase_types, only: NFLM, MF_OK, MF_NO_CONV, MF_THERMO
	use rr_multiphase,    only: rr_multi, rr_classic
	use linalg,           only: lu_factor, lu_solve, chol_modified, chol_solve
	implicit none

	private
	public :: phase_properties, split_ss_gdem, split_newton

	real(pr), parameter :: n_trace = 1E-15_pr       ! amounts below this are not in the norm (GC3)
	integer, parameter  :: NVM = NCM*NFLM           ! length of the vector of ln K (fluids + solids)

contains

!-------------------------------------------------------------------------------
!	Properties of the NF fluid phases (NTOPI).
!	G0 (in): sum_i z_i (ln z_i + ln phi_i(z)), Gibbs energy of the homogeneous feed (RT units).
!	beta(NF), y(NC,NF) (in): amounts and mole fractions; for an absent phase (beta = 0), y
!	  are the Rachford-Rice "mole fractions" (they are normalized to evaluate ln phi, which
!	  gives the K-factors of the absent phase for the next substitution step).
!	lnphi(NC,NF), Zf(NF), label(NF) (out): ln phi_ij, Z and label (-1, +1, 0) of each phase,
!	  each one with the root of lowest Gibbs energy (iTyp = 0), as GC3.
!	G (out): Gibbs energy of the split relative to the feed,
!	  G = sum_j beta_j sum_i y_ij (ln y_ij + ln phi_ij) + sum_s beta_s ln phi_ss - G0.
!	gnorm (out): sum over the present phases j < NF and components with n_ij >= 1e-15 of
!	  [z_i (mu_ij - mu_i,NF)]^2, mu_ij = ln y_ij + ln phi_ij (sum of squares, as GNORM of GC3);
!	  present solids contribute [z_s (ln phi_ss - mu_s,NF)]^2.
!	lnK(NC,NF-1) (out): ln K_ij = ln phi_i,NF - ln phi_ij.
!	ws(NF): work areas of the phases. info: MF_OK or MF_THERMO.
!	beta_s(NC), lnphi_s(NC) (optional, together): pure solids (beta_s > 0 present).
!	lnK_s(NC) (optional, out): ln phi_s,NF - ln phi_ss.
	subroutine phase_properties (model, NC, T, P, G0, NF, beta, y, lnphi, Zf, label, G, gnorm, lnK, ws, info, &
	                             z, beta_s, lnphi_s, lnK_s, root)

		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, NF
		real(pr), intent(in)              :: T, P, G0, beta(NF), y(NC,NF), z(NC)
		real(pr), intent(out)             :: lnphi(NC,NF), G, gnorm, lnK(NC,max(NF-1,1))
		real(pr), intent(inout)           :: Zf(NF)        ! (in: estimate of Z when root is followed)
		integer, intent(out)              :: label(NF), info
		type(thermo_work), intent(inout)  :: ws(NF)
		real(pr), intent(in), optional    :: beta_s(NC), lnphi_s(NC)
		real(pr), intent(out), optional   :: lnK_s(NC)
		integer, intent(inout), optional  :: root(NF)      ! roots followed (lnphi_root); absent: iTyp = 0

		integer  :: i, j, k, IC, lab(2)
		real(pr) :: w(NCM), mu(NCM,NFLM), Zr(2)

		info = MF_OK
		G = -G0
		gnorm = 0
		do j = 1, NF
		  w(:NC) = max(y(:NC,j), 0.0_pr)
		  w(:NC) = w(:NC)/sum(w(:NC))
		  if (present(root)) then
		    call lnphi_root (model, NC, T, P, w(:NC), root(j), Zf(j), lnphi(:,j), label(j), IC, work = ws(j))
		    if (IC /= 1 .and. IC /= -1) info = MF_THERMO
		  else
		    Zr = 0
		    call lnphi_TP (model, NC, T, P, w(:NC), 0, 0, Zr, lab, IC, lnphi(:,j), work = ws(j))
		    if (IC /= 1 .and. IC /= -1) info = MF_THERMO
		    k = 1 + (IC + 1)/2                  ! phase of lowest Gibbs energy
		    k = max(1, min(2, k))
		    Zf(j) = Zr(k); label(j) = lab(k)
		  endif
		  do i = 1, NC
		    mu(i,j) = 0
		    if (w(i) > 0) mu(i,j) = log(w(i)) + lnphi(i,j)
		    if (beta(j) > 0 .and. w(i) > 0) G = G + beta(j)*w(i)*mu(i,j)
		  enddo
		enddo
!		Norm of the chemical potential differences with the reference phase NF
		do j = 1, NF - 1
		  if (beta(j) <= 0) cycle
		  do i = 1, NC
		    if (beta(j)*y(i,j) >= n_trace) gnorm = gnorm + (z(i)*(mu(i,j) - mu(i,NF)))**2
		  enddo
		enddo
		if (present(beta_s)) then
		  do i = 1, NC
		    if (beta_s(i) > 0) then
		      G = G + beta_s(i)*lnphi_s(i)
		      if (beta_s(i) >= n_trace) gnorm = gnorm + (z(i)*(lnphi_s(i) - mu(i,NF)))**2
		    endif
		  enddo
		endif
		do j = 1, NF - 1
		  lnK(:NC,j) = lnphi(:NC,NF) - lnphi(:NC,j)
		enddo
		if (present(lnK_s)) lnK_s(:NC) = lnphi(:NC,NF) - lnphi_s(:NC)
	endsubroutine phase_properties

!-------------------------------------------------------------------------------
!	Successive substitution with GDEM acceleration (DSUB).
!	G0: see phase_properties. NF (inout): number of fluid phases (phases whose amount goes
!	  to zero are removed). beta(NFLM), y(NC,NFLM) (inout): initial estimate and result
!	  (the best one found: lowest G). info (out): MF_OK if gnorm < glim, MF_NO_CONV if not
!	  (the result is then the initial estimate for the second-order method), MF_THERMO.
!	glim: tolerance on gnorm (sum of squares; GC3 uses 1e-16). ncycles, nsteps: GDEM
!	  cycles and substitution steps per cycle (GC3: 4 and 5).
!	can_solid(NC), lnphi_s(NC) (optional, together): pure solids that may form;
!	  beta_s(NC) (optional, out): their amounts.
!	G, gnorm (out): Gibbs energy and norm of the result. nSS (optional, out): substitution steps.
!	lnphi(NC,NFLM), Zf(NFLM), label(NFLM) (optional, out): properties of the result.
	subroutine split_ss_gdem (model, NC, T, P, z, G0, NF, beta, y, info, glim, ncycles, nsteps, G, gnorm, &
	                          can_solid, lnphi_s, beta_s, nSS, lnphi, Zf, label)

		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, ncycles, nsteps
		real(pr), intent(in)              :: T, P, z(NC), G0, glim
		integer, intent(inout)            :: NF
		real(pr), intent(inout)           :: beta(NFLM), y(NC,NFLM)
		integer, intent(out)              :: info
		real(pr), intent(out)             :: G, gnorm
		logical, intent(in), optional     :: can_solid(NC)
		real(pr), intent(in), optional    :: lnphi_s(NC)
		real(pr), intent(out), optional   :: beta_s(NC)
		integer, intent(out), optional    :: nSS
		real(pr), intent(out), optional   :: lnphi(NC,NFLM), Zf(NFLM)
		integer, intent(out), optional    :: label(NFLM)

		type(thermo_work) :: ws(NFLM)
		integer  :: root_j(NFLM)                ! roots followed (lnphi_root)
		integer  :: root_prev(NFLM)
		logical  :: verified                    ! last evaluation done with the roots of lowest G
		logical  :: solids, cycle_done, restart
		integer  :: i, j, L, KK, iso, icor, nv, inf, piv(3), labj(NFLM), NF_best, steps
		real(pr) :: lnphi_j(NCM,NFLM), Zj(NFLM), lnK(NCM,NFLM), lnK_s(NCM), bs(NCM), lnphi_rr(NCM,NFLM)
		real(pr) :: Gmin, gnorm_best, beta_best(NFLM), y_best(NCM,NFLM), bs_best(NCM)
		real(pr) :: beta_save(NFLM)
		real(pr) :: v_old(NVM)                  ! ln K used for the next substitution step
		real(pr) :: v_new(NVM)                  ! last ln K from substitution (before extrapolation)
		real(pr) :: v_cur(NVM)                  ! ln K from the current step
		real(pr) :: v_ext(NVM)                  ! GDEM extrapolate
		real(pr) :: dlast(NVM)                  ! last substitution step, v_cur - v_old
		real(pr) :: Wst(NVM,4)                  ! stored iterates for GDEM
		real(pr) :: Delta(NVM,3)                ! differences of successive iterates
		real(pr) :: Bm(3,3), c(3), smax, cpr, fac
		real(pr), parameter :: slim = 0.5_pr    ! maximum change of ln K by an extrapolation
		real(pr), parameter :: dG_tol = 1E-12_pr

		solids = present(can_solid) .and. present(lnphi_s)
		bs = 0
		root_j = 0
		verified = .false.
		steps = 0
		info = MF_NO_CONV

		do                                    ! restart point (after removing a phase)
!		  A single fluid phase is already the result, unless pure solids may form (then the
!		  solid amounts and the fluid composition are iterated as usual)
		  if (NF <= 1 .and. .not. solids) then
		    gnorm = 0
		    call evaluate (G, gnorm)
		    info = MF_OK
		    exit
		  endif
		  do j = 1, NF
		    call thermo_work_reset (ws(j))
		  enddo
		  root_j = 0
		  nv = NC*(NF - 1)
		  if (solids) nv = nv + NC
		  call evaluate (G, gnorm)
		  if (info == MF_THERMO) exit
		  call pack_lnK (v_old)
		  v_new(:nv) = v_old(:nv)
		  Gmin = G
		  call save_best ()
!		  No convergence test here (as DSUB): a phase just added has beta ~ 1e-16, its amounts
!		  are below n_trace and the norm of the initial state is zero
		  restart = .false.
		  do L = 1, ncycles
		    iso = 0
		    icor = 0
		    cycle_done = .false.
		    do while (.not. cycle_done)       ! repeated if the extrapolation increased G
		      iso = iso + 1
		      cycle_done = .true.
		      do KK = 1, nsteps
		        beta_save(:NF) = beta(:NF)
		        call substitution_step (v_old)
		        call evaluate (G, gnorm)
		        if (info == MF_THERMO) then
		          call finish ()
		          return
		        endif
		        call pack_lnK (v_cur)
		        if (KK == 1 .and. G > Gmin + dG_tol) then
!		          The extrapolation increased G: back off towards the last substitution result
		          beta(:NF) = beta_save(:NF)
		          if (iso > 2 .or. L == ncycles) then
		            v_old(:nv) = v_new(:nv)
		          else
		            v_old(:nv) = (v_new(:nv) + v_old(:nv))/2
		          endif
		          icor = icor + 1
		          if (L == ncycles .or. icor > 4) exit   ! cycle finished without extrapolation
		          cycle_done = .false.
		          exit
		        endif
		        if (G <= Gmin + dG_tol) then
		          Gmin = G
		          call save_best ()
		          if (remove_phases()) then
		            restart = .true.
		            exit
		          endif
		          if (gnorm < glim) then
!		            Converged with the followed roots: verified with the roots of lowest G (a
!		            followed root may have become metastable); if one changed, iterate on
		            root_prev(:NF) = root_j(:NF)
		            root_j = 0
		            call evaluate (G, gnorm)
		            if (info == MF_THERMO) then
		              call finish ()
		              return
		            endif
		            if (all(root_j(:NF) == root_prev(:NF))) then
		              info = MF_OK
		              call finish ()
		              return
		            endif
		            call pack_lnK (v_cur)
		            Gmin = G
		            call save_best ()
		          endif
		          if (L == ncycles) exit
		        endif
!		        Store the result of the substitution step
		        if (KK >= 2) Wst(:nv,KK-1) = v_cur(:nv)
		        dlast(:nv) = v_cur(:nv) - v_old(:nv)
		        v_old(:nv) = v_cur(:nv)
		      enddo
		      if (restart) exit
		    enddo
		    if (restart) exit
		    if (KK <= nsteps .or. L == ncycles) cycle  ! cycle not completed: no extrapolation
!		    GDEM extrapolation of order 2 with the last 4 iterates
		    do j = 1, 3
		      Delta(:nv,j) = Wst(:nv,j+1) - Wst(:nv,j)
		    enddo
		    do j = 1, 3
		      do i = 1, 3
		        Bm(i,j) = dot_product(Delta(:nv,i), Delta(:nv,j))
		      enddo
		    enddo
		    if (Bm(3,3) < 1E-20_pr) exit       ! converged (danger of underflow)
		    Bm(3,:) = 0; Bm(3,3) = 1
		    c = (/ 0.0_pr, 0.0_pr, 1.0_pr /)
		    call lu_factor (3, Bm, piv, inf)
		    call lu_solve (3, Bm, piv, c)
		    v_new(:nv) = v_old(:nv)
		    v_ext(:nv) = (c(1)*Wst(:nv,2) + c(2)*Wst(:nv,3) + c(3)*Wst(:nv,4))/sum(c)
!		    Safeguards: limited change, and in the direction of the last substitution step
		    smax = max(slim, maxval(abs(v_ext(:nv) - v_new(:nv))))
		    cpr = dot_product(v_ext(:nv) - v_new(:nv), dlast(:nv))
		    if (cpr > 0 .and. smax <= slim) then
		      v_old(:nv) = v_ext(:nv)
		    else
		      fac = slim/smax
		      if (cpr < 0) fac = -fac
		      v_old(:nv) = v_new(:nv) + fac*(v_ext(:nv) - v_new(:nv))
		    endif
		  enddo
		  if (.not. restart) then
		    call restore_best ()
		    exit
		  endif
		enddo
		call finish ()

	contains

!		Optional outputs; properties re-evaluated at the returned (best) state
		subroutine finish ()
			real(pr) :: Gtmp, gtmp_norm
			if (present(nSS)) nSS = steps
			if (present(beta_s)) beta_s(:NC) = bs(:NC)
			if (present(lnphi) .or. present(Zf) .or. present(label)) then
			  if (.not. verified) then
			    root_j = 0                          ! final evaluation: roots of lowest G
			    call evaluate (Gtmp, gtmp_norm)
			  endif
			  if (present(lnphi)) lnphi(:NC,:NF) = lnphi_j(:NC,:NF)
			  if (present(Zf)) Zf(:NF) = Zj(:NF)
			  if (present(label)) label(:NF) = labj(:NF)
			endif
		endsubroutine finish

!		Properties of the current phases
		subroutine evaluate (Gout, gn)
			real(pr), intent(out) :: Gout, gn
			verified = all(root_j(:NF) == 0)
			if (solids) then
			  call phase_properties (model, NC, T, P, G0, NF, beta(:NF), y(:,:NF), lnphi_j(:NC,:NF), Zj(:NF), &
			                         labj(:NF), Gout, gn, lnK(:NC,:max(NF-1,1)), ws(:NF), inf, z, bs(:NC), lnphi_s, lnK_s(:NC), &
			                         root = root_j(:NF))
			else
			  call phase_properties (model, NC, T, P, G0, NF, beta(:NF), y(:,:NF), lnphi_j(:NC,:NF), Zj(:NF), &
			                         labj(:NF), Gout, gn, lnK(:NC,:max(NF-1,1)), ws(:NF), inf, z, root = root_j(:NF))
			endif
			if (inf /= MF_OK) info = MF_THERMO
		endsubroutine evaluate

!		One substitution step: Rachford-Rice with the K-factors v (ln phi relative to phase NF)
		subroutine substitution_step (v)
			real(pr), intent(in) :: v(NVM)
			integer  :: jj
			real(pr) :: b1
			do jj = 1, NF - 1
			  lnphi_rr(:NC,jj) = -v((jj-1)*NC+1:jj*NC)
			enddo
			lnphi_rr(:NC,NF) = 0
			if (solids) then
			  call rr_multi (NC, NF, z, lnphi_rr(:NC,:NF), beta(:NF), y(:,:NF), inf, can_solid, &
			                 -v((NF-1)*NC+1:NF*NC), bs(:NC))
			elseif (NF == 2) then
!			  Two fluid phases without solids: classic Rachford-Rice (same result, cheaper)
			  b1 = beta(1)/max(beta(1) + beta(2), tiny(1.0_pr))
			  call rr_classic (NC, z, v(:NC), b1, y(:NC,2), y(:NC,1), inf, beta_x = beta(2))
			  beta(1) = b1
			else
			  call rr_multi (NC, NF, z, lnphi_rr(:NC,:NF), beta(:NF), y(:,:NF), inf)
			endif
			steps = steps + 1
		endsubroutine substitution_step

		subroutine pack_lnK (v)
			real(pr), intent(out) :: v(NVM)
			integer :: jj
			do jj = 1, NF - 1
			  v((jj-1)*NC+1:jj*NC) = lnK(:NC,jj)
			enddo
			if (solids) v((NF-1)*NC+1:NF*NC) = lnK_s(:NC)
		endsubroutine pack_lnK

		subroutine save_best ()
			NF_best = NF; gnorm_best = gnorm
			beta_best(:NF) = beta(:NF); y_best(:NC,:NF) = y(:NC,:NF); bs_best(:NC) = bs(:NC)
		endsubroutine save_best

		subroutine restore_best ()
			NF = NF_best; G = Gmin; gnorm = gnorm_best
			verified = .false.
			beta(:NF) = beta_best(:NF); y(:NC,:NF) = y_best(:NC,:NF); bs(:NC) = bs_best(:NC)
		endsubroutine restore_best

!		Removes the fluid phases whose amount is zero; .true. if any was removed
		logical function remove_phases ()
			integer :: jj, kk
			remove_phases = .false.
			kk = 0
			do jj = 1, NF
			  if (beta(jj) > 0) then
			    kk = kk + 1
			    beta(kk) = beta(jj); y(:NC,kk) = y(:NC,jj)
			  endif
			enddo
			if (kk < NF .and. kk >= 1) then
			  NF = kk
			  remove_phases = .true.
			endif
		endfunction remove_phases

	endsubroutine split_ss_gdem

!-------------------------------------------------------------------------------
!	Second-order minimization of the Gibbs energy of the split (PHASN + MURML of GC3).
!
!	Variables (Michelsen 1982b; book ch. 11 sec. 4, eqs. 31-32): theta_ij = n_ij/z_i, the
!	fraction of component i that goes to phase j. For each component, the phase with the
!	largest theta_ij is dependent (theta_iM = 1 - sum of the others): this avoids obtaining a
!	small amount as the difference of large ones (round-off) and the 1/n_iF terms that make
!	the Hessian ill-conditioned. The pure solids present form, as in GC3, one more "phase"
!	(the last one), in which theta_i = n_s,i/z_i for each solid component.
!	  G = sum_k sum_i n_ik mu_ik - G0,  mu_ik = ln y_ik + ln phi_ik (fluid), ln phi_ss (solid)
!	  dG/dtheta_ij = z_i (mu_ij - mu_iM)
!	  Hessian, from each fluid phase k: z_i z_j d2G/dn_ik dn_jk
!	      = z_i z_j [(n dln phi_i/dn_j - 1)/beta_k + delta_ij/n_ik], with the signs of the
!	      dependent variables (the pure solids do not contribute).
!	Trace components (mole fraction below eps_trace in a phase) are not variables in that
!	phase; after each step they are corrected with the K-factors of the previous evaluation.
!	With three or more phases, the two fluid phases whose energies are most alike (evaluated
!	with the composition of the smallest phase) are merged if that does not increase G.
!	Minimization (MURML): Newton with the modified Cholesky factorization (pivots >= 1e-7,
!	elements of L bounded); the same factorization is reused (up to 5 steps) if the gradient
!	decreased a lot and the predicted decrease was good; step limited to step_max in the
!	largest variable and divided by 3 until G decreases.
!
!	Differences with GC3: only fluid phases are candidates for merging (GC3 could merge a fluid
!	phase with the group of solids); the amounts used to classify the trace components are
!	those of the evaluated state (GC3 used those of the last evaluation, possibly a rejected
!	trial point); the result is the best state found (GC3 printed the last evaluated one).
!
!	G0: see phase_properties. NF (inout): fluid phases (one may be removed by merging).
!	beta(NFLM), y(NC,NFLM) (inout): fluid phases; result: the best state found (lowest G).
!	info (out): MF_OK (squared gradient norm below glim), MF_NO_CONV, MF_THERMO.
!	glim: tolerance on the sum of squares of the gradient of the active variables (GC3: 1e-16).
!	max_iter: Newton iterations (factorizations; GC3: 10). step_max: largest change of a
!	variable in one step (GC3: 0.5 with two phases, 0.2 with more, counting the solids).
!	eps_trace: mole fraction below which a component is a trace in a phase (GC3: 1e-4, or
!	1e-3 sqrt|tm| after a stability test whose minimization gave |tm| < 0.01).
!	G, g2 (out): Gibbs energy and squared gradient norm of the result.
!	solid_on(NC), lnphi_s(NC), beta_s(NC) (optional, together): pure solids that are part of
!	the split, their ln(f_S/P) and amounts (inout).
!	nIter (optional, out): Newton iterations. lnphi, Zf, label (optional, out): fluid phases of
!	the result.
	subroutine split_newton (model, NC, T, P, z, G0, NF, beta, y, info, glim, max_iter, step_max, eps_trace, G, g2, &
	                         solid_on, lnphi_s, beta_s, nIter, lnphi, Zf, label)

		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, max_iter
		real(pr), intent(in)              :: T, P, z(NC), G0, glim, step_max, eps_trace
		integer, intent(inout)            :: NF
		real(pr), intent(inout)           :: beta(NFLM), y(NC,NFLM)
		integer, intent(out)              :: info
		real(pr), intent(out)             :: G, g2
		logical, intent(in), optional     :: solid_on(NC)
		real(pr), intent(in), optional    :: lnphi_s(NC)
		real(pr), intent(inout), optional :: beta_s(NC)
		integer, intent(out), optional    :: nIter
		real(pr), intent(out), optional   :: lnphi(NC,NFLM), Zf(NFLM)
		integer, intent(out), optional    :: label(NFLM)

		integer, parameter  :: NPHM = NFLM + 1         ! fluid phases + the group of pure solids
		integer, parameter  :: NSLM = NCM*NFLM         ! slots of the vector of variables
		real(pr), parameter :: delta_piv = 1E-7_pr    ! smallest pivot of the modified Cholesky (DEL of MURML)
		real(pr), parameter :: dG_acc = 1E-10_pr      ! a G larger by less than this is accepted (MURML, PHASN)
		type(thermo_work) :: ws(NFLM)
		logical  :: solids, sol_on(NCM), converged, restart_iter
		integer  :: nph, isol, ng, nsl, i, j, it, nts, nact, nmod, jmin
		integer  :: ipos(NSLM)                         ! slots of the active variables
		integer  :: dep(NCM)                          ! dependent phase of each component
		integer  :: ncon(NCM,NPHM)                     ! 1 independent, 0 dependent, -1 trace (PHASN)
		integer  :: ival(NCM)                         ! 0 if the component has no variables
		integer  :: lab_ph(NPHM)
		integer  :: root_ph(NPHM)                     ! roots followed (lnphi_root)
		real(pr) :: theta(NCM,NPHM), theta_best(NCM,NPHM)
		real(pr) :: bph(NPHM)                          ! phase amounts per mol of feed
		real(pr) :: lnphi_ph(NCM,NPHM), Zph(NPHM)
		real(pr) :: mu_red(NCM,NPHM)                   ! mu_ik - ln z_i (TM of PHASN)
		real(pr) :: ener(NPHM)                         ! sum_i n_ik mu_red_ik
		real(pr) :: delen(NPHM)                        ! energy of each phase with the composition of the smallest one
		real(pr) :: xmin(NCM)                         ! composition of the smallest phase
		real(pr) :: Gbest, F, Fnew, dels, GNUL
		real(pr) :: xs(NSLM), x4(NSLM), grad(NSLM), s(NSLM)
		real(pr) :: E(NSLM), sa(NSLM)
!		The three matrices (115 KB each) on the heap: on the stack they made the routine take 0.5 MB of
!		the 1 MB of a thread of a simulator (all locals are on the stack in the library, see config.mk).
!		Allocated once per call (a few per flash).
		real(pr), allocatable :: Hs(:,:), A(:,:), L(:,:)
		real(pr) :: beta_max, smax, gp, dp, fac, alfa, ff, pred, calpre, gps, gnw, rg, sabs

		info = MF_OK
		allocate (Hs(NSLM,NSLM), A(NSLM,NSLM), L(NSLM,NSLM))
		Hs = 0; A = 0; L = 0
		solids = present(solid_on) .and. present(lnphi_s) .and. present(beta_s)
		sol_on = .false.
		if (solids) sol_on(:NC) = solid_on(:NC)
		solids = any(sol_on(:NC))
		nph = NF; isol = 0
		if (solids) then
		  nph = NF + 1; isol = nph
		endif
		GNUL = G0 - sum(z(:NC)*log(z(:NC)))         ! sum_i z_i ln phi_i(z) (GNUL of GC3)
		theta = 0
		do j = 1, NF
		  theta(:NC,j) = beta(j)*y(:NC,j)/z(:NC)
		  call thermo_work_reset (ws(j))
		enddo
		if (solids) then
		  do i = 1, NC
		    if (sol_on(i)) theta(i,isol) = beta_s(i)/z(i)
		  enddo
		endif
		dep = 1; ncon = 1; ival = 1; xmin = 0; nact = 0
		root_ph = 0; Zph = 0
		Gbest = huge(1.0_pr)
		it = 0
		converged = .false.
		gps = 0
!		Initial state (VBEST and GMIN of GC3 come from DSUB)
		call compute (.false., F)
		theta_best = theta
		Gbest = F
		if (nph < 2 .or. info == MF_THERMO) then
		  call finish ()
		  return
		endif
		do                                         ! Newton iterations (label 10 of MURML)
		  it = it + 1
		  call level2 (F)
		  if (info == MF_THERMO) exit
		  x4(:nsl) = xs(:nsl)
		  gps = sum(grad(ipos(:nact))**2)
		  if (gps < glim) then
		    converged = .true.
		    exit
		  endif
!		  Hessian of the active variables and its modified Cholesky factorization
		  beta_max = 0
		  do i = 1, nact
		    do j = 1, i
		      A(i,j) = Hs(ipos(i),ipos(j))
		      sabs = abs(A(i,j))
		      if (i == j) sabs = sabs*nact
		      beta_max = max(beta_max, sabs)
		    enddo
		  enddo
		  beta_max = sqrt(beta_max/nact)
		  call chol_modified (nact, A(:nact,:nact), beta_max, delta_piv, L(:nact,:nact), E(:nact), nmod)
		  nts = 0
		  restart_iter = .false.
		  do                                       ! steps with the same factorization (label 40)
		    nts = nts + 1
		    sa(:nact) = -grad(ipos(:nact))
		    call chol_solve (nact, L(:nact,:nact), sa(:nact))
		    s(:nsl) = 0
		    s(ipos(:nact)) = sa(:nact)
		    smax = maxval(abs(s(:nsl)))
		    gp = dot_product(s(:nsl), grad(:nsl))
		    dp = sum(sa(:nact)**2*E(:nact))
		    fac = 1
		    if (smax > step_max) fac = step_max/smax
		    alfa = 1
		    do                                     ! step reduction (label 70)
		      ff = alfa*fac
		      xs(:nsl) = x4(:nsl) + ff*s(:nsl)
!		      Reduction below 1e-4: change of sign; below 1e-5: accepted (as MURML)
		      if (abs(alfa) < 1E-4_pr) alfa = -alfa
		      if (abs(alfa) < 1E-5_pr) exit
		      call level1 (Fnew)
		      if (info == MF_THERMO) exit
		      dels = Fnew - F
		      if (dels < dG_acc) exit
		      if (nts > 1) then
		        restart_iter = .true.               ! no improvement with the old factorization
		        exit
		      endif
		      alfa = alfa/3
		    enddo
		    if (restart_iter .or. info == MF_THERMO) exit
!		    Predicted improvement (quadratic approximation)
		    pred = ff*gp - ff**2/2*(gp + dp)
		    calpre = dels/(pred + 1E-19_pr)
		    gnw = sum(grad(ipos(:nact))**2)
		    rg = gnw/gps
		    gps = gnw
		    if (gps < glim) then
		      converged = .true.
		      exit
		    endif
		    F = Fnew
		    x4(:nsl) = xs(:nsl)
		    if (nts >= 5) exit
!		    Repeat with the same factorization only if the results are sufficiently promising
		    if (.not. (rg < 0.02_pr .and. calpre > 0.3_pr)) exit
		  enddo
		  if (converged .or. info == MF_THERMO) exit
		  if (it >= max_iter .or. gps <= glim) exit
		enddo
		if (converged) info = MF_OK
		if (.not. converged .and. info /= MF_THERMO) info = MF_NO_CONV
		call finish ()

	contains

!		Slot (position in the vector of variables) of component i, column a
		integer function slot (ii, a)
			integer, intent(in) :: ii, a
			slot = ii + (a - 1)*NC
		endfunction slot

!		Phase represented by column a of component i: column dep(i) holds the last phase
		integer function phase_of (ii, a)
			integer, intent(in) :: ii, a
			phase_of = a
			if (a == dep(ii)) phase_of = nph
		endfunction phase_of

!		Evaluation with second derivatives (PHASN with IVAR = 2): from the best state,
!		identification of the dependent and trace variables, G, gradient, Hessian, and
!		merging of two phases if it does not increase G
		subroutine level2 (Fv)
			real(pr), intent(out) :: Fv
			integer  :: ii, k, a, jmax, kk
			logical  :: some_independent
			real(pr) :: smin, xm, xm1, thmax
			do                                       ! repeated after merging two phases
			  ng = nph - 1
			  nsl = NC*ng
			  theta(:NC,:nph) = theta_best(:NC,:nph)
			  jmin = 1; smin = 1
			  do k = 1, nph
			    if (bph(k) > smin) cycle
			    smin = bph(k); jmin = k
			  enddo
			  do ii = 1, NC
			    ival(ii) = 1
			    thmax = 0; xm1 = 0; jmax = 1
			    do k = 1, nph
			      xm = theta(ii,k)*z(ii)/max(bph(k), 1E-20_pr)      ! mole fraction in phase k
			      xm1 = max(xm1, xm)
			      ncon(ii,k) = 1
			      if (xm < eps_trace) ncon(ii,k) = -1
			      if (k == jmin) xmin(ii) = xm
			      if (theta(ii,k) >= thmax) then
			        thmax = theta(ii,k); jmax = k
			      endif
			    enddo
			    dep(ii) = jmax
			    ncon(ii,jmax) = 0
			    if (xm1 <= eps_trace) then             ! trace in every phase: no variables
			      ival(ii) = 0
			      ncon(ii,jmax) = -1
			      cycle
			    endif
			    some_independent = .false.
			    do k = 1, nph
			      if (ncon(ii,k) < 0 .and. theta(ii,k)*z(ii)/max(bph(jmax), 1E-20_pr) > eps_trace) ncon(ii,k) = 1
			      if (ncon(ii,k) > 0) some_independent = .true.
			    enddo
			    if (.not. some_independent) ival(ii) = 0
			  enddo
!			  Active variables, column by column
			  nact = 0
			  do a = 1, ng
			    do ii = 1, NC
			      if (ival(ii) == 0) cycle
			      if (ncon(ii,phase_of(ii,a)) < 0) cycle
			      nact = nact + 1
			      ipos(nact) = slot(ii,a)
			    enddo
			  enddo
			  if (nact == 0) then
			    nact = 1; ipos(1) = 1
			  endif
			  do a = 1, ng
			    do ii = 1, NC
			      xs(slot(ii,a)) = theta(ii,phase_of(ii,a))
			    enddo
			  enddo
			  call compute (.true., Fv)
			  if (info == MF_THERMO) return
			  if (.not. merged()) exit
			enddo
		endsubroutine level2

!		Evaluation after a step (PHASN with IVAR = 1): theta from the variables, dependent
!		variables by difference, trace components corrected with the old K-factors and phase
!		amounts, normalization; then G and gradient
		subroutine level1 (Fv)
			real(pr), intent(out) :: Fv
			integer  :: ii, k, iv
			logical  :: has_trace
			real(pr) :: th_new(NPHM), tm(NPHM), rsm, bfas, sfj, rest, slimt, ssum, lt(NPHM), lmax
			do ii = 1, NC
			  iv = dep(ii)
			  do k = 1, nph
			    if (k == iv) cycle
			    if (k == nph) then
			      th_new(k) = xs(slot(ii,iv))
			    else
			      th_new(k) = xs(slot(ii,k))
			    endif
			  enddo
			  has_trace = any(ncon(ii,:nph) == -1)
			  rsm = 1
			  if (has_trace) then
			    bfas = bph(iv)
			    if (iv == isol) bfas = theta(ii,isol)*z(ii)
			    rsm = 0
			    do k = 1, nph
			      if (k == iv) then
			        tm(k) = 1
			      elseif (k == isol .and. .not. sol_on(ii)) then
			        tm(k) = 0
			      else
			        sfj = bph(k)
			        if (k == isol) sfj = theta(ii,k)            ! as PHASN (XVL, not XVL*z)
!			        ln of the factor (no upper limit in PHASN: a trace of a heavy compound in liquid CO2
!			        at 160 K had ln phi differences above 700, exp overflowed and the flash ended with
!			        NaN and info = 0); beyond exp(600), the logarithms are used below
			        lt(k) = -huge(1.0_pr)
			        if (sfj > 0) lt(k) = log(sfj/max(bfas, 1E-300_pr)) + max(lnphi_ph(ii,iv) - lnphi_ph(ii,k), -80.0_pr)
			        if (lt(k) <= 600) then
			          tm(k) = sfj/max(bfas, 1E-300_pr)*exp(max(lnphi_ph(ii,iv) - lnphi_ph(ii,k), -80.0_pr))
			        else
			          tm(k) = huge(1.0_pr)
			        endif
			      endif
			      if (tm(k) < huge(1.0_pr)) rsm = rsm + tm(k)
			    enddo
!			    Factors beyond exp(600): the same ratios tm(k)/rsm from the logarithms, shifted by the
!			    largest one
			    if (any(tm(:nph) == huge(1.0_pr))) then
			      do k = 1, nph
			        if (k == iv) then
			          lt(k) = 0
			        elseif (k == isol .and. .not. sol_on(ii)) then
			          lt(k) = -huge(1.0_pr)
			        endif
			      enddo
			      lmax = maxval(lt(:nph))
			      rsm = 0
			      do k = 1, nph
			        tm(k) = 0
			        if (lt(k) > -huge(1.0_pr)) tm(k) = exp(max(lt(k) - lmax, -700.0_pr))
			        rsm = rsm + tm(k)
			      enddo
			    endif
			  endif
			  rest = 1
			  do k = 1, nph
			    if (k == iv) cycle
			    theta(ii,k) = th_new(k)
			    if (theta(ii,k) /= 0 .and. ncon(ii,k) == -1) theta(ii,k) = tm(k)/rsm
			    rest = rest - theta(ii,k)
			  enddo
			  theta(ii,iv) = rest
			  ssum = 0
			  do k = 1, nph
			    slimt = 1E-8_pr
			    if (k == isol) slimt = 0
			    if (theta(ii,k) < 0) theta(ii,k) = slimt
			    ssum = ssum + theta(ii,k)
			  enddo
			  theta(ii,:nph) = theta(ii,:nph)/ssum
			enddo
			do k = 1, ng
			  do ii = 1, NC
			    xs(slot(ii,k)) = theta(ii,phase_of(ii,k))
			  enddo
			enddo
			call compute (.false., Fv)
		endsubroutine level1

!		G, gradient and (hess = .true.) Hessian and energies of the phases at the current theta;
!		the best state is updated if G does not increase by more than dG_acc
		subroutine compute (hess, Fv)
			logical, intent(in)   :: hess
			real(pr), intent(out) :: Fv
			integer  :: ii, jj, k, a, ai1, ai2, aj1, aj2, a1, a2, IC, lab(2), kr
			real(pr) :: Xk(NCM), w(NCM), Phi(NCM,NCM), Sk(NCM,NCM), Zr(2), sgn
			Fv = -GNUL
			if (nact > 0) then
			  grad(:NC*(nph-1)) = 0
			  if (hess) Hs(:NC*(nph-1),:NC*(nph-1)) = 0
			endif
			do k = 1, nph
			  Xk(:NC) = theta(:NC,k)*z(:NC)
			  bph(k) = sum(Xk(:NC))
			  if (k == isol) then
			    do ii = 1, NC
			      if (sol_on(ii)) then
			        lnphi_ph(ii,k) = lnphi_s(ii)
			        mu_red(ii,k) = lnphi_s(ii) - log(z(ii))
			      else
			        lnphi_ph(ii,k) = 100
			        mu_red(ii,k) = -log(z(ii))
			      endif
			    enddo
			  else
			    w(:NC) = Xk(:NC)/bph(k)
!			    Root followed (lnphi_root): full evaluation (root of lowest G) with the Hessian,
!			    once per Newton iteration; the followed root in the step reduction
			    if (hess) then
			      root_ph(k) = 0
			      call lnphi_root (model, NC, T, P, w(:NC), root_ph(k), Zph(k), lnphi_ph(:NC,k), lab_ph(k), IC, &
			                       dlnphi_dn = Phi(:NC,:NC), work = ws(k))
			    else
			      call lnphi_root (model, NC, T, P, w(:NC), root_ph(k), Zph(k), lnphi_ph(:NC,k), lab_ph(k), IC, work = ws(k))
			    endif
			    if (IC /= 1 .and. IC /= -1) info = MF_THERMO
			    mu_red(:NC,k) = lnphi_ph(:NC,k) + log(max(theta(:NC,k), 1E-300_pr)/bph(k))
			  endif
			  if (hess) delen(k) = sum(xmin(:NC)*mu_red(:NC,k))
			  ener(k) = sum(Xk(:NC)*mu_red(:NC,k))
			  Fv = Fv + ener(k)
			  if (nact == 0) cycle                     ! initial evaluation: only G
!			  Gradient: z_i (mu_ik - mu_i,dep)
			  do ii = 1, NC
			    if (k == dep(ii)) then
			      do a = 1, nph - 1
			        grad(slot(ii,a)) = grad(slot(ii,a)) - mu_red(ii,k)*z(ii)
			      enddo
			    else
			      a = k
			      if (k == nph) a = dep(ii)
			      grad(slot(ii,a)) = grad(slot(ii,a)) + mu_red(ii,k)*z(ii)
			    endif
			  enddo
!			  Hessian (fluid phases only)
			  if (.not. hess .or. k == isol) cycle
			  do ii = 1, NC
			    do jj = 1, NC
			      Sk(ii,jj) = z(ii)/bph(k)*(Phi(ii,jj) - 1)*z(jj)
			    enddo
			    Sk(ii,ii) = Sk(ii,ii) + z(ii)/max(theta(ii,k), 1E-300_pr)
			  enddo
			  do ii = 1, NC
			    do jj = 1, NC
			      sgn = 1
			      ai1 = k; if (k == nph) ai1 = dep(ii)
			      ai2 = ai1
			      if (dep(ii) == k) then
			        sgn = -sgn; ai1 = 1; ai2 = nph - 1
			      endif
			      aj1 = k; if (k == nph) aj1 = dep(jj)
			      aj2 = aj1
			      if (dep(jj) == k) then
			        sgn = -sgn; aj1 = 1; aj2 = nph - 1
			      endif
			      do a1 = ai1, ai2
			        do a2 = aj1, aj2
			          Hs(slot(ii,a1),slot(jj,a2)) = Hs(slot(ii,a1),slot(jj,a2)) + sgn*Sk(ii,jj)
			        enddo
			      enddo
			    enddo
			  enddo
			enddo
			if (Fv <= Gbest + dG_acc) then
			  Gbest = Fv
			  theta_best(:NC,:nph) = theta(:NC,:nph)
			endif
		endsubroutine compute

!		Merging of two fluid phases (end of PHASN): the phase most alike the smallest one
!		(energies with the composition of the smallest phase) is merged with it if G does
!		not increase by more than 1e-10. .true. if the phases were merged.
		logical function merged ()
			integer  :: ii, k, kk, jj, j2, IC, lab(2)
			real(pr) :: dmin, delt, Xm(NCM), sft, lnphi_m(NCM), Zr(2), engo
			type(thermo_work) :: wm
			merged = .false.
			if (nph <= 2 .or. NF < 2 .or. jmin == isol) return
			dmin = 1; kk = 0
			do k = 1, nph
			  if (k == jmin .or. k == isol) cycle
			  delt = delen(k) - delen(jmin)
			  if (delt > dmin) cycle
			  kk = k; dmin = delt
			enddo
			if (kk == 0) return
			Xm(:NC) = z(:NC)*(theta(:NC,jmin) + theta(:NC,kk))
			sft = bph(jmin) + bph(kk)
			call thermo_work_reset (wm)
			Zr = 0
			call lnphi_TP (model, NC, T, P, Xm(:NC)/sum(Xm(:NC)), 0, 0, Zr, lab, IC, lnphi_m(:NC), work = wm)
			engo = ener(jmin) + ener(kk)
			do ii = 1, NC
			  engo = engo - Xm(ii)*(lnphi_m(ii) + log(Xm(ii)/sft/z(ii)))
			enddo
			if (engo < -dG_acc) return
!			Merge: the lower index keeps the sum; the last fluid phase takes the place of the other
			jj = max(jmin, kk); j2 = min(jmin, kk)
			theta(:NC,j2) = theta(:NC,j2) + theta(:NC,jj)
			bph(j2) = bph(j2) + bph(jj)
			theta(:NC,jj) = theta(:NC,NF); bph(jj) = bph(NF)
			call thermo_work_reset (ws(j2)); call thermo_work_reset (ws(jj))
			root_ph = 0
			if (solids) then
			  theta(:NC,NF) = theta(:NC,isol); bph(NF) = bph(isol)
			  theta(:NC,isol) = 0
			  isol = NF
			endif
			NF = NF - 1
			nph = nph - 1
			theta_best(:NC,:nph) = theta(:NC,:nph)
			merged = .true.
		endfunction merged

!		Result: the best state, with its properties. The trace components are not variables
!		and the convergence test does not see them (their gradient has the factor z_i y_ik);
!		their amounts in the phases where they are traces are refined by successive
!		substitution with the current fugacity coefficients (equal fugacity with the dependent
!		phase), so that the equality of fugacities holds also for them.
		subroutine finish ()
			integer  :: k, ii, iv, pass
			real(pr) :: Gtmp, change, th_old, ssum
			theta(:NC,:nph) = theta_best(:NC,:nph)
			nact = 0
			root_ph = 0                           ! final evaluation: roots of lowest G
			call compute (.false., Gtmp)
			if (info == MF_OK .and. nph >= 2) then
			  do pass = 1, 10
			    change = 0
			    do ii = 1, NC
			      iv = maxloc(theta(ii,:nph), 1)              ! dependent phase: largest amount
			      if (iv == isol) cycle
			      do k = 1, nph
			        if (k == iv .or. k == isol) cycle
			        if (theta(ii,k)*z(ii)/bph(k) >= eps_trace) cycle   ! not a trace in phase k
			        th_old = theta(ii,k)
			        theta(ii,k) = theta(ii,iv)*bph(k)/bph(iv)*exp(lnphi_ph(ii,iv) - lnphi_ph(ii,k))
			        change = max(change, abs(theta(ii,k) - th_old)/max(theta(ii,k), 1E-300_pr))
			      enddo
			      ssum = sum(theta(ii,:nph))
			      theta(ii,:nph) = theta(ii,:nph)/ssum
			    enddo
			    call compute (.false., Gtmp)
			    if (change < 1E-12_pr) exit
			  enddo
			endif
			G = Gtmp
			g2 = gps
			do k = 1, NF
			  beta(k) = bph(k)
			  y(:NC,k) = theta(:NC,k)*z(:NC)/bph(k)
			enddo
			if (solids) beta_s(:NC) = theta(:NC,isol)*z(:NC)
			if (present(nIter)) nIter = it
			if (present(lnphi)) lnphi(:NC,:NF) = lnphi_ph(:NC,:NF)
			if (present(Zf)) Zf(:NF) = Zph(:NF)
			if (present(label)) label(:NF) = lab_ph(:NF)
		endsubroutine finish

	endsubroutine split_newton

endmodule phase_split
