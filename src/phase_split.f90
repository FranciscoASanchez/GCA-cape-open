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
	use fugacity,         only: lnphi_TP
	use multiphase_types, only: NFLM, MF_OK, MF_NO_CONV, MF_THERMO
	use rr_multiphase,    only: rr_multi
	use linalg,           only: lu_factor, lu_solve
	implicit none

	private
	public :: phase_properties, split_ss_gdem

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
	                             z, beta_s, lnphi_s, lnK_s)

		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, NF
		real(pr), intent(in)              :: T, P, G0, beta(NF), y(NC,NF), z(NC)
		real(pr), intent(out)             :: lnphi(NC,NF), Zf(NF), G, gnorm, lnK(NC,max(NF-1,1))
		integer, intent(out)              :: label(NF), info
		type(thermo_work), intent(inout)  :: ws(NF)
		real(pr), intent(in), optional    :: beta_s(NC), lnphi_s(NC)
		real(pr), intent(out), optional   :: lnK_s(NC)

		integer  :: i, j, k, IC, lab(2)
		real(pr) :: w(NCM), mu(NCM,NFLM), Zr(2)

		info = MF_OK
		G = -G0
		gnorm = 0
		do j = 1, NF
		  w(:NC) = max(y(:NC,j), 0.0_pr)
		  w(:NC) = w(:NC)/sum(w(:NC))
		  Zr = 0
		  call lnphi_TP (model, NC, T, P, w(:NC), 0, 0, Zr, lab, IC, lnphi(:,j), work = ws(j))
		  if (IC /= 1 .and. IC /= -1) info = MF_THERMO
		  k = 1 + (IC + 1)/2                    ! phase of lowest Gibbs energy
		  k = max(1, min(2, k))
		  Zf(j) = Zr(k); label(j) = lab(k)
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
		            info = MF_OK
		            call restore_best ()
		            call finish ()
		            return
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
			  call evaluate (Gtmp, gtmp_norm)
			  if (present(lnphi)) lnphi(:NC,:NF) = lnphi_j(:NC,:NF)
			  if (present(Zf)) Zf(:NF) = Zj(:NF)
			  if (present(label)) label(:NF) = labj(:NF)
			endif
		endsubroutine finish

!		Properties of the current phases
		subroutine evaluate (Gout, gn)
			real(pr), intent(out) :: Gout, gn
			if (solids) then
			  call phase_properties (model, NC, T, P, G0, NF, beta(:NF), y(:,:NF), lnphi_j(:NC,:NF), Zj(:NF), &
			                         labj(:NF), Gout, gn, lnK(:NC,:max(NF-1,1)), ws(:NF), inf, z, bs(:NC), lnphi_s, lnK_s(:NC))
			else
			  call phase_properties (model, NC, T, P, G0, NF, beta(:NF), y(:,:NF), lnphi_j(:NC,:NF), Zj(:NF), &
			                         labj(:NF), Gout, gn, lnK(:NC,:max(NF-1,1)), ws(:NF), inf, z)
			endif
			if (inf /= MF_OK) info = MF_THERMO
		endsubroutine evaluate

!		One substitution step: Rachford-Rice with the K-factors v (ln phi relative to phase NF)
		subroutine substitution_step (v)
			real(pr), intent(in) :: v(NVM)
			integer :: jj
			do jj = 1, NF - 1
			  lnphi_rr(:NC,jj) = -v((jj-1)*NC+1:jj*NC)
			enddo
			lnphi_rr(:NC,NF) = 0
			if (solids) then
			  call rr_multi (NC, NF, z, lnphi_rr(:NC,:NF), beta(:NF), y(:,:NF), inf, can_solid, &
			                 -v((NF-1)*NC+1:NF*NC), bs(:NC))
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

endmodule phase_split
