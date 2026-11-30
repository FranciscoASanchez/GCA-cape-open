!===============================================================================
!  stability: tangent plane stability analysis of a set of phases (port of PURE, the pure
!  trial phases of SRKPUR, FSTAB + MURML and ONEDIR of GC3).
!
!  Michelsen and Mollerup (2007), ch. 9 (tangent plane distance) and ch. 11 secs. 5-8;
!  Michelsen (1982a), Fluid Phase Equilib. 9: 1-19. See docs/gc3_estabilidad.md and
!  docs/gc3_onedir.md.
!
!  The phase set is stable if the modified tangent plane distance
!     tm(W) = 1 + sum_i W_i (ln W_i + ln phi_i(W) - d_i - 1)
!  is non-negative for every trial phase W, where d_i = ln(f_i/P) is the common fugacity of
!  the current phases (book eq. 33; for the feed, d_i = ln z_i + ln phi_i(z)). For a
!  normalized composition w, tpd = sum_i w_i (ln w_i + ln phi_i(w) - d_i).
!
!  trial_phases (PURE): screening of C+1 trial phases (ideal vapour and the pure liquids;
!    book sec. 7), plus an intermediate one when there are several phases, with three
!    parallel successive substitution steps and the ratio U = 2 tm/(s g) (book sec. 6).
!  tpd_minimize: minimization of tm in alpha_i = 2 sqrt(W_i) (book ch. 9 eqs. 21-22) with a
!    trust-region Newton method (ch. 9 eq. 20); replaces FSTAB + MURML (ln W and Murray).
!  tpd_eigen_search (ONEDIR): one-dimensional search of tm along the eigenvector of the
!    smallest eigenvalue of the Hessian at the trivial solution (Michelsen 1982a eqs. 32-37).
!  stability_test: the sequence of GC3: screening; if not clearly unstable, minimization;
!    pure solids; eigenvector search as last resort.
!
!  Units: T [K], P [bar].
!===============================================================================
module stability

	use thermo_models,    only: pr, NCM, thermo_model, thermo_work, thermo_work_reset
	use fugacity,         only: lnphi_TP, lnphi_root
	use multiphase_types, only: trial_state, MF_OK, MF_NO_CONV
	use linalg,           only: lu_factor, lu_solve, trust_region_step
	implicit none

	private
	public :: pure_trials_init, trial_phases, tpd_minimize, tpd_eigen_search, stability_test

	integer, parameter :: NTM = NCM + 2         ! trial phases: NC pure + intermediate + vapour

contains

!-------------------------------------------------------------------------------
!	Pure-component trial phases (part of SRKPUR): first successive substitution estimate
!	ln W_j = d_j - ln phi_j(pure liquid i) of the trial phase "pure i", and explicit test
!	of instability with respect to a pure phase: if d_i - ln phi_i(pure i) =
!	ln(f_i/f_i,pure) >= 0 the pure liquid i has a lower chemical potential (jpur = the i
!	with the largest value; 0 if none). The other trial phases are then moved away from
!	component jpur (ln W_jpur reduced by that value + 3), as GC3.
!	P_factor: the pure liquids are evaluated at P_factor*P (book ch. 11 sec. 7; GC3: 1).
	subroutine pure_trials_init (model, NC, T, P, d, ts, jpur, P_factor)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC
		real(pr), intent(in)              :: T, P, d(NC), P_factor
		type(trial_state), intent(inout)  :: ts
		integer, intent(out)              :: jpur

		type(thermo_work) :: ws
		integer  :: i, label(2), IC
		real(pr) :: n(NCM), Zr(2), lnphi_pure(NCM), lnf_ratio_max

		jpur = 0
		lnf_ratio_max = 0
		do i = 1, NC
		  if (.not. ts%try_pure(i)) cycle
!		  ln phi of the pure liquids depends only on T and P: calculated once per (T, P)
		  if (.not. (ts%pure_ok(i) .and. ts%T_pure == T .and. ts%P_pure == P*P_factor)) then
		    n(:NC) = 0; n(i) = 1
		    call thermo_work_reset (ws)
		    Zr = 0
		    call lnphi_TP (model, NC, T, P*P_factor, n(:NC), +1, 0, Zr, label, IC, ts%lnphi_pure(:NC,i), work = ws)
		    if (.not. (ts%T_pure == T .and. ts%P_pure == P*P_factor)) ts%pure_ok = .false.
		    ts%pure_ok(i) = .true.; ts%T_pure = T; ts%P_pure = P*P_factor
		  endif
		  lnphi_pure(:NC) = ts%lnphi_pure(:NC,i)
		  ts%lnW(i,:NC) = d(:NC) - lnphi_pure(:NC)
		  if (ts%lnW(i,i) >= lnf_ratio_max) then
		    lnf_ratio_max = ts%lnW(i,i)
		    jpur = i
		  endif
		enddo
		if (jpur == 0) return
		do i = 1, NC
		  if (ts%try_pure(i) .and. i /= jpur) ts%lnW(i,jpur) = ts%lnW(i,jpur) - (lnf_ratio_max + 3)
		enddo
	endsubroutine pure_trials_init

!-------------------------------------------------------------------------------
!	Screening of trial phases (PURE).
!	z(NC): feed. d(NC): ln(f_i/P) of the current phases. NF, y(NC,NF), Zf(NF): current fluid
!	phases. solid_present: a pure solid phase is present (the pure trial phases are then not
!	reinitialized, as GC3). ts (inout): memory of the trial phases (set ts%try_pure before
!	the first call of a flash point; the pure trial phases are initialized when NF = 1).
!	w(NC) (out): composition of the most promising trial phase. tpd_screen (out): tpd of
!	that phase if negative (instability verified), otherwise 0; -1 for an explicit
!	pure-phase instability.
	subroutine trial_phases (model, NC, T, P, z, d, NF, y, Zf, solid_present, ts, w, tpd_screen, P_factor, w_root, w_Z)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, NF
		real(pr), intent(in)              :: T, P, z(NC), d(NC), y(NC,NF), Zf(NF), P_factor
		logical, intent(in)               :: solid_present
		type(trial_state), intent(inout)  :: ts
		real(pr), intent(out)             :: w(NC), tpd_screen
		integer, intent(out), optional    :: w_root   ! root of w in its last evaluation (0: unknown)
		real(pr), intent(out), optional   :: w_Z      ! and its Z (see lnphi_root)

		integer, parameter  :: n_steps = 3     ! parallel successive substitution steps (NA)
		type(thermo_work) :: ws
		integer  :: i, j, k, kk, nt, jmax, jmin, jclosest, jpur, kmin, iTyp, label(2), IC, kr, iGues
		real(pr) :: Wtr(NCM)                    ! "mole numbers" of the trial phase
		real(pr) :: wt(NCM), lnphi_t(NCM), Zr(2), sumW, ln_sumW, dist, dist_min
		real(pr) :: dw_closest(NCM)             ! w_trial - composition of the closest phase
		real(pr) :: tpd, dtpd_ds                ! normalized tpd and its derivative towards the closest phase
		real(pr) :: U, Umin, Zmax, x_ref(NCM), ratio, gd
		logical  :: multiphase

		jpur = 0; jmin = 0; kmin = 1
		if (present(w_root)) w_root = 0
		if (present(w_Z)) w_Z = 0
!		Multiphase state: more than one phase counting the pure solids (NF of PURE)
		multiphase = NF > 1 .or. solid_present
		nt = NC + 1
		do k = 1, nt
		  if (.not. multiphase) ts%status(k) = 1
		  if (ts%status(k) /= 0) ts%status(k) = 1
		enddo
		if (multiphase) then
!		  Additional trial phase for multiphase states: between the feed and the fluid phase with
!		  the largest Z (the most vapour-like). GC3 also considers the pure solid phase, with the Z
!		  it keeps for it (that of the pure liquid), which is not comparable.
		  nt = NC + 2
		  jmax = 1; Zmax = 0
		  do j = 1, NF
		    if (Zf(j) >= Zmax) then
		      Zmax = Zf(j); jmax = j
		    endif
		  enddo
		  ts%lnW(nt-1,:NC) = log((3*z(:NC) + 2*y(:NC,jmax))/5)
		  ts%status(nt-1) = 1
		endif
		ts%status(nt) = 1
		if (multiphase .and. ts%reinit_pure) then
		  do k = 1, NC
		    if (ts%try_pure(k)) ts%status(k) = 1
		  enddo
		endif
		if (.not. multiphase .or. ts%reinit_pure) call pure_trials_init (model, NC, T, P, d, ts, jpur, P_factor)
!		Ideal vapour trial phase: ln W_i = d_i (phi = 1)
		do i = 1, NC
		  if (.not. ts%try_pure(i)) ts%status(i) = 0
		  ts%lnW(nt,i) = d(i)
		enddo
		if (jpur > 0) then
		  w(:NC) = 1E-10_pr; w(jpur) = 1
		  tpd_screen = -1
		  return
		endif

		Umin = huge(1.0_pr)
		do kk = 1, n_steps
		  kmin = 3
		  Umin = 1E20_pr
		  do k = 1, nt
		    if (ts%status(k) == 0 .or. ts%status(k) >= 3) cycle
		    iTyp = +1
		    if (k == nt) iTyp = -1                ! the vapour trial phase with the vapour root
		    do i = 1, NC
		      Wtr(i) = 1E-25_pr
		      if (ts%lnW(k,i) > -80) Wtr(i) = exp(ts%lnW(k,i))
		    enddo
		    sumW = sum(Wtr(:NC)); ln_sumW = log(sumW)
		    wt(:NC) = Wtr(:NC)/sumW
		    call thermo_work_reset (ws)
!		    Z of the previous step of this trial phase as estimate (same root requested)
		    kr = 1 + (iTyp + 1)/2
		    Zr = 0; Zr(kr) = ts%Z(k)
		    iGues = 0
		    if (ts%Z(k) > 0) iGues = 1
		    call lnphi_TP (model, NC, T, P, Wtr(:NC), iTyp, iGues, Zr, label, IC, lnphi_t(:NC), work = ws)
		    ts%Z(k) = 0
		    if (IC == 1) ts%Z(k) = Zr(kr)
!		    Closest current phase
		    dist_min = NC; jclosest = 1
		    do j = 1, max(NF, 1)
		      dist = sum((wt(:NC) - y(:NC,j))**2)
		      if (dist <= dist_min) then
		        dist_min = dist; jclosest = j
		        dw_closest(:NC) = wt(:NC) - y(:NC,j)
		      endif
		    enddo
!		    Successive substitution step, tpd and its derivative along the line to the closest phase
		    tpd = 0; dtpd_ds = 0
		    do i = 1, NC
		      gd = ts%lnW(k,i) - ln_sumW + lnphi_t(i) - d(i)      ! ln w_i + ln phi_i - d_i
		      ts%lnW(k,i) = d(i) - lnphi_t(i)
		      tpd = tpd + wt(i)*gd
		      dtpd_ds = dtpd_ds + gd*dw_closest(i)
		    enddo
!		    Ratio U (book ch. 11 sec. 6): -> 1 towards a trivial solution
		    U = 1 + tpd
		    if (dtpd_ds > 0) U = 2*tpd/dtpd_ds
		    if (tpd < 0) U = tpd
		    if (dist_min < 2E-3_pr .and. U > 0.8_pr) ts%status(k) = 0
		    if (kk /= 1 .and. U >= 0) then
		      if (ts%status(k) == 0) cycle
		      if (U >= ts%U_old(k)) then          ! U not decreasing: one (or two) strikes
		        ts%status(k) = ts%status(k) + 1
		        if (U > 1) ts%status(k) = ts%status(k) + 1
		      endif
		    endif
		    ts%U_old(k) = U
		    if (ts%status(k) >= 3) cycle
		    if (U > Umin) cycle
		    kmin = ts%status(k); Umin = U
		    jmin = jclosest
		    w(:NC) = wt(:NC)
		    if (present(w_root)) w_root = iTyp*IC
		    if (present(w_Z)) w_Z = Zr(kr)
		  enddo
		  if (Umin < 0) exit                      ! instability verified
		enddo
		tpd_screen = 0
		if (Umin < 0) tpd_screen = Umin
		if (tpd_screen < -1E-7_pr .or. jmin == 0) return

!		Search inconclusive: "reflection" with respect to the closest trivial solution (added by
!		the author to GC3, 27/02/2014, to look for a numerical error)
		x_ref(:NC) = y(:NC,jmin)
		do i = 1, NC
		  ratio = min(max(x_ref(i)/w(i), 0.5_pr), 2.0_pr)
		  wt(i) = x_ref(i)*ratio
		enddo
		do kk = 1, n_steps
		  call thermo_work_reset (ws)
		  Zr = 0
		  call lnphi_TP (model, NC, T, P, wt(:NC), +1, 0, Zr, label, IC, lnphi_t(:NC), work = ws)
		  if (kk < n_steps) wt(:NC) = exp(max(d(:NC) - lnphi_t(:NC), -80.0_pr))
		enddo
		wt(:NC) = wt(:NC)/sum(wt(:NC))
		tpd = 0; dtpd_ds = 0
		do i = 1, NC
		  gd = log(wt(i)) + lnphi_t(i) - d(i)
		  tpd = tpd + wt(i)*gd
		  dtpd_ds = dtpd_ds + gd*(wt(i) - x_ref(i))
		enddo
		if (tpd < 0) then
		  tpd_screen = tpd
		  w(:NC) = wt(:NC)
		  return
		endif
		U = 1 + tpd
		if (dtpd_ds > 0) U = 2*tpd/dtpd_ds
		if (kmin == 0 .or. kmin == 3) then
		  w(:NC) = wt(:NC)
		elseif (U < (1 + kmin)*Umin/2) then
		  w(:NC) = wt(:NC)
		endif
	endsubroutine trial_phases

!-------------------------------------------------------------------------------
!	Minimization of tm from the trial composition w_start, in alpha_i = 2 sqrt(W_i):
!	  g_i = dtm/dalpha_i = sqrt(W_i) S_i,   S_i = ln W_i + ln phi_i(W) - d_i      (eq. 21)
!	  H_ij = delta_ij (1 + S_i/2) + sqrt(W_i W_j) dln phi_i/dW_j                  (eq. 22)
!	  (with alpha_i/2 in place of sqrt(W_i), valid when a step leaves some alpha_i < 0)
!	with a trust-region Newton method. The trial phase uses the root of lowest Gibbs energy.
!	tm (out): minimum of tm. W(NC) (out): "mole numbers" at the minimum. info: MF_OK or
!	MF_NO_CONV. nIter (optional, out). tol (optional): on max |g_i| (default 1e-9).
	subroutine tpd_minimize (model, NC, T, P, d, w_start, tm, W, info, nIter, tol, root0, Z0)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC
		real(pr), intent(in)              :: T, P, d(NC), w_start(NC)
		real(pr), intent(out)             :: tm, W(NC)
		integer, intent(out)              :: info
		integer, intent(out), optional    :: nIter
		real(pr), intent(in), optional    :: tol
		integer, intent(in), optional     :: root0    ! root of w_start, if known (else 0)
		real(pr), intent(in), optional    :: Z0       ! and its Z: no full evaluation at the start

		integer, parameter :: maxIt = 100
		type(thermo_work) :: ws
		integer  :: it, label(2), IC, pass, root_prev
		logical  :: verified                    ! last evaluation done with the root of lowest G
		integer  :: root_t                      ! root followed for the trial phase (see lnphi_root)
		real(pr) :: Zt                          ! its Z (estimate for the next evaluation)
		real(pr) :: alpha(NCM), alpha_new(NCM), g(NCM), H(NCM,NCM), step(NCM), tm_new, g_new(NCM), H_new(NCM,NCM)
		real(pr) :: delta, pred, eta, actual, rho, tolg, S(NCM), S_new(NCM)

		tolg = 1E-9_pr                          ! of the order of the noise of ln phi (volume solver)
		if (present(tol)) tolg = tol
		call thermo_work_reset (ws)
		alpha(:NC) = 2*sqrt(max(w_start(:NC), 0.0_pr))
		root_t = 0; Zt = 0
		if (present(root0) .and. present(Z0)) then
		  if (root0 /= 0 .and. Z0 > 0) then
		    root_t = root0; Zt = Z0
		  endif
		endif
		call evaluate (alpha, tm, g, H, S)
		do pass = 1, 3                          ! repeated if the root of lowest G changed at the end
		delta = 1
		info = MF_NO_CONV
		do it = 1, maxIt
		  if (present(nIter)) nIter = it - 1
		  if (maxval(abs(g(:NC))) < tolg) then
		    info = MF_OK
		    exit
		  endif
		  call trust_region_step (NC, H(:NC,:NC), g(:NC), delta, step(:NC), pred, eta)
		  alpha_new(:NC) = alpha(:NC) + step(:NC)
		  call evaluate (alpha_new, tm_new, g_new, H_new, S_new)
		  actual = tm - tm_new
		  rho = actual/max(pred, tiny(1.0_pr))
		  if (actual >= -10*epsilon(1.0_pr)*max(1.0_pr, abs(tm))) then      ! accepted
		    alpha(:NC) = alpha_new(:NC); tm = tm_new; g(:NC) = g_new(:NC); H(:NC,:NC) = H_new(:NC,:NC); S(:NC) = S_new(:NC)
		  endif
		  if (rho < 0.25_pr) then
		    delta = norm2(step(:NC))/4
		  elseif (rho > 0.75_pr .and. norm2(step(:NC)) > 0.99_pr*delta) then
		    delta = 2*delta
		  endif
		  if (delta < 1E-14_pr) then
!		    The trust region collapsed: no further decrease of tm is possible within the noise
!		    of ln phi; accepted as converged if the gradient is small
		    if (maxval(abs(g(:NC))) < 100*tolg) info = MF_OK
		    exit
		  endif
		enddo
!		The followed root must still be the one of lowest Gibbs energy at the minimum
		if (verified) exit
		root_prev = root_t
		root_t = 0
		call evaluate (alpha, tm, g, H, S)
		if (root_t == root_prev) exit
		enddo
		W(:NC) = alpha(:NC)**2/4

	contains

		subroutine evaluate (a, f, gr, He, S)
			real(pr), intent(in)  :: a(NCM)
			real(pr), intent(out) :: f, gr(NCM), He(NCM,NCM), S(NCM)
			real(pr) :: Wl(NCM), lnphi(NCM), Phi(NCM,NCM), sumW
			integer  :: i, j, lab1
			Wl(:NC) = max(a(:NC)**2/4, 1E-300_pr)
			sumW = sum(Wl(:NC))
!			Root of the trial phase followed along the minimization (lnphi_root): full evaluation
!			at the start and at the minimum (an intermediate metastable root does not matter)
			verified = root_t == 0
			call lnphi_root (model, NC, T, P, Wl(:NC), root_t, Zt, lnphi(:NC), lab1, IC, dlnphi_dn = Phi(:NC,:NC), work = ws)
			S(:NC) = log(Wl(:NC)) + lnphi(:NC) - d(:NC)
			f = 1 + sum(Wl(:NC)*(S(:NC) - 1))
!			Derivatives with respect to alpha of any sign (a step may leave some alpha_i < 0;
!			W = alpha^2/4 is the same, but dW/dalpha = alpha/2 changes sign): alpha_i/2 = sqrt(W_i)
!			for alpha_i >= 0 (book eqs. 21-22)
			gr(:NC) = a(:NC)/2*S(:NC)
			do j = 1, NC
			  do i = 1, NC
			    He(i,j) = a(i)*a(j)/4*Phi(i,j)/sumW            ! Phi = n dln phi/dn, n = W
			  enddo
			  He(j,j) = He(j,j) + 1 + S(j)/2
			enddo
		endsubroutine evaluate

	endsubroutine tpd_minimize

!-------------------------------------------------------------------------------
!	One-dimensional eigenvector search (ONEDIR; "One dimensional eigenvector search routine"
!	of Michelsen). For each fluid phase k (composition y(:,k)): B = I + D^1/2 Phi D^1/2, the
!	Hessian of tm in alpha at the trivial solution (book ch. 9 eq. 22; D = diag(y_k),
!	Phi = n dln phi/dn); if the dominant eigenvalue estimate of B - I (3 power iterations)
!	is below -0.7, its smallest eigenvalue lambda_min and eigenvector u are found by inverse
!	iteration, and tm is followed along the valley alpha = alpha_k + s u (eqs. 32-34), with
!	the direction chosen by the sign of the third derivative (eq. 35), an orthogonal Newton
!	correction (eqs. 36-37) and a secant search for the minimum. See docs/gc3_onedir.md.
!	d(NC): ln(f_i/P). NF, y(NC,NF): current fluid phases.
!	tm_min (out): the most negative tm found (0 if none). lnW_best(NC) (out): its ln W.
!	gc3_start (optional): start the power iteration from the last column (GC3, because of a
!	typo: XMAT instead of XMAX) instead of the column of the largest diagonal element.
	subroutine tpd_eigen_search (model, NC, T, P, d, NF, y, tm_min, lnW_best, gc3_start)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, NF
		real(pr), intent(in)              :: T, P, d(NC), y(NC,NF)
		real(pr), intent(out)             :: tm_min, lnW_best(NC)
		logical, intent(in), optional     :: gc3_start

		type(thermo_work) :: ws
		integer  :: i, j, k, it, imax, label(2), IC, piv(NCM), inf, loc, ig, ist, ineg, ipos, ncn
		real(pr) :: zr(NCM)                     ! sqrt of the phase composition
		real(pr) :: M(NCM,NCM)                  ! B - I = D^1/2 Phi D^1/2, then B (factored)
		real(pr) :: Phi(NCM,NCM), lnphi_k(NCM), Zr2(2)
		real(pr) :: u(NCM), v(NCM), lambda_est, lambda_min, lambda_inv_old, pr1, pr2, sp1, sp2
		real(pr) :: yv(NCM)                     ! direction of the search in sqrt(W): u/(2 sqrt(y))
		real(pr) :: sqW(NCM), W(NCM), lnphi_W(NCM), corr(NCM), grd(NCM), gdg(NCM), dist(NCM)
		real(pr) :: s, ds, s_max, s_min_step, tmf, tm_pred, gain, xpr, gy, gy_old, tn, ttt, yn, dds
		real(pr) :: gy_neg, s_neg, gy_pos, s_pos, rv, sy, tmv
		real(pr) :: fun_min, W_best(NCM)
		logical  :: last_column, flipped

		last_column = .false.
		if (present(gc3_start)) last_column = gc3_start
		tm_min = 0
		lnW_best(:NC) = 0
		do k = 1, NF
		  zr(:NC) = sqrt(y(:NC,k))
!		  B - I at the trivial solution
		  call thermo_work_reset (ws)
		  Zr2 = 0
		  call lnphi_TP (model, NC, T, P, y(:NC,k), 0, 0, Zr2, label, IC, lnphi_k(:NC), dlnphi_dn = Phi(:NC,:NC), work = ws)
		  do j = 1, NC
		    if (Phi(j,j) == 0) Phi(j,j) = 1E-16_pr    ! avoid null diagonal elements (GC3, 2012)
		  enddo
		  do j = 1, NC
		    M(:NC,j) = zr(:NC)*Phi(:NC,j)*zr(j)
		  enddo
!		  Estimate of the dominant eigenvalue of B - I by 3 power iterations
		  imax = NC
		  if (.not. last_column) imax = maxloc([(abs(M(i,i)), i = 1, NC)], 1)
		  u(:NC) = M(:NC,imax)/norm2(M(:NC,imax))
		  do it = 1, 3
		    v(:NC) = matmul(M(:NC,:NC), u(:NC))
		    pr1 = dot_product(v(:NC), u(:NC)); pr2 = dot_product(v(:NC), v(:NC))
		    u(:NC) = v(:NC)/sqrt(pr2)
		  enddo
		  lambda_est = pr2/pr1                    ! eigenvalue estimate of B - I
		  if (lambda_est > -0.7_pr) cycle         ! smallest eigenvalue of B estimated > 0.3: not promising
!		  Smallest eigenvalue and eigenvector of B by inverse iteration (B stays factored)
		  do j = 1, NC
		    M(j,j) = M(j,j) + 1
		  enddo
		  call lu_factor (NC, M(:NC,:NC), piv(:NC), inf)
		  lambda_inv_old = 0
		  do it = 1, 10
		    v(:NC) = u(:NC)
		    call lu_solve (NC, M(:NC,:NC), piv(:NC), v(:NC))
		    v(:NC) = v(:NC) - u(:NC)              ! B^-1 u - u = (1/lambda - 1) u for an eigenvector
		    sp1 = dot_product(v(:NC), u(:NC)); sp2 = dot_product(v(:NC), v(:NC))
		    lambda_min = 1/(sp2/sp1 + 1)
		    u(:NC) = v(:NC)/sqrt(sp2)
		    if (abs(lambda_min - lambda_inv_old) < 1E-6_pr) exit
		    lambda_inv_old = lambda_min
		  enddo
		  lambda_min = 1/(sp2/sp1 + 1)
!		  Search along the valley: sqrt(W_i) = sqrt(y_i)(1 + s yv_i), yv = u/(2 sqrt(y))
		  yv(:NC) = u(:NC)/zr(:NC)/2
		  ipos = 0; ineg = 0; fun_min = 0; gy_old = 1; ncn = 0
		  s_max = 0.98_pr                         ! terminates at 0.98 if nothing is found
		  s_min_step = 0.02_pr                    ! first step (may miss a very, very close minimum)
		  ds = 1.5_pr*s_min_step
		  ig = 0; ist = 0
		  s = s_min_step
		  gy_neg = 0; s_neg = 0; gy_pos = 0; s_pos = 0
		  do                                      ! one point of the search (label 190)
		    loc = 0
		    do                                    ! repeated once if the correction changes the sign of tm
		      loc = loc + 1
		      if (ig == 0) ist = ist + 1
		      do i = 1, NC
		        sy = s*yv(i)
		        if (sy >= 0) then
		          sqW(i) = zr(i)*(1 + sy)
		        else
		          sqW(i) = zr(i)/((1 - sy)*(1 + sy*sy))    ! avoid negative mole fractions
		        endif
		      enddo
		      if (ig /= 0) then
		        do i = 1, NC
		          ttt = s*s*corr(i)               ! quadratic correction of the valley curvature
		          yn = sqW(i) + ttt
		          sqW(i) = yn
		          if (yn <= 0 .or. abs(yn/ttt) < 0.5_pr) sqW(i) = exp((d(i) - lnphi_W(i))/2)
		        enddo
		      endif
		      W(:NC) = sqW(:NC)**2
!		      Distance to the phases already located: limit the search to avoid overlap
		      do j = 1, NF
		        dist(j) = sum((W(:NC) - y(:NC,j))**2)
		      enddo
		      do j = 1, NF
		        if (dist(j)/dist(k) < 0.5_pr) s_max = s
		      enddo
		      call thermo_work_reset (ws)
		      Zr2 = 0
		      call lnphi_TP (model, NC, T, P, W(:NC), 0, 0, Zr2, label, IC, lnphi_W(:NC), work = ws)
		      xpr = 0; tmf = 1
		      do i = 1, NC
		        dds = d(i) - lnphi_W(i)
		        if (dds > -14) then
		          tmv = log(W(i)) - dds
		        else
		          sqW(i) = exp(dds/2); W(i) = sqW(i)**2       ! very small amounts by direct substitution
		          tmv = 0
		        endif
		        tmf = tmf + W(i)*(tmv - 1)
		        grd(i) = sqW(i)*(log(W(i)) + lnphi_W(i) - d(i))   ! gradient of tm in alpha
		        gdg(i) = grd(i)
		        xpr = xpr + u(i)*grd(i)
		      enddo
		      gy = xpr/s/lambda_min               ! projected gradient; 1 for a quadratic valley
!		      Sign of the third derivative at the origin: change the direction if it is wrong
		      tn = (gy - 1)*lambda_min/s
		      flipped = .false.
		      if (ig /= 1 .and. tn*s >= 0 .and. ist < 2) then
		        u(:NC) = -u(:NC); yv(:NC) = -yv(:NC)
		        flipped = .true.
		        exit
		      endif
!		      Correction orthogonal to u towards the bottom of the valley (Newton step with B)
		      gdg(:NC) = gdg(:NC) - xpr*u(:NC)
		      call lu_solve (NC, M(:NC,:NC), piv(:NC), gdg(:NC))
		      gain = dot_product(gdg(:NC), grd(:NC) + xpr*u(:NC))/2
		      if (ig == 0) then
		        corr(:NC) = -gdg(:NC)/s_min_step**2/2
		      else
		        corr(:NC) = corr(:NC) - gdg(:NC)/s/s/2
		      endif
		      tm_pred = tmf - gain
!		      Only verified results are accepted: repeat once if the corrected value changes sign
		      if (loc == 1 .and. tm_pred*tmf < 0) cycle
		      exit
		    enddo
		    if (flipped) cycle                    ! restart the point in the other direction
		    if (tmf < fun_min) then
		      fun_min = tmf
		      W_best(:NC) = W(:NC)
		    endif
		    if (lambda_min < 0) gy = -gy
!		    Next point (label 180 of ONEDIR)
		    if (ig /= 0) then
		      if (ineg == 1) then
		        if (gy < 0 .and. ipos == 0) then
		          gy_neg = gy; s_neg = s; ds = 1.5_pr*ds
		        else
!		          Stationary point bracketed; only 3 further steps (inverse linear interpolation)
		          ipos = 1
		          ncn = ncn + 1
		          if (ncn > 3) exit
		          if (gy > 0) then
		            gy_pos = gy; s_pos = s
		          else
		            gy_neg = gy; s_neg = s
		          endif
		          rv = (gy_pos - gy_neg)/(s_pos - s_neg)
		          s = s_neg - gy_neg/rv
		          ds = 0
		        endif
		      elseif (gy < 0) then
		        ineg = 1
		        gy_neg = gy; s_neg = s; ds = 1.5_pr*ds
		      else
		        if (gy > gy_old) exit             ! tm increasing along the valley: no close minimum
		        ds = 1.5_pr*ds
		      endif
		    endif
		    gy_old = gy
		    if (s == s_max) exit
		    s = s + ds
		    if (s > s_max) s = s_max
		    ig = 1
		    if (s == 0) exit
		  enddo
		  if (fun_min < 0) then
		    lnW_best(:NC) = log(W_best(:NC))
		    tm_min = fun_min
		    if (fun_min <= -1E-10_pr) return
		  endif
		enddo
	endsubroutine tpd_eigen_search

!-------------------------------------------------------------------------------
!	Stability test of the current phase set (sequence of GC3, with one instability
!	criterion, tpd < -tol_tpd, and the shortcut for clear instabilities).
!	unstable (out): .true. if a new phase must be added; kind_new (out): 1 fluid phase (w),
!	2 pure solid (solid_new). w(NC) (out): composition of the new fluid phase.
!	tm_found (out): the negative tm found (0 if stable).
!	tm_minimized (optional, out): tm at the minimum found by tpd_minimize (0 if the
!	minimization was not run, i.e. after the shortcut); GC3 uses it for the tolerance of the
!	trace components of the split (EPSV = 1e-3 sqrt|tm| if |tm| < 0.01).
	subroutine stability_test (model, NC, T, P, z, d, NF, y, Zf, solid_present, ts, tol_tpd, tpd_shortcut, &
	                           P_factor, eigen_search, unstable, kind_new, w, solid_new, tm_found, can_solid, lnphi_s, &
	                           tm_minimized)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, NF
		real(pr), intent(in)              :: T, P, z(NC), d(NC), y(NC,NF), Zf(NF), tol_tpd, tpd_shortcut, P_factor
		logical, intent(in)               :: solid_present, eigen_search
		type(trial_state), intent(inout)  :: ts
		logical, intent(out)              :: unstable
		integer, intent(out)              :: kind_new, solid_new
		real(pr), intent(out)             :: w(NC), tm_found
		logical, intent(in), optional     :: can_solid(NC)
		real(pr), intent(in), optional    :: lnphi_s(NC)
		real(pr), intent(out), optional   :: tm_minimized

		integer  :: i, k, info, w_root, kt, root_k
		real(pr) :: tpd_screen, Wmin(NCM), lnW(NCM), tm, dmin, wk(NCM), w_Z

		unstable = .true.; kind_new = 1; solid_new = 0
		if (present(tm_minimized)) tm_minimized = 0
!		1. Screening of trial phases
		call trial_phases (model, NC, T, P, z, d, NF, y, Zf, solid_present, ts, w, tpd_screen, P_factor, w_root, w_Z)
		tm_found = tpd_screen
!		Clear instability: split directly. Not after the explicit pure-phase test (tpd_screen =
!		-1 is a flag, not a tpd): GC3 then added the pure phase itself, which can be far from the
!		minimum of tm (e.g. pure water instead of a water-rich liquid) and the split may return to
!		the trivial solution, again and again (one of the infinite cycles of GC3); here tm is
!		minimized from the pure phase and the new phase is the minimum.
		if (tpd_screen < tpd_shortcut .and. tpd_screen /= -1) return
!		2. Minimization of tm from the most promising trial phase
		call tpd_minimize (model, NC, T, P, d, w, tm, Wmin, info, root0 = w_root, Z0 = w_Z)
		if (present(tm_minimized)) tm_minimized = tm
		if (tm < -tol_tpd .and. .not. trivial(Wmin(:NC)/sum(Wmin(:NC)))) then
		  tm_found = tm
		  w(:NC) = Wmin(:NC)/sum(Wmin(:NC))
		  return
		endif
!		2b. Multiple starts (ts%multistart): the screening abandons the trial phases that approach
!		an existing phase, so a minimum close to it (not near-critical enough for the eigenvector
!		search) can be missed; tm is minimized also from the estimates of the pure-component trial
!		phases and from the ideal vapour (ln W = d)
		if (ts%multistart) then
		  do k = 1, NC + 1
		    if (k <= NC) then
		      if (.not. ts%try_pure(k)) cycle
		      wk(:NC) = exp(max(ts%lnW(k,:NC) - maxval(ts%lnW(k,:NC)), -700.0_pr))
		    else
		      wk(:NC) = exp(max(d(:NC) - maxval(d(:NC)), -700.0_pr))
		    endif
		    wk(:NC) = wk(:NC)/sum(wk(:NC))
!		    Root and Z of the last screening evaluation of that trial phase as start
		    kt = k
		    if (k > NC .and. (NF > 1 .or. solid_present)) kt = NC + 2
		    root_k = 1
		    if (k > NC) root_k = -1
		    if (.not. (ts%Z(kt) > 0)) root_k = 0
		    call tpd_minimize (model, NC, T, P, d, wk, tm, Wmin, info, root0 = root_k, Z0 = ts%Z(kt))
		    if (tm < -tol_tpd .and. .not. trivial(Wmin(:NC)/sum(Wmin(:NC)))) then
		      tm_found = tm
		      if (present(tm_minimized)) tm_minimized = tm
		      w(:NC) = Wmin(:NC)/sum(Wmin(:NC))
		      return
		    endif
		  enddo
		endif
!		3. Pure solids with a fugacity below the current one
		if (present(can_solid) .and. present(lnphi_s)) then
		  dmin = -tol_tpd
		  do i = 1, NC
		    if (can_solid(i) .and. lnphi_s(i) - d(i) < dmin) then
		      dmin = lnphi_s(i) - d(i); solid_new = i
		    endif
		  enddo
		  if (solid_new > 0) then
		    kind_new = 2
		    tm_found = dmin
		    return
		  endif
		endif
!		4. Eigenvector search for close minima (near-critical phases) as last resort
		if (eigen_search) then
		  call tpd_eigen_search (model, NC, T, P, d, NF, y, tm, lnW)
		  if (tm < -tol_tpd .and. .not. trivial(exp(lnW(:NC))/sum(exp(lnW(:NC))))) then
		    tm_found = tm
		    w(:NC) = exp(lnW(:NC))/sum(exp(lnW(:NC)))
		    return
		  endif
		endif
		unstable = .false.
		tm_found = 0

	contains

!		Trivial solution: the trial composition is one of the current phases (its tm is zero
!		up to the noise of ln phi, and it is not a new phase; book ch. 9)
		logical function trivial (wn)
			real(pr), intent(in) :: wn(NC)
			integer :: j
			trivial = .false.
			do j = 1, NF
			  if (maxval(abs(wn - y(:,j))) < 1E-5_pr) trivial = .true.
			enddo
		endfunction trivial

	endsubroutine stability_test

endmodule stability
