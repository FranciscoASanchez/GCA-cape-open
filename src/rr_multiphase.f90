!===============================================================================
!  rr_multiphase: multiphase Rachford-Rice with pure solids (port of PITON of GC3,
!  following Michelsen and Mollerup 2007, ch. 11 secs. 1-2, and the course cookbook).
!
!  Phase amounts for composition-independent fugacity coefficients: the fluid phase
!  amounts beta_j >= 0 minimize
!
!     Q(beta) = sum_j beta_j - sum_i z_i ln E_i,     E_i = sum_j beta_j/phi_ij     (eqs. 10-11)
!
!  with gradient g_j = 1 - sum_i z_i/(E_i phi_ij) (eq. 13) and Hessian
!  H_jk = sum_i z_i/(E_i^2 phi_ij phi_ik) (eq. 17). At the minimum, g_j = 0 for the phases
!  present and g_j >= 0 for the absent ones (eq. 12); y_ij = z_i/(E_i phi_ij) (eq. 14).
!
!  Pure solids (eqs. 18-26): the amount of the pure solid s that minimizes Q for given
!  fluid amounts is beta_s = z_s - phi_ss E_s (eq. 23), where phi_ss = f_S/P of the pure
!  solid. If beta_s > 0 the solid is present: the mole fractions of s in the fluid phases
!  are fixed, y_sj = phi_ss/phi_sj, and its term in Q becomes
!  z_s - phi_ss E_s - z_s ln(z_s/phi_ss) (eq. 24). This "reduced" Q (Q minimized with
!  respect to the solid amounts) is convex and has a continuous gradient when a solid
!  appears or disappears, so Newton's method with a line search applies unchanged.
!
!  Procedure (book, steps i-vi): Newton step H d = -g on the active phases (inactive ones
!  decoupled; 1e-10 added to the diagonal, for more phases than components); step cut so
!  that exactly one beta becomes zero (that phase becomes inactive); step halving until
!  Q decreases; at convergence, an inactive phase with g_j < 0 is reactivated (one at a
!  time) and iterations continue.
!
!  Only the ratios phi_ij/phi_ik of each component matter: ln phi_ij may be given relative
!  to any reference (e.g. ln phi_ij = -ln K_ij with ln phi of the reference phase = 0).
!  For numerical range, a_ij = exp(c_i - ln phi_ij) <= 1 with c_i = min_j ln phi_ij is used.
!
!  rr_classic: classic two-phase Rachford-Rice (one equation in beta), used by the phase
!  split when there are two fluid phases and no solids; also for a negative flash.
!===============================================================================
module rr_multiphase

	use thermo_models,    only: pr, NCM
	use multiphase_types, only: NFLM, MF_OK, MF_NO_CONV, MF_BAD_INPUT
	use linalg,           only: lu_factor, lu_solve
	implicit none

	private
	public :: rr_multi, rr_classic

	integer, parameter  :: maxIt = 100
	real(pr), parameter :: tol_default = 1E-13_pr
	real(pr), parameter :: hessian_shift = 1E-10_pr     ! added to the Hessian diagonal (book)

contains

!-------------------------------------------------------------------------------
!	NC, NF: components and fluid phases (all candidate phases, present or not).
!	z(NC): feed. lnphi(NC,NF): ln phi_ij of the fluid phases (relative per component).
!	beta(NF) (inout): initial estimate (>= 0; the phases with beta > 0 start active) and
!	  result. y(NC,NF) (out): mole fractions y_ij = z_i/(E_i phi_ij) (for an absent phase,
!	  the "mole fractions" sum to less than 1).
!	info (out): MF_OK or MF_NO_CONV.
!	can_solid(NC), lnphi_s(NC) (optional, together): pure solids that may form and their
!	  ln phi_ss = ln(f_S/P) (same reference as lnphi). beta_s(NC) (optional, out): amounts.
!	Q (optional, out): objective function at the solution (with the internal scaling).
!	nIter (optional, out): Newton iterations. tol (optional): on max |g_j| (default 1e-13).
	subroutine rr_multi (NC, NF, z, lnphi, beta, y, info, can_solid, lnphi_s, beta_s, Q, nIter, tol)

		integer, intent(in)             :: NC, NF
		real(pr), intent(in)            :: z(NC), lnphi(NC,NF)
		real(pr), intent(inout)         :: beta(NF)
		real(pr), intent(out)           :: y(NC,NF)
		integer, intent(out)            :: info
		logical, intent(in), optional   :: can_solid(NC)
		real(pr), intent(in), optional  :: lnphi_s(NC)
		real(pr), intent(out), optional :: beta_s(NC)
		real(pr), intent(out), optional :: Q
		integer, intent(out), optional  :: nIter
		real(pr), intent(in), optional  :: tol

		logical  :: active(NFLM), solid_may(NCM), solid_in(NCM)
		integer  :: i, j, k, it, nA, idx(NFLM), piv(NFLM), jzero, jneg, ls, inf
		real(pr) :: c(NCM)                      ! c_i = min_j ln phi_ij (scaling)
		real(pr) :: a(NCM,NFLM)                 ! a_ij = exp(c_i - ln phi_ij), proportional to 1/phi_ij
		real(pr) :: b(NCM)                      ! b_s = exp(ln phi_ss - c_s), proportional to phi_ss
		real(pr) :: E(NCM)                      ! E_i (scaled): sum_j beta_j a_ij
		real(pr) :: Qval, Qnew, g(NFLM), H(NFLM,NFLM), Hr(NFLM,NFLM), d(NFLM), beta_new(NFLM)
		real(pr) :: alpha, alpha_max, tolg, gmin

		tolg = tol_default
		if (present(tol)) tolg = tol
		solid_may = .false.
		if (present(can_solid) .and. present(lnphi_s)) solid_may(:NC) = can_solid(:NC)
		do i = 1, NC
		  c(i) = minval(lnphi(i,:NF))
		  a(i,:NF) = exp(c(i) - lnphi(i,:NF))
		  b(i) = 0
		  if (solid_may(i)) b(i) = exp(min(lnphi_s(i) - c(i), 300.0_pr))
		enddo
		where (beta(:NF) < 0) beta(:NF) = 0
		if (all(beta(:NF) <= 0)) beta(:NF) = 1.0_pr/NF
		active(:NF) = beta(:NF) > 0
		info = MF_NO_CONV

		call evaluate (beta, Qval, .true.)
		do it = 1, maxIt
		  if (present(nIter)) nIter = it - 1
!		  Convergence on the active phases; then reactivation of one inactive phase
		  if (maxval(abs(g(:NF)), mask = active(:NF)) < tolg) then
		    jneg = 0; gmin = -tolg
		    do j = 1, NF
		      if (.not. active(j) .and. g(j) < gmin) then
		        gmin = g(j); jneg = j
		      endif
		    enddo
		    if (jneg == 0) then
		      info = MF_OK
		      exit
		    endif
		    active(jneg) = .true.             ! beta(jneg) = 0, moved by the next step
		  endif
!		  Newton step on the active phases
		  nA = 0
		  do j = 1, NF
		    if (active(j)) then
		      nA = nA + 1; idx(nA) = j
		    endif
		  enddo
		  do k = 1, nA
		    Hr(:nA,k) = H(idx(:nA),idx(k))
		    Hr(k,k) = Hr(k,k) + hessian_shift
		    d(k) = -g(idx(k))
		  enddo
		  call lu_factor (nA, Hr(:nA,:nA), piv(:nA), inf)
		  call lu_solve (nA, Hr(:nA,:nA), piv(:nA), d(:nA))
!		  Step cut so that exactly one phase amount becomes zero
		  alpha_max = 1; jzero = 0
		  do k = 1, nA
		    j = idx(k)
		    if (d(k) < 0 .and. beta(j) + d(k) < 0) then
		      if (beta(j)/(-d(k)) < alpha_max) then
		        alpha_max = beta(j)/(-d(k)); jzero = j
		      endif
		    endif
		  enddo
!		  The last active phase is never removed
		  if (nA == 1 .and. jzero > 0) then
		    alpha_max = alpha_max/2; jzero = 0
		  endif
!		  Step halving until Q decreases (roundoff allowance near convergence)
		  alpha = alpha_max
		  do ls = 1, 60
		    beta_new(:NF) = beta(:NF)
		    do k = 1, nA
		      beta_new(idx(k)) = max(beta(idx(k)) + alpha*d(k), 0.0_pr)
		    enddo
		    if (alpha == alpha_max .and. jzero > 0) beta_new(jzero) = 0
		    call evaluate (beta_new, Qnew, .false.)
		    if (Qnew <= Qval + 10*epsilon(1.0_pr)*max(1.0_pr, abs(Qval))) exit
		    alpha = alpha/2
		  enddo
		  if (ls > 60) exit                     ! no decrease found: not converged
		  beta(:NF) = beta_new(:NF)
		  active(:NF) = active(:NF) .and. beta(:NF) > 0
		  call evaluate (beta, Qval, .true.)
!		  A step that no longer changes beta is convergence of the active set too. Relative
!		  to each phase amount: with an absolute test (4 eps max(1, beta)), a small phase
!		  growing from ~1e-16 (Newton roughly doubles it per step: y ~ z/beta) stopped there,
!		  with g = 1 - sum y ~ -1e9 (K ~ e^+-35, beta ~ 5e-7; 2026-12-01)
		  if (all(abs(alpha*d(:nA)) <= 4*epsilon(1.0_pr)*beta(idx(:nA)))) &
		    g(:NF) = merge(0.0_pr, g(:NF), active(:NF))
		enddo

!		Results
		do j = 1, NF
		  do i = 1, NC
		    if (solid_in(i)) then
		      y(i,j) = b(i)*a(i,j)                  ! fixed by the pure solid: phi_ss/phi_ij
		    else
		      y(i,j) = z(i)*a(i,j)/E(i)
		    endif
		  enddo
		enddo
		if (present(beta_s)) then
		  beta_s(:NC) = 0
		  where (solid_in(:NC)) beta_s(:NC) = z(:NC) - b(:NC)*E(:NC)
		endif
		if (present(Q)) Q = Qval

	contains

!		Q at the phase amounts bb; with derivatives, also gradient (all phases) and Hessian
		subroutine evaluate (bb, Qout, derivatives)
			real(pr), intent(in)  :: bb(NF)
			real(pr), intent(out) :: Qout
			logical, intent(in)   :: derivatives
			integer :: ii, jj, kk
			Qout = sum(bb(:NF))
			do ii = 1, NC
			  E(ii) = sum(bb(:NF)*a(ii,:NF))
			  solid_in(ii) = solid_may(ii)
			  if (solid_in(ii)) solid_in(ii) = z(ii) - b(ii)*E(ii) > 0
			  if (solid_in(ii)) then
			    Qout = Qout + z(ii) - b(ii)*E(ii) - z(ii)*log(z(ii)/b(ii))
			  elseif (z(ii) > 0) then
			    Qout = Qout - z(ii)*log(E(ii))
			  endif
			enddo
			if (.not. derivatives) return
			g(:NF) = 1
			H(:NF,:NF) = 0
			do ii = 1, NC
			  if (solid_in(ii)) then
			    g(:NF) = g(:NF) - b(ii)*a(ii,:NF)
			  else
			    g(:NF) = g(:NF) - z(ii)*a(ii,:NF)/E(ii)
			    do kk = 1, NF
			      do jj = 1, NF
			        H(jj,kk) = H(jj,kk) + z(ii)*a(ii,jj)*a(ii,kk)/E(ii)**2
			      enddo
			    enddo
			  endif
			enddo
		endsubroutine evaluate

	endsubroutine rr_multi
!-------------------------------------------------------------------------------
!
!	Classic two-phase Rachford-Rice (book ch. 10): with K_i = y_i/x_i, the amount beta of
!	the y phase is the root of
!
!	   f(beta) = sum_i z_i (K_i - 1)/t_i,      t_i = 1 + (K_i - 1) beta,
!
!	with x_i = z_i/t_i, y_i = K_i x_i. f' = -sum_i z_i (K_i - 1)^2/t_i^2 < 0: f is
!	monotone (it is the derivative of the convex Q(beta) = -sum_i z_i ln t_i), so the
!	root is unique in the interval where all t_i > 0 and a bracketed Newton converges.
!	It is rr_multi for two phases without solids (same result), without the matrices.
!
!	Bounds (Whitson and Michelsen 1989): x_i <= 1 and y_i <= 1 at the solution give
!	   beta_min = max_{K_i > 1} (K_i z_i - 1)/(K_i - 1),
!	   beta_max = min_{K_i < 1} (1 - z_i)/(1 - K_i),
!	tighter than the asymptotes 1/(1 - K_max), 1/(1 - K_min). Non-negative flash (default):
!	[max(0, beta_min), min(1, beta_max)], and if f(0) <= 0 (sum z K <= 1) beta = 0, if
!	f(1) >= 0 (sum z/K <= 1) beta = 1: the absent phase then has the "mole fractions" of
!	the incipient phase (y = K z or x = z/K, not normalized), as in rr_multi. Negative
!	flash (negative = .true.): the root in [beta_min, beta_max], possibly outside [0, 1].
!
!	If beta > 1/2, the problem is solved for the x phase (K -> 1/K, beta -> 1 - beta), so
!	that the smaller phase amount, and the t_i near it, are obtained with full relative
!	precision. The result gives both amounts (beta and beta_x = 1 - beta, each computed
!	directly).
!
!	Newton on g(beta) = (beta - a)(c - beta) f(beta), a = 1/(1 - K_max), c = 1/(1 - K_min)
!	(the asymptotes of f; Leibovici and Neoschil 1992), safeguarded by the bracket of the
!	root (bisection if a step leaves it). g has the root of f and removes its two nearest
!	poles, so it is much more linear near them. Compared (2026-12-01) on the 6586 two-phase
!	calls to PITON of the 32 GC3 inputs and on 8437 synthetic cases (K up to e^40, feeds
!	down to 1e-12): Newton on f, 3.90 and 7.1 iterations on average; on
!	xi = ln[(beta - beta_min)/(beta_max - beta)], 5.4 and 7.9; on g, 3.33 and 4.1; same
!	cost per iteration.
!
!	NC: components. z(NC): feed (sum 1). lnK(NC): ln K_i = ln(y_i/x_i).
!	beta (inout): estimate (used if inside the interval) and result (amount of the y phase).
!	x(NC), y(NC) (out). info (out): MF_OK, MF_NO_CONV, or MF_BAD_INPUT (negative flash
!	without a root: all K_i on the same side of 1).
!	beta_x (optional, out): amount of the x phase. nIter (optional, out): iterations.
!	tol (optional): relative on the smaller phase amount (default 1e-14).
!
	subroutine rr_classic (NC, z, lnK, beta, x, y, info, beta_x, nIter, tol, negative)

		integer, intent(in)             :: NC
		real(pr), intent(in)            :: z(NC), lnK(NC)
		real(pr), intent(inout)         :: beta
		real(pr), intent(out)           :: x(NC), y(NC)
		integer, intent(out)            :: info
		real(pr), intent(out), optional :: beta_x
		integer, intent(out), optional  :: nIter
		real(pr), intent(in), optional  :: tol
		logical, intent(in), optional   :: negative

		real(pr), parameter :: lnK_max = 700          ! exp overflow guard
		logical  :: neg, swap
		integer  :: i, it
		real(pr) :: K(NCM)                            ! K-factors of the solved problem (1/K if swapped)
		real(pr) :: t(NCM)                            ! t_i = 1 + (K_i - 1) b
		real(pr) :: b                                 ! amount being solved for (beta or 1 - beta)
		real(pr) :: blo, bhi                          ! bracket of the root (f(blo) > 0 > f(bhi))
		real(pr) :: bmin, bmax                        ! interval
		real(pr) :: a, c                              ! asymptotes 1/(1 - K_max), 1/(1 - K_min)
		real(pr) :: f, df, fnoise, b_new, db, tolb
		real(pr) :: s0, s1                            ! sum z K, sum z/K

		tolb = 1E-14_pr
		if (present(tol)) tolb = tol
		neg = .false.
		if (present(negative)) neg = negative
		info = MF_OK
		if (present(nIter)) nIter = 0
		do i = 1, NC
		  K(i) = exp(max(min(lnK(i), lnK_max), -lnK_max))
		enddo

!		Interval of the root
		s0 = 0; s1 = 0
		do i = 1, NC
		  if (z(i) <= 0) cycle
		  s0 = s0 + z(i)*K(i); s1 = s1 + z(i)/K(i)
		enddo
		call interval ()
		if (.not. neg) then
!		  One phase: f(0) <= 0 or f(1) >= 0
		  if (s0 <= 1) then
		    beta = 0
		    x(:NC) = z(:NC); y(:NC) = K(:NC)*z(:NC)
		    if (present(beta_x)) beta_x = 1
		    return
		  elseif (s1 <= 1) then
		    beta = 1
		    y(:NC) = z(:NC); x(:NC) = z(:NC)/K(:NC)
		    if (present(beta_x)) beta_x = 0
		    return
		  endif
		elseif (bmin == -huge(1.0_pr) .or. bmax == huge(1.0_pr)) then
		  info = MF_BAD_INPUT
		  return
		endif

!		Side of the root: if beta > 1/2, solve for the x phase (with K' = 1/K and
!		b' = 1 - beta, t'_i = t_i/K_i and f'(b') = -f(beta)). Decided with f(1/2), not
!		with the midpoint of the interval: near beta = 1 the interval may be narrower than
!		the resolution of beta. The bounds are computed again with K' (not as 1 - bmax,
!		1 - bmin, which lose the relative precision of a small b').
		if (bmin >= 0.5_pr) then
		  swap = .true.
		elseif (bmax <= 0.5_pr) then
		  swap = .false.
		else
		  call fval (0.5_pr)
		  swap = f > 0
		endif
		if (swap) then
		  K(:NC) = 1/K(:NC)
		  call interval ()
		  b = 1 - beta
		else
		  b = beta
		endif
!		Bracket: the half of the interval with the root, by the sign of f at the midpoint of
!		the interval of the problem solved (if the root is very close to 1 - b', the midpoint
!		of the original interval is too imprecise to decide)
		blo = bmin; bhi = bmax
		call fval ((bmin + bmax)/2)
		if (f > 0) then
		  blo = (bmin + bmax)/2
		else
		  bhi = (bmin + bmax)/2
		endif
		if (.not. (b > blo .and. b < bhi)) b = (blo + bhi)/2
		a = 1/(1 - maxval(K(:NC), mask = z(:NC) > 0))
		c = 1/(1 - minval(K(:NC), mask = z(:NC) > 0))

		info = MF_NO_CONV
		do it = 1, maxIt
		  if (present(nIter)) nIter = it
		  call fval (b)
		  df = 0; fnoise = 0
		  do i = 1, NC
		    if (z(i) <= 0) cycle
		    df = df - z(i)*((K(i) - 1)/t(i))**2
		    fnoise = fnoise + z(i)*abs((K(i) - 1)/t(i))
		  enddo
		  fnoise = 4*epsilon(1.0_pr)*fnoise
		  if (f > 0) then
		    blo = b
		  else
		    bhi = b
		  endif
		  if (abs(f) <= fnoise) then
		    info = MF_OK
		    exit
		  endif
!		  Newton on g = (b - a)(c - b) f:  g' = (a + c - 2b) f + (b - a)(c - b) f'
		  b_new = b - (b - a)*(c - b)*f/((a + c - 2*b)*f + (b - a)*(c - b)*df)
		  if (.not. (b_new > blo .and. b_new < bhi)) b_new = (blo + bhi)/2
		  db = b_new - b
		  b = b_new
		  if (abs(db) <= tolb*abs(b) .or. bhi - blo <= tolb*abs(b)) then
		    info = MF_OK
		    exit
		  endif
		enddo

!		Results (t at the final b)
		call fval (b)
		do i = 1, NC
		  if (z(i) > 0) then
		    x(i) = z(i)/t(i)
		  else
		    x(i) = 0
		  endif
		  y(i) = K(i)*x(i)
		enddo
		if (swap) then
		  t(:NC) = x(:NC); x(:NC) = y(:NC); y(:NC) = t(:NC)
		  beta = 1 - b
		  if (present(beta_x)) beta_x = b
		else
		  beta = b
		  if (present(beta_x)) beta_x = 1 - b
		endif

	contains

!		Bounds bmin, bmax of the root for the current K (clipped to [0, 1] unless negative)
		subroutine interval ()
			integer  :: ii
			real(pr) :: zc                       ! 1 - z_i (sum of the others if z_i > 1/2: no cancellation)
			bmin = -huge(1.0_pr); bmax = huge(1.0_pr)
			do ii = 1, NC
			  if (z(ii) <= 0) cycle
			  zc = 1 - z(ii)
			  if (z(ii) > 0.5_pr) zc = sum(z(:ii-1)) + sum(z(ii+1:NC))
			  if (K(ii) > 1) then
			    bmin = max(bmin, (K(ii)*z(ii) - 1)/(K(ii) - 1))
			  elseif (K(ii) < 1) then
			    bmax = min(bmax, zc/(1 - K(ii)))
			  endif
			enddo
			if (.not. neg) then
			  bmin = max(bmin, 0.0_pr); bmax = min(bmax, 1.0_pr)
			endif
		endsubroutine interval

!		f and t_i at bb
		subroutine fval (bb)
			real(pr), intent(in) :: bb
			integer :: ii
			f = 0
			do ii = 1, NC
			  t(ii) = 1 + (K(ii) - 1)*bb
			  if (z(ii) > 0) f = f + z(ii)*(K(ii) - 1)/t(ii)
			enddo
		endsubroutine fval

	endsubroutine rr_classic

endmodule rr_multiphase
