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
!===============================================================================
module rr_multiphase

	use thermo_models,    only: pr, NCM
	use multiphase_types, only: NFLM, MF_OK, MF_NO_CONV
	use linalg,           only: lu_factor, lu_solve
	implicit none

	private
	public :: rr_multi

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
!		  A step that no longer changes beta is convergence of the active set too
		  if (maxval(abs(alpha*d(:nA))) <= 4*epsilon(1.0_pr)*max(1.0_pr, maxval(beta(:NF)))) &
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

endmodule rr_multiphase
