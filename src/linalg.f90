!===============================================================================
!  linalg: dense linear algebra for small systems (Newton steps of the algorithms).
!
!  lu_factor: LU factorization with partial pivoting (in place, as LUDCMP).
!  lu_solve:  solves A x = b with the factorization (b is replaced by x).
!  chol_factor, chol_solve: Cholesky factorization A = L L^T of a symmetric matrix
!             (fails, info > 0, if A is not positive definite) and solution of A x = b.
!  trust_region_step: step of a trust-region Newton method (Michelsen and Mollerup 2007,
!             ch. 9 eq. 20): (H + eta I) s = -g with eta >= 0 such that H + eta I is
!             positive definite and |s| <= delta.
!  chol_modified: modified Cholesky factorization of Gill and Murray (SPLIT of GC3):
!             L L^T = H + E, E diagonal >= 0, so that a descent direction is obtained when H
!             is not positive definite. chol_solve then gives (H + E) s = b.
!===============================================================================
module linalg

	use thermo_models, only: pr
	implicit none

	private
	public :: lu_factor, lu_solve, chol_factor, chol_solve, trust_region_step, chol_modified

contains

!-------------------------------------------------------------------------------
!	info = 0: ok; info = k > 0: zero pivot in column k (singular matrix).
subroutine lu_factor (n, A, piv, info)

	integer, intent(in)     :: n
	real(pr), intent(inout) :: A(n,n)
	integer, intent(out)    :: piv(n), info

	integer  :: i, k, p
	real(pr) :: fila(n)

	info = 0
	do k = 1, n
	  p = k - 1 + maxloc(abs(A(k:n,k)), 1)
	  piv(k) = p
	  if (A(p,k) == 0) then
	    if (info == 0) info = k
	    cycle
	  endif
	  if (p /= k) then
	    fila = A(k,:); A(k,:) = A(p,:); A(p,:) = fila
	  endif
	  do i = k + 1, n
	    A(i,k) = A(i,k)/A(k,k)
	    A(i,k+1:n) = A(i,k+1:n) - A(i,k)*A(k,k+1:n)
	  enddo
	enddo

endsubroutine lu_factor
!-------------------------------------------------------------------------------
subroutine lu_solve (n, A, piv, b)

	integer, intent(in)     :: n, piv(n)
	real(pr), intent(in)    :: A(n,n)
	real(pr), intent(inout) :: b(n)

	integer  :: i, k
	real(pr) :: t

	do k = 1, n
	  if (piv(k) /= k) then
	    t = b(k); b(k) = b(piv(k)); b(piv(k)) = t
	  endif
	enddo
	do i = 2, n
	  b(i) = b(i) - dot_product(A(i,:i-1), b(:i-1))
	enddo
	do i = n, 1, -1
	  b(i) = (b(i) - dot_product(A(i,i+1:n), b(i+1:n)))/A(i,i)
	enddo

endsubroutine lu_solve
!-------------------------------------------------------------------------------
!	A = L L^T (only the lower triangle of A is used). info = 0: ok; info = k > 0: the
!	matrix is not positive definite (non-positive pivot k).
subroutine chol_factor (n, A, L, info)

	integer, intent(in)   :: n
	real(pr), intent(in)  :: A(n,n)
	real(pr), intent(out) :: L(n,n)
	integer, intent(out)  :: info

	integer  :: i, j
	real(pr) :: s

	info = 0
	L = 0
	do j = 1, n
	  s = A(j,j) - dot_product(L(j,:j-1), L(j,:j-1))
	  if (s <= 0) then
	    info = j
	    return
	  endif
	  L(j,j) = sqrt(s)
	  do i = j + 1, n
	    L(i,j) = (A(i,j) - dot_product(L(i,:j-1), L(j,:j-1)))/L(j,j)
	  enddo
	enddo

endsubroutine chol_factor
!-------------------------------------------------------------------------------
!	Solves L L^T x = b (b is replaced by x)
subroutine chol_solve (n, L, b)

	integer, intent(in)     :: n
	real(pr), intent(in)    :: L(n,n)
	real(pr), intent(inout) :: b(n)

	integer :: i

	do i = 1, n
	  b(i) = (b(i) - dot_product(L(i,:i-1), b(:i-1)))/L(i,i)
	enddo
	do i = n, 1, -1
	  b(i) = (b(i) - dot_product(L(i+1:n,i), b(i+1:n)))/L(i,i)
	enddo

endsubroutine chol_solve
!-------------------------------------------------------------------------------
!	Trust-region step: s solves (H + eta I) s = -g with the smallest eta >= 0 (found by
!	doubling, starting from a value proportional to the size of H) such that H + eta I is
!	positive definite and |s| <= delta. pred (out): reduction predicted by the quadratic
!	model, -(g.s + s.H.s/2). eta (out): shift used.
subroutine trust_region_step (n, H, g, delta, s, pred, eta)

	integer, intent(in)   :: n
	real(pr), intent(in)  :: H(n,n), g(n), delta
	real(pr), intent(out) :: s(n), pred, eta

	integer  :: i, info, k
	real(pr) :: A(n,n), L(n,n), eta0

	eta = 0
	eta0 = 1E-4_pr*max(maxval(abs(H)), 1E-12_pr)
	do k = 1, 200
	  A = H
	  do i = 1, n
	    A(i,i) = A(i,i) + eta
	  enddo
	  call chol_factor (n, A, L, info)
	  if (info == 0) then
	    s = -g
	    call chol_solve (n, L, s)
	    if (norm2(s) <= delta*(1 + 1E-12_pr)) exit
	  endif
	  eta = max(2*eta, eta0)
	enddo
	pred = -(dot_product(g, s) + dot_product(s, matmul(H, s))/2)

endsubroutine trust_region_step
!-------------------------------------------------------------------------------
!	Modified Cholesky factorization (Gill and Murray; SPLIT of GC3, same operations):
!	L L^T = H + E. Each pivot is at least delta, and the elements of L are bounded by
!	beta_max (column scaled if needed); E(i) = (final pivot)^2 - (original pivot) when the
!	pivot was modified, 0 otherwise. Only the lower triangle of H is used.
!	nmod (out): number of modified pivots.
subroutine chol_modified (n, H, beta_max, delta, L, E, nmod)

	integer, intent(in)   :: n
	real(pr), intent(in)  :: H(n,n), beta_max, delta
	real(pr), intent(out) :: L(n,n), E(n)
	integer, intent(out)  :: nmod

	integer  :: i, j
	logical  :: modified
	real(pr) :: sv, svr, s, xm

	L = 0; E = 0; nmod = 0
	do i = 1, n
	  modified = .false.
	  sv = H(i,i) - dot_product(L(i,:i-1), L(i,:i-1))
	  if (sv < delta*delta) modified = .true.
	  svr = max(sqrt(abs(sv)), delta)
	  xm = 0
	  do j = i + 1, n
	    s = (H(j,i) - dot_product(L(i,:i-1), L(j,:i-1)))/svr
	    xm = max(xm, abs(s))
	    L(j,i) = s
	  enddo
	  if (xm >= beta_max) then                ! elements of L bounded by beta_max
	    modified = .true.
	    xm = xm/beta_max
	    L(i+1:n,i) = L(i+1:n,i)/xm
	    svr = svr*xm
	  endif
	  if (modified) E(i) = svr**2 - sv
	  L(i,i) = svr
	  if (modified) nmod = nmod + 1
	enddo

endsubroutine chol_modified
!-------------------------------------------------------------------------------

endmodule linalg
