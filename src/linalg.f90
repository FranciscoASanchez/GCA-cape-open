!===============================================================================
!  linalg: álgebra lineal densa para sistemas chicos (Newton de los algoritmos).
!
!  lu_factor: factorización LU con pivoteo parcial (en el lugar, como LUDCMP).
!  lu_solve:  resuelve A x = b con la factorización (b se reemplaza por x).
!===============================================================================
module linalg

	use thermo_models, only: pr
	implicit none

	private
	public :: lu_factor, lu_solve

contains

!-------------------------------------------------------------------------------
!	info = 0: ok; info = k > 0: pivote nulo en la columna k (matriz singular).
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

endmodule linalg
