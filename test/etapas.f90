!-------------------------------------------------------------------------------
!  etapas.f90: verifica la reutilización de la etapa V de gca_Ar (área de trabajo).
!
!  Uso:  ./etapas.x entrada.txt
!     entrada.txt: modelo GCA y puntos "T V n(1..NC)".
!
!  Para cada punto, con UNA misma área de trabajo para todos los puntos:
!    a) iDer = iTemp = 0 y luego iDer = iTemp = 2 en el mismo V (la segunda reusa la
!       etapa V), b) iDer = iTemp = 1 en el mismo V, c) iDer = iTemp = 2 en V*1.01.
!  a) y b) deben coincidir BIT A BIT con la llamada sin área de trabajo. En c), con
!  asociación por la vía numérica (OptiNewton), la continuación de Xs cambia el punto de
!  partida de la iteración: se exige coincidencia a 1e-12 relativo.
!-------------------------------------------------------------------------------
program etapas

	use gca_model
	implicit none

	type(gca_data) :: g
	type(gca_work) :: w
	character(256) :: arg
	integer  :: ios, NC, ip, nMal
	real(pr) :: T, V, n(NCM), peorC

	call get_command_argument(1, arg)
	open (1, file = trim(arg), status = 'old'); open (3, status = 'scratch')
	call gca_read (g, 1, 3)
	NC = g%NC
	nMal = 0; ip = 0; peorC = 0
	call gca_work_reset (w)
	do
	  read (1, *, iostat = ios) T, V, n(:NC)
	  if (ios /= 0) exit
	  ip = ip + 1
	  call compara (V, 0, 2, 'a')                ! 0,0 con área y después 2,2 con área
	  call compara (V, -1, 1, 'b')               ! 1,1 con área (etapa V en caché)
	  call compara (V*1.01_pr, -1, 2, 'c')       ! otro V
	enddo
	write (*, '(A, A, A, I3, A, I3, A, ES9.2)') '# ', trim(arg), '   puntos:', ip, '   diferencias:', nMal, &
	  '   (caso c, máx. dif. relativa:', peorC
	write (*, '(A)') ')'

contains

!	Si iPrev >= 0, hace antes una llamada con iDer = iTemp = iPrev usando el área de trabajo
	subroutine compara (Vx, iPrev, iD, caso)

		real(pr), intent(in)     :: Vx
		integer, intent(in)      :: iPrev, iD
		character(1), intent(in) :: caso
		real(pr) :: a(7), b(7), an(NC,3), bn(NC,3), a2(NC,NC), b2(NC,NC), tol

		if (iPrev >= 0) call llama (Vx, iPrev, .true., b, bn, b2)
		call llama (Vx, iD, .false., a, an, a2)
		call llama (Vx, iD, .true., b, bn, b2)
		tol = 0
		if (caso == 'c') tol = 1E-12_pr
		if (dif(a(1:4), b(1:4)) > tol) call mal (caso, 'Ar, ArV, ArV2, ArV3', dif(a(1:4), b(1:4)))
		if (iD >= 1) then
		  if (dif(a(5:6), b(5:6)) > tol) call mal (caso, 'ArT, ArTV', dif(a(5:6), b(5:6)))
		  if (dif(reshape(an, [3*NC]), reshape(bn, [3*NC])) > tol) &
		    call mal (caso, 'Arn, ArVn, ArTn', dif(reshape(an, [3*NC]), reshape(bn, [3*NC])))
		endif
		if (iD >= 2) then
		  if (dif(a(7:7), b(7:7)) > tol) call mal (caso, 'ArT2', dif(a(7:7), b(7:7)))
!		  Arn2 de un componente asociativo en traza está mal condicionado (CLAUDE.md, hallazgo 8):
!		  amplifica las diferencias de redondeo de Xs hasta ~1e-8; en c) se tolera 1e-6.
		  if (dif(reshape(a2, [NC*NC]), reshape(b2, [NC*NC])) > max(tol, merge(1E-6_pr, 0.0_pr, caso == 'c'))) &
		    call mal (caso, 'Arn2', dif(reshape(a2, [NC*NC]), reshape(b2, [NC*NC])))
		endif
		if (caso == 'c') peorC = max(peorC, dif(a(1:7), b(1:7)), dif(reshape(an, [3*NC]), reshape(bn, [3*NC])))

	endsubroutine compara

	subroutine mal (caso, que, d)
		character(*), intent(in) :: caso, que
		real(pr), intent(in)     :: d
		nMal = nMal + 1
		write (*, '(A, I3, A, A, A, A, A, ES9.2)') '  punto', ip, '  caso ', caso, ': difiere ', que, '  rel =', d
	endsubroutine mal

!	Máxima diferencia relativa (respecto del máximo |a| del arreglo)
	real(pr) function dif (a, b)
		real(pr), intent(in) :: a(:), b(:)
		dif = maxval(abs(a - b))/max(maxval(abs(a)), tiny(1.0_pr))
	endfunction dif

	subroutine llama (Vx, iD, conArea, r, rn, r2)

		real(pr), intent(in)  :: Vx
		integer, intent(in)   :: iD
		logical, intent(in)   :: conArea
		real(pr), intent(out) :: r(7), rn(NC,3), r2(NC,NC)

		rn = 0; r2 = 0
		if (conArea) then
		  call gca_Ar (g, NC, iD, iD, T, Vx, n(:NC), r(1), r(2), r(5), r(6), r(3), r(7), &
		               rn(:,1), rn(:,2), rn(:,3), r2, r(4), w)
		else
		  call gca_Ar (g, NC, iD, iD, T, Vx, n(:NC), r(1), r(2), r(5), r(6), r(3), r(7), &
		               rn(:,1), rn(:,2), rn(:,3), r2, r(4))
		endif

	endsubroutine llama

endprogram etapas
