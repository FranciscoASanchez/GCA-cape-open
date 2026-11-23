!-------------------------------------------------------------------------------
!  regr.f90: driver de regresión para la GCA nueva (gca_lib.f90).
!
!  Uso:  ./regr.x entrada.txt salida.txt
!
!  Para cada punto (T, V, n) de la entrada llama a GCAEOS_Ar con varias
!  combinaciones de banderas (iTemp, iDer) y escribe, con precisión completa,
!  solo las cantidades que esas banderas definen.
!
!  Después repite todos los puntos en orden inverso con las banderas completas
!  (iTemp = 2, iDer = 2). Si no hay dependencia de la historia de llamadas,
!  esa pasada debe coincidir bit a bit con la pasada directa.
!-------------------------------------------------------------------------------
program regr

	use GCAEOS_parameters
	implicit none

	integer, parameter :: inputFile = 1, outputFile = 2, logFile = 3, maxPts = 200
	integer, parameter :: nComb = 6
	integer, parameter :: combTemp(nComb) = (/ 2, 1, 0, 1, 0, 0 /)
	integer, parameter :: combDer(nComb)  = (/ 2, 1, 1, 2, 2, 0 /)

	character(256)     :: inName, outName
	integer            :: i, ic, ios, ip, NC, nPts
	real(pr)           :: Tp(maxPts), Vp(maxPts)
	real(pr), allocatable :: np(:,:)

	call get_command_argument(1, inName)
	call get_command_argument(2, outName)
	open (unit = inputFile, file = trim(inName), status = 'old')
	open (unit = outputFile, file = trim(outName))
	open (unit = logFile, file = trim(outName)//'.log')

	read (inputFile, *) NC, NG, NGA
	call GCA_PARGR (NC, inputFile, logFile)
	call GCA_PARMOL (NC, inputFile, logFile)
	allocate (np(NC,maxPts))

!	Puntos de estado: T [K], V [L], n(1:NC) [mol], hasta fin de archivo o línea no numérica
	nPts = 0
	do
	  read (inputFile, *, iostat = ios) Tp(nPts+1), Vp(nPts+1), np(:NC,nPts+1)
	  if (ios /= 0) exit
	  nPts = nPts + 1
	  if (nPts == maxPts) exit
	enddo

	write (outputFile, '(A, I3, A, I3, A, I3)') '# NC =', NC, '   NST =', NST, '   puntos =', nPts

!	Pasada directa, todas las combinaciones de banderas
	do ip = 1, nPts
	  do ic = 1, nComb
	    call evaluar (ip, combTemp(ic), combDer(ic), 'D')
	  enddo
	enddo

!	Pasada inversa, banderas completas
	do ip = nPts, 1, -1
	  call evaluar (ip, 2, 2, 'R')
	enddo

	close (outputFile)
	close (logFile)

contains

	subroutine evaluar (ip, iTemp, iDer, pasada)

		integer, intent(in)      :: ip, iTemp, iDer
		character(1), intent(in) :: pasada

		real(pr) :: Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3
		real(pr) :: Arn(NC), ArVn(NC), ArTn(NC), Arn2(NC,NC)
		integer  :: j

!		Siempre con t_deriv = 2: con t_deriv = 1, GCA_T_parameters usa T2 sin
!		inicializar en dDeldT (bug del original, ver CLAUDE.md).
		call GCA_T_parameters (Tp(ip), NC, 2)
		call GCAEOS_Ar (NC, iDer, iTemp, Tp(ip), Vp(ip), np(:NC,ip), Ar, ArV, ArT, ArTV, ArV2, ArT2, &
		                Arn, ArVn, ArTn, Arn2, ArV3)

		write (outputFile, '(A, A, I3, A, I1, A, I1)') pasada, ' punto', ip, '  iTemp=', iTemp, '  iDer=', iDer
		write (outputFile, 100) 'Ar  ', Ar
		write (outputFile, 100) 'ArV ', ArV
		write (outputFile, 100) 'ArV2', ArV2
		write (outputFile, 100) 'ArV3', ArV3
		if (iTemp >= 1) then
		  write (outputFile, 100) 'ArT ', ArT
		  write (outputFile, 100) 'ArTV', ArTV
		endif
		if (iTemp >= 2) write (outputFile, 100) 'ArT2', ArT2
		if (iDer >= 1) then
		  write (outputFile, 100) 'Arn ', Arn(:NC)
		  write (outputFile, 100) 'ArVn', ArVn(:NC)
		  if (iTemp >= 1) write (outputFile, 100) 'ArTn', ArTn(:NC)
		endif
		if (iDer >= 2) then
		  do j = 1, NC
		    write (outputFile, 100) 'Arn2', Arn2(:NC,j)
		  enddo
		endif

100		format (A4, *(1X, ES24.16E3))

	endsubroutine evaluar

endprogram regr
