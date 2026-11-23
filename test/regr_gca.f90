!-------------------------------------------------------------------------------
!  regr_gca.f90: driver de regresión para gca_model (src/gca_model.f90), llamado
!  a través del contenedor y despachador de thermo_models (src/thermo_models.f90).
!
!  Uso:  ./regr_gca.x entrada1.txt salida1.txt [entrada2.txt salida2.txt]
!
!  Misma salida que ref/gca_nueva/regr.f90: para cada punto (T, V, n) llama a
!  gca_Ar con 6 combinaciones de (iTemp, iDer) y luego repite los puntos en
!  orden inverso con las banderas completas.
!
!  Con dos entradas carga DOS INSTANCIAS del modelo en el mismo programa y
!  alterna las llamadas entre ellas punto a punto. Cada salida debe coincidir
!  con la referencia de su sistema evaluado por separado.
!-------------------------------------------------------------------------------
program regr_gca

	use thermo_models
	use gca_model, only: gca_read
	implicit none

	integer, parameter :: maxPts = 200, maxInst = 2
	integer, parameter :: nComb = 6
	integer, parameter :: combTemp(nComb) = (/ 2, 1, 0, 1, 0, 0 /)
	integer, parameter :: combDer(nComb)  = (/ 2, 1, 1, 2, 2, 0 /)

	type(thermo_model) :: model(maxInst)
	character(256)     :: inName, outName
	integer            :: ic, ios, ip, k, nInst, nPts(maxInst), outUnit(maxInst)
	real(pr)           :: Tp(maxPts,maxInst), Vp(maxPts,maxInst), np(NCM,maxPts,maxInst)

	nInst = command_argument_count()/2
	do k = 1, nInst

	  call get_command_argument(2*k - 1, inName)
	  call get_command_argument(2*k, outName)
	  open (unit = 1, file = trim(inName), status = 'old')
	  open (unit = 3, file = trim(outName)//'.log')
	  model(k)%id = MODEL_GCA
	  call gca_read (model(k)%gca, 1, 3)
	  close (3)

	  nPts(k) = 0
	  do
	    read (1, *, iostat = ios) Tp(nPts(k)+1,k), Vp(nPts(k)+1,k), np(:model(k)%gca%NC,nPts(k)+1,k)
	    if (ios /= 0) exit
	    nPts(k) = nPts(k) + 1
	    if (nPts(k) == maxPts) exit
	  enddo
	  close (1)

!	  newunit: GCA_PARGR usa las unidades 10-15 por número fijo
	  open (newunit = outUnit(k), file = trim(outName))
	  write (outUnit(k), '(A, I3, A, I3, A, I3)') '# NC =', model(k)%gca%NC, '   NST =', model(k)%gca%NST, '   puntos =', nPts(k)

	enddo

!	Pasada directa: punto a punto, alternando instancias
	do ip = 1, maxval(nPts(:nInst))
	  do k = 1, nInst
	    if (ip > nPts(k)) cycle
	    do ic = 1, nComb
	      call evaluar (k, ip, combTemp(ic), combDer(ic), 'D')
	    enddo
	  enddo
	enddo

!	Pasada inversa, banderas completas
	do ip = maxval(nPts(:nInst)), 1, -1
	  do k = 1, nInst
	    if (ip > nPts(k)) cycle
	    call evaluar (k, ip, 2, 2, 'R')
	  enddo
	enddo

	do k = 1, nInst
	  close (outUnit(k))
	enddo

contains

	subroutine evaluar (k, ip, iTemp, iDer, pasada)

		integer, intent(in)      :: k, ip, iTemp, iDer
		character(1), intent(in) :: pasada

		integer  :: j, NC, u
		real(pr) :: Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3
		real(pr) :: Arn(NCM), ArVn(NCM), ArTn(NCM), Arn2(NCM,NCM)

		NC = model(k)%gca%NC
		u = outUnit(k)
		call thermo_Ar (model(k), NC, iDer, iTemp, Tp(ip,k), Vp(ip,k), np(:NC,ip,k), Ar, ArV, ArT, ArTV, ArV2, ArT2, &
		             Arn(:NC), ArVn(:NC), ArTn(:NC), Arn2(:NC,:NC), ArV3)

		write (u, '(A, A, I3, A, I1, A, I1)') pasada, ' punto', ip, '  iTemp=', iTemp, '  iDer=', iDer
		write (u, 100) 'Ar  ', Ar
		write (u, 100) 'ArV ', ArV
		write (u, 100) 'ArV2', ArV2
		write (u, 100) 'ArV3', ArV3
		if (iTemp >= 1) then
		  write (u, 100) 'ArT ', ArT
		  write (u, 100) 'ArTV', ArTV
		endif
		if (iTemp >= 2) write (u, 100) 'ArT2', ArT2
		if (iDer >= 1) then
		  write (u, 100) 'Arn ', Arn(:NC)
		  write (u, 100) 'ArVn', ArVn(:NC)
		  if (iTemp >= 1) write (u, 100) 'ArTn', ArTn(:NC)
		endif
		if (iDer >= 2) then
		  do j = 1, NC
		    write (u, 100) 'Arn2', Arn2(:NC,j)
		  enddo
		endif

100		format (A4, *(1X, ES24.16E3))

	endsubroutine evaluar

endprogram regr_gca
