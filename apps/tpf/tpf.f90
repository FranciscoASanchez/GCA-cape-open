!===============================================================================
!  tpf: flash L-V con fracción vaporizada y T o P especificada (sobre flash_lv).
!
!  Lee el mismo formato de entrada que TPfractionFlash v0.5.3 y escribe la misma salida
!  (output.<nombre>.txt, thermoOut.<nombre>.txt), para usar las entradas existentes y
!  compararse con TPF. Por ahora solo la GCA (modelo 1). P en atm en la entrada y la
!  salida, como TPF (bar dentro del cálculo).
!
!  Uso: tpf [entrada]   (por defecto input.txt; la base FOR01*.DAT en el directorio actual)
!
!  Diferencias con TPF: un punto sin convergencia se informa ("No convergence"); si T es
!  mayor que el máximo Tc con T especificada, el punto se marca y se sigue (TPF terminaba).
!===============================================================================
program tpf

	use thermo_models, only: pr, thermo_model, atm2bar, MODEL_GCA
	use gca_tools,     only: gca_load_legacy
	use flash_lv
	implicit none

	type(thermo_model) :: model
	character(256)     :: archivo
	character(80)      :: name
	character          :: calc_type
	integer  :: inputFile, outputFile, thermoOut, imodel, NC, ng, nh, i, ios, info, nIt
	integer, allocatable  :: idx(:)
	real(pr) :: n(30), T, Patm, P, beta, Ntot
	real(pr), allocatable :: feed(:), K(:), x(:), y(:)
	real(pr) :: Zf(2)
	logical, allocatable  :: gas(:), heavy(:), trace(:)

	archivo = 'input.txt'
	if (command_argument_count() > 0) call get_command_argument(1, archivo)
	open (newunit = inputFile, file = trim(archivo), status = 'old')
	read (inputFile, '(A)') name
	name = adjustl(name)
	write (*, '(/, " Output file = ", A, /)') trim(name)
!	newunit: PARGR usa las unidades 10 a 15 para la base FOR01x.DAT
	open (newunit = outputFile, file = 'output.'//trim(name)//'.txt')
	open (newunit = thermoOut, file = 'thermoOut.'//trim(name)//'.txt')

	read (inputFile, *) imodel, NC
	if (imodel /= MODEL_GCA) stop 'tpf: por ahora solo la GCA (modelo 1)'
	call gca_load_legacy (model, NC, inputFile, thermoOut, info)
	if (info /= 0) write (*, '(" Aviso: falló el reajuste de dc del compuesto ", I0)') info
	close (thermoOut)
	write (outputFile, '(3X, "T(K)    P(atm)      V/F", 3X, 3(" -"), 6X, <NC>(A10, 5X), 5X, "Z")') model%gca%cName(:NC)

	allocate (feed(NC), K(NC), x(NC), y(NC), gas(NC), heavy(NC), trace(NC))
	gas = .false.; heavy = .false.
!	Gases permanentes y pesados (un índice en ambas listas: normal, como TPF)
	read (inputFile, *) ng
	if (ng > 0) then
	  allocate (idx(ng)); read (inputFile, *) idx
	  gas(idx) = .true.; deallocate (idx)
	endif
	read (inputFile, *) nh
	if (nh > 0) then
	  allocate (idx(nh)); read (inputFile, *) idx
	  do i = 1, nh
	    if (gas(idx(i))) then
	      gas(idx(i)) = .false.
	    else
	      heavy(idx(i)) = .true.
	    endif
	  enddo
	endif

	do
	  read (inputFile, *, iostat = ios) n(:NC), T, Patm, beta, calc_type
	  Ntot = sum(n(:NC))
	  if (ios /= 0 .or. Patm <= 0 .or. T <= 0 .or. Ntot <= 0) exit
	  feed = n(:NC)/Ntot
	  trace = feed <= 0
	  where (trace) feed = Ntot/6.02E23_pr
	  beta = min(max(beta, 0.0_pr), 1.0_pr)
	  P = Patm*atm2bar
	  call flash_beta (model, NC, calc_type, T, P, feed, beta, K, x, y, Zf, info, gas, heavy, trace, nIt)
	  Patm = P/atm2bar
	  call escribe ()
	enddo
	close (inputFile)
	close (outputFile)

contains

	subroutine escribe ()
		real(pr) :: w(NC,2)
		if (info == FLASH_THERMO .or. info == FLASH_INIT .or. info == FLASH_T_SC) then
		  write (outputFile, '(2X, F7.2, 2X, G10.4, 2X, F5.3, " No VLE found at this conditions", ///)') T, Patm, beta
		  return
		endif
		w(:,1) = y; w(:,2) = x
		where (trace) 
		  w(:,1) = 0; w(:,2) = 0
		endwhere
		where (gas) K = 1E100_pr
		where (heavy) K = 1E-100_pr
		write (outputFile, '(2X, F7.2, 2X, G10.4, 2X, G10.4, "  y = [ ", <NC>(G14.8, X), " ] ", F10.7, /, &
		&                              3(" -"), 28X, " x = [ ", <NC>(G14.8, X), " ] ", F10.7, /, &
		&                          3(" -"), 24X, " ln(K) = [ ", <NC>(G14.8, X), " ] ", / )') &
		&                          T, Patm, beta, (w(:,i), Zf(i), i = 1, 2), log(K)
		if (info == FLASH_NO_CONV) write (outputFile, '(2X, "No convergence (", I0, " iterations)", /)') nIt
	endsubroutine escribe

endprogram tpf
