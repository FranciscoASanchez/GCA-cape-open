!===============================================================================
!  tpf: L-V flash at specified vapor fraction and T or P (on top of flash_lv).
!
!  Reads the same input format as TPfractionFlash v0.5.3 and writes the same output
!  (output.<name>.txt, thermoOut.<name>.txt), so existing input files can be used and the
!  results compared with TPF. GCA only (model 1) for now. P in atm in input and output, as
!  in TPF (bar inside the calculation).
!
!  Usage: tpf [input]   (default input.txt; FOR01*.DAT database in the current directory)
!
!  Differences with TPF: a non-converged point is reported ("No convergence"); if T is
!  larger than the largest Tc with T specified, the point is flagged and the program goes
!  on (TPF stopped).
!===============================================================================
program tpf

	use thermo_models, only: pr, thermo_model, atm2bar, MODEL_GCA
	use gca_tools,     only: gca_load_legacy
	use flash_lv
	implicit none

	type(thermo_model) :: model
	character(256)     :: input_name
	character(80)      :: name
	character          :: calc_type
	integer  :: inputFile, outputFile, thermoOut, imodel, NC, ng, nh, i, ios, info, nIt
	integer, allocatable  :: idx(:)
	real(pr) :: n(30), T, Patm, P, beta, Ntot
	real(pr), allocatable :: feed(:), K(:), x(:), y(:)
	real(pr) :: Zf(2)
	logical, allocatable  :: gas(:), heavy(:), trace(:)

	input_name = 'input.txt'
	if (command_argument_count() > 0) call get_command_argument(1, input_name)
	open (newunit = inputFile, file = trim(input_name), status = 'old')
	read (inputFile, '(A)') name
	name = adjustl(name)
	write (*, '(/, " Output file = ", A, /)') trim(name)
!	newunit: PARGR uses units 10 to 15 for the FOR01x.DAT database
	open (newunit = outputFile, file = 'output.'//trim(name)//'.txt')
	open (newunit = thermoOut, file = 'thermoOut.'//trim(name)//'.txt')

	read (inputFile, *) imodel, NC
	if (imodel /= MODEL_GCA) stop 'tpf: only the GCA (model 1) for now'
	call gca_load_legacy (model, NC, inputFile, thermoOut, info)
	if (info /= 0) write (*, '(" Warning: dc fit failed for compound ", I0)') info
	close (thermoOut)
	write (outputFile, '(3X, "T(K)    P(atm)      V/F", 3X, 3(" -"), 6X, <NC>(A10, 5X), 5X, "Z")') model%gca%cName(:NC)

	allocate (feed(NC), K(NC), x(NC), y(NC), gas(NC), heavy(NC), trace(NC))
	gas = .false.; heavy = .false.
! This algorithm allows taking into account non-soluble gases and non-volatile compounds.
! (An index present in both lists is a normal compound, as in TPF.)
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

! Succesive flashes will be performed, at user specified conditions until an error occure:
! * Error while reading (iostat <> 0)
! * T,P = 0
! * Sum (n(i)) = 0)
	do
	  read (inputFile, *, iostat = ios) n(:NC), T, Patm, beta, calc_type
	  Ntot = sum(n(:NC))
	  if (ios /= 0 .or. Patm <= 0 .or. T <= 0 .or. Ntot <= 0) exit
! Input mole fractions:
	  feed = n(:NC)/Ntot
	  trace = feed <= 0
	  where (trace) feed = Ntot/6.02E23_pr          ! 1 molecule per mole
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
!		Compounds in small amounts are set to zero, since they don't really do anything to the
!		mixture. The magnitude, however, is arbitrary and may be changed.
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
