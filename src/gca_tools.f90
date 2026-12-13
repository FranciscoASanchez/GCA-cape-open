!===============================================================================
!  gca_tools: GCA-EOS specific routines that need algorithms (they do not fit in
!  gca_model, which is below the algorithms).
!
!  - gca_fit_dc: fits the critical diameter d_c of a compound to reproduce a saturation
!    pressure (usual practice of the author).
!  - gca_load_legacy: loads a model with the TPfractionFlash/GC3 input format and fits d_c
!    as the old PARMOL.
!
!  Units: those of the model for input pressures (atm), bar for the calculation.
!===============================================================================
module gca_tools

	use thermo_models, only: pr, thermo_model, MODEL_GCA, atm2bar
	use gca_model,     only: gca_read_legacy, gca_invalidate_cache
	use saturation,    only: psat_pure
	implicit none

	private
	public :: gca_fit_dc, gca_load_legacy, atm2bar


contains

!-------------------------------------------------------------------------------
!
!	Fits model%gca%dc(i) so that the saturation pressure of pure compound i at T is Pfit
!	[bar] ("fits dc(i) to reproduce the vapor pressure datum", as in PARMOL). Newton in d_c
!	on ln(Psat_calc/Pfit), with a finite-difference derivative (relative step 1e-6),
!	step limited to 5 % of d_c (as the old PARMOL).
!	info: 0 ok; 1 not converged; 2 the saturation pressure could not be calculated.
!
subroutine gca_fit_dc (model, NC, i, T, Pfit, info, nIt)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, i
	real(pr), intent(in)              :: T, Pfit
	integer, intent(out)              :: info
	integer, intent(out), optional    :: nIt

	integer, parameter  :: maxIt = 50
	real(pr), parameter :: h = 1E-6_pr
	integer  :: it, inf, k
	real(pr) :: dc, P1, P2, f1, f2, del

	info = 1
	dc = model%gca%dc(i)
!	Initial pressure guess: approximate Antoine equation of the model (in atm)
	P1 = exp(model%gca%HA(i) + model%gca%HB(i)/T)*atm2bar
	do it = 1, maxIt
	  call psat_con_dc (dc, P1, inf)
	  if (inf /= 0 .and. it == 1) then
!	    no saturation at T with the initial d_c (T above the critical temperature of the model, e.g. a d_c
!	    estimated from a poor Pc): smaller d_c (stronger attraction, higher critical temperature), up to 20
!	    steps of 5 %
	    do k = 1, 20
	      dc = 0.95_pr*dc
	      P1 = exp(model%gca%HA(i) + model%gca%HB(i)/T)*atm2bar
	      call psat_con_dc (dc, P1, inf)
	      if (inf == 0) exit
	    enddo
	  endif
	  if (inf /= 0) then
	    info = 2
	    exit
	  endif
	  f1 = log(P1/Pfit)
	  if (abs(f1) < 1E-12_pr) then
	    info = 0
	    exit
	  endif
	  P2 = P1
	  call psat_con_dc (dc*(1 + h), P2, inf)
	  if (inf /= 0) then
	    info = 2
	    exit
	  endif
	  f2 = log(P2/Pfit)
	  del = -f1/((f2 - f1)/(dc*h))
	  if (abs(del) > 0.05_pr*dc) del = sign(0.05_pr*dc, del)
	  dc = dc + del
	  if (abs(del) < 1E-14_pr*dc) then
	    info = 0
	    exit
	  endif
	enddo
	call fija_dc (dc)
	if (present(nIt)) nIt = it

contains

	subroutine fija_dc (d)
		real(pr), intent(in) :: d
		model%gca%dc(i) = d
		call gca_invalidate_cache (model%gca)
	endsubroutine fija_dc

	subroutine psat_con_dc (d, P, inf)
		real(pr), intent(in)    :: d
		real(pr), intent(inout) :: P
		integer, intent(out)    :: inf
		call fija_dc (d)
		call psat_pure (model, NC, i, T, P, inf)
	endsubroutine psat_con_dc

endsubroutine gca_fit_dc
!-------------------------------------------------------------------------------
!
!	Loads a GCA model with the TPfractionFlash/GC3 input format (after the "model NC"
!	line, read by the caller) and fits d_c as the old PARMOL: for each compound with
!	Tsat > 0.1 K or omega > 1e-8, to (Tsat, Psat) or, if Tsat = 0, to
!	(0.7 Tc, Pc 10^-(1+omega)). Writes to outputFile the table of pure-compound properties
!	(with the fitted d_c), with the same format as the old PARMOL.
!	info: 0 ok; if a fit fails, the index of the first compound that failed; -1 error reading the input
!	or the group databases, -2 more compounds or groups than the dimensions (no stop).
!	data_dir (optional): directory of the group databases FOR010.DAT ... FOR015.DAT (with its final
!	separator; default: the current directory).
!	fit_omega (optional, default .true.): .false. fits d_c only to (Tsat, Psat), never to the point
!	from omega (the compound database, whose d_c is already fitted, gives omega as a property).
!
subroutine gca_load_legacy (model, NC, inputFile, outputFile, info, data_dir, fit_omega)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, inputFile, outputFile
	integer, intent(out)              :: info
	character(*), intent(in), optional :: data_dir
	logical, intent(in), optional     :: fit_omega

	integer  :: i, inf
	real(pr) :: T, P, om_min

	model%id = MODEL_GCA
	model%gca%data_dir = ''
	if (present(data_dir)) model%gca%data_dir = data_dir
	call gca_read_legacy (model%gca, NC, inputFile, outputFile, info)
	if (info /= 0) then
	  info = -info
	  return
	endif
	om_min = 1.D-8
	if (present(fit_omega)) then
	  if (.not. fit_omega) om_min = huge(1.0_pr)
	endif
	do i = 1, NC
	  if (model%gca%Tsat(i) > 1.D-1 .or. model%gca%omega(i) > om_min) then
	    T = model%gca%Tsat(i)
	    P = model%gca%Psat(i)
	    if (model%gca%Tsat(i) < 1.D-7) then
	      T = 0.7_pr*model%gca%TC(i)
	      P = model%gca%PC(i)*exp(-(1 + model%gca%omega(i))*2.3026_pr)
	    endif
	    call gca_fit_dc (model, NC, i, T, P*atm2bar, inf)
	    if (inf /= 0 .and. info == 0) info = i
	  endif
	enddo

	write (outputFile, 10)
	do i = 1, NC
	  write (outputFile, 11) model%gca%cName(i), model%gca%TC(i), model%gca%PC(i), model%gca%omega(i), &
	    model%gca%Tsat(i), model%gca%Psat(i), model%gca%dc(i), model%gca%MW(i), model%gca%Pen(i)
	enddo

10	FORMAT(//, X, 'Pure component properties', //, 3X, 'Compound', 6X, 'Tc(K)', 1X, 'Pc(atm)', 3X, 'omega', 2X, &
	       'Tsat(K)', 2X, 'Psat(atm)', 2X, 'dc(cm/mol^1/3)', 3X, "M(g/mol)", 3X, "c(cm3/mol)", /, 2X, 100("-"))
11	FORMAT(4X, A10, 1X, 2F7.1, 3X, F6.4, F9.2, 2X, F8.4, 5X, F8.4, 7X, F6.2, 8X, F6.2)

endsubroutine gca_load_legacy
!-------------------------------------------------------------------------------

endmodule gca_tools
