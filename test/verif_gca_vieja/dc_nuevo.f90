!-------------------------------------------------------------------------------
!  dc_nuevo.f90: d_c ajustados por gca_load_legacy (gca_tools) al leer una entrada de
!  TPfractionFlash, y verificación: presión de saturación con el d_c ajustado.
!  Uso: ./dc_nuevo.x entrada_TPF.txt
!-------------------------------------------------------------------------------
program dc_nuevo
	use thermo_models
	use gca_tools
	use saturation
	implicit none
	type(thermo_model) :: model
	character(256) :: f
	integer  :: imodel, NC, i, info, inf
	real(pr) :: T, P, Pfit
	call get_command_argument(1, f)
	open (21, file = trim(f), status = 'old'); open (23, file = '/dev/null')
	read (21, *)
	read (21, *) imodel, NC
	call gca_load_legacy (model, NC, 21, 23, info)
	do i = 1, NC
	  P = -1
	  if (model%gca%Tsat(i) > 1.D-1 .or. model%gca%omega(i) > 1.D-8) then
	    T = model%gca%Tsat(i); Pfit = model%gca%Psat(i)
	    if (T < 1.D-7) then
	      T = 0.7_pr*model%gca%TC(i); Pfit = model%gca%PC(i)*exp(-(1 + model%gca%omega(i))*2.3026_pr)
	    endif
	    P = Pfit*atm2bar
	    call psat_pure (model, NC, i, T, P, inf)
	    P = abs(P/(Pfit*atm2bar) - 1)
	  endif
	  write (*, '(I3, ES24.16, A, ES9.2, I3)') i, model%gca%dc(i), '  |Psat/Pfit - 1| =', P, info
	enddo
end program dc_nuevo
