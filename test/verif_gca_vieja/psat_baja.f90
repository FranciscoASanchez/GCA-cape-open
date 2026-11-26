!  psat_baja.f90: presión de saturación de puros a T decrecientes (p^sat muy baja):
!  iteraciones, residuo ln phiL - ln phiV (o ln phiL + ln P - ln psat con vapor ideal).
!  Uso: ./psat_baja.x entrada_TPF.txt i Tmax Tmin nT
program psat_baja
	use thermo_models
	use gca_tools
	use saturation
	use fugacity
	implicit none
	type(thermo_model) :: model
	character(256) :: f, a
	integer  :: imodel, NC, i, info, k, nT, nIt, lab(2), IC
	real(pr) :: T, Tmax, Tmin, P, Z(2), n(30), lnL(30), Zl(2)
	call get_command_argument(1, f)
	call get_command_argument(2, a); read (a, *) i
	call get_command_argument(3, a); read (a, *) Tmax
	call get_command_argument(4, a); read (a, *) Tmin
	call get_command_argument(5, a); read (a, *) nT
	open (21, file = trim(f), status = 'old'); open (23, status = 'scratch')
	read (21, *); read (21, *) imodel, NC
	call gca_load_legacy (model, NC, 21, 23, info)
	n = 0; n(i) = 1
	write (*, '(A)') '     T [K]     psat [bar]   it  info   |ln phi_sat|'
	do k = 0, nT - 1
	  T = Tmax - (Tmax - Tmin)*k/(nT - 1)
	  P = exp(model%gca%HA(i) + model%gca%HB(i)/T)*atm2bar          ! Antoine aproximada (como gca_fit_dc)
	  call psat_pure (model, NC, i, T, P, info, Z, nIt)
	  Zl = 0
	  call lnphi_TP (model, NC, T, P, n(:NC), 1, 0, Zl, lab, IC, lnL(:NC))
	  write (*, '(F10.2, ES16.6, I5, I5, ES14.2)') T, P, nIt, info, abs(lnL(i))
	enddo
end program psat_baja
