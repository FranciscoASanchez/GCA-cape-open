!-------------------------------------------------------------------------------
!  puro_viejo_nuevo.f90: compara la GCA vieja (GCEOS) y la nueva (lnphi_TP) para cada
!  compuesto puro de una entrada de TPF, con LOS MISMOS d_c (los del PARMOL viejo), en
!  (Tsat, Psat) del ajuste: Z y ln phi del líquido y del vapor.
!  Uso: ./puro_viejo_nuevo.x entrada_TPF.txt
!-------------------------------------------------------------------------------
program puro_viejo_nuevo
	use thermo_models
	use gca_tools
	use gca_model, only: gca_invalidate_cache
	use fugacity
	use volume_solver, only: R_gas
	implicit none
	integer, parameter :: NCMv = 30
	type(thermo_model) :: model
	character(256) :: f
	integer  :: imodel, NC, NG, NGA, NST, i, ICL, ICV, info, lab(2), IC
	real(8)  :: x(NCMv), phL(NCMv), phV(NCMv), d1(NCMv,NCMv), d2(NCMv), d3(NCMv), ZL, ZV, T, Pfit
	real(pr) :: Zn(2), lnL(NCMv), lnV(NCMv), Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn(NCMv), ArVn(NCMv), ArTn(NCMv), Arn2(NCMv,NCMv), V, ident, lnL_v, Arn_i
	real(8)  :: DC, D, DT, HA, HB
	COMMON /MOL/ DC(NCMv), D(NCMv), DT(NCMv), HA(NCMv), HB(NCMv)
	call get_command_argument(1, f)
	open (21, file = trim(f), status = 'old'); open (23, file = '/dev/null')
	read (21, *); read (21, *) imodel, NC; read (21, *) NG, NGA
	call PARGR (NC, NG, NGA, NST, 21, 23)
	call PARMOL (NC, NG, NST, 21, 23)
	rewind (21); read (21, *); read (21, *)
	call gca_load_legacy (model, NC, 21, 23, info)
	model%gca%dc(:NC) = DC(:NC); call gca_invalidate_cache (model%gca)
	write (*, '(A)') '  i  compuesto    |ZL v/n - 1|  |ZV v/n - 1|  |lnphiL v-n|  |lnphiV v-n|  identidad(L): |viejo|   |nuevo|  |Arn_i - Ar - V ArV|/RT'
	do i = 1, NC
	  T = model%gca%Tsat(i); Pfit = model%gca%Psat(i)
	  if (T < 1.D-1) then
	    T = 0.7d0*model%gca%TC(i); Pfit = model%gca%PC(i)*exp(-(1 + model%gca%omega(i))*2.3026d0)
	  endif
	  x = 0; x(i) = 1
	  call PARAGC (T, NC, NG, NST, 1)
	  ZL = 0; ZV = 0
	  call GCEOS (NC, NG, NST, 1, 1, T, Pfit, x, phL, d1, d2, d3, ZL, 0, 1, ICL)
	  call GCEOS (NC, NG, NST, 1, 1, T, Pfit, x, phV, d1, d2, d3, ZV, 0, -1, ICV)
	  Zn = 0
	  call lnphi_TP (model, NC, T, Pfit*atm2bar, x(:NC), 1, 0, Zn, lab, IC, lnL(:NC))
	  lnL_v = phL(i)
	  V = Zn(2)*R_gas*T/(Pfit*atm2bar)
	  call thermo_Ar (model, NC, 2, 0, T, V, x(:NC), Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn(:NC), ArVn(:NC), ArTn(:NC), Arn2(:NC,:NC), ArV3)
	  ident = Ar/(R_gas*T) + Zn(2) - 1 - log(Zn(2))
	  Arn_i = abs(Arn(i) - Ar + V*ArV)/(R_gas*T)
	  ZL = abs(ZL/Zn(2) - 1); phL(i) = abs(phL(i) - lnL(i))
	  Zn = 0
	  call lnphi_TP (model, NC, T, Pfit*atm2bar, x(:NC), -1, 0, Zn, lab, IC, lnV(:NC))
	  ZV = abs(ZV/Zn(1) - 1); phV(i) = abs(phV(i) - lnV(i))
	  write (*, '(I3, 2X, A10, 4ES13.2, 3X, 3ES12.2)') i, model%gca%cName(i), ZL, ZV, phL(i), phV(i), abs(lnL_v - ident), abs(lnL(i) - ident), Arn_i
	enddo
end program puro_viejo_nuevo
