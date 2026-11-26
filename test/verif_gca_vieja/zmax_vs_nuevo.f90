!-------------------------------------------------------------------------------
!  zmax_vs_nuevo.f90: compara ZMAX (GCA vieja) con Z_TP (volume_solver + gca_model)
!  en una grilla de T y P, para vapor (iTyp = -1) y líquido (iTyp = +1).
!
!  Uso:  ./zmax_vs_nuevo.x viejo.txt nuevo.txt Tmin Tmax nT x(1..NC)
!-------------------------------------------------------------------------------
program zmax_vs_nuevo

	use thermo_models
	use gca_model, only: gca_read, gca_invalidate_cache
	use volume_solver
	implicit none

	integer, parameter :: NCMv = 30, nP = 25
	! atm2bar comes from thermo_models (same value: R_gas*1000/82.05)
	type(thermo_model) :: model
	character(256) :: fv, fn, arg
	integer  :: NC, NG, NGA, NST, iT, nT, iP, ityp, k, ICv, ICn, lab(2), nIgual, nDistinto, nSoloV, nSoloN, nAmbosMal
	real(pr) :: Tmin, Tmax, T, Patm, x(NCMv), Zv(2), Zn(2), errZ
	real(pr) :: DC, D, DT, HA, HB
	COMMON /MOL/ DC(NCMv), D(NCMv), DT(NCMv), HA(NCMv), HB(NCMv)

	call get_command_argument(1, fv); call get_command_argument(2, fn)
	call get_command_argument(3, arg); read (arg, *) Tmin
	call get_command_argument(4, arg); read (arg, *) Tmax
	call get_command_argument(5, arg); read (arg, *) nT
	open (unit = 21, file = trim(fv), status = 'old'); open (unit = 23, status = 'scratch')
	read (21, *) NC, NG, NGA
	call PARGR (NC, NG, NGA, NST, 21, 23)
	call PARMOL (NC, NG, NST, 21, 23)
	close (21)
	do k = 1, NC
	  call get_command_argument(5 + k, arg); read (arg, *) x(k)
	enddo
	open (unit = 22, file = trim(fn), status = 'old')
	model%id = MODEL_GCA
	call gca_read (model%gca, 22, 23)
	close (22)
	model%gca%dc(:NC) = DC(:NC)
	call gca_invalidate_cache (model%gca)

	nIgual = 0; nDistinto = 0; nSoloV = 0; nSoloN = 0; nAmbosMal = 0
	do iT = 1, nT
	  T = Tmin + (Tmax - Tmin)*(iT - 1)/max(nT - 1, 1)
	  call PARAGC (T, NC, NG, NST, 1)
	  do iP = 1, nP
	    Patm = 10**(-5 + 8*(iP - 1)/real(nP - 1, pr))
	    do ityp = -1, 1, 2
	      k = 1; if (ityp > 0) k = 2
	      Zv = 0
	      call ZMAX (Zv, ityp, T, Patm, x, 0, NC, NG, NST, ICv)
	      Zn = 0
	      call Z_TP (model, NC, T, Patm*atm2bar, x(:NC), ityp, 0, Zn, lab, ICn)
	      errZ = abs(Zv(k) - Zn(k))/Zn(k)
	      if (errZ < 1E-7_pr .and. ICv == ICn) then
	        nIgual = nIgual + 1
	      elseif (errZ < 1E-7_pr) then
	        nSoloV = nSoloV + 1                     ! mismo Z, distinto IC
	      else
	        nDistinto = nDistinto + 1
	        write (*, '(A, F8.2, ES10.2, A, I3, A, ES14.6, I4, A, ES14.6, I4, A, I3)') '  T, P[atm] =', T, Patm, &
	          '  iTyp =', ityp, '   ZMAX: Z, IC =', Zv(k), ICv, '   nuevo: Z, IC =', Zn(k), ICn, '  etiqueta', lab(k)
	      endif
	    enddo
	  enddo
	enddo
	write (*, '(A, I6, A, I6, A, I6)') '# coinciden:', nIgual, '   mismo Z y distinto IC:', nSoloV, &
	  '   Z distinto:', nDistinto

endprogram zmax_vs_nuevo
