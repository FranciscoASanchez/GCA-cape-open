!-------------------------------------------------------------------------------
!  rendimiento_fug.f90: tiempo por llamada de GCEOS (GCA vieja: ZMAX + ln phi) contra
!  lnphi_TP (Z_TP + thermo_Ar con reutilización de la etapa V).
!
!  Uso:  ./rendimiento_fug.x viejo.txt nuevo.txt Tmin Tmax nT x(1..NC)
!
!  Grilla de nT temperaturas y 25 presiones (1e-5 a 1e3 atm), vapor y líquido, solo
!  donde la fase pedida existe. Casos:
!    1. ln phi solo, sin estimación de Z
!    2. ln phi solo, con estimación (Z de referencia * 1.05)
!    3. ln phi + d/dT + d/dP + n d/dn, sin estimación
!    4. ln phi + d/dT + d/dP + n d/dn, con estimación
!  En la vieja, PARAGC(T) queda fuera de la medición (el nuevo guarda en caché lo que
!  depende de T). Estimación en la vieja: IGz = 1 (vapor) o 3 (líquido, Newton puro).
!-------------------------------------------------------------------------------
program rendimiento_fug

	use thermo_models
	use gca_model, only: gca_read, gca_invalidate_cache
	use volume_solver, only: Z_TP, R_gas
	use fugacity
	implicit none

	integer, parameter :: NCMv = 30, nP = 25, nCasos = 4, nRep = 100
	! atm2bar comes from thermo_models (same value: R_gas*1000/82.05)
	type(thermo_model) :: model
	character(256) :: fv, fn, arg
	character(44)  :: nombre(nCasos)
	integer  :: NC, NG, NGA, NST, iT, nT, iP, ic, k, rep, ICv, ICn, lab(2), labRef(2), mtyp, iGz, iDer, iTemp, nPts(nCasos)
	integer(8) :: c0, c1, cr
	real(pr) :: Tmin, Tmax, T, Patm, P, x(NCMv), Zref(2), Zn(2), CZ, tV(nCasos), tN(nCasos)
	real(pr) :: phi(NCMv), dlphi(NCMv,NCMv), dlphiT(NCMv), dlphiP(NCMv), lnp(NCMv), dT(NCMv), dP(NCMv), dn(NCMv,NCMv)
	real(pr) :: DC, D, DT_, HA, HB
	COMMON /MOL/ DC(NCMv), D(NCMv), DT_(NCMv), HA(NCMv), HB(NCMv)

	nombre = [character(44) :: 'ln phi, sin estimación', 'ln phi, con estimación', &
	          'ln phi + derivadas, sin estimación', 'ln phi + derivadas, con estimación']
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
	call system_clock(count_rate = cr)

	tV = 0; tN = 0; nPts = 0
	do iT = 1, nT
	  T = Tmin + (Tmax - Tmin)*(iT - 1)/max(nT - 1, 1)
	  call PARAGC (T, NC, NG, NST, 1)
	  do iP = 1, nP
	    Patm = 10**(-5 + 8*(iP - 1)/real(nP - 1, pr))
	    P = Patm*atm2bar
	    Zref = 0
	    call Z_TP (model, NC, T, P, x(:NC), 0, 0, Zref, labRef, ICn)
	    do mtyp = -1, 1, 2
	      k = 1; if (mtyp > 0) k = 2
	      if (k == 1 .and. labRef(1) > 0) cycle          ! solo donde la fase pedida existe
	      if (k == 2 .and. labRef(2) < 0) cycle
	      do ic = 1, nCasos
	        iDer = 1; iTemp = 0
	        if (ic >= 3) then
	          iDer = 2; iTemp = 1
	        endif
	        nPts(ic) = nPts(ic) + 1
!	        Vieja
	        call system_clock(c0)
	        do rep = 1, nRep
	          CZ = 0; iGz = 0
	          if (mod(ic, 2) == 0) then
	            CZ = Zref(k)*1.05_pr
	            iGz = 1; if (k == 2) iGz = 3
	          endif
	          call GCEOS (NC, NG, NST, iDer, iTemp, T, Patm, x, phi, dlphi, dlphiT, dlphiP, CZ, iGz, mtyp, ICv)
	        enddo
	        call system_clock(c1)
	        tV(ic) = tV(ic) + real(c1 - c0, pr)/cr/nRep
!	        Nueva
	        call system_clock(c0)
	        do rep = 1, nRep
	          Zn = 0
	          if (mod(ic, 2) == 0) Zn = Zref*1.05_pr
	          if (ic <= 2) then
	            call lnphi_TP (model, NC, T, P, x(:NC), mtyp, mod(ic+1, 2), Zn, lab, ICn, lnp(:NC))
	          else
	            call lnphi_TP (model, NC, T, P, x(:NC), mtyp, mod(ic+1, 2), Zn, lab, ICn, lnp(:NC), &
	                           dT(:NC), dP(:NC), dn(:NC,:NC))
	          endif
	        enddo
	        call system_clock(c1)
	        tN(ic) = tN(ic) + real(c1 - c0, pr)/cr/nRep
	      enddo
	    enddo
	  enddo
	enddo

	write (*, '(A, A, A, I2)') '# ', trim(fv), '   NST =', NST
	write (*, '(A)') '#  caso                                      puntos   tiempo us (vieja / nueva)   cociente'
	do ic = 1, nCasos
	  write (*, '(2X, A44, I6, 6X, 2F9.2, 6X, F6.2)') nombre(ic), nPts(ic), 1E6_pr*tV(ic)/nPts(ic), &
	    1E6_pr*tN(ic)/nPts(ic), tV(ic)/tN(ic)
	enddo

endprogram rendimiento_fug
