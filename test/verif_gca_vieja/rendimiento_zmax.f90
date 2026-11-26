!-------------------------------------------------------------------------------
!  rendimiento_zmax.f90: costo de ZMAX (GCA vieja) contra Z_TP (volume_solver +
!  gca_model): evaluaciones de P(V) y tiempo por llamada.
!
!  Uso:  ./rendimiento_zmax.x viejo.txt nuevo.txt Tmin Tmax nT x(1..NC)
!
!  Casos (grilla de nT temperaturas y 25 presiones entre 1e-5 y 1e3 atm):
!    1. iTyp = 0, sin estimación (ambas raíces y comparación de G; uso de GC3)
!    2. vapor (iTyp = -1), sin estimación
!    3. líquido (iTyp = +1), sin estimación (ZMAX calcula también el vapor)
!    4. vapor con estimación (Z de referencia * 1.05): ZMAX iGues = 1; nuevo iGues = 1
!    5. líquido con estimación: ZMAX iGues = 3 (Newton puro); nuevo iGues = 1
!  Evaluaciones: ZMAX cuenta las suyas en common /itervolumen/ nroIter(2); el nuevo
!  devuelve nEval. El tiempo se mide repitiendo cada llamada nRep veces.
!  En la vieja, PARAGC(T) se llama fuera de la medición (el nuevo guarda en caché lo
!  que depende de T, así que también queda fuera).
!-------------------------------------------------------------------------------
program rendimiento_zmax

	use thermo_models
	use gca_model, only: gca_read, gca_invalidate_cache
	use volume_solver
	implicit none

	integer, parameter :: NCMv = 30, nP = 25, nCasos = 5, nRep = 200
	! atm2bar comes from thermo_models (same value: R_gas*1000/82.05)
	type(thermo_model) :: model
	character(256) :: fv, fn, arg
	character(40)  :: nombre(nCasos)
	integer  :: NC, NG, NGA, NST, iT, nT, iP, ic, k, rep, ICv, ICn, lab(2), labRef(2), iTypC(nCasos), iGv, iGn, n
	integer  :: neV(nCasos), neN(nCasos), nPts(nCasos), ne
	integer(8) :: c0, c1, cr
	real(pr) :: Tmin, Tmax, T, Patm, x(NCMv), Zv(2), Zn(2), Zref(2), tV(nCasos), tN(nCasos)
	real(pr) :: DC, D, DT, HA, HB
	integer  :: nroIter
	COMMON /MOL/ DC(NCMv), D(NCMv), DT(NCMv), HA(NCMv), HB(NCMv)
	common /itervolumen/ nroIter(2)

	nombre = [character(40) :: 'iTyp=0 sin estimación (GC3)', 'vapor sin estimación', 'líquido sin estimación', &
	          'vapor con estimación', 'líquido con estimación']
	iTypC = [0, -1, 1, -1, 1]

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

	neV = 0; neN = 0; nPts = 0; tV = 0; tN = 0
	do iT = 1, nT
	  T = Tmin + (Tmax - Tmin)*(iT - 1)/max(nT - 1, 1)
	  call PARAGC (T, NC, NG, NST, 1)
	  do iP = 1, nP
	    Patm = 10**(-5 + 8*(iP - 1)/real(nP - 1, pr))

!	    Raíces de referencia (para las estimaciones de los casos 4 y 5)
	    Zref = 0
	    call Z_TP (model, NC, T, Patm*atm2bar, x(:NC), 0, 0, Zref, labRef, ICn)

	    do ic = 1, nCasos
	      k = 1; if (iTypC(ic) > 0) k = 2
	      if (ic >= 4) then
!	        Solo si la fase pedida existe (si no, no hay estimación válida de esa fase)
	        if (k == 1 .and. labRef(1) > 0) cycle
	        if (k == 2 .and. labRef(2) < 0) cycle
	      endif
	      nPts(ic) = nPts(ic) + 1
	      iGv = 0; iGn = 0
	      if (ic == 4) iGv = 1
	      if (ic == 5) iGv = 3
	      if (ic >= 4) iGn = 1

!	      Vieja: evaluaciones (una llamada) y tiempo (nRep llamadas)
	      call prepara (Zv)
	      nroIter = 0
	      n = iGv
	      call ZMAX (Zv, iTypC(ic), T, Patm, x, n, NC, NG, NST, ICv)
	      neV(ic) = neV(ic) + sum(nroIter)
	      call system_clock(c0)
	      do rep = 1, nRep
	        call prepara (Zv)
	        n = iGv
	        call ZMAX (Zv, iTypC(ic), T, Patm, x, n, NC, NG, NST, ICv)
	      enddo
	      call system_clock(c1)
	      tV(ic) = tV(ic) + real(c1 - c0, pr)/cr/nRep

!	      Nuevo
	      call prepara (Zn)
	      call Z_TP (model, NC, T, Patm*atm2bar, x(:NC), iTypC(ic), iGn, Zn, lab, ICn, nEval = ne)
	      neN(ic) = neN(ic) + ne
	      call system_clock(c0)
	      do rep = 1, nRep
	        call prepara (Zn)
	        call Z_TP (model, NC, T, Patm*atm2bar, x(:NC), iTypC(ic), iGn, Zn, lab, ICn)
	      enddo
	      call system_clock(c1)
	      tN(ic) = tN(ic) + real(c1 - c0, pr)/cr/nRep
	    enddo
	  enddo
	enddo

	write (*, '(A, A, A, I2)') '# ', trim(fv), '   NST =', NST
	write (*, '(A)') '#  caso                            puntos   evaluaciones (vieja / nueva)   tiempo us (vieja / nueva)   cociente t'
	do ic = 1, nCasos
	  write (*, '(2X, A32, I6, 6X, 2F8.1, 9X, 2F9.2, 8X, F6.2)') nombre(ic), nPts(ic), &
	    real(neV(ic))/nPts(ic), real(neN(ic))/nPts(ic), 1E6_pr*tV(ic)/nPts(ic), 1E6_pr*tN(ic)/nPts(ic), tV(ic)/tN(ic)
	enddo

contains

!	Estimación inicial: Z de referencia * 1.05 para los casos con estimación; 0 si no
	subroutine prepara (Z)
		real(pr), intent(out) :: Z(2)
		if (ic >= 4) then
		  Z = Zref*1.05_pr
		else
		  Z = 0
		endif
	endsubroutine prepara

endprogram rendimiento_zmax
