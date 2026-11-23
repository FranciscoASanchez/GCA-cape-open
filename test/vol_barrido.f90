!-------------------------------------------------------------------------------
!  vol_barrido.f90: prueba del solver de volumen (src/volume_solver.f90).
!
!  Uso:  ./vol_barrido.x entrada.txt Tmin Tmax nT
!     entrada.txt: modelo GCA y luego líneas de composición n(1..NC).
!     P: 25 valores logarítmicos entre 1e-5 y 1e3 bar.
!
!  Para cada composición, T y P:
!   1. Z_TP con iTyp = 0 (ambas raíces), con cada variable de iteración (VAR_*).
!   2. Barrido fino independiente de P(eta) en (0, 1): cuenta raíces de P = Ps e
!      inflexiones (supuesto de Topliss: a lo sumo una).
!   3. Verifica: |P(V) - Ps|/Ps, dP/deta > 0, que Z(1) sea la raíz de menor eta y Z(2)
!      la de mayor eta del barrido, coherencia con iTyp = -1 y +1, y que el camino rápido
!      (estimación = raíz * 1.05) vuelva a la misma raíz.
!   4. Evaluaciones del modelo por variable (camino robusto) y en el camino rápido.
!-------------------------------------------------------------------------------
program vol_barrido

	use thermo_models
	use gca_model, only: gca_read
	use volume_solver
	implicit none

	integer, parameter :: nP = 25, nVar = 5, nScan = 3000
	type(thermo_model) :: model
	character(256)     :: arg
	integer  :: NC, ios, iT, nT, iP, iv, k, ic, IC1, ICr, nRaices, nInfl, ne, neMax(nVar), neRap, neRapMax
	integer  :: lab(2), labR(2), nCasos, nFallas, tipos(3), maxInfl, nCasosRap
	integer  :: neTot(nVar), neClas, nClas, neV(nVar), neL(nVar), labx(2), ICx
	real(pr) :: Zx(2)
	real(pr) :: n(30), Tmin, Tmax, T, P, Z(2), Zref(2), Zr(2), b, nRT, eta, etaS(nScan), Pscan(nScan), f2scan(nScan)
	real(pr) :: raizMin, raizMax, err
	type(isotherm_data) :: iso
	logical  :: falla

	call get_command_argument(1, arg)
	open (unit = 1, file = trim(arg), status = 'old')
	open (unit = 3, file = '/dev/null')
	model%id = MODEL_GCA
	call gca_read (model%gca, 1, 3)
	NC = model%gca%NC
	call get_command_argument(2, arg); read (arg, *) Tmin
	call get_command_argument(3, arg); read (arg, *) Tmax
	call get_command_argument(4, arg); read (arg, *) nT

	nCasos = 0; nFallas = 0; tipos = 0; maxInfl = 0; neTot = 0; neMax = 0; neRap = 0; neRapMax = 0; nCasosRap = 0; neClas = 0; nClas = 0; neV = 0; neL = 0
	do
	  read (1, *, iostat = ios) n(:NC)
	  if (ios /= 0) exit
	  write (*, '(A, *(F6.3))') '# composición: ', n(:NC)
	  do iT = 1, nT
	    T = Tmin + (Tmax - Tmin)*(iT - 1)/max(nT - 1, 1)
	    ne = 0
	    call isotherm_classify (model, NC, T, n(:NC), iso, ne)
	    tipos(iso%tipo) = tipos(iso%tipo) + 1
	    neClas = neClas + ne; nClas = nClas + 1
	    b = iso%b
	    nRT = sum(n(:NC))*R_gas*T

!	    Barrido independiente de P(eta) y d2P/deta2 (no depende de Ps)
	    do k = 1, nScan
	      if (k <= nScan/2) then
	        etaS(k) = 10**(-9 + 8.69_pr*(k - 1)/(nScan/2 - 1))           ! 1e-9 .. ~0.49
	      else
	        etaS(k) = 0.49_pr + 0.5099_pr*(k - nScan/2)/(nScan/2)        ! .. 0.9999
	      endif
	      call P_eta (etaS(k), Pscan(k), f2scan(k))
	    enddo
	    nInfl = count(f2scan(1:nScan-1)*f2scan(2:nScan) < 0)
	    maxInfl = max(maxInfl, nInfl)
	    if (nInfl > 1) write (*, '(A, F8.2, A, I2)') '  T =', T, ': inflexiones en el barrido =', nInfl

	    do iP = 1, nP
	      P = 10**(-5 + 8*(iP - 1)/real(nP - 1, pr))
	      nCasos = nCasos + 1
	      falla = .false.

!	      Raíces del barrido
	      nRaices = 0; raizMin = -1; raizMax = -1
	      do k = 1, nScan - 1
	        if ((Pscan(k) - P)*(Pscan(k+1) - P) < 0) then
	          nRaices = nRaices + 1
	          if (raizMin < 0) raizMin = etaS(k)
	          raizMax = etaS(k)
	        endif
	      enddo

!	      Solver, todas las variables
	      do iv = 1, nVar
	        Z = 0
	        call Z_TP (model, NC, T, P, n(:NC), 0, 0, Z, lab, IC1, var = iv, nEval = ne)
	        neTot(iv) = neTot(iv) + ne
	        Zx = 0
	        call Z_TP (model, NC, T, P, n(:NC), -1, 0, Zx, labx, ICx, var = iv, nEval = ne)
	        neV(iv) = neV(iv) + ne
	        Zx = 0
	        call Z_TP (model, NC, T, P, n(:NC), 1, 0, Zx, labx, ICx, var = iv, nEval = ne)
	        neL(iv) = neL(iv) + ne
	        neMax(iv) = max(neMax(iv), ne)
	        if (iv == 1) then
	          Zref = Z; labR = lab; ICr = IC1
	        elseif (maxval(abs(Z - Zref)/Zref) > 1E-9_pr) then
	          falla = .true.
	          write (*, '(A, I1, A, F8.2, ES10.2, 4ES14.6)') '  var ', iv, ' difiere: T, P, Z, Zref =', T, P, Z, Zref
	        endif
	      enddo

!	      Verificación de cada raíz
	      do k = 1, 2
	        eta = b*P/(Zref(k)*nRT)
	        call verifica (eta, P, err)
	        if (err > 1E-9_pr) then
	          falla = .true.
	          write (*, '(A, I1, A, F8.2, ES10.2, A, ES10.2)') '  raíz ', k, ': T, P =', T, P, '  residuo/dPdeta:', err
	        endif
	      enddo
!	      Raíces extremas del barrido (vapor = menor eta, líquido = mayor eta)
	      if (nRaices > 0) then
	        if (.not. en_celda(b*P/(Zref(1)*nRT), raizMin) .or. .not. en_celda(b*P/(Zref(2)*nRT), raizMax)) then
	          falla = .true.
	          write (*, '(A, F8.2, ES10.2, A, I2, A, 4ES12.4)') '  no coincide con el barrido: T, P =', T, P, &
	            '  nRaices =', nRaices, '  eta solver / barrido:', b*P/(Zref(1)*nRT), b*P/(Zref(2)*nRT), raizMin, raizMax
	        endif
	      endif

!	      Coherencia con iTyp = -1 y +1
	      do ic = -1, 1, 2
	        k = 1; if (ic > 0) k = 2
	        Z = 0
	        call Z_TP (model, NC, T, P, n(:NC), ic, 0, Z, lab, IC1)
	        if (abs(Z(k) - Zref(k))/Zref(k) > 1E-9_pr) then
	          falla = .true.
	          write (*, '(A, I2, A, F8.2, ES10.2, 2ES14.6)') '  iTyp =', ic, ' distinto de iTyp = 0: T, P, Z, Zref =', &
	            T, P, Z(k), Zref(k)
	        endif

!	        Camino rápido desde la raíz perturbada (solo si la fase pedida existe)
	        if (IC1 == 1) then
	          Zr = Zref*1.05_pr
	          call Z_TP (model, NC, T, P, n(:NC), ic, 1, Zr, lab, IC1, nEval = ne)
	          nCasosRap = nCasosRap + 1
	          neRap = neRap + ne
	          neRapMax = max(neRapMax, ne)
	          if (abs(Zr(k) - Zref(k))/Zref(k) > 1E-9_pr) then
	            falla = .true.
	            write (*, '(A, I2, A, F8.2, ES10.2, 2ES14.6)') '  rápido iTyp =', ic, ' distinto: T, P, Z, Zref =', &
	              T, P, Zr(k), Zref(k)
	          endif
	        endif
	      enddo
	      if (falla) nFallas = nFallas + 1

	    enddo
	  enddo
	enddo

	write (*, '(A, I6, A, I5, A, 3I5, A, I2)') '# casos:', nCasos, '   fallas:', nFallas, '   isotermas A/B/C:', tipos, &
	  '   máx. inflexiones:', maxInfl
	write (*, '(A, 5F7.1)') '# evaluaciones medias (robusto) por variable 1..5:', real(neTot)/nCasos
	write (*, '(A, 5I7)')   '# evaluaciones máximas (robusto) por variable 1..5:', neMax
	write (*, '(A, 5F7.1)') '# evaluaciones medias, solo vapor (iTyp=-1):        ', real(neV)/nCasos
	write (*, '(A, 5F7.1)') '# evaluaciones medias, solo líquido (iTyp=+1):      ', real(neL)/nCasos
	write (*, '(A, F7.1)') '# evaluaciones medias de la clasificación (incluidas arriba):', real(neClas)/max(nClas,1)
	write (*, '(A, F7.1, A, I4)') '# camino rápido: evaluaciones medias', real(neRap)/max(nCasosRap,1), '   máx.', neRapMax

contains

	subroutine P_eta (eta, P, f2)
		real(pr), intent(in)  :: eta
		real(pr), intent(out) :: P, f2
		real(pr) :: V, Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn(NC), ArVn(NC), ArTn(NC), Arn2(NC,NC)
		V = b/eta
		call thermo_Ar (model, NC, 0, 0, T, V, n(:NC), Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3)
		P = nRT/V - ArV
		f2 = -(V**3/b**2)*(2*ArV2 + V*ArV3)
	endsubroutine P_eta

!	Residuo de P relativo a max(Ps, nRT/V); si dP/deta <= 0 devuelve 1 (falla)
	subroutine verifica (eta, Ps, err)
		real(pr), intent(in)  :: eta, Ps
		real(pr), intent(out) :: err
		real(pr) :: V, Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn(NC), ArVn(NC), ArTn(NC), Arn2(NC,NC), Pc, f1
		V = b/eta
		call thermo_Ar (model, NC, 0, 0, T, V, n(:NC), Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3)
		Pc = nRT/V - ArV
		f1 = (nRT + V*V*ArV2)/b
		err = abs(Pc - Ps)/max(Ps, nRT/V)          ! escala de los términos que se restan
		if (f1 <= 0) err = 1
	endsubroutine verifica

!	¿eta está en la celda del barrido que empieza en etaCelda?
	logical function en_celda (eta, etaCelda)
		real(pr), intent(in) :: eta, etaCelda
		integer :: k
		en_celda = .false.
		do k = 1, nScan - 1
		  if (etaS(k) == etaCelda) then
		    en_celda = (eta >= etaS(k)*(1 - 1E-9_pr) .and. eta <= etaS(k+1)*(1 + 1E-9_pr))
		    return
		  endif
		enddo
	endfunction en_celda

endprogram vol_barrido
