!-------------------------------------------------------------------------------
!  fd_gca.f90: verifica las derivadas analíticas de gca_Ar contra diferencias
!  finitas centradas.
!
!  Uso:  ./fd_gca.x entrada.txt [h_rel] [numerico]
!     numerico: fuerza la solución numérica de Xs (analytic_Xs = .false.)
!
!  Para cada punto (T, V, n) de la entrada compara cada derivada con la
!  diferencia centrada de la cantidad de orden inferior, por todos los caminos
!  disponibles:
!     ArV  <- Ar(V)          ArV2 <- ArV(V)        ArV3 <- ArV2(V)
!     ArT  <- Ar(T)          ArT2 <- ArT(T)
!     ArTV <- ArV(T), ArT(V)
!     Arn  <- Ar(n)          ArVn <- ArV(n), Arn(V)
!     ArTn <- ArT(n), Arn(T) Arn2 <- Arn(n)
!  Error relativo: |fd - an| / max(|an|, escala), con escala = máx |an| del
!  arreglo (para no dividir por ceros de elementos individuales).
!-------------------------------------------------------------------------------
program fd_gca

	use gca_model
	implicit none

	integer, parameter :: maxPts = 200

	type(gca_data)     :: gca
	character(256)     :: inName, arg
	integer            :: i, ios, ip, j, NC, nPts
	real(pr)           :: h_rel, hT, hV, hn, Tp(maxPts), Vp(maxPts), np(NCM,maxPts), peor, peorPunto
	real(pr)           :: T, V, n(NCM), nm(NCM)

!	Resultados en el punto (a) y en los puntos desplazados (p: +h, m: -h)
	real(pr) :: Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn(NCM), ArVn(NCM), ArTn(NCM), Arn2(NCM,NCM)
	real(pr) :: pAr, pArV, pArT, pArTV, pArV2, pArT2, pArV3, pArn(NCM), pArVn(NCM), pArTn(NCM), pArn2(NCM,NCM)
	real(pr) :: mAr, mArV, mArT, mArTV, mArV2, mArT2, mArV3, mArn(NCM), mArVn(NCM), mArTn(NCM), mArn2(NCM,NCM)
	real(pr) :: fdV(NCM), fdT(NCM), fdArVn(NCM), fdArTn(NCM), fdArn(NCM), fdArn2(NCM,NCM), fdArVn2(NCM), fdArTn2(NCM)

	call get_command_argument(1, inName)
	h_rel = 1E-5_pr
	if (command_argument_count() > 1) then
	  call get_command_argument(2, arg)
	  read (arg, *) h_rel
	endif

	open (unit = 1, file = trim(inName), status = 'old')
	open (unit = 3, file = 'fd_gca.log')
	call gca_read (gca, 1, 3)
	if (command_argument_count() > 2) then
	  call get_command_argument(3, arg)
	  if (trim(arg) == 'numerico') gca%analytic_Xs = .false.
	endif
	close (3)
	NC = gca%NC
	nPts = 0
	do
	  read (1, *, iostat = ios) Tp(nPts+1), Vp(nPts+1), np(:NC,nPts+1)
	  if (ios /= 0) exit
	  nPts = nPts + 1
	  if (nPts == maxPts) exit
	enddo
	close (1)

	write (*, '(A, A, A, I2, A, ES8.1)') '# ', trim(inName), '   NST =', gca%NST, '   h_rel =', h_rel
	peor = 0
	do ip = 1, nPts

	  T = Tp(ip); V = Vp(ip); n(:NC) = np(:NC,ip)
	  call calc (T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn, ArVn, ArTn, Arn2)
	  write (*, '(/, A, I3, A, F8.2, A, ES10.3, A, *(ES9.2))') 'punto', ip, '   T =', T, '   V =', V, '   n =', n(:NC)
	  peorPunto = 0

!	  Derivadas en V
	  hV = h_rel*V
	  call calc (T, V + hV, n, pAr, pArV, pArT, pArTV, pArV2, pArT2, pArV3, pArn, pArVn, pArTn, pArn2)
	  call calc (T, V - hV, n, mAr, mArV, mArT, mArTV, mArV2, mArT2, mArV3, mArn, mArVn, mArTn, mArn2)
	  call informe ('ArV  <- Ar(V)  ', (/ ArV /),  (/ (pAr - mAr)/(2*hV) /))
	  call informe ('ArV2 <- ArV(V) ', (/ ArV2 /), (/ (pArV - mArV)/(2*hV) /))
	  call informe ('ArV3 <- ArV2(V)', (/ ArV3 /), (/ (pArV2 - mArV2)/(2*hV) /))
	  call informe ('ArTV <- ArT(V) ', (/ ArTV /), (/ (pArT - mArT)/(2*hV) /))
	  call informe ('ArVn <- Arn(V) ', ArVn(:NC),  (pArn(:NC) - mArn(:NC))/(2*hV))

!	  Derivadas en T
	  hT = h_rel*T
	  call calc (T + hT, V, n, pAr, pArV, pArT, pArTV, pArV2, pArT2, pArV3, pArn, pArVn, pArTn, pArn2)
	  call calc (T - hT, V, n, mAr, mArV, mArT, mArTV, mArV2, mArT2, mArV3, mArn, mArVn, mArTn, mArn2)
	  call informe ('ArT  <- Ar(T)  ', (/ ArT /),  (/ (pAr - mAr)/(2*hT) /))
	  call informe ('ArT2 <- ArT(T) ', (/ ArT2 /), (/ (pArT - mArT)/(2*hT) /))
	  call informe ('ArTV <- ArV(T) ', (/ ArTV /), (/ (pArV - mArV)/(2*hT) /))
	  call informe ('ArTn <- Arn(T) ', ArTn(:NC),  (pArn(:NC) - mArn(:NC))/(2*hT))

!	  Derivadas en n
!	  Paso relativo a n_tot (con h = h_rel*n_j, un componente en traza da un cambio
!	  por debajo del redondeo). Si n_j es menor que 2h: diferencia hacia adelante
!	  de 2º orden, f' = (-3 f(x) + 4 f(x+h) - f(x+2h))/(2h).
	  do j = 1, NC
	    hn = h_rel*sum(n(:NC))
	    if (n(j) > 2*hn) then
	      nm(:NC) = n(:NC); nm(j) = n(j) + hn
	      call calc (T, V, nm, pAr, pArV, pArT, pArTV, pArV2, pArT2, pArV3, pArn, pArVn, pArTn, pArn2)
	      nm(:NC) = n(:NC); nm(j) = n(j) - hn
	      call calc (T, V, nm, mAr, mArV, mArT, mArTV, mArV2, mArT2, mArV3, mArn, mArVn, mArTn, mArn2)
	      fdArn(j)  = (pAr - mAr)/(2*hn)
	      fdArVn(j) = (pArV - mArV)/(2*hn)
	      fdArTn(j) = (pArT - mArT)/(2*hn)
	      fdArn2(:NC,j) = (pArn(:NC) - mArn(:NC))/(2*hn)
	    else
!	      Traza: paso 100 veces menor (el error de truncamiento de la diferencia hacia
!	      adelante con h >> n_j domina; verificado que escala como h^2)
	      hn = hn/100
	      nm(:NC) = n(:NC); nm(j) = n(j) + hn
	      call calc (T, V, nm, pAr, pArV, pArT, pArTV, pArV2, pArT2, pArV3, pArn, pArVn, pArTn, pArn2)
	      nm(:NC) = n(:NC); nm(j) = n(j) + 2*hn
	      call calc (T, V, nm, mAr, mArV, mArT, mArTV, mArV2, mArT2, mArV3, mArn, mArVn, mArTn, mArn2)
	      fdArn(j)  = (-3*Ar + 4*pAr - mAr)/(2*hn)
	      fdArVn(j) = (-3*ArV + 4*pArV - mArV)/(2*hn)
	      fdArTn(j) = (-3*ArT + 4*pArT - mArT)/(2*hn)
	      fdArn2(:NC,j) = (-3*Arn(:NC) + 4*pArn(:NC) - mArn(:NC))/(2*hn)
	    endif
	  enddo
	  call informe ('Arn  <- Ar(n)  ', Arn(:NC),  fdArn(:NC))
	  call informe ('ArVn <- ArV(n) ', ArVn(:NC), fdArVn(:NC))
	  call informe ('ArTn <- ArT(n) ', ArTn(:NC), fdArTn(:NC))
	  call informe ('Arn2 <- Arn(n) ', reshape(Arn2(:NC,:NC), (/ NC*NC /)), reshape(fdArn2(:NC,:NC), (/ NC*NC /)))
	  call informe ('Arn2 simetría  ', reshape(Arn2(:NC,:NC), (/ NC*NC /)), reshape(transpose(Arn2(:NC,:NC)), (/ NC*NC /)))

	  write (*, '(A, ES9.2)') '  peor error del punto: ', peorPunto
	  peor = max(peor, peorPunto)

	enddo
	write (*, '(/, A, ES9.2)') '# peor error global: ', peor

contains

	subroutine calc (T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn, ArVn, ArTn, Arn2)

		real(pr), intent(in)  :: T, V, n(NCM)
		real(pr), intent(out) :: Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn(NCM), ArVn(NCM), ArTn(NCM), Arn2(NCM,NCM)

		call gca_Ar (gca, NC, 2, 2, T, V, n(:NC), Ar, ArV, ArT, ArTV, ArV2, ArT2, &
		             Arn(:NC), ArVn(:NC), ArTn(:NC), Arn2(:NC,:NC), ArV3)

	endsubroutine calc

	subroutine informe (nombre, an, fd)

		character(*), intent(in) :: nombre
		real(pr), intent(in)     :: an(:), fd(:)

		real(pr) :: escala, err

		escala = max(maxval(abs(an)), tiny(1.0_pr))
		err = maxval(abs(fd - an)/max(abs(an), escala))
		peorPunto = max(peorPunto, err)
		write (*, '(2X, A, A, ES9.2, A)') nombre, '  err rel = ', err, merge('   <-- REVISAR', '              ', err > 1E-6_pr)

	endsubroutine informe

endprogram fd_gca
