!-------------------------------------------------------------------------------
!  xs_compara.f90: compara gca_Ar con Xs analítica (analytic_Xs = .true.) y con
!  Xs numérica (OptiNewton) en los puntos de una entrada.
!
!  Uso:  ./xs_compara.x entrada.txt
!-------------------------------------------------------------------------------
program xs_compara

	use gca_model
	implicit none

	type(gca_data) :: ga, gn
	character(256) :: arg
	integer        :: ios, NC, ip
	real(pr)       :: T, V, n(NCM), peor, e
	real(pr) :: Ar(2), ArV(2), ArT(2), ArTV(2), ArV2(2), ArT2(2), ArV3(2)
	real(pr) :: Arn(NCM,2), ArVn(NCM,2), ArTn(NCM,2), Arn2(NCM,NCM,2)

	call get_command_argument(1, arg)
	open (unit = 1, file = trim(arg), status = 'old')
	open (unit = 3, file = 'xs_compara.log')
	call gca_read (ga, 1, 3)
	close (3)
	gn = ga                          ! copia de la instancia (dimensiones fijas)
	gn%analytic_Xs = .false.
	NC = ga%NC
	peor = 0
	ip = 0
	write (*, '(A, A, A, I2)') '# ', trim(arg), '   NST =', ga%NST
	do
	  read (1, *, iostat = ios) T, V, n(:NC)
	  if (ios /= 0) exit
	  ip = ip + 1
	  call gca_Ar (ga, NC, 2, 2, T, V, n(:NC), Ar(1), ArV(1), ArT(1), ArTV(1), ArV2(1), ArT2(1), &
	               Arn(:NC,1), ArVn(:NC,1), ArTn(:NC,1), Arn2(:NC,:NC,1), ArV3(1))
	  call gca_Ar (gn, NC, 2, 2, T, V, n(:NC), Ar(2), ArV(2), ArT(2), ArTV(2), ArV2(2), ArT2(2), &
	               Arn(:NC,2), ArVn(:NC,2), ArTn(:NC,2), Arn2(:NC,:NC,2), ArV3(2))
	  e = max(rel(Ar), rel(ArV), rel(ArT), rel(ArTV), rel(ArV2), rel(ArT2), rel(ArV3), &
	          relv(Arn(:NC,:)), relv(ArVn(:NC,:)), relv(ArTn(:NC,:)), relv(reshape(Arn2(:NC,:NC,:), (/NC*NC, 2/))))
	  write (*, '(A, I3, A, ES9.2)') 'punto', ip, '   máx. dif. relativa analítica vs numérica:', e
	  peor = max(peor, e)
	enddo
	write (*, '(A, ES9.2)') '# peor: ', peor

contains

	real(pr) function rel (x)
		real(pr), intent(in) :: x(2)
		rel = abs(x(1) - x(2))/max(abs(x(2)), tiny(1.0_pr))
	endfunction rel

	real(pr) function relv (x)
		real(pr), intent(in) :: x(:,:)
		relv = maxval(abs(x(:,1) - x(:,2)))/max(maxval(abs(x(:,2))), tiny(1.0_pr))
	endfunction relv

endprogram xs_compara
