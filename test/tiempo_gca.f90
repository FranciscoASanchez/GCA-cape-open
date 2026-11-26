!-------------------------------------------------------------------------------
!  tiempo_gca.f90: tiempo por llamada de gca_Ar.
!
!  Uso:  ./tiempo_gca.x entrada.txt
!     entrada.txt: modelo GCA y una línea "T V n(1..NC)".
!
!  Mide (microsegundos por llamada, -O2) para iDer = iTemp = 0 (lo que usa el
!  solver de volumen) e iDer = iTemp = 2 (todas las derivadas), con Xs analítica
!  (si el esquema lo permite) y numérica (OptiNewton), y con Xs analítica más un área
!  de trabajo (gca_work: continuación de Xs y lo que no depende de V), como dentro del
!  solver de volumen. V se perturba levemente en cada llamada para que no haya atajos;
!  T es fija (el caché de lo que depende de T queda fuera de la medición).
!-------------------------------------------------------------------------------
program tiempo_gca

	use gca_model
	implicit none

	integer, parameter :: nRep = 200000
	type(gca_data) :: g
	type(gca_work) :: w
	character(256) :: arg
	integer    :: it, NC, iDer, k
	integer(8) :: c0, c1, cr
	real(pr)   :: T, V, n(NCM), Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn(NCM), ArVn(NCM), ArTn(NCM), Arn2(NCM,NCM), s
	real(pr)   :: tiempo(3)

	call get_command_argument(1, arg)
	open (1, file = trim(arg)); open (3, status = 'scratch')
	call gca_read (g, 1, 3)
	NC = g%NC
	read (1, *) T, V, n(:NC)
	s = 0
	call gca_work_reset (w)
	do iDer = 0, 2, 2
	  do k = 1, 3
	    g%analytic_Xs = (k /= 2)
	    call system_clock(c0, cr)
	    do it = 1, nRep
	      if (k < 3) then
	        call gca_Ar (g, NC, iDer, iDer, T, V*(1 + 1E-9_pr*mod(it,7)), n(:NC), Ar, ArV, ArT, ArTV, ArV2, ArT2, &
	                     Arn(:NC), ArVn(:NC), ArTn(:NC), Arn2(:NC,:NC), ArV3)
	      else
	        call gca_Ar (g, NC, iDer, iDer, T, V*(1 + 1E-9_pr*mod(it,7)), n(:NC), Ar, ArV, ArT, ArTV, ArV2, ArT2, &
	                     Arn(:NC), ArVn(:NC), ArTn(:NC), Arn2(:NC,:NC), ArV3, w)
	      endif
	      s = s + Ar
	    enddo
	    call system_clock(c1)
	    tiempo(k) = real(c1 - c0, pr)/cr/nRep*1E6_pr
	  enddo
	  write (*, '(A, A, I2, A, I1, A, F7.3, A, F7.3, A, F7.3, A)') trim(arg), '  NST =', g%NST, '  iDer = iTemp =', iDer, &
	        '   Xs analítica:', tiempo(1), ' us   numérica:', tiempo(2), ' us   analítica + área de trabajo:', tiempo(3), ' us'
	enddo
	if (s == 0) write (*, *) s

endprogram tiempo_gca
