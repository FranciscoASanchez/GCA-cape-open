!-------------------------------------------------------------------------------
!  verif.f90: compara la GCA vieja de GC3 (GCA-v1.13.6.2: GCEOS + ZMAX) con
!  gca_model (gca_Ar), al mismo T, P, composición y Z.
!
!  Uso:  ./verif.x viejo.txt nuevo.txt puntos.txt
!     puntos.txt: líneas "T[K]  P[atm]  MTYP  n(1..NC)"
!
!  Para cada punto: la vieja resuelve Z con ZMAX y da ln(phi) y derivadas;
!  con V = Z n R T / P se evalúa gca_Ar y se calculan las mismas cantidades.
!  Unidades de la nueva: bar, L; se convierte con las constantes del modelo.
!-------------------------------------------------------------------------------
program verif

	use gca_model
	implicit none

	integer, parameter :: NCMv = 30
	real(pr), parameter :: Rgas = 0.08314472_pr, RGC = 82.05_pr
	real(pr), parameter :: atm2bar = Rgas*1000/RGC          ! consistente con la GCA

	type(gca_data) :: gca
	character(256) :: fv, fn, fp
	integer        :: NC, NG, NGA, NST, ios, MTYP, IC, i, j, ip
	real(pr)       :: T, P, x(NCMv), CZ
	real(pr)       :: phi(NCMv), dlphi(NCMv,NCMv), dlphiT(NCMv), dlphiP(NCMv)
	real(pr)       :: Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn(NCMv), ArVn(NCMv), ArTn(NCMv), Arn2(NCMv,NCMv)
	real(pr)       :: V, ntot, RT, Pn, PV, PT, Pni(NCMv), lnphiN(NCMv), dPN(NCMv), dTN(NCMv), dnN(NCMv,NCMv)
	real(pr)       :: e_phi, e_P, e_T, e_n, fdP(NCMv), fdT(NCMv), fdn(NCMv,NCMv)

!	COMMON de la GCA vieja: d_c que usa (para copiarlos a la nueva)
	real(pr)       :: DC, D, DT, HA, HB
	COMMON /MOL/   DC(NCMv), D(NCMv), DT(NCMv), HA(NCMv), HB(NCMv)

	call get_command_argument(1, fv)
	call get_command_argument(2, fn)
	call get_command_argument(3, fp)

!	GCA vieja
	open (unit = 21, file = trim(fv), status = 'old')
	open (unit = 23, file = 'verif_viejo.log')
	read (21, *) NC, NG, NGA
	call PARGR (NC, NG, NGA, NST, 21, 23)
	call PARMOL (NC, NG, NST, 21, 23)
	close (21); close (23)

!	GCA nueva
	open (unit = 22, file = trim(fn), status = 'old')
	open (unit = 24, file = 'verif_nuevo.log')
	call gca_read (gca, 22, 24)
	close (22); close (24)
	if (gca%NC /= NC .or. gca%NST /= NST) then
	  write (*, *) 'Distinto NC o NST: ', NC, gca%NC, NST, gca%NST
	  stop 1
	endif
	gca%dc(:NC) = DC(:NC)
	call gca_invalidate_cache (gca)

	write (*, '(A, A, A, I2, A, *(F10.6))') '# ', trim(fv), '   NST =', NST, '   dc =', DC(:NC)
	write (*, '(A)') '#  T       P      MTYP IC    Z            err_Z      ln(phi)     dlnphi/dP  dlnphi/dT  n*dlnphi/dn'
	open (unit = 25, file = trim(fp), status = 'old')
	ip = 0
	do
	  read (25, *, iostat = ios) T, P, MTYP, x(:NC)
	  if (ios /= 0) exit
	  ip = ip + 1

!	  Vieja
	  call PARAGC (T, NC, NG, NST, 1)
	  CZ = 0
	  call GCEOS (NC, NG, NST, 2, 1, T, P, x, phi, dlphi, dlphiT, dlphiP, CZ, 0, MTYP, IC)

!	  Nueva, al mismo Z
	  ntot = sum(x(:NC))
	  V = CZ*RGC*T*ntot/P/1000                    ! [L]
	  call gca_Ar (gca, NC, 2, 1, T, V, x(:NC), Ar, ArV, ArT, ArTV, ArV2, ArT2, &
	               Arn(:NC), ArVn(:NC), ArTn(:NC), Arn2(:NC,:NC), ArV3)
	  RT = Rgas*T
	  Pn = ntot*RT/V - ArV                        ! [bar]
	  PV = -ntot*RT/V**2 - ArV2
	  PT = ntot*Rgas/V - ArTV
	  Pni(:NC) = RT/V - ArVn(:NC)
	  lnphiN(:NC) = Arn(:NC)/RT - log(CZ)
	  dPN(:NC) = (-Pni(:NC)/PV/RT - 1/Pn)*atm2bar          ! [1/atm]
	  dTN(:NC) = ArTn(:NC)/RT - Arn(:NC)/(RT*T) + Pni(:NC)*PT/PV/RT + 1/T
	  do j = 1, NC
	    dnN(:NC,j) = 1 + ntot*(Arn2(:NC,j)/RT + Pni(:NC)*Pni(j)/PV/RT)
	  enddo

!	  Diferencias (absolutas en ln phi y n dlnphi/dn; relativas en las otras)
	  e_P   = abs(Pn/atm2bar - P)/P
	  e_phi = maxval(abs(phi(:NC) - lnphiN(:NC)))
	  e_T   = maxval(abs(dlphiT(:NC) - dTN(:NC)))/max(maxval(abs(dTN(:NC))), 1E-300_pr)
	  e_n   = maxval(abs(dlphi(:NC,:NC) - dnN(:NC,:NC)))
	  write (*, '(F7.2, ES9.2, 2I4, F12.8, 5ES11.2)') T, P, MTYP, IC, CZ, e_P, e_phi, &
	    maxval(abs(dlphiP(:NC) - dPN(:NC)))/max(maxval(abs(dPN(:NC))), 1E-300_pr), e_T, e_n
!	  Árbitro: diferencias finitas centradas de ln(phi) de la VIEJA (ZMAX resuelve Z en cada punto)
	  call fd_vieja ()
	  write (*, '(4X, A, 2ES11.2, A, 2ES11.2, A, 2ES11.2)') 'error vs dif. finitas  [vieja nueva]   dP:', &
	    maxval(abs(dlphiP(:NC) - fdP(:NC)))/maxval(abs(fdP(:NC))), maxval(abs(dPN(:NC) - fdP(:NC)))/maxval(abs(fdP(:NC))), &
	    '   dT:', maxval(abs(dlphiT(:NC) - fdT(:NC)))/maxval(abs(fdT(:NC))), maxval(abs(dTN(:NC) - fdT(:NC)))/maxval(abs(fdT(:NC))), &
	    '   n dn:', maxval(abs(dlphi(:NC,:NC) - fdn(:NC,:NC))), maxval(abs(dnN(:NC,:NC) - fdn(:NC,:NC)))

	enddo
	close (25)

contains

!	Diferencias finitas centradas de ln(phi) calculado por la GCA vieja
	subroutine fd_vieja ()

		real(pr) :: h, CZa, xa(NCMv), pp(NCMv), pm(NCMv), aux2(NCMv,NCMv), aux1(NCMv), aux3(NCMv)
		integer  :: ICa, k

		h = 1E-5_pr*P
		CZa = 0; call PARAGC (T, NC, NG, NST, 1)
		call GCEOS (NC, NG, NST, 1, 0, T, P + h, x, pp, aux2, aux1, aux3, CZa, 0, MTYP, ICa)
		CZa = 0
		call GCEOS (NC, NG, NST, 1, 0, T, P - h, x, pm, aux2, aux1, aux3, CZa, 0, MTYP, ICa)
		fdP(:NC) = (pp(:NC) - pm(:NC))/(2*h)

		h = 1E-5_pr*T
		CZa = 0; call PARAGC (T + h, NC, NG, NST, 1)
		call GCEOS (NC, NG, NST, 1, 0, T + h, P, x, pp, aux2, aux1, aux3, CZa, 0, MTYP, ICa)
		CZa = 0; call PARAGC (T - h, NC, NG, NST, 1)
		call GCEOS (NC, NG, NST, 1, 0, T - h, P, x, pm, aux2, aux1, aux3, CZa, 0, MTYP, ICa)
		fdT(:NC) = (pp(:NC) - pm(:NC))/(2*h)

		call PARAGC (T, NC, NG, NST, 1)
		do k = 1, NC
		  h = 1E-5_pr*x(k)
		  xa(:NC) = x(:NC); xa(k) = x(k) + h
		  CZa = 0
		  call GCEOS (NC, NG, NST, 1, 0, T, P, xa, pp, aux2, aux1, aux3, CZa, 0, MTYP, ICa)
		  xa(:NC) = x(:NC); xa(k) = x(k) - h
		  CZa = 0
		  call GCEOS (NC, NG, NST, 1, 0, T, P, xa, pm, aux2, aux1, aux3, CZa, 0, MTYP, ICa)
		  fdn(:NC,k) = sum(x(:NC))*(pp(:NC) - pm(:NC))/(2*h)
		enddo

	endsubroutine fd_vieja

endprogram verif
