!-------------------------------------------------------------------------------
!  verif_fug.f90: verifica lnphi_TP (src/fugacity.f90).
!
!  Uso:  ./verif_fug.x viejo.txt nuevo.txt puntos.txt
!     puntos.txt: líneas "T[K]  P[atm]  MTYP  n(1..NC)"
!
!  1. Contra la GCA vieja (GCEOS + ZMAX, con su propio solver): Z, ln phi, d ln phi/dP,
!     d ln phi/dT, n d ln phi/dn.
!  2. Contra diferencias finitas centradas de ln phi nuevo en P, T y n.
!  3. Identidades: Gibbs-Duhem (sum_i x_i n d ln phi_i/dn_j = 0), simetría de
!     n d ln phi_i/dn_j, y sum_i x_i d ln phi_i/dP = (Z - 1)/P.
!-------------------------------------------------------------------------------
program verif_fug

	use thermo_models
	use gca_model, only: gca_read, gca_invalidate_cache
	use volume_solver, only: R_gas
	use fugacity
	implicit none

	integer, parameter :: NCMv = 30
	! atm2bar comes from thermo_models (same value: R_gas*1000/82.05)
	type(thermo_model) :: model
	character(256) :: fv, fn, fp
	integer  :: NC, NG, NGA, NST, ios, MTYP, IC, ICn, lab(2), j, k
	real(pr) :: T, Patm, P, x(NCMv), CZ, Zn(2), phi(NCMv), dlphi(NCMv,NCMv), dlphiT(NCMv), dlphiP(NCMv)
	real(pr) :: lnp(NCMv), dT(NCMv), dP(NCMv), dn(NCMv,NCMv), fdP(NCMv), fdT(NCMv), fdn(NCMv,NCMv)
	real(pr) :: e(8), peor(8)
	real(pr) :: DC, D, DT_, HA, HB
	COMMON /MOL/ DC(NCMv), D(NCMv), DT_(NCMv), HA(NCMv), HB(NCMv)

	call get_command_argument(1, fv); call get_command_argument(2, fn); call get_command_argument(3, fp)
	open (unit = 21, file = trim(fv), status = 'old'); open (unit = 23, status = 'scratch')
	read (21, *) NC, NG, NGA
	call PARGR (NC, NG, NGA, NST, 21, 23)
	call PARMOL (NC, NG, NST, 21, 23)
	close (21)
	open (unit = 22, file = trim(fn), status = 'old')
	model%id = MODEL_GCA
	call gca_read (model%gca, 22, 23)
	close (22)
	model%gca%dc(:NC) = DC(:NC)
	call gca_invalidate_cache (model%gca)

	write (*, '(A, A, A, I2)') '# ', trim(fv), '   NST =', NST
	write (*, '(A)') '#   T      P[atm] MTYP | vieja vs nueva: Z     lnphi    dP       dT      n dn  | dif. finitas: dP' // &
	                 '       dT       n dn   | G-D     simetría  sum x dP'
	peor = 0
	open (unit = 25, file = trim(fp), status = 'old')
	do
	  read (25, *, iostat = ios) T, Patm, MTYP, x(:NC)
	  if (ios /= 0) exit
	  P = Patm*atm2bar

!	  Vieja
	  call PARAGC (T, NC, NG, NST, 1)
	  CZ = 0
	  call GCEOS (NC, NG, NST, 2, 1, T, Patm, x, phi, dlphi, dlphiT, dlphiP, CZ, 0, MTYP, IC)

!	  Nueva
	  Zn = 0
	  call lnphi_TP (model, NC, T, P, x(:NC), MTYP, 0, Zn, lab, ICn, lnp(:NC), dT(:NC), dP(:NC), dn(:NC,:NC))
	  k = 1; if (MTYP > 0) k = 2

!	  1. Vieja vs nueva (d ln phi/dP de la vieja en 1/atm)
	  e(1) = abs(CZ - Zn(k))/Zn(k)
	  e(2) = maxval(abs(phi(:NC) - lnp(:NC)))
	  e(3) = rel(dlphiP(:NC)/atm2bar, dP(:NC))
	  e(4) = rel(dlphiT(:NC), dT(:NC))
	  e(5) = maxval(abs(dlphi(:NC,:NC) - dn(:NC,:NC)))

!	  2. Diferencias finitas de la nueva
	  call dif_finitas ()
	  e(6) = max(rel(fdP(:NC), dP(:NC)), rel(fdT(:NC), dT(:NC)))
	  e(7) = maxval(abs(fdn(:NC,:NC) - dn(:NC,:NC)))

!	  3. Identidades
	  e(8) = 0
	  do j = 1, NC
	    e(8) = max(e(8), abs(sum(x(:NC)*dn(:NC,j)))/sum(x(:NC)))
	  enddo
	  write (*, '(F7.2, ES9.2, I3, 2X, 5ES9.1, 2X, ES9.1, 2ES9.1, 2X, 3ES9.1)') T, Patm, MTYP, e(1:5), rel(fdP(:NC), dP(:NC)), &
	    rel(fdT(:NC), dT(:NC)), e(7), e(8), maxval(abs(dn(:NC,:NC) - transpose(dn(:NC,:NC)))), &
	    abs(sum(x(:NC)*dP(:NC))/sum(x(:NC)) - (Zn(k) - 1)/P)*P
	  peor = max(peor, e)
	enddo
	write (*, '(A, 5ES9.1, A, 2ES9.1, A, ES9.1)') '# peor (Z, lnphi, dP, dT, n dn vieja/nueva):', peor(1:5), &
	  '   dif. finitas (dP o dT, n dn):', peor(6:7), '   G-D:', peor(8)

contains

	real(pr) function rel (a, b)
		real(pr), intent(in) :: a(:), b(:)
		rel = maxval(abs(a - b))/max(maxval(abs(b)), tiny(1.0_pr))
	endfunction rel

	subroutine dif_finitas ()
		real(pr) :: h, Zx(2), lp(NCMv), lm(NCMv), xa(NCMv)
		integer  :: labx(2), ICx, jj

		h = 1E-5_pr*P
		Zx = 0; call lnphi_TP (model, NC, T, P + h, x(:NC), MTYP, 0, Zx, labx, ICx, lp(:NC))
		Zx = 0; call lnphi_TP (model, NC, T, P - h, x(:NC), MTYP, 0, Zx, labx, ICx, lm(:NC))
		fdP(:NC) = (lp(:NC) - lm(:NC))/(2*h)
		h = 1E-5_pr*T
		Zx = 0; call lnphi_TP (model, NC, T + h, P, x(:NC), MTYP, 0, Zx, labx, ICx, lp(:NC))
		Zx = 0; call lnphi_TP (model, NC, T - h, P, x(:NC), MTYP, 0, Zx, labx, ICx, lm(:NC))
		fdT(:NC) = (lp(:NC) - lm(:NC))/(2*h)
		do jj = 1, NC
		  h = 1E-5_pr*x(jj)
		  xa(:NC) = x(:NC); xa(jj) = x(jj) + h
		  Zx = 0; call lnphi_TP (model, NC, T, P, xa(:NC), MTYP, 0, Zx, labx, ICx, lp(:NC))
		  xa(:NC) = x(:NC); xa(jj) = x(jj) - h
		  Zx = 0; call lnphi_TP (model, NC, T, P, xa(:NC), MTYP, 0, Zx, labx, ICx, lm(:NC))
		  fdn(:NC,jj) = sum(x(:NC))*(lp(:NC) - lm(:NC))/(2*h)
		enddo
	endsubroutine dif_finitas

endprogram verif_fug
