!===============================================================================
!  fugacity: fugacity coefficients and their derivatives at T and P, model-agnostic.
!
!  On top of thermo_Ar (A^r(T,V,n) and derivatives) and Z_TP (volume solver). Same
!  conventions as GCEOS (old GCA) and TERMO (thermopack):
!     ln phi_i                 = (dA^r/dn_i)/RT - ln Z
!     d ln phi_i/dP |T,n       = -(dP/dn_i)/(RT dP/dV) - 1/P
!     d ln phi_i/dT |P,n       = (d2A^r/dTdn_i)/RT - (dA^r/dn_i)/(RT T) + (dP/dn_i)(dP/dT)/(RT dP/dV) + 1/T
!     n d ln phi_i/dn_j |T,P   = 1 + n [ (d2A^r/dn_i dn_j)/RT + (dP/dn_i)(dP/dn_j)/(RT dP/dV) ]
!  with dP/dV = -nRT/V^2 - ArV2, dP/dT = nR/V - ArTV, dP/dn_i = RT/V - ArVn_i.
!
!  Units: T [K], P [bar], V [L], n [mol]; d ln phi/dP in 1/bar.
!===============================================================================
module fugacity

	use thermo_models, only: pr, thermo_model, thermo_work, thermo_work_reset, thermo_Ar
	use volume_solver, only: Z_TP, R_gas
	implicit none

	private
	public :: lnphi_TP

contains

!-------------------------------------------------------------------------------
!
!	ln phi at T, P and n, and optional derivatives.
!
!	iTyp, iGues, Z, label, IC: as in Z_TP. ln phi corresponds to:
!	   iTyp = -1: Z(1) (vapor, or the other phase if IC = -1)
!	   iTyp = +1: Z(2) (liquid, or the other phase if IC = -1)
!	   iTyp =  0: the phase with lower G: Z(1) if IC = -1, Z(2) if IC = +1 (as GCEOS)
!	Derivatives: only those passed are calculated (dlnphi_dT, dlnphi_dP, dlnphi_dn).
!	work (optional): work area of the caller (e.g., a flash), reset by the caller with
!	thermo_work_reset at the start of its calculation; if not present, a local one is
!	used. In both cases, the call with derivatives at the converged V reuses the V stage
!	of the solver.
!
subroutine lnphi_TP (model, NC, T, P, n, iTyp, iGues, Z, label, IC, lnphi, dlnphi_dT, dlnphi_dP, dlnphi_dn, work)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, iTyp, iGues
	real(pr), intent(in)              :: T, P, n(NC)
	real(pr), intent(inout)           :: Z(2)
	integer, intent(out)              :: label(2), IC
	real(pr), intent(out)             :: lnphi(NC)
	real(pr), intent(out), optional   :: dlnphi_dT(NC), dlnphi_dP(NC), dlnphi_dn(NC,NC)
	type(thermo_work), intent(inout), optional :: work

	type(thermo_work) :: wsl
	real(pr) :: Vr(2)
	real(pr) :: x(NC)                       ! mole fractions: everything returned is intensive

!	The model is evaluated with the normalized composition: callers may pass "mole numbers" of
!	any scale (e.g. the trial phases of the stability analysis, with W down to 1e-300 when the
!	minimization of tm goes towards W = 0), and the model with such amounts overflows
	x = n/sum(n)
	if (present(work)) then
	  call Z_TP (model, NC, T, P, x, iTyp, iGues, Z, label, IC, work = work, V = Vr)
	  call derivadas (work)
	else
	  call thermo_work_reset (wsl)
	  call Z_TP (model, NC, T, P, x, iTyp, iGues, Z, label, IC, work = wsl, V = Vr)
	  call derivadas (wsl)
	endif

contains

	subroutine derivadas (ws)

		type(thermo_work), intent(inout) :: ws

		integer  :: k, iDer, iTemp, j
		real(pr) :: V, ntot, RT, PV, PT, Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3
		real(pr) :: Arn(NC), ArVn(NC), ArTn(NC), Arn2(NC,NC), Pn(NC)

!		Phase that ln phi corresponds to
		if (iTyp < 0) then
		  k = 1
		elseif (iTyp > 0) then
		  k = 2
		else
		  k = 1 + (IC + 1)/2
		endif
		V = Vr(k)

		iDer = 1
		if (present(dlnphi_dn)) iDer = 2
		iTemp = 0
		if (present(dlnphi_dT)) iTemp = 1
!		dlnphi_dP needs ArVn, which gca_Ar does not calculate with iDer = 1 and iTemp = 0
		if (present(dlnphi_dP) .and. iDer == 1 .and. iTemp == 0) iDer = 2
		call thermo_Ar (model, NC, iDer, iTemp, T, V, x, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3, ws)

		ntot = sum(x(:NC))
		RT = R_gas*T
		lnphi(:NC) = Arn(:NC)/RT - log(Z(k))
		if (present(dlnphi_dP) .or. present(dlnphi_dT) .or. present(dlnphi_dn)) then
		  PV = -ntot*RT/V**2 - ArV2
		  Pn(:NC) = RT/V - ArVn(:NC)
		endif
		if (present(dlnphi_dP)) dlnphi_dP(:NC) = -Pn(:NC)/(RT*PV) - 1/P
		if (present(dlnphi_dT)) then
		  PT = ntot*R_gas/V - ArTV
		  dlnphi_dT(:NC) = ArTn(:NC)/RT - Arn(:NC)/(RT*T) + Pn(:NC)*PT/(RT*PV) + 1/T
		endif
		if (present(dlnphi_dn)) then
		  do j = 1, NC
		    dlnphi_dn(:NC,j) = 1 + ntot*(Arn2(:NC,j)/RT + Pn(:NC)*Pn(j)/(RT*PV))
		  enddo
		endif

	endsubroutine derivadas

endsubroutine lnphi_TP
!-------------------------------------------------------------------------------

endmodule fugacity
