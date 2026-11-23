!===============================================================================
!  fugacity: coeficientes de fugacidad y sus derivadas a T y P, agnóstico del modelo.
!
!  Sobre thermo_Ar (A^r(T,V,n) y derivadas) y Z_TP (solver de volumen). Mismas
!  convenciones que GCEOS (GCA vieja) y TERMO (thermopack):
!     ln phi_i                 = (dA^r/dn_i)/RT - ln Z
!     d ln phi_i/dP |T,n       = -(dP/dn_i)/(RT dP/dV) - 1/P
!     d ln phi_i/dT |P,n       = (d2A^r/dTdn_i)/RT - (dA^r/dn_i)/(RT T) + (dP/dn_i)(dP/dT)/(RT dP/dV) + 1/T
!     n d ln phi_i/dn_j |T,P   = 1 + n [ (d2A^r/dn_i dn_j)/RT + (dP/dn_i)(dP/dn_j)/(RT dP/dV) ]
!  con dP/dV = -nRT/V^2 - ArV2, dP/dT = nR/V - ArTV, dP/dn_i = RT/V - ArVn_i.
!
!  Unidades: T [K], P [bar], V [L], n [mol]; d ln phi/dP en 1/bar.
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
!	ln phi a T, P y n, y derivadas opcionales.
!
!	iTyp, iGues, Z, label, IC: como en Z_TP. ln phi corresponde a:
!	   iTyp = -1: Z(1) (vapor, o la otra fase si IC = -1)
!	   iTyp = +1: Z(2) (líquido, o la otra fase si IC = -1)
!	   iTyp =  0: la fase de menor G: Z(1) si IC = -1, Z(2) si IC = +1 (como GCEOS)
!	Derivadas: se calculan solo las que se pasan (dlnphi_dT, dlnphi_dP, dlnphi_dn).
!	work (opcional): área de trabajo de quien llama (por ejemplo, un flash), reiniciada
!	por él con thermo_work_reset al empezar su cálculo; si no se pasa, se usa una
!	propia. En ambos casos, la llamada con derivadas en el V convergido reusa la etapa V
!	del solver.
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

	if (present(work)) then
	  call Z_TP (model, NC, T, P, n, iTyp, iGues, Z, label, IC, work = work, V = Vr)
	  call derivadas (work)
	else
	  call thermo_work_reset (wsl)
	  call Z_TP (model, NC, T, P, n, iTyp, iGues, Z, label, IC, work = wsl, V = Vr)
	  call derivadas (wsl)
	endif

contains

	subroutine derivadas (ws)

		type(thermo_work), intent(inout) :: ws

		integer  :: k, iDer, iTemp, j
		real(pr) :: V, ntot, RT, PV, PT, Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3
		real(pr) :: Arn(NC), ArVn(NC), ArTn(NC), Arn2(NC,NC), Pn(NC)

!		Fase a la que corresponde ln phi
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
		call thermo_Ar (model, NC, iDer, iTemp, T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3, ws)

		ntot = sum(n(:NC))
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
