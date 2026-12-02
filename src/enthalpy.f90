!===============================================================================
!  enthalpy: molar enthalpy and entropy of a fluid phase and of a pure solid, model-agnostic.
!
!  Fluid phase: H = sum_i y_i Hgi_i(T) + H^R,  H^R = -R T^2 sum_i y_i (dln phi_i/dT)_{P,y}
!  (Hgi from ideal_gas; dln phi/dT from lnphi_TP). Partial molar entropy (reference: the pure ideal
!  gases at T and P_REF = 1 atm):
!    sbar_i = Sgi_i(T) - R [ln y_i + ln(P/P_REF) + ln phi_i + T (dln phi_i/dT)_{P,n}]
!  (= Sgi_i - R ln(f_i/P_REF) + (hbar_i - Hgi_i)/T), and S = sum_i y_i sbar_i.
!  Pure solid i: H_S = H_L(pure i, T, P) - [dHfus + A_Cp (T - Tfus) + B_Cp/2 (T^2 - Tfus^2)] -
!  dv_fus (P - Ptr), S_S = S_L(pure i, T, P) - [dHfus/Tfus + A_Cp ln(T/Tfus) + B_Cp (T - Tfus)],
!  consistent with the fugacity of the solid (pure_solids): mu_S = H_S - T S_S (the DCp terms only if
!  A_Cp > 0, the dv_fus term only if dv_fus > 0, as there). With gc3_constants, H_S as GC3 (DCp terms
!  always, without the dv_fus term).
!
!  Units: T [K], P [bar], H [J/mol], S [J/(mol K)].
!===============================================================================
module enthalpy

	use thermo_models,    only: pr, NCM, thermo_model, thermo_work, thermo_work_reset
	use fugacity,         only: lnphi_TP
	use multiphase_types, only: solid_data
	use ideal_gas,        only: P_REF
	implicit none

	private
	public :: fluid_enthalpy, solid_enthalpy, fluid_partial_enthalpy, partial_entropy, fluid_partial_entropy, solid_entropy

	real(pr), parameter :: R_J = 8.314462618_pr          ! J/(mol K) (CODATA 2018)
	real(pr), parameter :: R_J_GC3 = 82.05_pr*0.101325_pr ! R of GC3 (atm cm3/(mol K) -> J/(mol K))

contains

!-------------------------------------------------------------------------------
!	Molar enthalpy of a fluid phase of composition y(NC) at T, P, with the root of lowest
!	Gibbs energy (iTyp = 0, as the flash) or the one given by iTyp.
!	Hgi(NC): ideal-gas molar enthalpies at T. Z (optional, out): compressibility factor.
	subroutine fluid_enthalpy (model, NC, T, P, y, iTyp, Hgi, H, Z, gc3_constants)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, iTyp
		real(pr), intent(in)              :: T, P, y(NC), Hgi(NC)
		real(pr), intent(out)             :: H
		real(pr), intent(out), optional   :: Z
		logical, intent(in), optional     :: gc3_constants

		type(thermo_work) :: ws
		integer  :: label(2), IC, k
		real(pr) :: Zr(2), lnphi(NCM), dlnphi_dT(NCM), R

		R = R_J
		if (present(gc3_constants)) then
		  if (gc3_constants) R = R_J_GC3
		endif
		call thermo_work_reset (ws)
		Zr = 0
		call lnphi_TP (model, NC, T, P, y, iTyp, 0, Zr, label, IC, lnphi(:NC), dlnphi_dT = dlnphi_dT(:NC), work = ws)
		H = dot_product(y, Hgi) - R*T**2*dot_product(y, dlnphi_dT(:NC))
		if (present(Z)) then
		  if (iTyp < 0) then
		    k = 1
		  elseif (iTyp > 0) then
		    k = 2
		  else
		    k = max(1, min(2, 1 + (IC + 1)/2))
		  endif
		  Z = Zr(k)
		endif
	endsubroutine fluid_enthalpy

!-------------------------------------------------------------------------------
!	Partial molar enthalpies of a fluid phase of composition y(NC) at T, P:
!	hbar_i = Hgi_i - R T^2 (dln phi_i/dT)_{P,n}; the molar enthalpy is sum_i y_i hbar_i.
!	iTyp: root requested (0: lowest Gibbs energy); IC (out): root used (-1 vapour-like,
!	+1 liquid-like; see lnphi_TP).
!	Optional outputs of the same evaluation: lnphi(NC), dlnphi_dT(NC), dlnphi_dn(NC,NC)
!	(n dln phi_i/dn_j), cZ (compressibility factor of the root used) and lab (its label).
	subroutine fluid_partial_enthalpy (model, NC, T, P, y, iTyp, Hgi, hbar, IC, gc3_constants, lnphi, dlnphi_dT, &
	                                   dlnphi_dn, cZ, lab)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, iTyp
		real(pr), intent(in)              :: T, P, y(NC), Hgi(NC)
		real(pr), intent(out)             :: hbar(NC)
		integer, intent(out)              :: IC
		logical, intent(in), optional     :: gc3_constants
		real(pr), intent(out), optional   :: lnphi(NC), dlnphi_dT(NC), dlnphi_dn(NC,NC), cZ
		integer, intent(out), optional    :: lab

		type(thermo_work) :: ws
		integer  :: label(2), k
		real(pr) :: Zr(2), lnphi_(NCM), dT_(NCM), R

		R = R_J
		if (present(gc3_constants)) then
		  if (gc3_constants) R = R_J_GC3
		endif
		call thermo_work_reset (ws)
		Zr = 0
		if (present(dlnphi_dn)) then
		  call lnphi_TP (model, NC, T, P, y, iTyp, 0, Zr, label, IC, lnphi_(:NC), dlnphi_dT = dT_(:NC), &
		                 dlnphi_dn = dlnphi_dn, work = ws)
		else
		  call lnphi_TP (model, NC, T, P, y, iTyp, 0, Zr, label, IC, lnphi_(:NC), dlnphi_dT = dT_(:NC), work = ws)
		endif
		hbar(:NC) = Hgi(:NC) - R*T**2*dT_(:NC)
		if (present(lnphi)) lnphi = lnphi_(:NC)
		if (present(dlnphi_dT)) dlnphi_dT = dT_(:NC)
!		Root used: the requested one (iTyp /= 0), or the one of lowest Gibbs energy given by IC
		if (iTyp < 0) then
		  k = 1
		elseif (iTyp > 0) then
		  k = 2
		else
		  k = max(1, min(2, 1 + (IC + 1)/2))
		endif
		if (present(cZ)) cZ = Zr(k)
		if (present(lab)) lab = label(k)
	endsubroutine fluid_partial_enthalpy

!-------------------------------------------------------------------------------
!	Molar enthalpy of pure solid i: that of the pure liquid i minus the enthalpy of fusion
!	at T (with the DCp terms) and dv_fus (P - P_tr) (see the module header). Hgi(NC): ideal-gas molar
!	enthalpies at T.
	subroutine solid_enthalpy (model, NC, T, P, sol, i, Hgi, H, gc3_constants)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, i
		real(pr), intent(in)              :: T, P, Hgi(NC)
		type(solid_data), intent(in)      :: sol
		real(pr), intent(out)             :: H
		logical, intent(in), optional     :: gc3_constants

		real(pr) :: x(NCM), HL, fac

		x(:NC) = 0; x(i) = 1
		call fluid_enthalpy (model, NC, T, P, x(:NC), +1, Hgi, HL, gc3_constants = gc3_constants)
!		GC3 converts the fusion terms with R2/R1 = 82.05/8.314 (atm cm3 per J) and prints with 0.101325
		fac = 1
		if (present(gc3_constants)) then
		  if (gc3_constants) fac = 82.05_pr/8.314_pr*0.101325_pr
		endif
		if (fac /= 1) then
!		  As GC3: the DCp terms always, no term of dv_fus
		  H = HL - fac*(sol%dHfus(i) + sol%ACp(i)*(T - sol%Tfus(i)) + sol%BCp(i)/2*(T**2 - sol%Tfus(i)**2))
		else
!		  Consistent with the fugacity of the solid (pure_solids: mu_S = mu_L - dG_fus(T) - dv_fus (P - P_tr),
!		  DCp terms only if A_Cp > 0, the dv_fus term only if dv_fus > 0): h_S = h_L - dH_fus(T) -
!		  dv_fus (P - P_tr) (dv_fus [L/mol] * P [bar] * 100 J/(L bar)), so that mu_S = h_S - T s_S
		  H = HL - sol%dHfus(i)
		  if (sol%ACp(i) > 0) H = H - sol%ACp(i)*(T - sol%Tfus(i)) - sol%BCp(i)/2*(T**2 - sol%Tfus(i)**2)
		  if (sol%dvfus(i) > 0) H = H - 100*sol%dvfus(i)*(P - sol%Ptr(i))
		endif
	endsubroutine solid_enthalpy

!-------------------------------------------------------------------------------
!	Partial molar entropies sbar(NC) [J/(mol K)] from the properties of an evaluation of a fluid
!	phase: Sgi(NC), ideal-gas entropies at T and P_REF; lny(NC), ln y_i (from ln n where the mole
!	fractions underflow: a trace has sbar -> +infinity but n_i sbar_i -> 0); lnphi(NC), dlnphi_dT(NC).
	subroutine partial_entropy (NC, T, P, Sgi, lny, lnphi, dlnphi_dT, sbar, gc3_constants)
		integer, intent(in)           :: NC
		real(pr), intent(in)          :: T, P, Sgi(NC), lny(NC), lnphi(NC), dlnphi_dT(NC)
		real(pr), intent(out)         :: sbar(NC)
		logical, intent(in), optional :: gc3_constants

		real(pr) :: R

		R = R_J
		if (present(gc3_constants)) then
		  if (gc3_constants) R = R_J_GC3
		endif
		sbar = Sgi - R*(lny + log(P/P_REF) + lnphi + T*dlnphi_dT)
	endsubroutine partial_entropy

!-------------------------------------------------------------------------------
!	Partial molar entropies of a fluid phase of composition y(NC) at T, P (see partial_entropy);
!	Sgi(NC): ideal-gas entropies at T and P_REF. iTyp, IC, cZ: as fluid_partial_enthalpy. The molar
!	entropy is sum_i y_i sbar_i (a zero mole fraction contributes 0).
	subroutine fluid_partial_entropy (model, NC, T, P, y, iTyp, Sgi, sbar, IC, gc3_constants, cZ)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, iTyp
		real(pr), intent(in)              :: T, P, y(NC), Sgi(NC)
		real(pr), intent(out)             :: sbar(NC)
		integer, intent(out)              :: IC
		logical, intent(in), optional     :: gc3_constants
		real(pr), intent(out), optional   :: cZ

		type(thermo_work) :: ws
		integer  :: label(2), k
		real(pr) :: Zr(2), lnphi(NCM), dT_(NCM), lny(NCM)

		call thermo_work_reset (ws)
		Zr = 0
		call lnphi_TP (model, NC, T, P, y, iTyp, 0, Zr, label, IC, lnphi(:NC), dlnphi_dT = dT_(:NC), work = ws)
		lny(:NC) = log(max(y, tiny(1.0_pr)))
		call partial_entropy (NC, T, P, Sgi, lny(:NC), lnphi(:NC), dT_(:NC), sbar, gc3_constants)
		if (present(cZ)) then
		  if (iTyp < 0) then
		    k = 1
		  elseif (iTyp > 0) then
		    k = 2
		  else
		    k = max(1, min(2, 1 + (IC + 1)/2))
		  endif
		  cZ = Zr(k)
		endif
	endsubroutine fluid_partial_entropy

!-------------------------------------------------------------------------------
!	Molar entropy of pure solid i: that of the pure liquid i minus the entropy of fusion at T (with
!	the DCp terms, consistent with solid_enthalpy). Sgi(NC): ideal-gas entropies at T and P_REF.
	subroutine solid_entropy (model, NC, T, P, sol, i, Sgi, S, gc3_constants)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC, i
		real(pr), intent(in)              :: T, P, Sgi(NC)
		type(solid_data), intent(in)      :: sol
		real(pr), intent(out)             :: S
		logical, intent(in), optional     :: gc3_constants

		real(pr) :: x(NCM), sbar(NCM), fac
		integer  :: IC

		x(:NC) = 0; x(i) = 1
		call fluid_partial_entropy (model, NC, T, P, x(:NC), +1, Sgi, sbar(:NC), IC, gc3_constants)
		fac = 1
		if (present(gc3_constants)) then
		  if (gc3_constants) fac = 82.05_pr/8.314_pr*0.101325_pr
		endif
		S = sbar(i) - fac*sol%dHfus(i)/sol%Tfus(i)
		if (sol%ACp(i) > 0 .or. fac /= 1) S = S - fac*(sol%ACp(i)*log(T/sol%Tfus(i)) + sol%BCp(i)*(T - sol%Tfus(i)))
	endsubroutine solid_entropy

endmodule enthalpy
