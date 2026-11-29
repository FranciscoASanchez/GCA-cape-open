!===============================================================================
!  pure_solids: fugacity of pure solid phases (port of SRKPUR of GC3).
!
!  The fugacity of the pure solid i is obtained from that of the pure (subcooled) liquid
!  at the same T and P and the fusion data (Michelsen and Mollerup 2007, ch. 11 sec. 2):
!
!     ln(f_S/P) = ln phi_L + Psi(T) - dv_fus (P - P_tr)/(R T)
!     Psi(T)    = -dH_fus/(R T_fus) (T_fus/T - 1)                       [enthalpy of fusion]
!                 - (A/R) ln(T_fus/T) + (A/R + B T_fus/(2R)) (T_fus/T - 1)
!                 + B/(2R) (T - T_fus)                                  [Cp_L - Cp_S = A + B T]
!
!  Psi is ln(f_S/f_L) at P = P_tr. As in GC3, the Cp terms are used only if A > 0, and
!  the pressure term only if dv_fus > 0.
!
!  Units: T [K], P [bar], dH_fus [J/mol], dv_fus [L/mol], A [J/(mol K)], B [J/(mol K2)].
!  The gas constant of the fusion terms is R_J = 8.314472 J/(mol K) (the value used by the
!  GCA, R_gas = 0.08314472 L bar/(mol K)); GC3 used 8.314 (optional argument R_fus).
!===============================================================================
module pure_solids

	use thermo_models,    only: pr, NCM, thermo_model, thermo_work, thermo_work_reset, atm2bar
	use volume_solver,    only: R_gas
	use fugacity,         only: lnphi_TP
	use multiphase_types, only: solid_data
	implicit none

	private
	public :: R_J, solid_possible, solid_lnphi_from_liquid, pure_solid_lnphi

	real(pr), parameter :: R_J = R_gas*100      ! [J/(mol K)]

contains

!-------------------------------------------------------------------------------
!	Psi(T) = ln(f_S/f_L) of pure component i at P = P_tr (see the module header)
	real(pr) function fusion_term (T, sol, i, R)
		real(pr), intent(in)         :: T, R
		type(solid_data), intent(in) :: sol
		integer, intent(in)          :: i
		real(pr) :: Tred                            ! T_fus/T
		Tred = sol%Tfus(i)/T
		fusion_term = -sol%dHfus(i)/(R*sol%Tfus(i))*(Tred - 1)
		if (sol%ACp(i) > 0) fusion_term = fusion_term - sol%ACp(i)/R*log(Tred) &
		  + (sol%ACp(i)/R + sol%BCp(i)/R*sol%Tfus(i)/2)*(Tred - 1) + sol%BCp(i)/(2*R)*(T - sol%Tfus(i))
	endfunction fusion_term

!-------------------------------------------------------------------------------
!	.true. if T and P are on the solid side of the fusion curve of component i:
!	T < T_fus when dv_fus = 0; otherwise P above the fusion pressure for dv_fus > 0
!	(solid denser than the liquid), P_fus = P_tr + Psi R T/dv_fus.
	logical function solid_possible (T, P, sol, i, R_fus)
		real(pr), intent(in)           :: T, P
		type(solid_data), intent(in)   :: sol
		integer, intent(in)            :: i
		real(pr), intent(in), optional :: R_fus
		real(pr) :: R, Pfus
		R = R_J
		if (present(R_fus)) R = R_fus
		solid_possible = sol%can_form(i)
		if (.not. solid_possible) return
		if (sol%dvfus(i) > 0) then
		  Pfus = sol%Ptr(i) + fusion_term(T, sol, i, R)*R_gas*T/sol%dvfus(i)
		  solid_possible = sol%dvfus(i)*(P - Pfus) >= 0
		else
		  solid_possible = T < sol%Tfus(i)
		endif
	endfunction solid_possible

!-------------------------------------------------------------------------------
!	ln(f_S/P) of pure solid i, given ln phi of the pure liquid i at T and P
	real(pr) function solid_lnphi_from_liquid (T, P, lnphi_L, sol, i, R_fus)
		real(pr), intent(in)           :: T, P, lnphi_L
		type(solid_data), intent(in)   :: sol
		integer, intent(in)            :: i
		real(pr), intent(in), optional :: R_fus
		real(pr) :: R
		R = R_J
		if (present(R_fus)) R = R_fus
		solid_lnphi_from_liquid = lnphi_L + fusion_term(T, sol, i, R)
		if (sol%dvfus(i) > 0) solid_lnphi_from_liquid = solid_lnphi_from_liquid - sol%dvfus(i)*(P - sol%Ptr(i))/(R_gas*T)
	endfunction solid_lnphi_from_liquid

!-------------------------------------------------------------------------------
!	ln(f_S/P) of all the pure solids that may form at T and P.
!	lnphi_s(i) (out): ln(f_S/P) of pure solid i (0 if can(i) = .false.).
!	can(i) (out): solid i may form (solid side of its fusion curve).
!	Zs(i) (optional, out): compressibility factor of solid i, Z_L - dv_fus P/(R T).
!	As in GC3, a solid is not considered below 1 atm if the pure liquid root does not exist
!	(the liquid reference fugacity would come from the vapour root).
	subroutine pure_solid_lnphi (model, NC, T, P, sol, lnphi_s, can, Zs, R_fus)
		type(thermo_model), intent(inout) :: model
		integer, intent(in)               :: NC
		real(pr), intent(in)              :: T, P
		type(solid_data), intent(in)      :: sol
		real(pr), intent(out)             :: lnphi_s(NC)
		logical, intent(out)              :: can(NC)
		real(pr), intent(out), optional   :: Zs(NC)
		real(pr), intent(in), optional    :: R_fus

		type(thermo_work) :: ws
		integer  :: i, label(2), IC
		real(pr) :: n(NCM), Z(2), lnphi_L(NCM)

		lnphi_s(:NC) = 0
		if (present(Zs)) Zs(:NC) = 0
		do i = 1, NC
		  can(i) = solid_possible(T, P, sol, i, R_fus)
		  if (.not. can(i)) cycle
!		  Pure liquid i (properties from the full NC-component model)
		  n(:NC) = 0; n(i) = 1
		  call thermo_work_reset (ws)
		  Z = 0
		  call lnphi_TP (model, NC, T, P, n(:NC), +1, 0, Z, label, IC, lnphi_L(:NC), work = ws)
		  if (P < atm2bar .and. IC /= 1) then
		    can(i) = .false.
		    cycle
		  endif
		  lnphi_s(i) = solid_lnphi_from_liquid(T, P, lnphi_L(i), sol, i, R_fus)
		  if (present(Zs)) then
		    Zs(i) = Z(2)
		    if (sol%dvfus(i) > 0) Zs(i) = Zs(i) - sol%dvfus(i)*P/(R_gas*T)
		  endif
		enddo
	endsubroutine pure_solid_lnphi

endmodule pure_solids
