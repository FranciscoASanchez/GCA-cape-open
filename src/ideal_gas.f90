!===============================================================================
!  ideal_gas: ideal-gas properties of pure compounds, separate from the residual model
!  (CLAUDE.md, "Gas ideal").
!
!  Passut and Danner (1972), Ind. Eng. Chem. Process Des. Dev. 11: 543 (published, public
!  domain coefficients):
!     H(T) = A + B T + C T^2 + D T^3 + E T^4 + F T^5   [BTU/lb], T in degrees Rankine
!     S(T) = B ln T + 2 C T + 3/2 D T^2 + 4/3 E T^3 + 5/4 F T^4 + G   [BTU/(lb R)], at 1 atm
!  (dS/dT = Cp/T with Cp = dH/dT; as NTRPY_GI of GCA 1.9.26+). The coefficients are those of the input
!  of TPF/GC3 (gca_load_legacy: CpCoef(1:7,i) = A..G, MW(i) in g/mol).
!
!  Units: T [K], H [J/mol], S [J/(mol K)].
!===============================================================================
module ideal_gas

	use thermo_models, only: pr
	implicit none

	private
	public :: ideal_gas_h, ideal_gas_s, ideal_gas_cp, P_REF

	real(pr), parameter :: BTU_LB = 2.326_pr                        ! 1 BTU(IT)/lb in J/g (exact)
	real(pr), parameter :: BTU_LB_GC3 = 1.0412238E4_pr*0.101325_pr/454   ! factor of NTLPY_GI of GC3
	real(pr), parameter :: K_TO_R = 1.8_pr                          ! K -> degrees Rankine
	real(pr), parameter :: P_REF = 1.01325_pr                       ! reference pressure of S [bar] (1 atm)

contains

!-------------------------------------------------------------------------------
!	Ideal-gas molar enthalpies Hgi(NC) [J/mol] at T [K] (Passut-Danner).
!	gc3_constants (optional): conversion factor of GC3 (to reproduce it), instead of the
!	exact one.
	subroutine ideal_gas_h (NC, T, MW, coef, Hgi, gc3_constants)
		integer, intent(in)           :: NC
		real(pr), intent(in)          :: T, MW(NC), coef(7,NC)
		real(pr), intent(out)         :: Hgi(NC)
		logical, intent(in), optional :: gc3_constants

		real(pr) :: TR, fac
		integer  :: i

		fac = BTU_LB
		if (present(gc3_constants)) then
		  if (gc3_constants) fac = BTU_LB_GC3
		endif
		TR = T*K_TO_R
		do i = 1, NC
		  Hgi(i) = coef(1,i) + TR*(coef(2,i) + TR*(coef(3,i) + TR*(coef(4,i) + TR*(coef(5,i) + TR*coef(6,i)))))
		  Hgi(i) = Hgi(i)*MW(i)*fac
		enddo
	endsubroutine ideal_gas_h

!-------------------------------------------------------------------------------
!	Ideal-gas molar entropies Sgi(NC) [J/(mol K)] of the pure compounds at T [K] and P_REF = 1 atm
!	(Passut-Danner). 1 BTU/(lb R) = 4.1868 J/(g K) (exact: BTU_LB*K_TO_R). The constant G fixes the
!	zero of the entropy of each compound; it does not enter in any equilibrium nor in a PS flash of
!	a closed system.
	subroutine ideal_gas_s (NC, T, MW, coef, Sgi)
		integer, intent(in)   :: NC
		real(pr), intent(in)  :: T, MW(NC), coef(7,NC)
		real(pr), intent(out) :: Sgi(NC)

		real(pr) :: TR
		integer  :: i

		TR = T*K_TO_R
		do i = 1, NC
		  Sgi(i) = coef(2,i)*log(TR) + TR*(2*coef(3,i) + TR*(1.5_pr*coef(4,i) + TR*(4*coef(5,i)/3 + TR*1.25_pr*coef(6,i)))) &
		         + coef(7,i)
		  Sgi(i) = Sgi(i)*MW(i)*BTU_LB*K_TO_R
		enddo
	endsubroutine ideal_gas_s

!-------------------------------------------------------------------------------
!	Ideal-gas molar heat capacities Cpgi(NC) [J/(mol K)] at T [K]: dH/dT of Passut-Danner,
!	Cp = B + 2 C T + 3 D T^2 + 4 E T^3 + 5 F T^4 [BTU/(lb R)], T in R (the Cp_GI of thermopack had the
!	powers of T shifted by one: finding 23 of CLAUDE.md).
	subroutine ideal_gas_cp (NC, T, MW, coef, Cpgi)
		integer, intent(in)   :: NC
		real(pr), intent(in)  :: T, MW(NC), coef(7,NC)
		real(pr), intent(out) :: Cpgi(NC)

		real(pr) :: TR
		integer  :: i

		TR = T*K_TO_R
		do i = 1, NC
		  Cpgi(i) = coef(2,i) + TR*(2*coef(3,i) + TR*(3*coef(4,i) + TR*(4*coef(5,i) + TR*5*coef(6,i))))
		  Cpgi(i) = Cpgi(i)*MW(i)*BTU_LB*K_TO_R
		enddo
	endsubroutine ideal_gas_cp

endmodule ideal_gas
