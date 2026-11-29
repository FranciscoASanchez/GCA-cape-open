!===============================================================================
!  ideal_gas: ideal-gas properties of pure compounds, separate from the residual model
!  (CLAUDE.md, "Gas ideal").
!
!  Passut and Danner (1972), Ind. Eng. Chem. Process Des. Dev. 11: 543 (published, public
!  domain coefficients):
!     H(T) = A + B T + C T^2 + D T^3 + E T^4 + F T^5   [BTU/lb], T in degrees Rankine
!  (G is the constant of the entropy expression, not used here). The coefficients are those of
!  the input of TPF/GC3 (gca_load_legacy: CpCoef(1:7,i) = A..G, MW(i) in g/mol).
!
!  Units: T [K], H [J/mol].
!===============================================================================
module ideal_gas

	use thermo_models, only: pr
	implicit none

	private
	public :: ideal_gas_h

	real(pr), parameter :: BTU_LB = 2.326_pr                        ! 1 BTU(IT)/lb in J/g (exact)
	real(pr), parameter :: BTU_LB_GC3 = 1.0412238E4_pr*0.101325_pr/454   ! factor of NTLPY_GI of GC3
	real(pr), parameter :: K_TO_R = 1.8_pr                          ! K -> degrees Rankine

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

endmodule ideal_gas
