!===============================================================================
!  thermo_models: model container and dispatcher.
!
!  The algorithms (volume, flash, stability, saturation, critical points) receive
!  type(thermo_model) and call only the routines of this module; never a specific
!  model.
!
!  Adding a model:
!    1. add its MODEL_xxx constant;
!    2. add its data component to the thermo_model type;
!    3. add a "case" to each dispatcher routine.
!
!  The model is passed intent(inout) because it may store a cache (e.g., what depends
!  on T in the GCA).
!
!  Units: T [K], V [L], n [mol], P [bar]; Ar [bar L].
!===============================================================================
module thermo_models

	use gca_model, only: pr, NCM, gca_data, gca_work, gca_work_reset, gca_Ar, gca_covolume, gca_subset
	implicit none

	private
	public :: pr, NCM, MODEL_NONE, MODEL_GCA, thermo_model, thermo_work, thermo_work_reset, thermo_Ar, thermo_covolume, thermo_has_ArV3, thermo_subset, &
	          thermo_critical, atm2bar

	integer, parameter :: MODEL_NONE = 0, MODEL_GCA = 1

!	atm -> bar conversion consistent with the GCA constants (R = 82.05 atm cm3/(mol K)
!	and 0.08314472 bar L/(mol K)): for the model, 1 atm = 1.013342 bar
	real(pr), parameter :: atm2bar = 0.08314472_pr*1000/82.05_pr

	type thermo_model
	  integer        :: id = MODEL_NONE      ! which model it is
	  type(gca_data) :: gca                  ! data if id == MODEL_GCA
	end type thermo_model

!	Work area of a calculation (volume solver, flash, ...). It is NOT state of the model:
!	the routine doing the calculation declares it as a local variable, resets it with
!	thermo_work_reset at the start and passes it to thermo_Ar. Each model stores there
!	whatever is useful between evaluations of the same calculation (in the GCA, the
!	continuation of the non-bonded fractions).
	type thermo_work
	  type(gca_work) :: gca
	end type thermo_work

contains

!-------------------------------------------------------------------------------
!	Resets the work area (at the start of a calculation).
subroutine thermo_work_reset (work)

	type(thermo_work), intent(inout) :: work

	call gca_work_reset (work%gca)

endsubroutine thermo_work_reset
!-------------------------------------------------------------------------------
!
!	Residual Helmholtz energy and derivatives.
!
!	iDer  = 0: no derivatives in n; 1: first ones (Arn, ArVn and, if iTemp > 0, ArTn); 2: also Arn2
!	iTemp = 0: no derivatives in T; 1: ArT, ArTV (and ArTn); 2: also ArT2
!	Ar, ArV, ArV2 always. ArV3 only if thermo_has_ArV3(model); otherwise 0 is returned.
!	work (optional): work area of the current calculation (see thermo_work).
!
!	Note: it is called thermo_Ar and not Ar to avoid clashing with Ar variables of the
!	programs that use this module.
!
subroutine thermo_Ar (model, NC, iDer, iTemp, T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3, work)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout), optional :: work
	integer, intent(in)               :: NC, iDer, iTemp
	real(pr), intent(in)              :: T, V, n(NC)
	real(pr), intent(out)             :: Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3
	real(pr), intent(out)             :: Arn(NC), ArVn(NC), ArTn(NC), Arn2(NC,NC)

	select case (model%id)

	case (MODEL_GCA)
	  if (present(work)) then
	    call gca_Ar (model%gca, NC, iDer, iTemp, T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3, work%gca)
	  else
	    call gca_Ar (model%gca, NC, iDer, iTemp, T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3)
	  endif

	case default
	  write (*, '(A, I0)') 'thermo_Ar: undefined model, id = ', model%id
	  stop 1

	end select

endsubroutine thermo_Ar
!-------------------------------------------------------------------------------
!
!	Lower bound of the volume (co-volume) of the mixture [L]: the volume must satisfy
!	V > b. It depends on the model (b in cubics; hard spheres with d(T) in the GCA).
!
subroutine thermo_covolume (model, NC, T, n, b)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, n(NC)
	real(pr), intent(out)             :: b

	select case (model%id)

	case (MODEL_GCA)
	  call gca_covolume (model%gca, NC, T, n, b)

	case default
	  write (*, '(A, I0)') 'thermo_covolume: undefined model, id = ', model%id
	  stop 1

	end select

endsubroutine thermo_covolume
!-------------------------------------------------------------------------------
!
!	Model with the NCs components comp(1:NCs) of model, in that order (same parameters). The
!	algorithms use it to remove the components absent from a feed.
!
subroutine thermo_subset (model, NCs, comp, sub)

	type(thermo_model), intent(in)  :: model
	integer, intent(in)             :: NCs, comp(NCs)
	type(thermo_model), intent(out) :: sub

	sub%id = model%id
	select case (model%id)

	case (MODEL_GCA)
	  call gca_subset (model%gca, NCs, comp, sub%gca)

	case default
	  write (*, '(A, I0)') 'thermo_subset: undefined model, id = ', model%id
	  stop 1

	end select

endsubroutine thermo_subset
!-------------------------------------------------------------------------------
!
!	Does the model provide an analytical ArV3? If not, the algorithm must use another
!	method (e.g., 2nd-order Newton or a numerical approximation).
!
logical function thermo_has_ArV3 (model)

	type(thermo_model), intent(in) :: model

	select case (model%id)
	case (MODEL_GCA)
	  thermo_has_ArV3 = .true.
	case default
	  thermo_has_ArV3 = .false.
	end select

endfunction thermo_has_ArV3
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
!
!	Critical properties and acentric factor of the pure compounds (for initial guesses,
!	e.g., the Wilson equation). Tc [K], Pc [bar].
!
subroutine thermo_critical (model, NC, Tc, Pc, omega)

	type(thermo_model), intent(in) :: model
	integer, intent(in)            :: NC
	real(pr), intent(out)          :: Tc(NC), Pc(NC), omega(NC)

	select case (model%id)
	case (MODEL_GCA)
	  Tc = model%gca%TC(:NC)
	  Pc = model%gca%PC(:NC)*atm2bar
	  omega = model%gca%omega(:NC)
	case default
	  Tc = 0; Pc = 0; omega = 0
	end select

endsubroutine thermo_critical
!-------------------------------------------------------------------------------

endmodule thermo_models
