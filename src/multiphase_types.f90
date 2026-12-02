!===============================================================================
!  multiphase_types: data types and constants of the multiphase flash (port of GC3).
!
!  Notation of Michelsen and Mollerup (2007), ch. 11 (see docs/diseno_flash_multifasico.md,
!  section 0). Units: T [K], P [bar], amounts per mol of feed.
!
!  Phase labels: -1 vapour, +1 liquid, 0 fluid (type C isotherm), 2 pure solid.
!===============================================================================
module multiphase_types

	use thermo_models, only: pr, NCM
	use fugacity,      only: volume_memory
	implicit none

	private
	public :: NFLM, NSOLM, NPM, KIND_VAPOUR, KIND_LIQUID, KIND_FLUID, KIND_SOLID
	public :: solid_data, phase_set, multiflash_options, trial_state, multiflash_memory, solid_subset
	public :: MF_OK, MF_NO_CONV, MF_CYCLE, MF_THERMO, MF_MAX_PHASES, MF_BAD_INPUT, MF_NARROW

	integer, parameter :: NFLM = 4              ! fluid phases (1 vapour + 3 liquids)
	integer, parameter :: NSOLM = NCM           ! pure solids: at most one per component
	integer, parameter :: NPM = NFLM + NSOLM

	integer, parameter :: KIND_VAPOUR = -1, KIND_LIQUID = 1, KIND_FLUID = 0, KIND_SOLID = 2

!	Exit codes
	integer, parameter :: MF_OK = 0             ! converged
	integer, parameter :: MF_NO_CONV = 1        ! iteration limit reached
	integer, parameter :: MF_CYCLE = 2          ! stability <-> split cycle limit reached
	integer, parameter :: MF_THERMO = 3         ! failure of the thermodynamic model
	integer, parameter :: MF_MAX_PHASES = 4     ! more phases than NFLM would be needed
	integer, parameter :: MF_BAD_INPUT = 5      ! invalid feed (negative amount, or all zero)
	integer, parameter :: MF_NARROW = 6         ! state-function flash: the specified H (or S) falls in a
	                                            ! jump at a single T (narrow-boiling: pure compound,
	                                            ! azeotrope, three phases of a binary); the TP flash does
	                                            ! not determine the phase amounts there

!	Pure-solid data (not part of the EOS model): one entry per component
	type solid_data
	  logical  :: can_form(NCM)                 ! component i may form a pure solid
	  real(pr) :: Tfus(NCM)                     ! fusion (triple point) temperature [K]
	  real(pr) :: Ptr(NCM)                      ! pressure of the triple point [bar]
	  real(pr) :: dHfus(NCM)                    ! enthalpy of fusion [J/mol]
	  real(pr) :: dvfus(NCM)                    ! volume change of fusion, v_L - v_S [L/mol]
	  real(pr) :: ACp(NCM), BCp(NCM)            ! Cp_L - Cp_S = A + B T [J/(mol K)], [J/(mol K2)]
	end type solid_data

!	State of a multiphase calculation (also the result)
	type phase_set
	  integer  :: NF                            ! number of phases present (fluid + solid)
	  integer  :: kind(NPM)                     ! phase label (see above)
	  integer  :: solid_of(NPM)                 ! component of a solid phase (0 for fluids)
	  real(pr) :: beta(NPM)                     ! phase amounts per mol of feed
	  real(pr) :: y(NCM,NPM)                    ! mole fractions y_ij
	  real(pr) :: Z(NPM)                        ! compressibility factors (fluids)
	  real(pr) :: lnphi(NCM,NPM)                ! ln phi_ij (fluids); ln(f/P) of the pure solid
	  real(pr) :: lnf(NCM)                      ! common ln(f_i/P) at equilibrium (book eq. 33)
	end type phase_set

!	Memory of the trial phases of the stability analysis between successive tests of the
!	same flash point (PURE of GC3 kept it in local arrays: "Trial phases 1 TO N are NOT
!	restored"). Trial phases 1..NC: pure-component liquids; NC+1 (only with more than one
!	phase): intermediate composition; last: ideal vapour.
	type trial_state
	  real(pr) :: lnW(NCM+2,NCM)                ! ln W_i of each trial phase (successive substitution)
	  integer  :: status(NCM+2)                 ! 0 abandoned; 1-2 active; >= 3 abandoned
	  real(pr) :: U_old(NCM+2)                  ! ratio U of the previous substitution step
	  real(pr) :: Z(NCM+2) = 0                  ! Z of the requested root in the last evaluation (0: unknown;
	                                            ! estimate for the next one)
	  logical  :: pure_ok(NCM) = .false.        ! ln phi of the pure liquids already calculated at (T_pure, P_pure)
	  real(pr) :: T_pure = 0, P_pure = 0
	  real(pr) :: lnphi_pure(NCM,NCM)           ! lnphi_pure(:,i): ln phi of pure liquid i (depends only on T, P)
	  logical  :: try_pure(NCM)                 ! pure-component trial phase enabled (NOTRY of GC3)
	  logical  :: multistart = .false.          ! minimize tm also from every pure trial phase and the ideal vapour
	                                            ! if the minimization from the best one is trivial (not in GC3)
	  logical  :: reinit_pure = .false.         ! reinitialize the pure trial phases also in multiphase states
	                                            ! (GC3 does it only with one phase)
	end type trial_state

!	Memory of the last solution of the multiphase flash, for the start of the next one (one per
!	stream, unit or thread, kept by the caller; no module state). Modes:
!	  0: always solve from the feed;
!	  1: (default) split at the new (T, P, z) from the stored phase set, then the usual cycle of
!	     stability test and split (the final stability test confirms the result);
!	  2: as 1, but first the solution extrapolated with the sensitivity of the split (same phase set,
!	     no stability test) is returned if the change is small: criterion 1, max|dtheta| <=
!	     dtheta_max (no evaluation); criterion 2 (default), sum_ij (z_i dmu_ij)^2 <= tol_accept at the
!	     extrapolated state and no negative tpd (< -tol_tpd of the options) of the stored trial phases
!	     (one evaluation per fluid phase and per trial phase). An accepted extrapolation does not move
!	     the base point of the memory. dtheta = (z0 ln(z/z0), ln(T/T0), ln(P/P0)) (the changes of the
!	     feed in ln z: exact for the dominant ln z_i of minor components).
	type multiflash_memory
	  integer  :: mode = 1
	  logical  :: valid = .false.
	  integer  :: NC = 0                        ! components of the stored solution: those present in its feed,
	  integer  :: NC_full = 0, comp(NCM) = 0    ! comp(1:NC) in the numbering of the caller (NC_full components)
	  real(pr) :: T = 0, P = 0, z(NCM) = 0
	  integer  :: NF = 0                        ! fluid phases
	  real(pr) :: beta(NFLM) = 0, y(NCM,NFLM) = 0
	  logical  :: solid_on(NCM) = .false.       ! pure solids present
	  real(pr) :: beta_s(NCM) = 0
	  type(trial_state) :: ts                   ! trial phases of the last stability test
!	  Stability test of a flash started from the memory:
!	    0: complete (default);
!	    1: quick (no multiple starts of the minimization of tm, no eigenvector search): e.g. in the
!	       iterations of a recycle loop; the caller asks for a complete test of the converged result
!	       (stability = 0 for that call);
!	    2: quick, unless the change since the stored solution is below dtheta_full (max of
!	       |d ln T|, |d ln P|, |dz_i|): the last iterations of a converging recycle loop get the
!	       complete test without the caller knowing (e.g. CAPE-OPEN).
	  integer  :: stability = 0
	  real(pr) :: dtheta_full = 1E-6_pr
	  integer  :: criterion = 2
	  real(pr) :: dtheta_max = 1E-3_pr, tol_accept = 1E-14_pr
!	  Properties of the stored solution and its sensitivity (mode 2): theta = (z_1..z_NC, ln T, ln P)
	  logical  :: has_sens = .false.
	  real(pr) :: lnf(NCM) = 0                  ! ln(f_i/P) of the equilibrium
	  integer  :: root(NFLM) = 0                ! root of each fluid phase (-1 vapour-like, +1 liquid-like)
	  integer  :: label(NFLM) = 0               ! label of each fluid phase (ps%kind)
	  type(volume_memory) :: vm(NFLM)           ! volume memory of each fluid phase
	  real(pr) :: dlnn(NCM,NFLM,NCM+2) = 0      ! d ln n_ij/d theta_c (n_ij = beta_j y_ij)
	  real(pr) :: dns(NCM,NCM+2) = 0            ! d n_s,i/d theta_c (amount of pure solid i)
	  real(pr) :: dlnf(NCM,NCM+2) = 0           ! d ln(f_i/P)/d theta_c
	  integer  :: n_solved = 0, n_from_memory = 0, n_fallback = 0, n_quick = 0, n_extrapolated = 0   ! counters
	end type multiflash_memory

!	Options of the multiphase flash
	type multiflash_options
	  real(pr) :: tol_tpd = 1E-10_pr            ! tpd below -tol_tpd means instability
	  real(pr) :: tpd_shortcut = -0.01_pr       ! tpd below this: split without minimizing tm
	  integer  :: max_cycles = 10               ! stability <-> split cycles (protection)
	  logical  :: pure_trials = .true.          ! pure-component trial phases
	  real(pr) :: pure_P_factor = 1             ! pure liquids evaluated at pure_P_factor*P
	                                            ! (book ch. 11 sec. 7; GC3 uses 1)
	  logical  :: eigen_search = .true.         ! ONEDIR as last resort of the stability test
	  integer  :: gdem_cycles = 4               ! GDEM acceleration cycles (DSUB)
	  integer  :: gdem_steps = 5                ! successive substitution steps per cycle
	  real(pr) :: glim = 1E-16_pr               ! split converged: sum of squares of the gradient (GLIM of GC3)
	  integer  :: newton_iter = 10              ! Newton iterations of the second-order split (NMAX of MURML)
	  logical  :: gc3_constants = .false.       ! gas constants of GC3 in the fusion terms (pure_solids)
	  logical  :: reinit_pure_trials = .true.   ! pure trial phases from the current equilibrium in every
	                                            ! stability test (GC3: only with one phase; they missed
	                                            ! e.g. a liquid rich in a heavy compound next to its solid)
	end type multiflash_options

contains

!-------------------------------------------------------------------------------
!	Pure-solid data of the components comp(1:NCs) (see thermo_subset)
	subroutine solid_subset (sol, NCs, comp, sub)

		type(solid_data), intent(in)  :: sol
		integer, intent(in)           :: NCs, comp(NCs)
		type(solid_data), intent(out) :: sub

		sub = sol
		sub%can_form(:NCs) = sol%can_form(comp); sub%can_form(NCs+1:) = .false.
		sub%Tfus(:NCs) = sol%Tfus(comp);   sub%Ptr(:NCs) = sol%Ptr(comp)
		sub%dHfus(:NCs) = sol%dHfus(comp); sub%dvfus(:NCs) = sol%dvfus(comp)
		sub%ACp(:NCs) = sol%ACp(comp);     sub%BCp(:NCs) = sol%BCp(comp)

	endsubroutine solid_subset

endmodule multiphase_types
