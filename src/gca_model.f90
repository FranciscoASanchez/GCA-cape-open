!===============================================================================
!  gca_model: GCA-EOS with per-instance state.
!
!  Origin: Codigo_GPEC/Nueva carpeta/gcaeosv.f90 (GCAEOS_Ar version 2.0),
!  transformed without changing the arithmetic:
!    - the GCAEOS_parameters module becomes the gca_data type (one instance per
!      loaded model; several instances may coexist);
!    - what depends on T (d, g, Delta and their derivatives) is stored as a cache in
!      gca_data; gca_Ar recalculates it only if T changed (always up to 2nd order in
!      T), so GCA_T_parameters no longer needs to be called beforehand;
!    - local variables without initialization in the declaration (no implicit save);
!      Xs and b_gc are local;
!    - fix: T2 not initialized in GCA_T_parameters with t_deriv = 1.
!
!  Units: T [K], V [L], n [mol]; Ar [bar L], ArV [bar], ...
!===============================================================================
module gca_model

	use iso_c_binding, only: c_double
	use association,   only: NSM, assoc_work, assoc_work_reset, assoc_guess, assoc_store, Xs_analytic, assoc_hessian, small_inverse
	implicit none

	private
	public :: pr, NCM, NGM, NSM, NGAM, gca_data, gca_work, gca_work_reset, gca_read, gca_read_legacy, gca_Ar, gca_covolume, gca_invalidate_cache, gca_subset, &
	          cas_in_line

	integer, parameter  :: pr = c_double
	integer, parameter  :: NCM = 30, NGM = 30, NGAM = 14      ! NSM comes from the association module
	integer, parameter  :: zz = 10
	real(pr), parameter :: Rgas = 0.08314472_pr, RGC = 82.05_pr

!	All the state of an instance of the GCA-EOS
	type gca_data

	  integer                       :: NC = 0, NG = 0, NGA = 0, NST = 0

!	  Compuestos
	  real(pr), dimension(NCM)      :: TC, PC, omega, Tsat, Psat, dc, HA, HB
!	  Data of the extra line of the TPF/GC3 format (gca_read_legacy): molar mass [g/mol],
!	  Peneloux correction [cm3/mol] and ideal-gas Cp coefficients (Passut-Danner)
	  real(pr), dimension(NCM)      :: MW, Pen
	  real(pr)                      :: CpCoef(7,NCM)
!	  Name (the first word of the name line of the input; up to 40 characters, the compound database
!	  gives longer names with spaces)
	  character(40), dimension(NCM) :: cName
!	  CAS number (optional, after the name in the input of TPF/GC3; blank if not given)
	  character(12), dimension(NCM) :: CAS = ''
!	  Directory of the group databases FOR010.DAT ... FOR015.DAT (prefix of the file names, with its
!	  final separator; empty: the current directory)
	  character(512)                :: data_dir = ''

!	  Attractive groups
	  integer, dimension(NCM,NGM)   :: ny
	  real(pr), dimension(NGM)      :: EPX, gstr, g1, g2, q, Tspl, Tstr
	  real(pr), dimension(NGM,NGM)  :: alpha, kstr, kp
	  character(10), dimension(NGM) :: GName

!	  Association
	  integer                       :: sigma(NSM,NCM)
	  real(pr), dimension(NSM,NSM)  :: eps_R, kappa
	  character(10),dimension(NGAM) :: GAName
!	  Analytical solution of Xs for NST = 1 and NST = 2 without self-association (the
!	  derivatives follow the general path). .false. forces the numerical solution (OptiNewton).
	  logical                       :: analytic_Xs = .true.

!	  Cache of what depends on T (valid if T == T_cache; always up to 2nd order in T)
	  real(pr)                      :: T_cache = -1
	  real(pr), dimension(NCM)      :: d, dt, dt2
	  real(pr), dimension(NGM,NGM)  :: g, dgdT, d2gdT2
	  real(pr), dimension(NSM,NSM)  :: Delta, dDeldT, d2DeldT2

	end type gca_data

!	V stage of gca_Ar (everything that depends on V and is used by the stage of derivatives
!	in n and T), valid for T, V and n equal to the stored ones. It allows a call with
!	derivatives at an already converged V (e.g., ln phi after the volume solver) not to
!	repeat the volume part. Generated from the list of V-stage variables read by the
!	derivative stage (see docs).
	type gca_vstage
	  logical  :: ok
	  real(pr) :: T, V, n(NCM)
	  logical  :: analytic
	  integer  :: pivot_vector(NSM)
	  real(pr), dimension(NGM,NGM) :: Aat_jk, DeltaAat_jk, E
	  real(pr), dimension(NGM)     :: HELP2, HELP4, HELP5, HELP6, HELP11, HELP12, theta, NyT
	  real(pr), dimension(NSM,NSM) :: H, Hinv, dXs_ds
	  real(pr), dimension(NSM)     :: aux, dXs_dT, dXs_dV, sm, sm_Xs, Xs
	  real(pr) :: dFVas, dia, DNOM, DYDV, Fas, Ffv, lambda1, lambda2, lambda3, Ntot, Prep, qT, R1, R2, R33, R34, R4, R6, RG_ratio, RT, Vgc, Y, Y2, Ar, ArV, ArV2, ArV3
	end type gca_vstage
!	Work area of a calculation (volume solver, flash): it is NOT state of the model. It is
!	a local variable of the caller, reset with gca_work_reset at the start of each
!	calculation, and passed to gca_Ar as an optional argument. No default values on
!	purpose (see assoc_work).
	type gca_work
	  type(assoc_work) :: assoc
	  type(gca_vstage) :: vs                  ! V stage of the last evaluation
!	  What does not depend on V (valid for T and n equal to the stored ones): n*nu, q~,
!	  theta, moles of sites and lambda_1..3. If the model parameters change, do not reuse
!	  the work area (it lives as long as a calculation).
	  logical  :: comp_ok
	  real(pr) :: T, n(NCM)
	  real(pr) :: NyT(NGM), qT, theta(NGM), sm(NSM), lambda1, lambda2, lambda3
	end type gca_work

contains

!-------------------------------------------------------------------------------
!
!	Invalidates the cache of what depends on T. Call it whenever model parameters are
!	modified (e.g., from a set_params routine).
!
subroutine gca_work_reset (work)

	type(gca_work), intent(inout) :: work

	call assoc_work_reset (work%assoc)
	work%comp_ok = .false.
	work%vs%ok = .false.

endsubroutine gca_work_reset
!-------------------------------------------------------------------------------
!
!	Invalidates the cache of what depends on T. Call it whenever model parameters are
!	modified (e.g., from a set_params routine).
!
subroutine gca_invalidate_cache (gca)

	type(gca_data), intent(inout) :: gca

	gca%T_cache = -1

endsubroutine gca_invalidate_cache
!-------------------------------------------------------------------------------
!
!	Model with a subset of the compounds: sub has the NCs compounds comp(1:NCs) of gca (in that
!	order) and the same groups and parameters (a group of a removed compound stays with zero
!	amounts). The cache of what depends on T is kept (reindexed). Used by the algorithms to remove
!	the components absent from a feed (z = 0) instead of carrying them as artificial traces.
!
subroutine gca_subset (gca, NCs, comp, sub)

	type(gca_data), intent(in)  :: gca
	integer, intent(in)         :: NCs, comp(NCs)
	type(gca_data), intent(out) :: sub

	sub = gca
	sub%NC = NCs
	sub%TC(:NCs) = gca%TC(comp);       sub%PC(:NCs) = gca%PC(comp)
	sub%omega(:NCs) = gca%omega(comp); sub%Tsat(:NCs) = gca%Tsat(comp)
	sub%Psat(:NCs) = gca%Psat(comp);   sub%dc(:NCs) = gca%dc(comp)
	sub%HA(:NCs) = gca%HA(comp);       sub%HB(:NCs) = gca%HB(comp)
	sub%MW(:NCs) = gca%MW(comp);       sub%Pen(:NCs) = gca%Pen(comp)
	sub%CpCoef(:,:NCs) = gca%CpCoef(:,comp)
	sub%cName(:NCs) = gca%cName(comp)
	sub%CAS(:NCs) = gca%CAS(comp)
	sub%ny(:NCs,:) = gca%ny(comp,:)
	sub%sigma(:,:NCs) = gca%sigma(:,comp)
	sub%d(:NCs) = gca%d(comp); sub%dt(:NCs) = gca%dt(comp); sub%dt2(:NCs) = gca%dt2(comp)

endsubroutine gca_subset
!-------------------------------------------------------------------------------
!
!	Reads a complete model: line "NC NG NGA", group parameters (PARGR) and molecular
!	parameters (PARMOL). The FOR0xx.DAT files are looked for in gca%data_dir (default: the current
!	directory).
!	info (optional, out): 0 ok; 1 error reading the input or the group databases; 2 more compounds or
!	groups than the dimensions. Without info, an error stops the program (as before).
!
subroutine gca_read (gca, inputFile, outputFile, info)

	type(gca_data), intent(inout) :: gca
	integer, intent(in)           :: inputFile, outputFile
	integer, intent(out), optional :: info

	integer :: inf

	read (inputFile, *) gca%NC, gca%NG, gca%NGA
	call GCA_PARGR (gca, gca%NC, inputFile, outputFile, inf)
	if (present(info)) info = inf
	if (inf /= 0) then
	  if (present(info)) return
	  error stop 'gca_read: error reading the group data (see the output file)'
	endif
	call GCA_PARMOL (gca, gca%NC, inputFile, outputFile)
	call gca_invalidate_cache (gca)

endsubroutine gca_read
!-------------------------------------------------------------------------------
!
!	Reads a model with the TPfractionFlash/GC3 input format (thermopack): line "NG NGA",
!	group parameters (PARGR, as in gca_read) and molecular parameters with the old PARMOL
!	format: line nUnit (0: Pc and Psat in MPa; 1: in atm) and, for each
!	compound, name / Tc Pc omega Tsat Psat dc / M Peneloux A B C D E F G.
!	If dc = 0 it is estimated from Tc and Pc. It does NOT fit dc to (Tsat, Psat): that is
!	done by gca_load_legacy (gca_tools module), which needs the saturation-pressure calculation.
!	Stored units: Tc, Tsat [K]; Pc, Psat [atm].
!	info (optional, out): as gca_read (1 also for an error reading the compound data). Without info, an
!	error stops the program (as before).
!
subroutine gca_read_legacy (gca, NC, inputFile, outputFile, info)

	type(gca_data), intent(inout) :: gca
	integer, intent(in)           :: NC, inputFile, outputFile
	integer, intent(out), optional :: info

	integer  :: i, nUnit, inf, ios
	real(pr) :: Tin, Pin
	character(512) :: line

	gca%NC = NC
	if (present(info)) info = 0
	read (inputFile, *, iostat = ios) gca%NG, gca%NGA
	inf = 1
	if (ios == 0) call GCA_PARGR (gca, NC, inputFile, outputFile, inf)
	if (inf /= 0) goto 900

	read (inputFile, *, iostat = ios) nUnit
	if (ios /= 0) goto 900
	gca%HA(:NC) = 0
	gca%HB(:NC) = 0
	do i = 1, NC
!	  (the name line: blank lines before it, also with tabs only, are skipped, as the list-directed read did)
	  line = ''
	  do while (verify(line, ' ' // achar(9)) == 0)
	    read (inputFile, '(A)', iostat = ios) line
	    if (ios /= 0) goto 900
	  enddo
	  read (line, *, iostat = ios) gca%cName(i)
	  if (ios /= 0) goto 900
	  gca%CAS(i) = cas_in_line(line)
	  read (inputFile, *, iostat = ios) gca%TC(i), gca%PC(i), gca%omega(i), gca%Tsat(i), gca%Psat(i), gca%dc(i)
	  if (ios /= 0) goto 900
	  read (inputFile, *, iostat = ios) gca%MW(i), gca%Pen(i), gca%CpCoef(:7,i)
	  if (ios /= 0) goto 900
	  if (nUnit == 0) then
	    gca%PC(i) = gca%PC(i)/0.101325_pr
	    gca%Psat(i) = gca%Psat(i)/0.101325_pr
	  endif
	  if (gca%dc(i) == 0) gca%dc(i) = (7.337449944_pr*gca%TC(i)/gca%PC(i))**.3333333333D0
!	  Approximate Antoine constants (as in PARMOL): guess of saturation pressures
	  if (gca%Tsat(i) < 1.D-1) then
	    Tin = 0.7_pr*gca%TC(i)
	    Pin = gca%PC(i)*exp(-(1 + gca%omega(i))*2.3026_pr)
	  else
	    Tin = gca%Tsat(i)
	    Pin = gca%Psat(i)
	  endif
	  gca%HB(i) = log(gca%PC(i)/Pin)/(1/gca%TC(i) - 1/Tin)
	  gca%HA(i) = log(gca%PC(i)) - gca%HB(i)/gca%TC(i)
	enddo
	call gca_invalidate_cache (gca)
	return
!	Error reading the input or the group databases
900	if (inf == 0) inf = 1
	if (present(info)) then
	  info = inf
	  return
	endif
	error stop 'gca_read_legacy: error reading the GCA data (see the output file)'

endsubroutine gca_read_legacy
!-------------------------------------------------------------------------------
!
!	CAS number in the name line of a compound: the first word after the name with the form of a CAS
!	number (2 to 7 digits, 2 digits, 1 check digit, separated by hyphens) and a valid check digit
!	(sum of the other digits times their position from the right, modulo 10); blank if none. The
!	other words (comments) are ignored, as before.
!
function cas_in_line (line) result (cas)

	character(*), intent(in) :: line
	character(12) :: cas

	integer :: i, j, k, n, ndig, h1, h2, isum, w
	character(len(line)) :: word
	logical :: first

	cas = ''
	i = 1
	n = len_trim(line)
	first = .true.
	do while (i <= n)
!	  next word (separated by blanks or tabs)
	  do while (i <= n)
	    if (line(i:i) /= ' ' .and. line(i:i) /= achar(9)) exit
	    i = i + 1
	  enddo
	  if (i > n) exit
	  j = i
	  do while (j <= n)
	    if (line(j:j) == ' ' .or. line(j:j) == achar(9)) exit
	    j = j + 1
	  enddo
	  word = line(i:j-1)
	  i = j
	  if (first) then
	    first = .false.                 ! the name
	    cycle
	  endif
!	  form NNNNNNN-NN-N
	  k = len_trim(word)
	  h2 = k - 1
	  h1 = index(word(:k), '-')
	  if (h1 < 3 .or. h1 > 8 .or. h2 /= h1 + 3) cycle
	  if (word(h2:h2) /= '-') cycle
	  if (verify(word(:h1-1), '0123456789') /= 0 .or. verify(word(h1+1:h2-1), '0123456789') /= 0 .or. &
	      verify(word(k:k), '0123456789') /= 0) cycle
!	  check digit
	  isum = 0
	  w = 0
	  ndig = 0
	  do i = h2 - 1, 1, -1
	    if (word(i:i) == '-') cycle
	    w = w + 1
	    isum = isum + w*(iachar(word(i:i)) - iachar('0'))
	  enddo
	  i = j
	  if (mod(isum, 10) /= iachar(word(k:k)) - iachar('0')) cycle
	  cas = word(:k)
	  return
	enddo

endfunction cas_in_line
!-------------------------------------------------------------------------------
SUBROUTINE gca_Ar (gca, NC, iDer, iTemp, T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3, work)
!       )
    
!-----------------------------------------------------------------------

!	iDer = 1: first derivatives with respect to the number of moles
!	     = 2:     "     second   "
!
!	iTemp = 1: derivatives with respect to T
!
!	ArVn is calculated only if iDer > 1 or iTemp > 0: iDer = 1 with iTemp = 0 is the
!	cheap "ln phi only" call (Arn), and ArVn is left undefined.
!
!-----------------------------------------------------------------------
	implicit none
!
   
	character(*), parameter :: versGCA = '2.0'
	integer, parameter :: maxIt = 200
	real(pr), parameter ::  pi = dacos(-1.0_pr), macheps = epsilon(1.0_pr)

!
	type(gca_data), intent(inout) :: gca             !! model (inout: cache of what depends on T)
	type(gca_work), intent(inout), optional :: work  !! work area of the calculation (Xs continuation)
	integer, intent(in)  :: NC, iDer, iTemp
	real(pr), intent(in) :: n(NC)                        !! Moles vector [mol]
	real(pr), intent(in) :: T                           !! Temperature [K]
	real(pr), intent(in) :: V                           !! Volume [L]
!                                                         
	real(pr), intent(out) :: Ar               !! Residual Helmholtz [bat L]
	real(pr), intent(out) :: ArV              !! \(\frac{\partial A^\mathrm{R}}{\partial V}\) [bar]
	real(pr), intent(out) :: ArT              !! \(\frac{dAr}{dT}\) [bar L/K]
	real(pr), intent(out) :: Artv             !! \left(\ \frac{\partial^2\ A^{\mathrm{R}}}{\partial\ V\ \partial\ T}\ \right)_{\bf{n}} [bar/K]
	real(pr), intent(out) :: ArV2             !! \(\frac{d^2A^\mathrm{R}}{\partial V^2}\)
	real(pr), intent(out) :: ArV3             !! \(\frac{\partial^3 A^\mathrm{R}}{\partial V^3}\) [bar/L^2]; always calculated (low cost)
	real(pr), intent(out) :: ArT2             !! \(\frac{d^2A^\mathrm{R}}{\partial T^2}\)
	real(pr), intent(out) :: Arn(NC)          !! \(\frac{\partial A^\mathrm{R}}{\partial n_i}\)
	real(pr), intent(out) :: ArVn(NC)         !! \(\frac{\partial^2 A^\mathrm{R}}{\partial V \partial n_i}\)
	real(pr), intent(out) :: ArTn(NC)         !! \(\frac{\partial^2 A^\mathrm{R}}{\partial T \partial n_i}\)
	real(pr), intent(out) :: Arn2(NC,NC)      !! \(\frac{\partial^2 A^\mathrm{R}}{\partial n_i \partial n_j}\)
      
!	Internal variables
	integer                      :: i, in, j, k, NC1, NG, NST
	real(pr)                     :: dFV, dFVdV, dFV3, DFDNI, dHEL, dPdni, dPdT, dPdV, F, ntot, rho, RT, RG_ratio, V2, V3, V4, Vgc
	real(pr)                     :: s_trace   ! site amount below which a site is a trace (relative to the total)
	real(pr), dimension(NC)      :: dPdn, dFdn, MS, DFDNT
	real(pr), dimension(NC,NC)   :: dFdnn

!	Internal variables used exclusively by the attractive term
	real(pr)                     :: argu, aa, AAH, ajk, akj, alf, Arn2_att(NC,NC), ArTV_att, arg, D2, d2AdT2a, D2ARG, d2Q, d2tau, D3, D4, D5, D6, D7, dAdTa, daKJ, darg, daT, dCrt, ddel, delI, delIK, dFdTa, dFV2att, dFV3att, dFVatt, dH2T, dH4T, dH5T, DH6T, dnom, dP, dPdTat, DQ_p, Fatt, H2, H2_p, H2H4, H2H8, H3H5, H3ij, H3kj, H4, H5, H6, H7ij, H7H6, H7kj, H8, H8ij, H9ij, H9kj, H10ij, H10kj, H11, H12, H20, H21, H30, H30TT, H31, H31TT, H32, H33, H34, H35, H36, Hder, HEL, HEL2, HEL2k, HEL3K, HEL4k, HEL5k, HEL6k, HEL7K, HEL9, HEL10, HEL11k, HEL12k, HEL13k, HEL14k, HELP, HELP1, HELPi, HELPi1, HELPi2, HELPT, qt, PSij, PSik, PTij, PSkj, tau, tet, thetaA, thetaE, thetaU, xMSi, xMSk, xSum
	real(pr), dimension(gca%NG)      :: dH2dT, dH4dT, dH5dT, dH6dT, HELP2, HELP4, HELP5, HELP6, HELP11, HELP12, HELP13, HELP14, nyT, theta
	real(pr), dimension(NC,gca%NG)   :: dH3dT, dH7dT, HELP8, PS
!	HELP3, HELP7, HELP9 and HELP10 are indexed (compound, group): the original code
!	declared them (NG,NG) and with NC > NG wrote outside the array (fixed 2026-11-23)
	real(pr), dimension(NC,gca%NG)       :: HELP3, HELP7, HELP9, HELP10
	real(pr), dimension(gca%NG,gca%NG)   :: Aat_jk, DeltaAat_jk, E

!	Internal variables used exclusively by the association term
	integer, dimension(gca%NST)      :: pivot_vector
	logical                          :: analytic                ! Xs from the analytical solution
	logical                          :: continua                ! initial Xs by continuation
	logical                          :: compCache               ! what does not depend on V comes from the work area
	logical                          :: vCache                  ! the V stage comes from the work area
	real(pr)                         :: Hinv(gca%NST,gca%NST)  ! explicit inverse of H (analytical Xs)
	real(pr)                     :: ArTV_assoc, aux_d2fn, d2AdT2as, d2FasdT2, dAdTassoc, dFasdT, dFVas, dFVVas, dFV3as, dPdTas, dFdnas, DFDNTAS, dPdnas, Fas, Sum_S
	real(pr), dimension(gca%NST)     :: aux, d2Fassoc_dsdT, dXs_dT, dXs_dV, d2Xs_dV2, sm, sm_Xs
	real(pr), dimension(gca%NST,NC)  :: dXs_dn
	real(pr), dimension(gca%NST,gca%NST) :: dXs_ds, H
	
!	Internal variables used exclusively by the free-volume term	

	real(pr)                     :: d2Fdn2_fv, d2AdT2fv, d2FfvdT2, D2YDT2, dAdTfv, dFV2fv, dFV3fv, dFVr, delDT, dia, diaT, diav, dla, dFdnr, dFdTr, dFfvdT, dl1, dl1ik, dl1Tn, dl2, dl2ik, dl2Tn, dl3, dl3ik, dl3Tn, dlam1k, dlam2k, dlam3k, dPrep, dPdTr, dYdni, dYdnk, dYdT, dYdTni, dYdV, dYdV3, dYdVT, dYdVV, dYik, Ffv, FfvTT(5), G_Y, Gp_Y, Gpp_Y, lambda1, lambda2, lambda3, ln_Y, Prep, R0, R1, R2, R3, R4, R5, R6, R20, R21, R25, R30, R30T, R31, R31T, R33, R34, T2LAM1, T2LAM2, T2LAM3, Tlam1, Tlam1I, Tlam2, Tlam2I, Tlam3, Tlam3I, Y, Y2, Y3, xDT
	real(pr)                     :: b_gc                    ! net co-volume [cm3] (formerly in the module)
	real(pr), dimension(gca%NST) :: Xs                      ! non-bonded fractions (formerly in the module)
	real(pr),dimension(NC)       :: dlam1, dlamT1, dlam2, dlamT2, dlam3, dlamT3, dYdn, dYdTn, dYVdn
	



	NG = gca%NG
	NST = gca%NST
!
!	T-dependent parameters: recalculated only if T changed
	if (T /= gca%T_cache) call gca_T_update (gca, T, NC)
!
!	Association accumulators (formerly initialized in the declaration = implicit save)
	ArTV_assoc = 0; aux_d2fn = 0; d2AdT2as = 0; d2FasdT2 = 0; dAdTassoc = 0; dFasdT = 0
	dFVas = 0; dFVVas = 0; dFV3as = 0; dPdTas = 0; dFdnas = 0; DFDNTAS = 0; dPdnas = 0; Fas = 0
!
	RG_ratio = RGAS/RGC                                 ! [bar*L/(atm*cm3)]
	VGC = 1000*V                                        ! [cm3]
!	Total number of moles:
	Ntot = sum(n(:NC))
	V2 = Vgc*Vgc                                        ! [cm6]
	V3 = Vgc*V2                                         ! [cm9]
	rho = NTOT / VGC                                    ! [mol/cm3]
	RT = T*Rgc                                          ! [atm cm3/mol]
	dPdV = 0; dPdT = 0; dPdn = 0; dPdTat = 0
	ArTn = 0; ArT2 = 0
!
!	V stage: if the work area has the one of this same T, V and n, it is restored
	vCache = .false.
	if (present(work)) then
	  if (work%vs%ok .and. work%vs%T == T .and. work%vs%V == V) vCache = all(work%vs%n(:NC) == n(:NC))
	endif
	if (vCache) then
	  Aat_jk(:NG,:NG) = work%vs%Aat_jk(:NG,:NG)
	  DeltaAat_jk(:NG,:NG) = work%vs%DeltaAat_jk(:NG,:NG)
	  E(:NG,:NG) = work%vs%E(:NG,:NG)
	  HELP2(:NG) = work%vs%HELP2(:NG)
	  HELP4(:NG) = work%vs%HELP4(:NG)
	  HELP5(:NG) = work%vs%HELP5(:NG)
	  HELP6(:NG) = work%vs%HELP6(:NG)
	  HELP11(:NG) = work%vs%HELP11(:NG)
	  HELP12(:NG) = work%vs%HELP12(:NG)
	  theta(:NG) = work%vs%theta(:NG)
	  NyT(:NG) = work%vs%NyT(:NG)
	  H(:NST,:NST) = work%vs%H(:NST,:NST)
	  Hinv(:NST,:NST) = work%vs%Hinv(:NST,:NST)
	  dXs_ds(:NST,:NST) = work%vs%dXs_ds(:NST,:NST)
	  aux(:NST) = work%vs%aux(:NST)
	  dXs_dT(:NST) = work%vs%dXs_dT(:NST)
	  dXs_dV(:NST) = work%vs%dXs_dV(:NST)
	  sm(:NST) = work%vs%sm(:NST)
	  sm_Xs(:NST) = work%vs%sm_Xs(:NST)
	  Xs(:NST) = work%vs%Xs(:NST)
	  pivot_vector(:NST) = work%vs%pivot_vector(:NST)
	  analytic = work%vs%analytic
	  dFVas = work%vs%dFVas; dia = work%vs%dia; DNOM = work%vs%DNOM; DYDV = work%vs%DYDV; Fas = work%vs%Fas; Ffv = work%vs%Ffv; lambda1 = work%vs%lambda1; lambda2 = work%vs%lambda2; lambda3 = work%vs%lambda3
	  Ntot = work%vs%Ntot; Prep = work%vs%Prep; qT = work%vs%qT; R1 = work%vs%R1; R2 = work%vs%R2; R33 = work%vs%R33; R34 = work%vs%R34; R4 = work%vs%R4; R6 = work%vs%R6
	  RG_ratio = work%vs%RG_ratio; RT = work%vs%RT; Vgc = work%vs%Vgc; Y = work%vs%Y; Y2 = work%vs%Y2; Ar = work%vs%Ar; ArV = work%vs%ArV; ArV2 = work%vs%ArV2; ArV3 = work%vs%ArV3
	else
!
!	Quantities that do not depend on V: from the work area if T and n did not change
	compCache = .false.
	if (present(work)) then
	  if (work%comp_ok .and. work%T == T) compCache = all(work%n(:NC) == n(:NC))
	endif
	if (compCache) then
	  NyT(:NG) = work%NyT(:NG)
	  qT = work%qT
	  theta(:NG) = work%theta(:NG)
	else
	NyT(:NG) = matmul(n(:NC),dfloat(gca%ny(:NC,:NG)))       !n~_j = \sum_{i=1}^{NC} {n_i \nu_{ji}}
!	total number of surface area moles:
	qT = dot_product(NyT(:NG),gca%q(:NG))                   !\tilde q
!	Surface fraccion of each group
	theta(:NG) = gca%q(:NG)/qT*NyT(:NG)
	endif
!
!	Association contribution
	Xs(:NST) = 1; dXs_dV(:NST) = 0;  dXs_dT(:NST) = 0; dXs_ds(:NST,:NST) = 0;
	sm_Xs(:NST) = 0; sm(:NST) = 0
!	Schemes with analytical solution: 1 site (1A) or 2 sites without self-association
	analytic = gca%analytic_Xs .and. (NST == 1 .or. (NST == 2 .and. gca%Delta(1,1) <= 0 .and. gca%Delta(2,2) <= 0))
	if (NST > 0) then

	  if (compCache) then
	    sm(:NST) = work%sm(:NST)
	  else
	    sm(:NST) = matmul(dfloat(gca%sigma(:NST,:NC)),n(:NC))
	  endif
!	  Guess of Xs by continuation from the previous evaluation of the same calculation
	  continua = .false.
	  if (present(work) .and. .not. analytic) call assoc_guess (work%assoc, NST, NC, T, Vgc, n, Xs(:NST), continua)
	  if (.not. analytic .and. .not. continua) then
!	    Initialize non-bonded fraction with 3 direct substitution steps
	    do i = 1, 3
	      do j = 1, NST

	        aux(j) = 1_pr/(1 + sum(sm(:NST)*Xs(:NST)*gca%Delta(:NST,j)/Vgc) )

	      enddo
	      Xs(:NST) = aux(:NST)
	    enddo
	  endif
!
	endif
! 	Total number of moles of association sites:
	Sum_S = sum(sm(:NST))
!
!     Free-volume contribution:
	if (compCache) then
	  lambda1 = work%lambda1; lambda2 = work%lambda2; lambda3 = work%lambda3
	else
	lambda1 = 0; lambda2 = 0; lambda3 = 0
	DO 3 I=1,NC

	  DIA = gca%D(I)
	  DLA = n(I)*DIA
	  lambda1 = lambda1+DLA                             !\lambda_1
	  DLA = DLA*DIA                                     
	  lambda2 = lambda2+DLA                             !\lambda_2
	  lambda3 = lambda3+DLA*DIA                         !\lambda_3

3	enddo
	endif
	if (present(work) .and. .not. compCache) then
	  work%comp_ok = .true.; work%T = T; work%n(:NC) = n(:NC)
	  work%NyT(:NG) = NyT(:NG); work%qT = qT; work%theta(:NG) = theta(:NG); work%sm(:NST) = sm(:NST)
	  work%lambda1 = lambda1; work%lambda2 = lambda2; work%lambda3 = lambda3
	endif
!
!-----------------------------------------------------------------------
!
!	Attractive contribution
	
	DNOM = QT/RT/Vgc
	DFVatt = 0; dFV2att = 0; dFV3att = 0
	dFVas = 0; dFVVas = 0; dFV3as = 0
	DO 35 K=1,NG
	                                                    !According to the Skjold-Jørgensen paper, these are some of the variables:
	  HEL2K  = 0                                        !H2_k = \sum_{j=1}^{NG} {\theta_j \tau_{jk}  \frac{\tilde q g_{jk}\rho}{TR} }
	  HEL4K  = 0                                        !H4_k = \sum_j^{NG} {\theta_j \tau_{jk} }
	  HEL5K  = 0                                        !H5_k = \frac{1}{H4_k} \frac{\partial H2_k}{\partial V} = \sum_{j=1}^{NG} {\theta_j \tau_{jk} \left( \frac{\tilde q  g_{jk}\rho}{TR} \right) \left(\frac{\alpha_{jk}\tilde q \Delta g_{jk}\rho}{TR}  \right)  }
	  HEL6K  = 0                                        !H6_k = \frac{1}{H4_k} \frac{\partial H4_k}{\partial V}
	  HEL11K = 0
	  HEL12K = 0
!	  New moments for 3rd derivative of F^{\mathrm{att}}:
	  HEL13k = 0
	  HEL14k = 0
	  DO 5 J = 1, NG

	    AAH = gca%g(J,K)*DNOM                               !g_{jk} \frac{Qt}{VRT} = - \frac{A^\mathrm{att}_{j,k}}{RT}
	    ARGU = gca%alpha(J,K)*(gca%g(J,K) - gca%g(k,k))*DNOM        !\alpha_{jk} \Delta g_{jk} \frac{\tilde q}{VRT}
	    Aat_jk(J,K)=AAH
	    DeltaAat_jk(j,k) = argu
	    E(J,K)=DEXP(ARGU)                               !\tau_{jk}
	    IF (theta(J) >= macheps) then

	      thetaE = theta(J)*E(J,K)                      !\theta_j \tau_{jk}
	      HEL4K = HEL4K + thetaE
	      thetaA = thetaE*AAH                           !\theta_j \tau_{jk} g_{jk} \frac{\tilde q}{VRT}
	      HEL2K = HEL2K + thetaA
	      thetaA = thetaA*ARGU
	      HEL5K = HEL5K + thetaA
	      thetaA = thetaA*ARGU
	      HEL11K = HEL11K + thetaA
	      thetaE = thetaE*ARGU                          !\theta_j \tau_{jk} \alpha_{jk} \Delta g_{jk} \frac{\tilde q}{VRT}
	      HEL6K = HEL6K + thetaE                        !
	      thetaE = thetaE*ARGU                          !\theta_j \tau_{jk} * \left( \alpha_{jk} \Delta g_{jk} \frac{\tilde q}{VRT} \right)^2
	      HEL12K = HEL12K + thetaE

	      thetaE = thetaE * ARGU
	      HEL14K = HEL14K + thetaE  ! H14
	      thetaA = thetaA * ARGU
	      HEL13K = HEL13K + thetaA  ! H13
	      
	    endif

5	  enddo
	  HEL2K = HEL2K/HEL4K
	  HEL5K = HEL5K/HEL4K
	  HEL6K = HEL6K/HEL4K
	  HEL11K = HEL11K/HEL4K
	  HEL12K = HEL12K/HEL4K
	  HEL13K = HEL13K/HEL4K
 	  HEL14K = HEL14K/HEL4K
	  IF (NYT(K) >= macheps*Ntot) then                 ! relative: the result must not depend on the scale of n

	    dFVatt = dFVatt + NyT(K)*gca%Q(K)*(HEL2K + HEL5K - HEL2K*HEL6K) ! mean + variance
	    dFV2att = dFV2att - (zz/2)*NYT(K)*gca%Q(K)*((2*HEL2K*HEL6K**2 - HEL2K*(HEL12K + 2*HEL6K) - 2*HEL5K*HEL6K) + HEL11K + 2*HEL5K)/V2
!	    Fix (2026-11-22): the original lacked the term 3*(H11 - 2*H5*H6 - H2*H12 + 2*H2*H6**2)
!	    (third mixed central moment E[(A - <A>)(beta - <beta>)^2]); it vanishes if alpha = 0.
!	    Original coefficients: 3*H11, 3*H2*H12, 6*H2*H6**2, -6*H5*H6. Verified against finite differences.
	    dFV3att = dFV3att + (zz/2)*NYT(K)*gca%Q(K)*( (HEL13K + 6*HEL11K + 6*HEL5K) - 3*HEL11K*HEL6K - HEL2K*(HEL14K + 6*HEL12K + 6*HEL6K)  &
	                                           + 6*HEL2K*HEL6K*HEL12K + 12*HEL2K*HEL6K**2 - 6*HEL2K*HEL6K**3 - 3*HEL12K*HEL5K        &
	                                           - 12*HEL5K*HEL6K + 6*HEL5K*HEL6K**2 )/V3
	    
	  endif
	  HELP2(K) = HEL2K                                  ! H2K/H4K
	  HELP4(K) = HEL4K                                  ! H4K
	  HELP5(K) = HEL5K                                  ! H5K/H4K
	  HELP6(K) = HEL6K                                  ! H6K/H4K
	  HELP11(K)= HEL11K
	  HELP12(K)= HEL12K
	  HELP13(k) = HEL13k
	  HELP14(k) = HEL14k
	  
35	enddo
!
!	DFV and DFVDV are the first and second derivatives of Ar/RT with respect to volume
!
	dFVatt = (zz/2)*dFVatt/Vgc                          ! \frac{\partial F^\mathrm{att}}{\partial V}
	dFV2att = dFV2att - 2*dFVatt/Vgc                    ! \frac{\partial^2 F^\mathrm{att}}{\partial V^2}
	dFV3att = dFV3att - 3*dFV2att/Vgc !-2*dFVatt/V2  ! \frac{\partial^3 F^\mathrm{att}}{\partial V^3}
!                                                         
!	Free-volume contribution                            
	b_gc = PI*lambda3/6                                 ! net co-volume, B = \frac{ nb^{\mathrm{vdw}} }{ 4 } [cm3]
	Y = 1_pr/(1 - b_gc/Vgc)
	Y2 = Y*Y
	Y3 = Y2*Y
	dYdV3 = Y / Vgc
	DYDV = -Y2*b_gc/V2                                  ! \frac{\partial Y}{\partial V}
! 	DYDVV = 2*DYDV**2/Y - 2*DYDV/Vgc                    ! \frac{\partial^2 Y}{\partial V^2}
	DYDVV = 2*Y3* b_gc / V3
!	dYdV3 = -6 * Y3*Y * b_gc / V3/Vgc                   ! \frac{\partial^3 Y}{\partial V^3}
	dYdV3 = -6 * dYdV3**4 * b_gc
!
!	DFVR is the repulsive contribution of DFV
	R1 = 3*lambda1*lambda2/lambda3
	R2 = lambda2**3/lambda3**2
	R6 = 2*Y - 1 - 1_pr/Y
	G_Y = (R1 + R2*R6 + ntot/Y)                         ! G(Y) = 3\frac{\lambda_1 \lambda_2}{\lambda_3} +  \frac{\lambda_2^3}{\lambda_3^2} (2Y - 1 - \frac{1}{Y}) + \frac{n_{\mathrm{tot}}}{Y}
	dFVR = G_Y*DYDV                                     ! \frac{\partial F^{\mathrm{fv}}}{\partial V}
! 	                                                    
	Prep = -RT*DFVR	                                    ! P^{\mathrm{fv}} = - RT \frac{ \partial F^{\mathrm{fv}} }{\partial V} [atm]
                                                          
!	Here the responsive contribution is added:         
	DFV = DFVatt + DFVR                                 ! \frac{\partial F^{\mathrm{att+rep}}}{\partial V}
	R33 = 2 + 1_pr/Y2
	Gp_Y = R2*R33 - ntot/Y2                             ! G'(Y)
	dFV2fv = DFVR*DYDVV/DYDV + Gp_Y*DYDV**2             ! \frac{\partial^2 F^{\mathrm{fv}}}{\partial V^2}
	Gpp_Y  = 2*(ntot - R2) / Y3                         ! G"(Y)
	dFV3fv = Gpp_Y * DYDV**3 + 3*Gp_Y*DYDV*DYDVV + G_Y*dYdV3  ! \frac{\partial^3 F^{\mathrm{fv}}}{\partial V^3}

	DFVDV = dFV2att + dFV2fv                            ! \frac{\partial^2 F^\mathrm{att+rep}}{\partial V^2}
	dFV3 = dFV3fv + dFV3att                             ! \frac{\partial^3 F^\mathrm{att+rep}}{\partial V^3}
!
!	Association contribution
	if (NST > 0) then
!
!	  General case for NST sites with any associating scheme:

	  if (analytic) then

!	    Analytical solution of Xs; the Hessian of Q (the same one built by Qfunction, without
!	    Q or logarithms) is inverted explicitly (1x1 or 2x2): the derivatives of Xs follow
!	    the same formulas of the general path, without LU.
	    call Xs_analytic (NST, sm(:NST), gca%Delta(:NST,:NST), 1_pr/Vgc, Xs(:NST))
	    call assoc_hessian (NST, Xs(:NST), sm(:NST), 1_pr/Vgc, gca%Delta(:NST,:NST), H(:NST,:NST))
	    call small_inverse (NST, H(:NST,:NST), Hinv(:NST,:NST))

	  else

!	    Calling general calculation of Xs
!	    With a work area (algorithms), a full Newton step <= 1e-10 ends the iteration without
!	    the last factorization: the error of Xs is ~1e-20, and the derivatives of Xs (ArV2,
!	    ArV3, Arn2, ArTn) use the LU of the previous point (relative change ~1e-10). Without a
!	    work area, the original criterion (regression bit for bit against the original code).
	    if (present(work)) then
	      call OptiNewton (maxIt, NST, sm(:NST), gca%Delta(:NST,:NST), 1_pr/Vgc, Xs(:NST), H(:NST,:NST), pivot_vector, in, 1E-10_pr)
	    else
	      call OptiNewton (maxIt, NST, sm(:NST), gca%Delta(:NST,:NST), 1_pr/Vgc, Xs(:NST), H(:NST,:NST), pivot_vector, in, 0.0_pr)
	    endif

	  endif
!
!	  Number of moles of non-bonded sites
	  sm_Xs(:NST) = sm(:NST)*Xs(:NST)
	    
!	  Vector -dg/dv provisionally stored in dXs_dV:
	  dXs_dV(:NST) = -sm(:NST)*matmul( gca%Delta(:NST,:NST), sm_Xs(:NST) )/V2
	  call solve_H (analytic, NST, H(:NST,:NST), Hinv(:NST,:NST), pivot_vector, dXs_dV(:NST))
!	  Trace sites (s <= 2 eps sum(s)): they are deactivated in the Hessian (identity row) and keep
!	  their own X at infinite dilution, X_k = 1/(1 + u_k), u_k = sum_l s_l X_l Delta_lk/V over
!	  the active sites. The solve does not give their derivatives, which are taken from that
!	  expression, dX_k = -X_k^2 du_k (the active sites do not see the trace ones).
	  s_trace = 2*macheps*sum(sm(:NST))
	  do k = 1, NST
	    if (sm(k) <= s_trace) dXs_dV(k) = -Xs(k)**2*( sum(gca%Delta(:NST,k)*sm(:NST)*dXs_dV(:NST), &
	                                       mask = sm(:NST) > s_trace) - (1/Xs(k) - 1) )/Vgc
	  enddo
	  if (present(work)) call assoc_store (work%assoc, NST, NC, T, Vgc, n, Xs(:NST), dXs_dV(:NST))

	  do i = 1, NST
        
!       Vector -h provisionally stored in d2Xs_dV2 
	    d2Xs_dV2(i) = sm(i)*sum(    sm_Xs(:NST)*( 2*gca%Delta(:NST,i)/V2 ) + 2*sm(:NST)*dXs_dV(:NST)*( - gca%Delta(:NST,i)/Vgc)    )/Vgc  &

	                   - 2*sm(i)*dXs_dV(i)**2/Xs(i)**3

	  enddo
	  call solve_H (analytic, NST, H(:NST,:NST), Hinv(:NST,:NST), pivot_vector, d2Xs_dV2(:NST)) 


!	  Association contribution to d(Ar/RT)/dV and d2(Ar/RT)/dV2:
	  dFVas = (Sum_S - sum(sm_Xs(:NST)))/Vgc/2
	  dFVVas = -(dFVas + dot_product(sm(:NST), dXs_dV(:NST))/2)/Vgc
	  dFV3as = -2*dFVVas/Vgc - sum( sm(:NST)*d2Xs_dV2(:NST)   )/Vgc/2
!
	endif
!	write (2, '(6(G, A))') dFV2att, "	", dFV2fv, "	", dFV3fv, "	", dFV3att, "	", dFVVas, "	", dFV3as
!
!	Addition of the association contribution
	dFV = dFV + dFVas                                   ! \frac{\partial F}{\partial V}
	dFVdV = dFVdV + dFVVas                              ! \frac{\partial^2 F}{\partial V^2}
	dFV3 = dFV3 + dFV3as
!-------------------------------------------------------------------------------------
!
!	Residual Helmholtz energy:
!	Attractive contribution
	Fatt = -(ZZ/2)*sum(NYT(:NG)*gca%Q(:NG)*HELP2(:NG)) ! F^{\mathrm{att}}
!	
!	Association contribution
	if (NST > 0) then
	  
	  Fas = dot_product(sm(:NST), dlog(Xs(:NST))) + (Sum_S - sum(sm_Xs(:NST)))/2 ! F^{\mathrm{assoc}}
	
	endif
!	
!	Repulsive contribution
	ln_Y = dlog(Y)
	R4 = Y2 - Y - ln_Y
	R34 = Y - 1
	if (R34 <= macheps) then

! 	  By def., Y > 1 at any pressure bc v > b. However, Y - 1 may be <= 0 due to round off.
!       The following expression is a 1st order Taylor expansion of Y - 1 that's allways > 0:
	  R34 = b_gc*Y/Vgc

	endif
	Ffv = R1*R34 + R2*R4 + nTOT*ln_Y                    ! F^{\mathrm{fv}}
	F = Ffv + Fatt + Fas                                ! [mol]
                                                          
	Ar = RT*F * RG_ratio                                ! [bar L]
	ArV = RT*DFV*1000 * RG_ratio                        ! [bar]
	ArV2 = RT*DFVDV*1000000 * RG_ratio                  ! [bar/L]
	ArV3 = RT*dFV3*1E9_pr * RG_ratio                    ! [bar/L^2]
	if (present(work)) then
	    work%vs%ok = .true.; work%vs%T = T; work%vs%V = V; work%vs%n(:NC) = n(:NC)
	    work%vs%Aat_jk(:NG,:NG) = Aat_jk(:NG,:NG)
	    work%vs%DeltaAat_jk(:NG,:NG) = DeltaAat_jk(:NG,:NG)
	    work%vs%E(:NG,:NG) = E(:NG,:NG)
	    work%vs%HELP2(:NG) = HELP2(:NG)
	    work%vs%HELP4(:NG) = HELP4(:NG)
	    work%vs%HELP5(:NG) = HELP5(:NG)
	    work%vs%HELP6(:NG) = HELP6(:NG)
	    work%vs%HELP11(:NG) = HELP11(:NG)
	    work%vs%HELP12(:NG) = HELP12(:NG)
	    work%vs%theta(:NG) = theta(:NG)
	    work%vs%NyT(:NG) = NyT(:NG)
	    work%vs%H(:NST,:NST) = H(:NST,:NST)
	    work%vs%Hinv(:NST,:NST) = Hinv(:NST,:NST)
	    work%vs%dXs_ds(:NST,:NST) = dXs_ds(:NST,:NST)
	    work%vs%aux(:NST) = aux(:NST)
	    work%vs%dXs_dT(:NST) = dXs_dT(:NST)
	    work%vs%dXs_dV(:NST) = dXs_dV(:NST)
	    work%vs%sm(:NST) = sm(:NST)
	    work%vs%sm_Xs(:NST) = sm_Xs(:NST)
	    work%vs%Xs(:NST) = Xs(:NST)
	    work%vs%pivot_vector(:NST) = pivot_vector(:NST)
	    work%vs%analytic = analytic
	    work%vs%dFVas = dFVas; work%vs%dia = dia; work%vs%DNOM = DNOM; work%vs%DYDV = DYDV; work%vs%Fas = Fas; work%vs%Ffv = Ffv; work%vs%lambda1 = lambda1; work%vs%lambda2 = lambda2; work%vs%lambda3 = lambda3
	    work%vs%Ntot = Ntot; work%vs%Prep = Prep; work%vs%qT = qT; work%vs%R1 = R1; work%vs%R2 = R2; work%vs%R33 = R33; work%vs%R34 = R34; work%vs%R4 = R4; work%vs%R6 = R6
	    work%vs%RG_ratio = RG_ratio; work%vs%RT = RT; work%vs%Vgc = Vgc; work%vs%Y = Y; work%vs%Y2 = Y2; work%vs%Ar = Ar; work%vs%ArV = ArV; work%vs%ArV2 = ArV2; work%vs%ArV3 = ArV3
	endif
	endif                                               ! end of the V stage
!
!
!
!---------------------------------------------------------------------------------------------
!---------------------------------------------------------------------------------------------
!---------------------------------------------------------------------------------------------
!---------------------------------------------------------------------------------------------
!	Derivatives with respect to T, n, and cross with also V
!
!	The DO 22 and DO 6 loops (and DO 8 at the end) are only needed for the derivatives with respect to n
	if (iDer > 0) then
	DO 22 I=1,NC

	  XSUM=0
	  DO 2 K=1,NG

	    PS(I,K)=0                                       ! PS_{ik} = \nu_{ik} q_k    
	    if (gca%NY(I,K) /= 0) then

	      PS(I,K)=DFLOAT(gca%NY(I,K))*gca%Q(K) 	
	      XSUM=XSUM+PS(I,K)

	    endif

2	   enddo
	   MS(I)=XSUM                                       ! MS_i = \sum_{k=1}^{NG}{\nu_{ki} q_k} 

22	enddo
!
!
!     Auxiliary variables for calculating ln(coef.fug.)i and its derivatives
!	with respect to T, P and number of moles of compound j
!
!     Attractive contribution
	DO 6 I=1,NC

	  XMSI=MS(I)
	  DO 61 K=1,NG

	    HEL3K = 0; HEL7K = 0; HEL9 = 0; HEL10 = 0
	    DO 23 J=1,NG

	      if (gca%ny(i,j) > 0) then

	        TAU=E(J,K)
	        AJK=Aat_jk(J,K)                             !g_{jk}*DNOM          
	        PSIJ=PS(I,J)*TAU
	        HEL7K=HEL7K+PSIJ                            !H7ik
	        PTIJ=PSIJ*DeltaAat_jk(j,k)                  ! DLOG(TAU)
	        PSIJ=PSIJ*AJK
	        HEL3K=HEL3K+PSIJ                            !H3ik
	        HEL10=HEL10+PTIJ
	        HEL9=HEL9+PTIJ*AJK

	      endif
!
23	    enddo
	    H4=HELP4(K)
	    HEL3K=HEL3K/H4
	    HEL7K=HEL7K/H4
	    HEL9=HEL9/H4
	    HEL10=HEL10/H4
	    HELP3(I,K)=HEL3K                                !H3ik/H4k
	    HELP7(I,K)=HEL7K                                !H7ik/H4k
	    HELP9(I,K)=HEL9
	    HELP10(I,K)=HEL10
	    HELP8(I,K)=HEL7K-XMSI*(1-HELP6(K))

61	  enddo

6	enddo
	endif
!
	if (iTemp > 0) then
!
!	  Derivatives of the attractive term with respect to T
	  DADTA = 0; DH3DT(:NC,:NG)=0; DH7DT(:NC,:NG)=0; DHEL=0
	  d2AdT2a = 0;  
	  DO 300 J=1,NG

	    H30=0; H31=0; H32=0; H33=0; H34=0; H35=0; H36=0
	    H30TT = 0; H31TT = 0                           ! Moments for Y" and N" (denominator and numerator 2nd derivatives)
	    AA = gca%g(J,J)
	    DAT = gca%dgdT(J,J)                                !\frac{\operator{d}g_{jj}}{\operator{d}T}
	    DO 301 K=1,NG

	      TAU=E(K,J)
	      TET=theta(K)
	      DAKJ=gca%dgdT(K,J)                               !\frac{\operator{d}g_{kj}}{\operator{d}T} 
	      ARG=DeltaAat_jk(k,j) !=DLOG(TAU)
	      AKJ=gca%g(K,J)
	      DDEL=DAKJ-DAT
	      DARG=0                                       !\frac{\partial (\alpha \Delta \tilde a )_{kj}}{\partial T}  = \frac{\tau'_{kj}}{\tau_{kj~}}
		D2ARG = 0                                    !\frac{\partial^2 (\alpha \Delta \tilde a )_{kj}}{\partial T^2}
	      DCRT=DABS(AKJ-AA)
	      ALF=gca%alpha(K,J)
	      if (DCRT > 1.E-2_pr) then

	        DARG=ARG*(DDEL/(AKJ-AA)-1_pr/T)
	        ! Delta_g'' = g_kj'' - g_jj'' ; DDEL = g_kj' - g_jj'
	        if (itemp > 1) D2ARG = ALF * DNOM * ( (gca%d2gdT2(K,J) - gca%d2gdT2(J,J)) - 2*DDEL/T + 2*(AKJ-AA)/T**2 )

	      endif
	      thetaU=TAU*TET
	      HELPI=TAU*DARG                               !HELPi = \tau'_{kj}
	      HELP=thetaU*DARG                             !HELP = \theta_k \tau'_{kj}
	      H30=H30+HELP                                 !H30_j = H4_{T,j}
	      HELPI1=HELPI*AKJ*DNOM
	      HELP1=HELP*AKJ*DNOM                          !HELP1 = \theta_k \tau'_{kj} g_{kj} {\tilde q}/V  ; DNOM contains also 1/(RT), but it's treated as constant.
	      H31=H31+HELP1                                !H31 = H2a_{T,j}
	      H32=H32+HELP*ARG
	      H33=H33+HELP1*ARG
	      HEL2=thetaU*DAKJ*DNOM                        !HEL2 = \theta_k \tau_{kj} g'_{kj} {\tilde q}/V
	      HELPI2=TAU*DAKJ*DNOM
	      H34=H34+HEL2                                 !H34 = H2b_{T,j}
	      H35=H35+HEL2*ARG
	      H36=H36+thetaU*DDEL*ALF*DNOM

	      ! \tau" = \tau  (ARG" + ARG'^2)
	      D2TAU = DARG**2 + D2ARG                           !\frac{\tau"}{\tau}
	      ! --- 2nd order moments ---	
	      H30TT = H30TT + thetaU * D2TAU                    ! H30_{TT,j} = \sum_k { \theta_k \tau"_{kj} } = H4_{T2,j}
	      

	      !  (\tau g)" = \tau" g + 2 \tau' g' + \tau g"
	      H31TT = H31TT + thetaU * (D2TAU * AKJ + 2*DARG * DAKJ + gca%d2gdT2(K,J))*dnom  ! H31TT = \sum_k { \theta_k * (\tau_{kj} g_{kj})" {\tilde q}/V }

	      if (iDer > 0) then                             ! DH3DT and DH7DT are only used in d2F/dndT
	      DO 302 I=1,NC

	        if (gca%ny(i,k) /= 0) then

	          PSIK=PS(I,K)
	          DH3DT(I,J)=DH3DT(I,J)+HELPI1*PSIK+HELPI2*PSIK  !d(H3ij/H4j)/dT
	          DH7DT(I,J)=DH7DT(I,J)+HELPI*PSIK               !d(H7ij/H4j)/dT

	        endif

302	      enddo
	      endif

301	    enddo
	    H2=HELP2(J)                                    
	    H4=HELP4(J)                                    !Denominator
	    H5=HELP5(J)
	    DH2T=(H31+H34)/H4                              !\frac{H2_{T,j}}{H4_j}
	    DH4T=H30/H4
	    DH5T=(H33+H35+H31)/H4
	    H6=HELP6(J)
	    DH6T=-H6/T+(H32+H36)/H4
	    DH2DT(J)=DH2T                                  !\frac{H2_{T,j}}{H4_j}
	    DH4DT(J)=DH4T                                  !\frac{H4_{T,j}}{H4_j}
	    DH5DT(J)=DH5T                                  !d(H5j/H4j)/dT
	    DH6DT(J)=DH6T                                  !d(H6j/H4j)/dT

! 	    For (dA/dT)att
	    DADTA = DADTA + NYT(J)*gca%Q(J)*(DH2T - DH4T*H2)   !\sum_j { n~_j q_j \left( \frac{H2_{T,j}}{H4_j} - \frac{H2_j H4_{T,j}}{H4_j^2} \right) }
!
!	    (dP/dT)att = -RT*(d2(F)att/dVdT) - R*(d(F)att/dV)
	    HEL = DH5T + DH2T - DH2T*H6 - H2*DH6T - (H5+H2 - 2*H2*H6)*DH4T
	    DHEL = DHEL + HEL*NYT(J)*gca%Q(J)    !- 2*V/(ZZ*RT)*(dP/dT)att
	    if (itemp > 1) then

	      H2_p = H2/dnom                                 !Pure numerator: \sum_k {\theta_k \tau_{kj} g_{kj}}, because H2 includes ({\tilde q}/VRT)
	      ! First derivative of the quotient (N*/Y)'
	      ! DH2T already includes (N/Y)' + (N/Y)/T bc of DNOM,
	      ! hence, we calculate tue "pure" in order to simplify:
! 	      DQ_p = (H31 + H34)/H4/DNOM - (H2_p/H4)*DH4T
! 	      DQ_p = DH2T - (H2/H4)*DH4T

	      ! Second derivative of the quotient (N*/Y)''
	      ! Q'' = (N''/Y) - (N/Y)(Y''/Y) - 2*(Y'/Y)*Q'
! 	      D2Q = (H31TT/H4) - (H2/H4)*(H30TT/H4) - 2*DH4T * DQ_p
	      d2Q = H31TT/H4 - 2*DH2T*DH4T - H2*H30TT/H4 + 2*H2*DH4T**2 !/H4

	      d2AdT2a = d2AdT2a + NYT(J)*gca%Q(J)*D2Q
	    
	    endif


300	  enddo
	  dAdTa  = -(ZZ/2)*RT*dAdTa                        ! \frac{\partial A^{\mathrm{att}}}{\partial T}  [atm L/K]
	  dPdTat = -(ZZ/2)*RT/Vgc*DHEL                     ! \frac{\partial P^{\mathrm{att}}}{\partial T}  [atm/K]
	  ArTV_att = -dPdTat                               ! \frac{\partial^2 A^{\mathrm{att}}}{\partial T \partial V}  [atm L/K]
	  if (itemp > 1) d2AdT2a = -(ZZ/2)*RT*d2AdT2a ! \frac{\partial^2 A^{\mathrm{att}}}{\partial T^2}  [atm L/K2]
! 	  write (2, *) Fatt*RT, "	", dAdTa, "	", d2AdT2a
!
!--------------------------------------------------------------------------

	endif
	dXs_dn(:NST,:NC) = 0
	dPdTas = 0
306	if (NST > 0) then

!	  Association contribution to d(Ar/RT)/dV and d2(Ar/RT)/dV2
	  if (iDer == 2 .OR. iTemp >= 1) then
!
!  	    Calculation of the number of associating site moles derivatives of the non-bonded fraction. This is required for the
!  	    calculation of d2[ln(phi_k)]/[dni dnj], and for d[ln(phi_k)]/dT and dP
	    if (iDer > 0) then                               ! dXs/ds only for derivatives with respect to n
	    s_trace = 2*macheps*sum(sm(:NST))
	    do i = 1, NST
	
	      if (sm(i) >= s_trace/2) dXs_ds(i,:NST) = -sm(i)*Xs(:NST)*gca%Delta(i,:NST)/Vgc
	      dXs_ds(i,i) = dXs_ds(i,i) + (1_pr/Xs(i) - 1 - dot_product( sm_Xs(:NST), gca%Delta(i,:NST) )/Vgc)

	    enddo
!
	    do i = 1,NST

	      dXs_ds(:NST,i) = -dXs_ds(:NST,i)
	      call solve_H (analytic, NST, H(:NST,:NST), Hinv(:NST,:NST), pivot_vector, dXs_ds(:NST,i))

	    enddo
!	    Trace sites: row k from X_k = 1/(1 + u_k) (see dXs_dV above)
	    do k = 1, NST
	      if (sm(k) <= s_trace) then
	        do j = 1, NST
	          dXs_ds(k,j) = -Xs(k)**2*( gca%Delta(j,k)*Xs(j) &
	                        + sum(gca%Delta(:NST,k)*sm(:NST)*dXs_ds(:NST,j), mask = sm(:NST) > s_trace) )/Vgc
	        enddo
	      endif
	    enddo

	    dXs_dn(:NST,:NC) = matmul(dXs_ds(:NST,:NST),dfloat(gca%sigma(:NST,:NC)))
	    endif
	    dFasdT = 0
	    if (iTemp > 0) then
!
!	      Calculation of the temperature derivative of the Helmholtz free energy:
	      aux(:NST) = matmul( gca%dDeldT(:NST,:NST), sm_Xs(:NST) )/Vgc
! 	      d(Ar/RT)assoc/dT
	      dFasdT = -dot_product( aux(:NST),sm_Xs(:NST) )/2
! 	      (dAr/dT)assoc
	      dAdTassoc = RT*dFasdT + Rgc*Fas

	      if (itemp > 1) then

!	        Vector -dg/dT provisionally stored in dXs_dT:
		  dXs_dT(:NST) = sm(:NST)*aux(:NST)
	        call solve_H (analytic, NST, H(:NST,:NST), Hinv(:NST,:NST), pivot_vector, dXs_dT(:NST))
	        aux(:NST) = 2*matmul( gca%dDeldT(:NST,:NST), sm(:NST)*dXs_dT(:NST) ) + matmul( gca%d2DeldT2(:NST,:NST), sm_Xs(:NST) )
	        d2FasdT2 = -dot_product( aux(:NST),sm_Xs(:NST) )/Vgc/2
	        d2AdT2as = 2*Rgc*dFasdT + RT*d2FasdT2
! 	        write (2, *) Fas*RT, "	", dAdTassoc, "	", d2AdT2as

	      endif

!	      (dP/dT)Vn = -(d2A/dTdV)n
!	      (d2A/dTdV)n = RT (d2(A/RT)/dTdV)n + R (d(A/RT)/dV)Tn
!	      dFVasoc = d(Aasoc/(nRT))/dv = d(Aasoc/RT)/dV
	      dPdTas = - Rgc*dFVas
	      do i = 1, NST  
! 
	        dPdTas = dPdTas + RT*sm_Xs(i)*SUM( sm_Xs(:NST)*gca%dDeldT(i,:NST)*(dXs_dV(:NST)/Xs(:NST) - 1_pr/Vgc/2) )/Vgc
	     
	      enddo
	      ArTV_assoc = -dPdTas
	      if (iDer > 0) then                             ! d2F/ds dT only for d2F/dn dT
	      do k = 1, NST

	        aux(:NST) = sm(:NST)*dXs_ds(:NST,k)
	        aux(:NST) = matmul( gca%dDeldT(:NST,:NST), aux(:NST) )
	        d2Fassoc_dsdT(k) = dot_product( sm_Xs(:NST), aux(:NST) )
	        d2Fassoc_dsdT(k) = -(d2Fassoc_dsdT(k) + Xs(k)*dot_product( sm_Xs(:NST), gca%dDeldT(:NST,k) ))/Vgc   ! \frac{\partial^2 F^{\mathrm{assoc}}}{\partial s_k \partial T}

	      enddo
	      endif	      
!
	    endif

	  endif

	endif
!
!	Repulsive contribution
	TLAM1=0; TLAM2=0; TLAM3=0
	T2LAM1=0; T2LAM2=0; T2LAM3=0
	DO 9 I=1,NC

	  DIA=gca%D(I)
	  if (iTemp > 0) then
	    
!	    d(d)/dT & aux. var. for \partial(\lambda_k)/{\partial T}
	    DIAT=gca%DT(I)
	    DELDT=DIAT
	    XDT=n(I)*DIAT
	    DLAMT1(I)=DELDT
	    TLAM1=TLAM1+XDT
	    DELDT=2*DELDT*DIA
	    DLAMT2(I)=DELDT
	    XDT=XDT*DIA
	    TLAM2=TLAM2+XDT
	    DLAMT3(I)= 3*DELDT*DIA/2
	    TLAM3=TLAM3+XDT*DIA
	    if (iTemp > 1) then
!	      Second derivatives
	      T2LAM1 = T2LAM1 + n(I)*gca%dT2(i)
	      T2LAM2 = T2LAM2 + n(I)*(DIAT**2 + DIA*gca%dT2(i))
	      T2LAM3 = T2LAM3 + n(I)*(2*DIA*DIAT**2 + DIA**2*gca%dT2(i))
	    endif
!
	  endif
311	  continue
	  DLAM1(I)=DIA/lambda1                              ! \frac{1}{\lambda_1} \frac{\partial \lambda_1}{ \partial n_i} 
	  DIAV=DIA*DIA                                      
	  DLAM2(I)=DIAV/lambda2                             ! \frac{1}{\lambda_2} \frac{\partial \lambda_2}{ \partial n_i} 
	  DLAM3(I)=DIAV*DIA                                 
                                                          
9	enddo                                               
                                            
	if (iTemp > 0) then
!                                                         
	  TLAM2=2*TLAM2
	  TLAM3=3*TLAM3
	  DYDT=Y2*pi*TLAM3/Vgc/6                            !\frac{\partial Y}{\partial T}
	  TLAM3=TLAM3/lambda3                               !d(lambda1)/dT / lambda1
	  TLAM2=TLAM2/lambda2                               !d(lambda2)/dT / lambda2
	  TLAM1=TLAM1/lambda1                               !d(lamdda3)/dT / lambda3
	  DYDVT=DYDV*TLAM3 + 2*DYDV*DYDT/Y                  !\frac{\partial^2 Y}{\partial V \partial T}
	  if (iTemp > 1) then

	  ! Apply the factors of the powers
	    T2LAM2 = 2*T2LAM2
	    T2LAM3 = 3*T2LAM3
	    D2YDT2 = 2*(DYDT**2)/Y + Y2*(PI/Vgc/6)*T2LAM3   !\frac{\partial^2 Y}{\partial T^2}

	    T2LAM3 = T2LAM3 / lambda3
	    T2LAM2 = T2LAM2 / lambda2
	    T2LAM1 = T2LAM1 / lambda1                       !d2(lambda1)/dT2 / lambda1

	  endif
!
	endif
312	continue
	DO 98 I = 1, NC

	  DYDN(I)=Y2*pi*DLAM3(I)/Vgc/6                      !dY/dni
	  if (iTemp /= 0) then
!
	    DYDTN(I) = 2*DYDN(I)/Y*DYDT + DLAMT3(I)/DLAM3(I)*DYDN(I) !d2Y/dTdni
!
	  endif
298	  DYVDN(I) = (2*DYDV/Y - 1_pr/Vgc)*DYDN(I)	    !d2Y/dVdni
	  DLAM3(I) = DLAM3(I)/lambda3       		    ! \frac{1}{\lambda_3} \frac{\partial \lambda_3}{ \partial n_i} 

98	enddo
	R0 = lambda2/lambda3
	R1 = R0*lambda1
	R3 = R0**2 * lambda2
	if (iTemp > 0) then

	  R30 = TLAM1 + TLAM2 - TLAM3
	  R31 = 3*TLAM2 - 2*TLAM3

! 	  d(A/RT)fv/dT
	  dFfvdT = 3*R1*R30*R34 + 3*R1*DYDT + R3*R6*DYDT + R3*R31*R4 + nTOT/Y*DYDT !   \frac{\partial F^{\mathrm{att}} }{\partial T} [mol/K]
! 	  (dAr/dT)fv
	  dAdTfv = Rgc*(T*dFfvdT + Ffv) !   \frac{\partial A^{\mathrm{fv}} }{\partial T}  [atm L/K]
	  ArT = (dAdTfv + dAdTa + dAdTassoc) * RG_ratio  ! [bar L/K]

  	  if (iTemp > 1) then

	    R30T = (T2LAM1 - TLAM1**2) + (T2LAM2 - TLAM2**2) - (T2LAM3 - TLAM3**2)
	    R31T = 3*(T2LAM2 - TLAM2**2) - 2*(T2LAM3 - TLAM3**2)

!	    Term A: d/dT (3*R1*R30*R34)
!	    hint: d(R1)/dT = R1*R30 and d(R34)/dT = DYDT
	    FfvTT(1) = 3*(R1*R30*R30*R34 + R1*R30T*R34 + R1*R30*DYDT)

! 	    Term B: d/dT (3*R1*DYDT)
	    FfvTT(2) = 3*(R1*R30*DYDT + R1*D2YDT2)

! 	    Term C: d/dT (R3*R31*R4)
!	    hint: d(R3)/dT = R3*R31 and d(R4)/dT = R6*DYDT
	    FfvTT(3) = R3*R31*R31*R4 + R3*R31T*R4 + R3*R31*R6*DYDT

! 	    Term D: d/dT (R3*R6*DYDT)
! 	    hint: d(R6)/dT = R33*DYDT
	    FfvTT(4) = R3*R31*R6*DYDT + R3*R33*DYDT**2 + R3*R6*D2YDT2

!	    Term E: d/dT (ntot/Y * DYDT)
	    FfvTT(5) = ntot * (D2YDT2/Y - (DYDT/Y)**2)

	    d2FfvdT2 = sum(FfvTT) !
	    d2AdT2fv = 2*Rgc*dFfvdT + RT*d2FfvdT2
	    ArT2 = (d2AdT2fv + d2AdT2a + d2AdT2as)*RG_ratio

	  endif
!
!	  (dP/dT)rep = -R*d(F)rep/dV - R*T*d2(F)rep/dVdT
	  DPDTR=Prep/T + DYDVT/DYDV*Prep - RT*DYDV*(3*R1*R30 + R3*R31*R6 + R3*R33*DYDT - nTOT/Y2*DYDT)   ! \(  \frac{\partial P^\mathrm{fv}}{\partial T} \) [atm/K]
	  DPDT = DPDTR + dPdTat + dPdTas     ! \left(  \frac{\partial P^{\mathrm{R}}}{\partial T} \right) [atm/K]
	  ArTV = -dPdT * RG_ratio*1000       ! \left(\ \frac{\partial^2\ A^{\mathrm{R}}}{\partial\ V\ \partial\ T}\ \right)_{\bf{n}} [bar/K]
	  DPDT = nTOT*Rgc/Vgc + DPDT         ! \(  \frac{\partial P}{\partial T} \) [atm/K]
! 	  write (2, *) Ffv*RT, "	", dAdTfv, "	", d2AdT2fv

	endif
314	continue
!-------------------------------------------------------------------------------
!
!
!	Calculation of dF/dn(i), d2FdVdn(i), d2FdTdn(i) and d2F/dn(i)dn(j)
	if (iDer == 0) then
	  Arn = 0; ArVn = 0; Arn2 = 0
	  RETURN
	endif
	DO 8 I = 1, NC

	  dFdnas = 0; dPdnas=0; dFdnTas=0; DFDTA=0; DFDNI=0; DPDNI=0
	  DYDNI=DYDN(I)
	  XMSI=MS(I)
	  NC1=I
	  DO 54 K = NC1,NC

	    DFDNN(I,K) = 0

54	  enddo
	  if (iTemp /= 0) then
!
	    TLAM1I=DLAMT1(I)/lambda1
	    TLAM2I=DLAMT2(I)/lambda2
	    TLAM3I=DLAMT3(I)/lambda3
	    DYDTNI=DYDTN(I)
!
	  endif
299	  CONTINUE
!
!  Attractive contribution
	  DO 50 J = 1,NG

	    TET=theta(J)
	    PSIJ=PS(I,J)
	    H3IJ=HELP3(I,J)
	    H7IJ=HELP7(I,J)
	    H2=HELP2(J)
	    H4=HELP4(J)
	    H5=HELP5(J)
	    H6=HELP6(J)
	    H8IJ=HELP8(I,J)
	    if (iDer > 1 .OR. iTemp > 0) then
!
	      H12=HELP12(J)
	      H10IJ=HELP10(I,J)
	      H9IJ=HELP9(I,J)
	      H11=HELP11(J)
	      H21=NYT(J)*gca%Q(J)
	      H20=H5+H2-H2*H6

	    endif
51	    HDER=-H2*(H7IJ-XMSI*(1 - H6))+H3IJ+XMSI*H5
	    DELI=-(HDER*TET+PSIJ*H2)
	    DFDNI=DFDNI+DELI                 !2./zz*d(F)att/dni
	    if (iTemp > 0) then
!
	      DH2T=DH2DT(J)
	      DH4T=DH4DT(J)
	      DH5T=DH5DT(J)
	      DH6T=DH6DT(J)
	      HELPT=PSIJ*(DH2T-H2*DH4T)+TET*(DH3DT(I,J)/H4+XMSI*DH5T-(H3IJ+XMSI*H5)*DH4T)
	      HELPT=HELPT-TET*H8IJ*(DH2T-2*H2*DH4T)-TET*H2*(DH7DT(I,J)/H4-DH4T*XMSI+DH6T*XMSI)
	      DFDTA=DFDTA-DELI/T-HELPT         !2./zz*d2(F)att/dnidT
!
	    endif
316	    CONTINUE
	    if (iDer > 1 .OR. iTemp > 0) then
!
	      DP = -PSIJ*H20
	      DP = DP - H21/QT*(XMSI*(3*H5 + H2 + H11)+H9IJ+H3IJ)
	      DP = DP + H21/QT*(H6*(H3IJ + 2*XMSI*H5) + H2*(H10IJ + XMSI*H12) + H7IJ*(H5 + H2) + 3*XMSI*H2*H6)
	      DP = DP - H21/QT*2*(H7IJ*H2*H6 + XMSI*H2*H6*H6)
	      DPDNI = DPDNI + (ZZ/2)*DP*RT/Vgc      !-R*T*d2(F)att/dVdni
!
	      if (iDer > 1) then

	        H3H5 = (H3IJ + XMSI*H5)/QT
	        H2H8 = H2*H8IJ/QT
	        H7H6 = TET*H2*(H7IJ + H6*XMSI)
	        H8=TET*H8IJ
	        H2H4=TET*H2
	        DO 53 K=NC1,NC

	          XMSK=MS(K)
	          PSKJ=PS(K,J)
	          H9KJ=HELP9(K,J)
	          H3KJ=HELP3(K,J)
	          H7KJ=HELP7(K,J)
	          H10KJ=HELP10(K,J)
	          D2=(H3KJ+XMSK*H5)/QT
	          D3=XMSK/QT*(H9IJ+H3IJ)
	          D4=(H7KJ-XMSK*(1 - H6))/QT
	          D5=(H9KJ+XMSK*(H11+H5))/QT
	          D6=(H10KJ+XMSK*H12)/QT
	          D7=XMSK*H10IJ/QT
	          DELIK=-(PSIJ*D2+(PSKJ-TET*XMSK)*H3H5)
	          DELIK=DELIK+(PSKJ-TET*XMSK)*H2H8-D4*H7H6+D2*H8-DELI*D4
	          DELIK=DELIK+H2H4*(D7+XMSI*D6)-TET*(D3+XMSI*D5)
	          DFDNN(I,K) = DFDNN(I,K) + DELIK             !2/zz*d2(F)att/dnidnj

53	        enddo

	      endif

	    endif

50	  enddo
	  if (iDer == 2) then

	    dFdnn(i,NC1:NC) = dFdnn(i,NC1:NC)*(zz/2)                ! \( \frac{\partial^2 A^\mathrm{att}/RT}{\partial n_i \partial n_j} \) [1/mol]
	    Arn2_att(i,NC1:NC) = RT*dFdnn(i,NC1:NC) * RG_ratio      ! \( \frac{\partial^2 A^\mathrm{att}}{\partial n_i \partial n_j} \) [bar L/mol^2] 

	  endif
!  	  Association contribution
	  if (maxval(gca%sigma(:NST,i)) > 0) then

!  	    Fugacity coefficient:
	    do j = 1, NST
!
!  	      dF/dn(i)  = SUM(sigma(j,i)*ln(Xs(j), j=1..NST) = ln [PROD( Xs(j)^sigma(j,i), j=1..NST)]
	      dFdnas = dFdnas + dlog(Xs(j))*dfloat(gca%sigma(j,i))

	    enddo
! 	    dFdnas = dlog(dFdnas)
	    if (iTemp > 0 .OR. iDer == 2) then
!
!	      dPasoc/dn(i) = -RT d2F/(dn(i)dV)
	      dPdnas = -RT*sum(dfloat(gca%sigma(:NST,i))*dXs_dV(:NST)/Xs(:NST))

	    endif
!
!	    d2(F)ass/dnidT
	    if (iTemp > 0) then

! 	      dFdnTas = sum(dfloat(sigma(:NST,i))*dXs_dT(:NST)/Xs(:NST))
	      dFdnTas = dot_product( dfloat(gca%sigma(:NST,i)), d2Fassoc_dsdT(:NST) )
	      
	    endif
	    if (iDer == 2) then
	      do k = NC1, NC

	        aux_d2fn = sum(dfloat(gca%sigma(:NST,i))*dXs_dn(:NST,k)/Xs(:NST))
!
!	        d2(F)att/dnidnj+d2(F)asoc/dnidnj
	        dFdnn(i,k) = dFdnn(i,k) + aux_d2fn
!
	      enddo
	    endif

	  endif
!
!  Repulsive contribution
	  DL1 = DLAM1(I)
	  DL2 = DLAM2(I)
	  DL3 = DLAM3(I)
	  R2 = DL1 + DL2 - DL3
	  R20 = R2 + DYDNI/R34
	  R20 = R20*R1*3
	  R5 = 3*DL2 - 2*DL3
	  DFDNR = R34*R20 + R3*R4*R5 + R3*R6*DYDNI + DLOG(Y) + nTOT/Y*DYDNI                                      !d(F)rep/dni
	  if (iTemp > 0) then

	    DL1TN = TLAM1I - TLAM1*DL1
	    DL2TN = TLAM2I - TLAM2*DL2
	    DL3TN = TLAM3I - TLAM3*DL3
	    DFDTR = DYDT*R20 + R34*R30*R20 + 3*R34*R1*(DL1TN + DL2TN - DL3TN + (DYDTNI-DYDT*DYDNI/R34)/R34)
	    DHEL = R31*R4*R5 + DYDT*R6*R5 + R4*(3*DL2TN - 2*DL3TN) + R6*R31*DYDNI + R33*DYDT*DYDNI + R6*DYDTNI
	    DFDTR = DFDTR + R3*DHEL+DYDT/Y - nTOT/Y*(DYDNI*DYDT/Y - DYDTNI) !d2(F)rep/dnidT
!
!	    d2(A^R/RT)/dn(i)dT:
	    DFDNT(I)=DFDTA*(ZZ/2) + DFDTR + dFdnTas ! \left( \frac{\partial^2 F}{\partial n_i \partial T} \right)_{V,\bold \mathbf{n} \setminus n_i}


	  endif
317	  CONTINUE

	  if (iDer > 1 .OR. iTemp > 0) then
!
!	    -R*T*d2(F)rep/dnidV
	    DPREP = Prep*DYVDN(I)/DYDV - DYDV*RT*(3*R1*R2 + R3*R6*R5 + R3*R33*DYDNI + 1_pr/Y - nTOT/Y2*DYDNI)
!	    dP/dni
	    DPDN(I) = DPDNI + DPREP + dPdnas
	    ArVn(i) = -DPDN(I)*RG_ratio*1000 ! [bar/mol]
	    dPdn(i) =  RT/V + dPdn(i)

	    if (iDer > 1) then
!
	      DO 56 K = NC1, NC

	        DYDNK=DYDN(K)
	        DLAM2K=DLAM2(K)
	        DLAM1K=DLAM1(K)
	        DLAM3K=DLAM3(K)
	        R21=DLAM1K+DLAM2K-DLAM3K
	        R25=3*DLAM2K-2*DLAM3K
	        d2Fdn2_fv=R20*(DYDNK+R34*R21)
	        DL1IK=DLAM1K*DL1
	        DL2IK=DLAM2K*DL2
	        DL3IK=DLAM3K*DL3
	        DYIK=DYDNI*DYDNK
	        d2Fdn2_fv=d2Fdn2_fv + 3*R34*R1*( -DL1IK - DL2IK + DL3IK) - 3*R1*(DYIK/R34 - 2*DYIK/Y)
	        d2Fdn2_fv=d2Fdn2_fv+R4*R5*R25*R3
	        d2Fdn2_fv=d2Fdn2_fv+R3*R5*R6*DYDNK+R3*R4*(2*DLAM3K*DL3 - 3*DLAM2K*DL2)
	        d2Fdn2_fv=d2Fdn2_fv+R3*R25*R6*DYDNI+R3*(R33+2*R6/Y)*DYIK
!	        d2(F)rep/dnidnj
	        d2Fdn2_fv = d2Fdn2_fv + (DYDNI + DYDNK)/Y + nTOT*DYIK/Y2
!
!	        d2(A^r/RT)/dn(i)dn(k):
	        DFDNN(I,K)=DFDNN(I,K)+d2Fdn2_fv         ! \left(\frac{\partial^2 F}{\partial n_i \partial n_j} \right)_{T,V, \bf{n} \setminus \lbrace{n_i, n_j \rbrace} !!(dFdnn_at + dFdnn_as) + dFdnn_rep
!	        (the original divided by nTot here, as if dFdnn were n_tot times the derivative:
!	        wrong for sum(n) /= 1; see CLAUDE.md, finding 19)
	        Arn2(i,k) = RT*dFdnn(i,k)*RG_ratio      ! \left(\frac{\partial^2 A^\mathrm{R}}{\partial n_i \partial n_j} \right)_{T,V,\bf{n} \setminus \lbrace{n_i, n_j \rbrace} [bar L/mol^2]
	        dFdnn(k,i) = dFdnn(i,k)
	        Arn2(k,i) = Arn2(i,k)

56 	      enddo
!
	    endif

	  endif
!	  d(A^r/RT)/dn(i):
	  DFDN(I) = DFDNI*(ZZ/2) + DFDNR + dFdnas
	  Arn(i) = RT*dFdn(i)*RG_ratio ![bar L/mol]
	  if (iTemp > 0 .and. iDer > 0) then
	    ArTn(i) = RT*(dFdnT(i) + dFdn(i)/T)*RG_ratio
	  endif

8	enddo

99	RETURN

ENDSUBROUTINE gca_Ar
!-----------------------------------------------------------------------
!
!	Hard-sphere co-volume of the mixture, b = pi/6 * sum(n_i d_i(T)^3), in L.
!	It is the lower bound of the volume (V > b) for the volume solver.
!	Same expression as b_gc in gca_Ar.
!
subroutine gca_covolume (gca, NC, T, n, b)

	type(gca_data), intent(inout) :: gca          ! inout: it may update the d(T) cache
	integer, intent(in)           :: NC
	real(pr), intent(in)          :: T            ! [K]
	real(pr), intent(in)          :: n(NC)        ! [mol]
	real(pr), intent(out)         :: b            ! [L]

	real(pr), parameter :: pi = dacos(-1.0_pr)

	if (T /= gca%T_cache) call gca_T_update (gca, T, NC)
	b = pi*sum(n(:NC)*gca%d(:NC)**3)/6/1000      ! [cm3] -> [L]

endsubroutine gca_covolume
!-----------------------------------------------------------------------
!
!	Updates the cache of T-dependent parameters (formerly GCA_T_parameters, which wrote
!	to the module). Always up to 2nd order in T.
!
SUBROUTINE gca_T_update (gca, T, NC)
!
	IMPLICIT none

	
	type(gca_data), intent(inout) :: gca
	integer, intent(in)  :: NC
	integer, parameter   :: t_deriv = 2
	real(pr), intent(in) :: T
	
	integer              :: i, j, NG1, NG, NST
	real(pr)             :: arg, d2kij, darg, dHEL, dkij, help, k_ij, T2, Tr
!
	NG = gca%NG
	NST = gca%NST
	T2 = T*T            ! fix: formerly assigned only if t_deriv > 1 (and it is used in dDeldT)
!
!	"Soft" sphere diameter:
	DO 1 I = 1, NC

	  ARG=-2*gca%TC(I)/T/3
	  DARG=DEXP(ARG)
	  if (t_deriv > 0) then

	    gca%DT(I)=gca%DC(I)*DARG*0.12_pr*ARG/T*1.065655_pr
	    if (t_deriv > 1) then
	      T2 = T*T
	      gca%dT2(i) = -2*gca%dT(i)*(3*T - gca%Tc(i))/T2/3
	    endif

	  endif
	  gca%D(I)=gca%DC(I)*(1 - 0.12_pr*DARG)*1.065655_pr

1	enddo
!	Specific variables of the attractive term
	DO 2 I = 1, NG

	  if (T < gca%Tspl(i)) then

	    TR = T/gca%TSTR(I)
	    if (t_deriv > 0) then

	      gca%DgDT(I,I) = gca%GSTR(I)*(gca%G1(I)/gca%TSTR(I) + gca%G2(I)/T)
		if (t_deriv > 1) gca%d2gdT2(i,i) = -gca%gStr(i)*gca%g2(i)/T2

	    endif
5	    gca%g(I,I) = gca%GSTR(I)*(1 + gca%G1(I)*(TR - 1) + gca%G2(I)*DLOG(TR))

	  else

	    gca%g(I,I) = gca%GSTR(I)/4 * (gca%TSPL(I)/T)**gca%EPX(I)
	    if (t_deriv > 0) then

	      gca%DgDT(I,I) = -gca%EPX(I)*gca%g(I,I)/T
	      if (t_deriv > 1) gca%d2gdT2(i,i) = -(1 + gca%epx(i))*gca%dgdT(i,i)/T

	    endif

	  endif

2	enddo

!	If there is only 1 group, we don't need k(i,j)
	if (NG > 1) then
	  DO 3 I = 1, NG - 1

	    NG1=I+1
	    DO 30 J = NG1, NG

	      TR=T/(gca%TSTR(I)+gca%TSTR(J))*2
	      k_ij=gca%Kstr(I,J)*(1 + gca%Kp(I,J)*DLOG(TR))
	      HELP=DSQRT(gca%g(I,I)*gca%g(J,J))
	      gca%g(I,J)=HELP*k_ij
	      if (t_deriv > 0) then

	        DKIJ=gca%Kstr(I,J)*gca%Kp(I,J)/T
	        dHEL = (gca%g(I,I)*gca%DgDT(J,J) + gca%g(J,J)*gca%DgDT(I,I))/2
	        gca%DgDT(I,J)=DKIJ*HELP + k_ij/HELP*dHEL
	        gca%DgDT(J,I)=gca%DgDT(I,J)
	        if (t_deriv > 1) then
              
	          d2kij = -DKIJ/T
	          gca%d2gdT2(i,j) = d2kij*HELP + dkij*(2*dHEL)/HELP - k_ij*dHEL**2/HELP**3 + k_ij*(gca%d2gdT2(i,i)*gca%g(j,j) + 2*gca%dgdT(i,i)*gca%dgdT(j,j) + gca%g(i,i)*gca%d2gdT2(j,j) )/HELP/2
	          gca%d2gdT2(j,i) = gca%d2gdT2(i,j)

		  endif

	      endif
	      gca%g(J,I)=gca%g(I,J)

30	    enddo

3	  enddo
	endif
!
	
	gca%Delta(:NST,:NST) = 0; gca%dDeldT(:NST,:NST) = 0; gca%d2DeldT2(:NST,:NST) = 0
	if (NST > 0) then
	  do i = 1,NST
	    do j = i,NST

	      gca%Delta(i,j) = gca%kappa(i,j)*(dexp(gca%eps_R(i,j)/T) - 1)
	      gca%Delta(j,i) = gca%Delta(i,j)
	      if (t_deriv > 0) then

	        gca%dDeldT(i,j) = -(gca%Delta(i,j) + gca%kappa(i,j))*gca%eps_R(i,j)/T2
	        gca%dDeldT(j,i) = gca%dDeldT(i,j)
	        if (t_deriv > 1) then

		    gca%d2DeldT2(j,i) = -gca%dDeldT(j,i)*(2_pr/T + gca%eps_R(j,i)/T2)
		    gca%d2DeldT2(i,j) = gca%d2DeldT2(j,i)

		  endif

	      endif

	    enddo
	  enddo
	endif
!
	gca%T_cache = T     ! the cache becomes valid for this T (formerly it was after the RETURN: never assigned)
	RETURN
ENDsubroutine gca_T_update
!-----------------------------------------------------------------------
SUBROUTINE GCA_PARMOL (gca, NC, inputFile, outputFile)
!
	implicit none
!
	type(gca_data), intent(inout) :: gca
	integer, intent(in) :: NC, inputFile, outputFile

	integer                      :: i, id(NGM), IER, IGP, IGZ, ij, iter_dc_fit, j, k, l, m, n, NG1, NST1, sigma_bak(gca%NST,NC)

	real(pr)                     :: d1, DCOLD, del, dFdD, dlc, dPdD, F1, F2, fCrt, P1, P2, PCOLD, Pfit, Pin, T, TCOLD, Tin, Z(2)
	real(pr), dimension(NGM)     :: NYOLD, EXPOL, GSTOL, G1OL, G2OL, TSTROL, TsplOL, Qol
	real(pr), dimension(NGM,NGM) :: XKIJOL, XK1OL, ALFOL
!
	real(pr), dimension(gca%NST,gca%NST) :: eps_R_bak, kappa_bak

!
!  	Antoine's constants initiation
	gca%HA(:NC) = 0D0
	gca%HB(:NC) = 0D0
	
	DO I = 1, NC

	  read (inputFile, *) gca%CNAME(I)
	  read (inputFile, *) gca%TC(I), gca%PC(I), gca%OMEGA(I), gca%TSAT(I), gca%PSat(I), gca%DC(I)
! 	  read (inputFile, *) PMM(I), Pen(i), HHA(I), HHB(I), HHC(I), HHD(I), HHE(i), HHF(i), HHG(i)
	  if (gca%dc(I) == 0) then

	    gca%DC(I)=7.337449944_pr*gca%TC(I)/gca%PC(I)
	    gca%DC(I)=gca%DC(I)**.3333333333D0

	  end if


!
!	Save the information of component "1", bc, in order to adjust dc(i), this subr. overwrites this information.
! 	nyOld(:NG) = ny(1,:NG)
! ! 	DO 8 I=1,NG
! !
! ! 	  NYOLD(I)=NY(1,I)
! !
! ! 8	enddo
! !
! !
! !	Storing associative group variables I understand that it is perhaps wasteful to store the ENTIRE package of variables, but it is also very simple... and secure.
! 	sigma_bak(:NST,:NC) = sigma(:NST,:NC)
! 	kappa_bak(:NST,:NST) = kappa(:NST,:NST)
! 	eps_R_bak(:NST,:NST) = eps_R(:NST,:NST)
! !
! !	Storage of molecular variables (repulsive term)
! 	TCOLD=TC(1)
! 	PCOLD=PC(1)
! 	DCOLD=DC(1)
! 	DO 3 I=1,NC
!
! !	  Adjust dc(i) to reproduce the vapor pressure data
! 	  NG1=0
! 	  if (I == 2) DCOLD=DC(1)
! 	  DO 400 J=1,NG
!
! !	    Storage of attractive group variables
! 	    if (NY(I,J) > 0) then
!
! 	      NG1=NG1+1
! 	      NY(1,NG1)=NY(I,J)
! 	      ID(NG1)=J
! 	      GSTOL(NG1)=GSTR(NG1)
! 	      G1OL(NG1)=G1(NG1)
! 	      G2OL(NG1)=G2(NG1)
! 	      TSTROL(NG1)=TSTR(NG1)
! 	      TSPLOL(NG1)=TSPL(NG1)
! 	      EXPOL(NG1)=EPX(NG1)
! 	      QOL(NG1)=Q(NG1)
! 	      GSTR(NG1)=GSTR(J)
! 	      G1(NG1)=G1(J)
! 	      G2(NG1)=G2(J)
! 	      TSTR(NG1)=TSTR(J)
! 	      TSPL(NG1)=TSPL(J)
! 	      EPX(NG1)=EPX(J)
! 	      Q(NG1)=Q(J)
!
! 	    endif
!
! 400	  enddo
!         DO 401 J=1,NG1
!
! 	    IJ=ID(J)
! 	    DO 4010 K=1,NG1
!
! 	      IK=ID(K)
! 	      XKIJOL(J,K)=kstr(J,K)
! 	      kstr(J,K)=kstr(IJ,IK)
! 	      XK1OL(J,K)=AKIJ(J,K)
! 	      AKIJ(J,K)=AKIJ(IJ,IK)
! 	      ALFOL(J,K)=alpha(J,K)
! 	      alpha(J,K)=alpha(IJ,IK)
!
! 4010	    enddo
!
! 401	  enddo
! !
! !
! !	  Transfer to position "1" of associative parameters
! 	  m = 0
! 	  do k = 1,NST
!
! 	    if (sigma_bak(k,i) /= 0) then
!
! 	      n = m
! 	      m = m + 1
! 	      sigma(m,1) = sigma_bak(k,i)
!
! 	      do l = k,NST
!
! 	        if (sigma_bak(l,i) /= 0) then
!
! 	          n = n + 1
! 	          kappa(m,n) = kappa_bak(k,l)
! 	          kappa(n,m) = kappa(m,n)
! 	          eps_R(m,n) = eps_R_bak(k,l)
! 	          eps_R(n,m) = eps_R(m,n)
!
! 	        endif
!
! 	      enddo
!
! 	    endif
!
! 	  enddo
! 	  NST1 = m
! !
! !
! !	  Load the properties of compound "i" into the first position.
! !	  Molecular and repulsive parameters:
! 	  TC(1)=TC(I)
! 	  PC(1)=PC(I)
! 	  DC(1)=DC(I)
! 	  if ((TSAT(I) > .1_pr) .OR. (omega(i) > 1E-8_pr)) then
!
! 	    T=TSAT(I)
! 	    P1=PSat(I)
! 	    PFIT=P1
! 	    if (Tsat(i) < 1e-7_pr) then
!
! 	      T=7*TC(I)/10
! 	      P1=PC(I)*DEXP(-(1 + OMEGA(I))*2.3026_pr)
! 	      PFIT=P1
!
! 	    endif
! 7	    CALL GCA_T_parameters (T, 1, NG1, NST1, 0)
! 	    IGP=1
! 	    IGZ=0
!
! !	    dc tuning loop
! 	    fCrt = 1.0
! 	    iter_dc_fit = 0
! 	    do while(fCrt >= 1E-8_pr)
!
! 	      iter_dc_fit = iter_dc_fit + 1
! 5	      D1=D(1)
!
! 	      CALL PSAT (T, P1, Z, 1, NG1, NST1, 1, IGP, IGZ, IER)
! 	      if (iter_dc_fit == 3) IGZ=5
! 	      F1 = P1 - PFIT
! 	      FCRT = DABS(F1)
!
! 	      P2 = P1
! 	      D(1) = D1 + 1e-4_pr
! 	      CALL PSAT (T, P2, Z, 1, NG1, NST1, 1, IGP, IGZ, IER)
! 	      F2 = P2 - PFIT
! 	      DFDD = (F2 - F1)/1e-4_pr
! 	      DPDD = (P2 - P1)/1e-4_pr
! 	      if (DFDD == 0) then
! 	        write (*, *) "comp = ", i
! 	        stop
! 	      endif
! 	      DEL = -F1/DFDD
! 	      DLC = DEL/D(1)
! 	      if (DLC >  .05_pr) DEL= .05_pr*D(1)
! 	      if (DLC < -.05_pr) DEL=-.05_pr*D(1)
! 	      D(1) = D1 + DEL
! 	      P2 = P1 + DEL*DPDD
! 	      Z(2)=Z(2)/P1*P2
! 	      P1 = P2
!
! 	    enddo
! !-----------------------------------------------------------------------
! !
! !	    New critical diameter value of compound "i":
! 4	    DC(I)=D(1) / (1 - 12*DEXP(-2*TC(I)/30/T)/100) / 1.065655_pr
! 	    TIN=TSAT(I)
! 	    PIN=PS(I)
!
! 	  endif
	  Tin = gca%Tsat(i)
	  Pin = gca%Psat(i)
	  if (gca%TSAT(I) < 1.D-1) TIN=7*gca%TC(I)/10
	  if (gca%TSAT(I) < 1.D-1) PIN=gca%PC(I)*DEXP(-(1 + gca%OMEGA(I))*2.3026_pr)
	  gca%HB(I)=DLOG(gca%PC(I)/PIN)/(1_pr/gca%TC(I) - 1_pr/TIN)
	  gca%HA(I)=DLOG(gca%PC(I))-gca%HB(I)/gca%TC(I)
	  enddo
!
!	  Reassignment of attractive group parameters:
! 	  DO 402 J = 1, NG1
!
! 	    GSTR(J)=GSTOL(J)
! 	    G1(J)=G1OL(J)
! 	    G2(J)=G2OL(J)
! 	    TSTR(J)=TSTROL(J)
! 	    TSPL(J)=TSPLOL(J)
! 	    EPX(J)=EXPOL(J)
! 	    Q(J)=QOL(J)
! 	    DO 4020 K=1,NG1
!
! 	      kstr(J,K)=XKIJOL(J,K)
! 	      AKIJ(J,K)=XK1OL(J,K)
! 	      alpha(J,K)=ALFOL(J,K)
!
! 4020	    enddo
!
! 402	  enddo
!
! 3	enddo
! !
! !	Reassignment of associative configuration and parameters
! 	sigma(:NST,:NC) = sigma_bak(:NST,:NC)
! 	kappa(:NST,:NST) = kappa_bak(:NST,:NST)
! 	eps_R(:NST,:NST) = eps_R_bak(:NST,:NST)
! !
! !	Reassignment of molecular parameters of component 1:
!       TC(1)=TCOLD
!       PC(1)=PCOLD
!       DC(1)=DCOLD
!
! !	Dispersive group configuration reassignment of component 1
! 	ny(1,:NG) = nyOld(:NG)
! ! 	do i = 1,NG
! !
! ! 	  ny(1,i) = nyOld(i)
! !
! ! 	enddo                                          ~/Dropbox/Fortran/Codigo_GPEC/GPEC_2/src
!
! !	if (nUnit == 1) then
! !
! ! 	  write (outputFile, 10)
! !
! ! 	elseif (nUnit == 0) then
! !
! ! 	  write (outputFile, 12)
! !
! ! 	endif
! ! 	write (outputFile, 13)
	write (outputFile, 10)
 	do i = 1,NC

 	  write (outputFile, 11) gca%CName(i),gca%TC(I),gca%PC(I),gca%OMEGA(I),gca%TSAT(I),gca%PSat(I),gca%DC(I) !,PMM(i),Pen(i)
 ! 	  PC(I)=1.01325*PC(I)  !  atm to bar for GPEC
! 	  dcb(i) = dc(i)

 	enddo

	RETURN
   10 FORMAT(//,X,'Pure component properties',//,3X,'Compound',6X,'Tc(K)',1X,'Pc(atm)',3X,'omega',2X,'Tsat(K)',2X,'Psat(atm)',2X, 'dc(cm/mol^1/3)',3X,"M(g/mol)",3X,"c(cm3/mol)")
   11 FORMAT(4X,A10,1X,2F7.1,3X,F6.4,F9.2,2X,F8.4,5X,F8.4,7X,F6.2,8X,F6.2)
ENDSUBROUTINE GCA_PARMOL
!-----------------------------------------------------------------------
SUBROUTINE GCA_PARGR (gca, NC, inputFile, outputFile, info)
!
	IMPLICIT none

	type(gca_data), intent(inout) :: gca
	integer, intent(in) :: NC, inputFile, outputFile
!	info: 0 ok; 1 a database file missing or unreadable, or an error reading the input or a database;
!	2 more compounds or groups than the dimensions (NCM, NGM, NGAM). No stop: the library may run
!	inside another program (CAPE-OPEN)
	integer, intent(out) :: info
	integer :: NG, NGA, NST
!	Units of FOR010.DAT ... FOR015.DAT (newunit: no clash with the units of the caller or of another
!	instance read at the same time)
	integer :: u10, u11, u12, u13, u14, u15

	real(8), dimension(:), allocatable :: X, X1, X2, Xa, Xa1, Xa2
	integer, dimension(:), allocatable :: spaces, MAssoc
!	integer, allocatable               :: aux_ny(:,:) 

	integer  :: aux_ny(NCM,NGM), i, i2, ii, it, ID(NGM), IDI, IDJ, IGROUP(NGM), IDG(NCM,NGM+1), INI, INJ, INT(2*(NGM+1)), ioS, iOwn, j, j2, jOwn, k, kk, l, m1, m2, maxIndex, NGroup, NGroupA, NOWNII, NOWNIJ, NNY(NCM,NGM+1), nyAss(NCM,NGAM)
	real(pr) :: abs_AX, AX, AK, alf1, alf2, cabs, DAX, DTR, TR, XK
!
!	Association energy and volume with 4 indices: they are only in this subroutine.
!	Allocatable (on the heap): 0.9 MB each, more than the stack of a thread of a simulator once the
!	library is compiled with all locals on the stack (thread safety, see config.mk).
	real(pr), dimension(:,:,:,:), allocatable :: enAs, volAs

	character(10) :: string
!
	NG = gca%NG
	NGA = gca%NGA
	info = 0
!	Zero, as the static arrays they were (pairs without data in FOR013 are read as zero)
	allocate (enAs(NSM,NGAM,NSM,NGAM), volAs(NSM,NGAM,NSM,NGAM))
	enAs = 0; volAs = 0
	u10 = huge(1); u11 = huge(1); u12 = huge(1); u13 = huge(1); u14 = huge(1); u15 = huge(1)
!
!	Error checking:
	if (NC > NCM) then

	  write (outputFile, *) 'Error: maximum number of compounds exceeded'
	  info = 2
	  return

	elseif (NG > NGM) then

	  write (outputFile, *) 'Error: maximum number of attractive groups exceeded'
	  info = 2
	  return

	elseif (NGA > NGAM) then

	  write (outputFile, *) 'Error: maximum number of associating groups exceeded'
	  info = 2
	  return

	endif
!
! 	Count number of groups in database:
	NGROUP = 0
	NGroupA = 0
	OPEN (NEWUNIT = u10, FILE = trim(gca%data_dir)//'FOR010.DAT', STATUS = 'OLD', ACTION = 'READ', IOSTAT = ios)
	if (ios /= 0) goto 900
	do
	  read (u10, *, iostat = ios)
	  if (ios /= 0) exit
	  NGROUP = NGROUP + 1
	enddo
	close (u10)
	allocate (X(NGROUP), X1(NGROUP), X2(NGROUP), spaces(NG))

	if (NGA > 0) then

	  OPEN (NEWUNIT = u14, FILE = trim(gca%data_dir)//'FOR014.DAT', STATUS = 'OLD', ACTION = 'READ', IOSTAT = ios)
	if (ios /= 0) goto 900
	  do
	    read (u14, *, iostat = ios)
	    if (ios /= 0) exit
	    NGROUPA = NGROUPA + 1
	  enddo
	  close (u14)
	  allocate (Xa(NGROUPA), Xa1(NGROUPA), Xa2(NGROUPA), Massoc(NGROUPA))

	endif
!
      read (inputFile, *, iostat = ios) NOWNII, NOWNIJ
	if (ios /= 0) goto 900
!
	call group_reading (inputFile, NGROUP, NC, NGM, NG, gca%ny(:NC,:NG), iGroup, ios)
	if (ios /= 0) goto 900
!	NY(:NC,:NG) = aux_ny(:NC,:NG)
!-----------------------------------------------------------------------
!
!	Reading of pure attractive group parameters from the database
	I=0
	J=1
	OPEN (NEWUNIT = u10, FILE = trim(gca%data_dir)//'FOR010.DAT', STATUS = 'OLD', ACTION = 'READ', IOSTAT = ios)
	if (ios /= 0) goto 900
!	do while(iGroup(j) > i)

!	  I=I+1
!	  do while(j <= NG)

11	    READ (u10, *, iostat = ios) (X(K),K=1,5) , k, string
	    if (ios /= 0) goto 900
	    i = i + 1
	  if (IGROUP(J) /= I) GOTO 11

	    ID(J)=I
	    gca%Q(J)=X(1)
	    gca%TSTR(J)=X(2)
	    gca%GSTR(J)=X(3)
	    gca%G1(J)=X(4)
	    gca%G2(J)=X(5)
	    gca%GName(j) = string
	    spaces(j) = strlen(gca%GName(j)) !non-blanc spaces in the name
	    J=J+1
	    if (J <= NG) GOTO 11

!	  enddo

!	enddo
	CLOSE (u10)
!-----------------------------------------------------------------------
!
!	Reading of pure attractive group parameters given by the user
	if (NOWNII > 0) then	!EQ.0) GOTO 12

	  DO 13 I = 1,NOWNII

	    read (inputFile, *, iostat = ios) IOWN, (X(J), J = 1,5), string
	    if (ios /= 0) goto 900
	    DO 1300 J=1,NG
	      if (IGROUP(J) == iOwn) then	!NE.IOWN) GOTO 13

	        gca%Q(J)=X(1)   		! surface area q of the group
	        gca%TSTR(J)=X(2)		! temperature t* of the group
	        gca%GSTR(J)=X(3)		! parameter g* of the group
	        gca%G1(J)=X(4)		! parameter g' of the group
	        gca%G2(J)=X(5)		! parameter g'' of the group
	        gca%GName(j) = string	! name
	        spaces(j) = strlen(gca%GName(j))

	      endif
1300	    enddo

13	  enddo

	endif
!-----------------------------------------------------------------------
!
!	Spline temperature by Newton's method
12	write (outputFile, 105) (J, J = 1,NC)
	write (outputFile, '(X,86("-"),<NC>("-----"))')
	do I = 1,NG

	  if (gca%G1(I) < -1.D-4) then	!GT.-1.D-4) GOTO 18

	    TR=1 - 1_pr/gca%G1(I)
	    IT=0
	    abs_AX = 1
	    do while(abs_AX > 1E-15_pr)

!	      Function to be made 0 = AX(Tspl)
16	      AX = 1 + gca%G1(I)*(TR - 1) + gca%G2(I)*DLOG(TR) - 1_pr/4
!	      Its derivative: d(AX)/d(Tspl)
	      DAX=gca%G1(I)+gca%G2(I)/TR
!	      Newton quotient:
	      DTR=-AX/DAX
	      TR=TR+DTR
	      IT=IT+1
!	    if (TR < 0.D0 .OR. IT > 10) GOTO 18
	      abs_AX=DABS(AX)
!	      if (AX > 1.D-15) GOTO 16
	      if (TR >= 0 .AND. it <= 10) then

	        gca%TSPL(I) = TR*gca%TSTR(I)
	        gca%EPX(I) = -4*(gca%G1(I)*TR+gca%G2(I))
!	        GOTO 15

	      else

!	        If Ts gives < 0 or does not converge, Ts = 1000.
	        gca%TSPL(I)=1000_pr
	        gca%epx(i) = 0
	        exit

	      endif

	    enddo

	  else
!
!  If g' > 0, there cannot be a Ts > 0 (or hardly)
18	   gca%TSPL(I)=1000_pr
	   gca%epx(i) = 0

	  endif
15	  write (outputFile, 106)ID(I), gca%GName(i), gca%TSTR(I), gca%Q(I), gca%GSTR(I), gca%G1(I), gca%G2(I), gca%Tspl(i), gca%epx(i), (gca%NY(J,I), J = 1, NC)

	enddo
14	continue
!-----------------------------------------------------------------------
105	FORMAT(///, X, 'Pure group atractive parameters:', /, 91X, 'Group configuration per component', /, 3X, &
&	       'No', 3X, "Name", 9X, 'T*(K)', 5X, 'q', 3X, 'g*(atm cm6/mol2)', 5X, 'g`', 8X, 'g"', 6X, "Ts(K)", 4X,        &
&	       "exp", X, <NC>I5)
106	FORMAT(2X, I3, 3X, A10, X, F7.2, F8.4, 4X, F10.1, 2X, 2F10.5, 3X, F7.2, 2X, F5.2, <NC>I5)

!  Reading of binary interaction parameters of attractive groups from the database (opened once: the
!  rows are read sequentially; with fixed unit numbers they were opened in the loop, a reopening of a
!  connected unit that did nothing)
	OPEN (NEWUNIT = u11, FILE = trim(gca%data_dir)//'FOR011.DAT', STATUS = 'OLD', ACTION = 'READ', IOSTAT = ios)
	if (ios /= 0) goto 900
	OPEN (NEWUNIT = u12, FILE = trim(gca%data_dir)//'FOR012.DAT', STATUS = 'OLD', ACTION = 'READ', IOSTAT = ios)
	if (ios /= 0) goto 900
	OPEN (NEWUNIT = u13, FILE = trim(gca%data_dir)//'FOR013.DAT', STATUS = 'OLD', ACTION = 'READ', IOSTAT = ios)
	if (ios /= 0) goto 900
      I=0
      J=0
!
!          -------        -------       -------
!	do while(j <= NG)

29	    J=J+1
!
	if (J > NG) GOTO 28

!	  do while(i <= iGroup(j))	! > i)

20	    I=I+1
	    II=NGROUP+1-I

	    READ(u11, *, iostat = ios) (X(K),K=1,II)
	    if (ios /= 0) goto 900
	    READ(u12, *, iostat = ios) (X1(K),K=1,II)
	    if (ios /= 0) goto 900
	    READ(u13, *, iostat = ios) (X2(K),K=1,NGROUP)
	    if (ios /= 0) goto 900
111	    FORMAT(8F11.5)

	  if (IGROUP(J) /= I) GOTO 20
!	  enddo
	  gca%kstr(J,J)=X(1)
	  gca%kp(J,J)=0
	  L=0
	  K=0

27	    L=L+1

	  if (L > NG) GOTO 29

25	      K=K+1
	    if (IGROUP(L) /= K) GOTO 25

	    CABS=DABS(88.888_pr-X2(K))
	    if (CABS < 1.E-3_pr) X2(K)=0
	    gca%alpha(J,L)=X2(K)
!
!          -------        -------       -------
!
	  if (K <= I) GOTO 27

	  KK=K-I+1
	  CABS=DABS(88.888_pr-X(KK))
	  IF (CABS > 1.E-3_pr) GOTO 400
	  gca%kstr(J,L)=1
	  gca%kp(J,L)=0
	  write (outputFile, 130) IGROUP(J), gca%GName(j)(:spaces(j)), IGROUP(L), gca%GName(l)(:spaces(l))
130	  FORMAT(/, ' Binary interaction parameters of groups ',I3,' (', A, ")  and ", I3,' (', A, ') are not available in the database.',/ &
&	          , ' Standard (predictive) values will be used unless they are specified by the user.')
	  GOTO 401
400	  gca%kstr(J,L)=X(KK)
	  gca%kp(J,L)=X1(KK)
401	  gca%kp(L,J)=gca%kp(J,L)
	  gca%kstr(L,J)=gca%kstr(J,L)
	  GOTO 27

28	CONTINUE
	CLOSE (u11)
	CLOSE (u12)
	CLOSE (u13)
!-----------------------------------------------------------------------
!
!	Reading of binary interaction parameters of attractive groups
!     given by the user
      if (NOWNIJ > 0) then	!EQ.0) GOTO 33
	  DO 21 I=1,NOWNIJ

	    read (inputFile, *, iostat = ios) IDI, IDJ, XK, AK, ALF1, ALF2
	    if (ios /= 0) goto 900
	    DO 22 J=1,NG

	      if (IGROUP(J) == IDI) INI=J
	      if (IGROUP(J) == IDJ) INJ=J

22	    enddo
	    gca%kstr(INI,INJ)=XK		! (k*)ij
	    gca%kstr(INJ,INI)=XK		! (k*)ji
	    gca%kp(INI,INJ)=AK		! (k')ij
	    gca%kp(INJ,INI)=AK		! (k')ji
	    gca%alpha(INI,INJ)=ALF1		! (alfa)ij
	    gca%ALphA(INJ,INI)=ALF2		! (alfa)ji

21	  enddo
	endif
!-----------------------------------------------------------------------
!
!	Printing of binary parameters
33	write (outputFile, 115) gca%GName(:NG)
115	FORMAT (/,1X,'Binary interaction parameter at T* matrix, [k*]', //, 18X, <NG>A10)
116	FORMAT (3X, A10, 2X, '|',<NG>(F8.4, 2X),'|')
	do i = 1, NG

	  write (outputFile, 116) gca%GName(i), gca%kstr(I,:I)

	enddo
	write (outputFile, 117) gca%GName(:NG)
117	FORMAT(/,1X,'Binary interaction parameter temperature dependence matrix, [k`]', //, 18X, <NG>A10)
	do i = 1,NG

	  write (outputFile, 116)  gca%GName(i), gca%kp(I,:I)

	enddo
!	alpha matrix: only with more than one group (with NG = 1 the <NG-1> format is not valid;
!	in GCA-v1.13.6.2 it was inside this same if)
	if (NG > 1) then
	  write (outputFile, 118) gca%GName(:NG)
118	  FORMAT(/,1X,'Binary dumping factors matrix, [alpha]', //, 18X, <NG>A10)
	  write (outputFile, '(3X, A10, 2X, "| -------  ", <NG-1>(F8.4, 2X), "|")') gca%GName(1), gca%ALphA(1,2:NG)
	  DO 23 I = 2, NG - 1

	    write (outputFile, 119)  gca%GName(i), gca%ALphA(I,:I-1), gca%ALphA(I,I+1:NG)

23	  enddo
119	  format (3X, A10, 2X, '|', <I-1>(F8.4, 2X), " -------  ", <NG-I>(F8.4, 2X), '|')
	  write (outputFile, '(3X, A10, 2X, "|", <NG-1>(F8.4, 2X), " -------  |")') gca%GName(NG), gca%ALphA(NG,1:NG-1)
	endif
!-----------------------------------------------------------------------
!
	NST = 0
	if (NGA > 0) then

	  deallocate (spaces)
	  allocate (spaces(NGA))
	  iGroup = 0
	  read (inputFile, *, iostat = ios) NOWNII, NOWNIJ ! The same but now for the assoc contr.
	  if (ios /= 0) goto 900
!
	  call group_reading (inputFile, NGROUPA, NC, NGAM, NGA, nyAss(:NC,:NGA), iGroup, ios)
	  if (ios /= 0) goto 900
!	  NYASS(:NC,:NGA) = aux_ny(:NC,:NGA)

	  open (newunit = u14, file = trim(gca%data_dir)//"FOR014.DAT", status = "old", action = "read", iostat = ios)
	  if (ios /= 0) goto 900
	  open (newunit = u15, file = trim(gca%data_dir)//"FOR015.DAT", status = "old", action = "read", iostat = ios)
	  if (ios /= 0) goto 900
	  X(1) = maxval(iGroup(:NGA))
	  maxIndex = X(1)
	  i2 = 0
! 	  Reading of the sites per group in the database. "i" is a group desired for the user, and "i2" represents
!	  a database group.
	  i = 1
	  do i2 = 1, NGROUPA !(databse group)

! 	    if (i > NGA) exit

	    read (u14, *, iostat = ios) Xa(i2), string !it's necessary to read _all_ the database, in order of being being able to
	                                !run over each row of the interaction matrix.
	    if (ios /= 0) goto 900
	    if (i2 == iGroup(i)) then

	      MAssoc(i) = Xa(i2)
	      gca%GAName(i) = string
	      spaces(i) = strlen(gca%GAName(i))
	      i = i + 1

	    endif

	  enddo
	  write (outputFile, 217) NGA
217	  FORMAT(//,X,"Number of associating groups =",I3)
!
	  write (outputFile, 218)
218	  FORMAT(/,X,'Associating group configuration ',/,34X,'Compound No')

	  write (outputFile, '("   No.  Name", 7X,  "No of sites ",<NC>(I4,X))')((I), I=1,NC)
!
	  write (outputFile, '(X,29("-"),<NC>(5("-")))')
	  DO I=1,NGA

	    write (outputFile, 219) iGroup(i), gca%GAName(i), MAssoc(I), (nyass(j,i), J=1,NC)
219	    FORMAT(2X, I3, 3X, A10, 4X, I3, 6X, <NC>(I4,X))

	  END DO

! 	  Reading of the binary association database
	  i = 1
	  j = 1
	  do i2 = 1, NGROUPA !(databse group)

	    do k = 1, Xa(i2)

	      j = i
	      do j2 = i2, NGROUPA !(databse group)

	        if (j2 == i2) then

	          do l = k, Xa(j2)

	            read (u15, *, iostat = ios) Xa1(:2)
	            if (ios /= 0) goto 900
	            if (i2 == iGroup(i) .AND. j2 == iGroup(j)) then

	               if (dabs(Xa1(1) - 88.888D0) < 1D-3) then
	                 write (outputFile, 130) IGROUP(i), gca%GAName(i)(:spaces(i)), IGROUP(j), gca%GAName(j)(:spaces(j))
	                 Xa1(1) = 0
	                 Xa1(2) = 0
	               endif
	               enAs(k,i,l,j) = Xa1(1)
	               enAs(l,j,k,i) = Xa1(1)
	               volAs(k,i,l,j) = Xa1(2)
	               volAs(l,j,k,i) = Xa1(2)

	            endif

	          enddo

	        else

	          do l = 1, Xa(j2)

	            read (u15, *, iostat = ios) Xa1(:2)
	            if (ios /= 0) goto 900
	            if (i2 == iGroup(i) .AND. j2 == iGroup(j)) then

	               if (dabs(Xa1(1) - 88.888_pr) < 1E-3_pr) then
	                 write (outputFile, 130) IGROUP(i), gca%GAName(i)(:spaces(i)), IGROUP(j), gca%GAName(j)(:spaces(j))
	                 Xa1(1) = 0
	                 Xa1(2) = 0
	               endif
	               enAs(k,i,l,j) = Xa1(1)
	               enAs(l,j,k,i) = Xa1(1)
	               volAs(k,i,l,j) = Xa1(2)
	               volAs(l,j,k,i) = Xa1(2)

	            endif

	          enddo

	        endif
	        if (j2 == iGroup(j)) then

	          j = j + 1 !time to assign in user matrix

	        endif

	      enddo

	    enddo
	    if (i2 == iGroup(i)) then

	      i = i + 1 !time to assign in user matrix
	      j = i

	    endif
	    if (i2 == maxIndex) exit !it's not necessary to continue reading

	  enddo
	  close (u14); close (u15)
!
!  Read user specified association parameters
	  do i2 = 1, NOWNII

	    read (inputFile, *, iostat = ios) iOwn, j, string
	    if (ios /= 0) goto 900
	    do i = 1, NGA

	      if (iGroup(i) == iOwn) then

	        MAssoc(i) = j
	        gca%GAName(i) = string

	      endif

	    enddo

	  enddo
	  do i2 = 1, NOWNIJ

	    read (inputFile, *, iostat = ios) k, iOwn, l, jOwn, Xa1(:2)
	    if (ios /= 0) goto 900
	    do i = 1, NGA
	      if (iGroup(i) == iOwn) then

	        do j = i, NGA
	          if (iGroup(j) == jOwn) then

	            enAs(k,i,l,j) = Xa1(1)
	            enAs(l,j,k,i) = Xa1(1)
	            volAs(k,i,l,j) = Xa1(2)
	            volAs(l,j,k,i) = Xa1(2)

	          endif
	        enddo

	      endif
	    enddo

	  enddo

!  Conversion of variables to the per-site notation "m" (and not per site
!  "k" in group "i")
	  m1 = 0
	  m2 = 0
	  do i = 1,NGA
	    do k = 1,Massoc(i)

	      m2 = m1
	      m1 = m1 + 1      	!I define the current site "k" as site "m1"
	      do j = i,NGA      !this definition is only valid because, so far, there has only been
	        if (i == j) then  !one site type in each group.
	          do l = k,Massoc(j)

	            m2 = m2 + 1 !I define the current site "l" as site "m2"
	            gca%eps_R(m1,m2) = enAs(k,i,l,j)
	            gca%eps_R(m2,m1) = gca%eps_R(m1,m2)
	            gca%kappa(m1,m2) = volAs(k,i,l,j)
	            gca%kappa(m2,m1) = gca%kappa(m1,m2)

	          enddo
	        else
	          do l = 1,Massoc(j)

	            m2 = m2 + 1  !I define the current site "l" as site "m2"
	            gca%eps_R(m1,m2) = enAs(k,i,l,j)
	            gca%eps_R(m2,m1) = gca%eps_R(m1,m2)
	            gca%kappa(m1,m2) = volAs(k,i,l,j)
	            gca%kappa(m2,m1) = gca%kappa(m1,m2)

	          enddo
	        endif
	      enddo

	    enddo
	  enddo
	  NST = sum(Massoc(:NGA))
!
        m1 = 0
!  Reassignment in 1..NST notation:
	  do i = 1,NC

	    m1 = 0
	    do j = 1,NGA
	      do k = 1, MAssoc(j)

	        m1 = m1 + 1
	        gca%sigma(m1,i) = nyAss(i,j)

	      enddo
	    enddo

	  enddo
!
!  Printing of association parameters
!
	  write (outputFile, '(/, X, "Associating energy matrix, [epsilon/R] (K)", /)')

	  write (outputFile, 220) ((gca%GAName(i), k = 1, MAssoc(i)), i = 1, NGA)
	  write (outputFile, 221) ((k, k = 1, MAssoc(i)), i = 1, NGA)
220	  FORMAT (23X, <NST>(A10, 1X) )
221	  format (23X, <NST>(I1, 10X))

!  Writing of the association energy parameters as a matrix
	  do i = 1,NGA
	    do k = 1,Massoc(i)

	      write (outputFile, 222) gca%GAName(i), k, ((enAs(k,i,l,j), l = 1, MAssoc(j)), j = 1,i)

	    enddo
	  enddo
222	  format(3X, A10, X, I2,' |',<NST>(2X,F7.1,2X),'|')
!  Writing of the association volume
	  write (outputFile, '(/," Associating volume matrix, [kappa] (cm3/mol)", /)')
	  write (outputFile, 220) ((gca%GAName(i), k = 1, MAssoc(i)), i = 1, NGA)
	  write (outputFile, 221) ((k, k = 1, MAssoc(i)), i = 1, NGA)
	  do i = 1,NGA
	    do k = 1,Massoc(i)

	      write (outputFile, 223) gca%GAName(i), k, ((volAs(k,i,l,j), l = 1, Massoc(j)), j = 1, i)

	    enddo
	  enddo
223	  format(3X, A10, X, I2,' |',<NST>(X,G10.4),' |')

	endif
!-----------------------------------------------------------------------


100	FORMAT(20I3)
101	FORMAT(5F10.2)
102	FORMAT(I3,5F10.2)

! ! 119	FORMAT(2I3, 4F10.2)
120	FORMAT(1X,90("-"))

	gca%NST = NST
	RETURN
!	Error reading the input or a database file (closing a unit that is not connected has no effect)
900	info = 1
	write (outputFile, '(A)') 'Error reading the group data (input file or databases FOR010.DAT ... FOR015.DAT)'
	close (u10, iostat = ios); close (u11, iostat = ios); close (u12, iostat = ios)
	close (u13, iostat = ios); close (u14, iostat = ios); close (u15, iostat = ios)
ENDsubroutine  GCA_PARGR
!-----------------------------------------------------------------------
      SUBROUTINE LUBksb(A,n,np,indx,b)
      INTEGER n,np,indx(n)
      REAL*8 a(np,np),b(n)
      INTEGER i,ii,j,ll
      REAL*8 sum
      ii=0
      do i=1,n

        ll=indx(i)
        sum=b(ll)
        b(ll)=b(i)
        if (ii.ne.0)then

          do j=ii,i-1

            sum=sum-a(i,j)*b(j)

	    enddo

        else if (sum.ne.0.d0) then

          ii=i

        endif
        b(i)=sum

	enddo
      do i=n,1,-1

        sum=b(i)
        do j=i+1,n
          sum=sum-a(i,j)*b(j)
	  enddo
        b(i)=sum/a(i,i)

	enddo
      return
      ENDsubroutine
!-----------------------------------------------------------------------
      SUBROUTINE LUDcmp(a,n,np,indx,d)
      INTEGER n,np,indx(n),NMAX
      REAL*8 d,a(np,np),TINY
      PARAMETER (NMAX=500,TINY=1.0e-20)
      INTEGER i,imax,j,k
      REAL*8 aamax,dum,sum,vv(NMAX)
      d = 1.D0
!      write(*,*)"Second line of LUDcmp -------------------------"
!      do lil = 1, N
!	  write(*,'("| ",<N>(E15.8,X)," |")')A(lil,:N)
!	enddo
      do i=1,n

        aamax=0.D0
        do j=1,n

          if (abs(a(i,j)).gt.aamax) aamax=dabs(a(i,j))

	  enddo
	  if(aamax.EQ.0.d0)then

	    write(*,'(/,"Singular matrix in LUDcmp",/)')
!	    stop

	  endif
        vv(i)=1.D0/aamax
	enddo
      do j=1,n

        do i=1,j-1

          sum=a(i,j)
          do k=1,i-1

            sum=sum-a(i,k)*a(k,j)

	    enddo
          a(i,j)=sum

	  enddo
        aamax=0.D0
!       With NaN in the matrix no comparison is true and imax stayed unset (out-of-bounds write and
!       a crash of the simulator through CAPE-OPEN); now the NaN propagates to the result instead.
        imax=j
        do i=j,n

          sum=a(i,j)
          do k=1,j-1

            sum = sum - a(i,k)*a(k,j)

	    enddo
          a(i,j)=sum
          dum=vv(i)*dabs(sum)
! 	    imax = 1
          if (dum.ge.aamax) then

            imax=i
            aamax=dum

          endif

	  enddo
        if (j.ne.imax)then

          do k=1,n

!		write(50,*)k
            dum=a(imax,k)
            a(imax,k)=a(j,k)
            a(j,k)=dum
	    enddo
          d=-d
          vv(imax)=vv(j)

        endif
        indx(j)=imax
        if(a(j,j).eq.0.d0)a(j,j)=TINY
        if(j.ne.n)then

          dum=1./a(j,j)
          do i=j+1,n

            a(i,j)=a(i,j)*dum

	    enddo
        endif

	enddo
!
      return
      ENDsubroutine
!-----------------------------------------------------------------------
integer function strlen(st)

    integer        :: i
    character      :: st*(*)

    i = len(st)
    do while (st(i:i) == ' ')
      i = i - 1
    enddo
    strlen = i
    return
end function strlen
!-----------------------------------------------------------------------
subroutine group_reading (inputFile, database_size, NC, NGM, NG, ny, iGroup, ios)

	implicit none
	integer                                :: i, ii, ij, iTop, j, j1, j2, jj

	integer, intent(in)                    :: database_size, inputFile, NC, NG, NGM
	integer, dimension(2*(NG+1))           :: idg_ny
	integer, dimension(NC,NGM+1)           :: idG, NNy

	integer, dimension(NGM), intent(out)   :: iGroup
	integer, dimension(NC,NG), intent(out) :: ny
	integer, intent(out)                   :: ios     ! iostat of the reading of the input


	idg_ny = 0
	ios = 0
	iGroup(:NGM) = database_size + 1
	DO 1 I = 1, NC

	  read (inputFile, *, iostat = ios) (idg_ny(J), J = 1, 2*NG)
	  if (ios /= 0) return
	  DO 2 J = 1, NG + 1

	    IDG(I,J) = idg_ny(2*J - 1)  !identified which is the group J in compound I
	    NNY(I,J) = idg_ny(2*J)      !number of groups J in compound I. Note that variable NNY is different fron NY, but related.

2	  enddo

	  II = 1
	  IJ = 1

!  Sorts ascending the attractive group ID numbers.

7	  if (idG(i,ij) /= 0) then !idG(i,ij) = 0 at the end of the read.

	      if (idG(i,ij) <= iGroup(ii)) then

	        if (idG(i,ij) /= iGroup(ii)) then

	          iTop = NGM - II
	          if (iTop /= 0) then

	            DO 6 J = 1, ITOP

	              J1 = NGM - J ! exchanges iGroup(j) with j+1
	              J2 = J1+1
	              IGROUP(J2)=IGROUP(J1)

6	            enddo

	          endif
8	          IGROUP(II)=IDG(I,IJ)

	        endif
5	        IJ=1+IJ

	      endif
4	      II = 1 + II

	    if (II <= NGM) goto 7

	  endif

1	enddo
!
!  Generate compound group contribution for the NG groups.
!  Result is stored in NY matrix.
!
	DO 10 I = 1, NC
	  DO 31 J = 1, NG

	    NY(I,J) = 0
	    JJ = 1
9	    if (idG(i,jj) /= 0) then

	      do while (jj <= NG)

	        if (idG(i,jj) == iGroup(j)) then

!	          Number of j groups in the I-th compound
	          NY(I,J) = NNY(I,JJ)
	          exit

	        else

32	          JJ = JJ + 1

	        endif

	      enddo

	    endif

31	  enddo
10 	enddo
!-----------------------------------------------------------------------
	return
endsubroutine group_reading
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!
!	Solves H x = b (b enters in x): with analytical Xs (NST <= 2) it uses the explicit
!	inverse; otherwise, the LU factorization of H left by OptiNewton.
!
subroutine solve_H (analytic, NST, H, Hinv, pivot, x)

	logical, intent(in)     :: analytic
	integer, intent(in)     :: NST, pivot(NST)
	real(pr), intent(in)    :: H(NST,NST), Hinv(NST,NST)
	real(pr), intent(inout) :: x(NST)

	if (analytic) then
	  if (NST == 1) then
	    x(1) = Hinv(1,1)*x(1)
	  else
	    x = matmul(Hinv, x)
	  endif
	else
	  call LUBksb (H, NST, NST, pivot, x)
	endif

endsubroutine solve_H
!-----------------------------------------------------------------------
subroutine OptiNewton (maxit, NTS, sm, Delta, rho, X, H, indx, in, tol_step)
!
	implicit real*8 (a-h, o-z)
	implicit integer (i-n)
!
!  tol_step > 0: a full step (alpha = 1) with max|DX| <= tol_step is accepted and the iteration
!  ends without factorizing the new Hessian (H and indx keep the LU of the previous point);
!  tol_step = 0: the original criterion (one more factorization, exit when the step <= 1e-15).
	real*8, intent(in) :: tol_step
!
!  Maximum number of iterations
!  parameter(maxit = 1000)
!
!  Association input parameters
	dimension delta(NTS,NTS),sm(NTS)
!
!  Output and intermediate parameters
	dimension X(NTS), Xnew(NTS), g(NTS), H(NTS,NTS), minXindx(1), indx(NTS)
!
!  Auxiliary parameters
	dimension Xold(NTS), DX(NTS), A(NTS,NTS), gnew(NTS), Hnew(NTS,NTS)
!
!  Initial calculation.
	call Qfunction (NTS, X, sm, rho, Delta, Q, g, H)
	im = 0
!
!  Start of the convergence loop
	do in = 1, maxit
!
!  Values of auxiliary variables
	  im = 1 + im
! 	  A = H
	  DX = -g
!
!  Solving the system of linear equations
	  call LUDcmp (H, NTS, NTS, indx, d)
	  call LUBksb (H, NTS, NTS, indx, DX)
!	  Resetting alpha
	  alpha = 1
!
!	  Calculating new X
1	  do i = 1, NTS
	    Xnew(i) = X(i) + alpha*DX(i)
!
!	    If a fraction is negative it is decreased but not made 0
	    if (Xnew(i) <= 0) then
	      Xnew(i) = X(i)/5
	    endif
	  enddo
!
!	  Exit of the convergence loop if the error is lower than a tolerance.
	  if (maxval(dabs(alpha*DX)) <= 1.d-15)exit
!
!	  New value of Q:
2	  call Qfunction (NTS, Xnew, sm, rho, Delta, Qnew, gnew, Hnew)
!
!	  Did Q increase?
	  if (Qnew > Q*(1 + 1.D-14)) then

3	    Q = Qnew
	    X = Xnew
	    if (alpha == 1 .and. maxval(dabs(DX)) <= tol_step) exit
	    g = gnew
	    H = Hnew

	  else

!	    If it did not, the step is decreased to 1/3.
	    alpha = alpha/3.
	    im = im + 1
	    goto 1

	  endif
	enddo
!
	return
	stop
100	format(5(F10.8,2X))
	endsubroutine
!-----------------------------------------------------------------------
subroutine Qfunction (NTS, X, sm, rho, Delta, Q, g, H)
!
!	Q = Sum(sm(k)·(ln X(k) - X(k) + 1) - 1/2·Sum(Sum(sm(k)·sm(l)·Delta(k,l)·X(l)/V),l=1,NST),k=1,NST)
!
!	  = Q1 + Q2
!
!	g(k) = sm(k)/X(k) - sm(k) - Sum(sm(k)*sm(l)*Delta(k,l)*X(l)/V),l=1,NST)
!
!	  = sm(k)/X(k) - sm(k) - SUMA
!
!	"H"(k,l) = -(sm(k) + SUMA)/X(k)*d(k,l) - sm(k)*sm(l)*Delta(k,l)/V
!
!	Where: sm(k)      = number of moles of sites "k"
!	       X(k)       = non-bonded fraction of site "k"
!	       Delta(k,l  = association strength between sites "k" and "l"
!	       NST        = total number of sites
!	       d(k,l)	= Kronecker delta, = 1 if "l" = "k", otherwise = 0.
!	       g(k)       = gradient of Q in the direction "k"
!	      "H"(k,l)   = Hessian k,l
!	note1: I take rho = 1/V where V = total volume. It assumes they are equal because the moles are normalized (I think).
!
!	Francisco, February 2010.
!
!	---------------------------------------
!	Since every time a calculation is interrupted, the program almost always stops in this subroutine.
!	That indicates it is a bottleneck, so I compressed the calculation of the variables
!	Q, g and H into the smallest possible number of loops. v-1.9.18
!
	implicit real*8 (a-h,o-z)
	implicit integer (i-n)
	real(8), parameter :: macheps = epsilon(1.D0)
	dimension X(NTS), sm(NTS), Delta(NTS,NTS), g(NTS), H(NTS,NTS)
!	Trace sites relative to the total amount of sites (the result must not depend on the scale of n)
	s_trace = 2*macheps*sum(sm(:NTS))
!
!	Initialization
	Q1 = 0
	Q2 = 0
	g = 0
	H = 0
!
!	Calculation of Q1, gradient and Hessian:
	do k = 1,NTS
	  if (sm(k) > s_trace) then

	    do l = 1,NTS

	      if (Delta(l,k) > 0 .AND. sm(l) > s_trace) then
	        H(l,k) = -sm(k)*sm(l)*Delta(l,k)*rho
!	        Note: g(k) is NOT yet the gradient_k. Fran 18/02/2010.
	        g(k) = g(k) - H(l,k)*X(l)
	        Q2 = Q2 + H(l,k)*X(k)*X(l)/2
	      endif

	    enddo
	    H(k,k) = H(k,k) - (sm(k) + g(k))/X(k)
!	    To avoid null elements in the diagonal.
	    if (H(k,k) == 0.0D0) H(k,k) = 1.0D-20
	    Q1 = Q1 + sm(k)*(dlog(X(k)) - X(k) + 1)
!
!	    Now g is the gradient_k:
	    g(k) = sm(k)/X(k) - sm(k) - g(k)

	  else

! 	    Trace site, deactivated from calculation although they have their
!	    own X at infinite dilution:
	    H(k,k) = 1
	    X(k) = 	1D0/(1 + sum(rho*sm(:NTS)*X(:NTS)*Delta(:NTS,k)) )

	  endif

	enddo
!
!	Calculation of Q:
	Q = Q1 + Q2
!
	return
endsubroutine
!-----------------------------------------------------------------------
endmodule gca_model
