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

	use thermo_models, only: pr, NCM, thermo_model, thermo_work, thermo_work_reset, thermo_Ar
	use volume_solver, only: Z_TP, R_gas
	implicit none

	private
	public :: lnphi_TP, lnphi_root, volume_memory, Z_extrapolate

!	Memory of the volume of a phase, for the estimate of its root at a new (T, P, x): the last
!	state and the derivatives of the molar volume, which come at no extra cost from the
!	derivatives of ln phi:
!	   (dV/dn_i)_T,P = -(dP/dn_i)/(dP/dV),  (dV/dT)_P,n = -(dP/dT)/(dP/dV),  (dV/dP)_T,n = 1/(dP/dV)
!	One per phase followed by the caller (e.g. one per phase of a flash, kept between calls).
	type volume_memory
	  logical  :: ok = .false.              ! a state is stored
	  logical  :: has_n = .false.           ! partial molar volumes available
	  logical  :: has_T = .false.           ! dV/dT available
	  integer  :: root = 0                  ! -1 vapour-like root, +1 liquid-like root
	  real(pr) :: T = 0, P = 0, V = 0       ! [K], [bar], molar volume [L/mol]
	  real(pr) :: x(NCM) = 0                ! mole fractions
	  real(pr) :: Vn(NCM) = 0               ! partial molar volumes (dV/dn_i)_T,P [L/mol]
	  real(pr) :: VT = 0, VP = 0            ! (dV/dT)_P,x [L/(mol K)], (dV/dP)_T,x [L/(mol bar)]
	end type volume_memory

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
subroutine lnphi_TP (model, NC, T, P, n, iTyp, iGues, Z, label, IC, lnphi, dlnphi_dT, dlnphi_dP, dlnphi_dn, work, vm)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, iTyp, iGues
	real(pr), intent(in)              :: T, P, n(NC)
	real(pr), intent(inout)           :: Z(2)
	integer, intent(out)              :: label(2), IC
	real(pr), intent(out)             :: lnphi(NC)
	real(pr), intent(out), optional   :: dlnphi_dT(NC), dlnphi_dP(NC), dlnphi_dn(NC,NC)
	type(thermo_work), intent(inout), optional :: work
	type(volume_memory), intent(inout), optional :: vm   ! estimate (with iGues > 0) and memory

	type(thermo_work) :: wsl
	real(pr) :: Vr(2), Zx
	integer  :: iG
	real(pr) :: x(NC)                       ! mole fractions: everything returned is intensive

!	The model is evaluated with the normalized composition: callers may pass "mole numbers" of
!	any scale (e.g. the trial phases of the stability analysis, with W down to 1e-300 when the
!	minimization of tm goes towards W = 0), and the model with such amounts overflows
	x = n/sum(n)
!	Estimate extrapolated from the memory of the phase (replaces the Z given by the caller)
	iG = iGues
	if (present(vm) .and. iGues > 0 .and. iTyp /= 0) then
	  Zx = Z_extrapolate(vm, NC, T, P, x)
	  if (Zx > 0) then
	    Z(1 + (iTyp + 1)/2) = Zx
	    iG = 1
	  endif
	endif
	if (present(work)) then
	  call Z_TP (model, NC, T, P, x, iTyp, iG, Z, label, IC, work = work, V = Vr)
	  call derivadas (work)
	else
	  call thermo_work_reset (wsl)
	  call Z_TP (model, NC, T, P, x, iTyp, iG, Z, label, IC, work = wsl, V = Vr)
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
!		Memory of the volume: what is available from this evaluation (ArVn needs iDer = 2 or
!		iTemp = 1, finding 15; ArTV needs iTemp = 1)
		if (present(vm)) then
		  PV = -ntot*RT/V**2 - ArV2
		  vm%ok = .true.
		  vm%root = -1
		  if (k == 2) vm%root = 1
		  vm%T = T; vm%P = P; vm%V = V; vm%x(:NC) = x(:NC)
		  vm%VP = 1/PV
		  vm%has_n = iDer == 2 .or. iTemp == 1
		  if (vm%has_n) vm%Vn(:NC) = -(RT/V - ArVn(:NC))/PV
		  vm%has_T = iTemp == 1
		  if (vm%has_T) vm%VT = -(ntot*R_gas/V - ArTV)/PV
		endif

	endsubroutine derivadas

endsubroutine lnphi_TP
!-------------------------------------------------------------------------------
!
!	Estimate of Z of a phase at (T, P, x) extrapolated from its memory vm (0 if there is none):
!	   ln V = ln V0 + (T0 VT/V0) ln(T/T0) + (P0 VP/V0) ln(P/P0) + sum_i Vn_i (x_i - x0_i)/V0
!	in ln T and ln P (exact for the ideal gas: d ln V/d ln P = -1) and linear in x (V is
!	homogeneous of degree one in n: V(x) = sum_i x_i Vn_i to first order).
!	x(NC): mole fractions (normalized).
!
real(pr) function Z_extrapolate (vm, NC, T, P, x) result (Zx)

	type(volume_memory), intent(in) :: vm
	integer, intent(in)             :: NC
	real(pr), intent(in)            :: T, P, x(NC)

	real(pr) :: lnV

	Zx = 0
	if (.not. vm%ok) return
	lnV = log(vm%V) + vm%P*vm%VP/vm%V*log(P/vm%P)
	if (vm%has_T) lnV = lnV + vm%T*vm%VT/vm%V*log(T/vm%T)
	if (vm%has_n) lnV = lnV + sum(vm%Vn(:NC)*(x(:NC) - vm%x(:NC)))/vm%V
	if (.not. (abs(lnV - log(vm%V)) < 2)) return   ! too far (or NaN): no estimate
	Zx = P*exp(lnV)/(R_gas*T)

endfunction Z_extrapolate
!-------------------------------------------------------------------------------
!
!	ln phi of a phase whose root is followed along an iteration (flash, stability).
!
!	The phase must be evaluated with the root of lowest Gibbs energy (iTyp = 0 of lnphi_TP),
!	but that request ignores any estimate: it must find out whether both roots exist, and
!	proving that one does not exist needs the classification of the isotherm (~10-20
!	evaluations of A^r). Along an iteration the composition changes little, so:
!	  root = 0 (in): full evaluation, iTyp = 0; root (out) = IC, the root of lowest G
!	                 (-1 vapour-like, +1 liquid-like).
!	  root = -1 or +1 (in): that root, with Zg as estimate (3-5 evaluations); if it does not
!	                 exist, lnphi_TP returns the other one (IC = -1) and root (out) changes sign.
!	The caller must evaluate with root = 0 from time to time and at the end (a followed root
!	may become metastable when the composition changes).
!	Zg (inout): estimate of Z (with root /= 0) and Z of the result. label, IC: of the result.
!	dlnphi_dn, work (optional): as lnphi_TP.
!
subroutine lnphi_root (model, NC, T, P, n, root, Zg, lnphi, label, IC, dlnphi_dn, work)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, P, n(NC)
	integer, intent(inout)            :: root
	real(pr), intent(inout)           :: Zg
	real(pr), intent(out)             :: lnphi(NC)
	integer, intent(out)              :: label, IC
	real(pr), intent(out), optional   :: dlnphi_dn(NC,NC)
	type(thermo_work), intent(inout), optional :: work

	integer  :: k, lab(2)
	real(pr) :: Zr(2)

	Zr = 0
	if (root == 0 .or. .not. (Zg > 0)) then
	  call lnphi_TP (model, NC, T, P, n, 0, 0, Zr, lab, IC, lnphi, dlnphi_dn = dlnphi_dn, work = work)
	  k = max(1, min(2, 1 + (IC + 1)/2))
	  root = IC
	else
	  k = 1 + (root + 1)/2                    ! 1 vapour, 2 liquid
	  Zr(k) = Zg
	  call lnphi_TP (model, NC, T, P, n, root, 1, Zr, lab, IC, lnphi, dlnphi_dn = dlnphi_dn, work = work)
	  if (IC == -1) root = -root              ! the requested root does not exist: the other one
	endif
	Zg = Zr(k)
	label = lab(k)

endsubroutine lnphi_root
!-------------------------------------------------------------------------------

endmodule fugacity
