!===============================================================================
!  volume_solver: compressibility factor at given T, P and n, model-agnostic.
!
!  Design (see docs/solver_volumen.md):
!    - Variable: eta = b/V (b from thermo_covolume; in the GCA it is the packing
!      fraction, in (0, 1)).
!    - Robust path (Topliss, Dimitrelis and Prausnitz, 1988): classifies the isotherm
!      P(eta) (type A with a loop, B monotonic with an inflection, C without inflection),
!      locates the inflection and the spinodals, decides whether the requested root
!      exists and solves it in an interval where P is monotonically increasing.
!    - Fast path (with a guess of Z): Halley's method safeguarded by an interval; if it
!      fails or the root is not of the requested type, the robust path is used.
!    - Labels (referential): -1 vapor, +1 liquid (side of the inflection of P(eta)),
!      0 fluid (type C isotherm: no inflection, T > T_Boyle of that composition).
!
!  Derivatives used (V = b/eta, P = nRT/V - ArV):
!      dP/deta    = (nRT + V^2 ArV2)/b
!      d2P/deta2  = -(V^3/b^2) (2 ArV2 + V ArV3)      (the ideal gas cancels out)
!
!  Units: T [K], P [bar], V [L], n [mol].
!===============================================================================
module volume_solver

	use thermo_models, only: pr, thermo_model, thermo_work, thermo_work_reset, thermo_Ar, thermo_covolume
	implicit none

	private
	public :: R_gas, ISO_A, ISO_B, ISO_C, isotherm_data, isotherm_classify, Z_TP
	public :: VAR_ETA, VAR_LN1ME, VAR_INV1ME3, VAR_LNETA, VAR_LNETA_LNP

!	Gas constant consistent with the GCA (Ar in bar L)
	real(pr), parameter :: R_gas = 0.08314472_pr

!	Isotherm types
	integer, parameter :: ISO_A = 1, ISO_B = 2, ISO_C = 3

!	Variable of the Halley steps (the interval is always kept in eta)
	integer, parameter :: VAR_ETA       = 1    ! u = eta
	integer, parameter :: VAR_LN1ME     = 2    ! u = -ln(1 - eta)
	integer, parameter :: VAR_INV1ME3   = 3    ! u = (1 - eta)^-3
	integer, parameter :: VAR_LNETA     = 4    ! u = ln(eta)          (= -ln V + const)
	integer, parameter :: VAR_LNETA_LNP = 5    ! u = ln(eta), function ln(P/Ps)

	real(pr), parameter :: eta0 = 1E-6_pr      ! "eta -> 0" for the classification
	integer,  parameter :: maxIt = 60

	type isotherm_data
	  integer  :: tipo = 0
	  real(pr) :: b                ! co-volume [L]
	  real(pr) :: eta_hi           ! upper bound with dP/deta > 0 and d2P/deta2 > 0
	  real(pr) :: eta_inf = 0      ! inflection of P(eta) (types A and B)
	  real(pr) :: P_inf = 0        ! P at the inflection
	  logical  :: spin = .false.   ! .true. if eta_max, eta_min, P_max, P_min are calculated
	  real(pr) :: eta_max = 0      ! vapor spinodal (maximum of P), type A
	  real(pr) :: eta_min = 0      ! liquid spinodal (minimum of P), type A
	  real(pr) :: P_max = 0, P_min = 0
	end type isotherm_data

contains

!-------------------------------------------------------------------------------
!
!	Z at T, P and n.
!
!	iTyp  = -1: vapor (result in Z(1));  +1: liquid (in Z(2));
!	         0: both roots if they exist (Z(1) vapor, Z(2) liquid) and IC indicates the
!	            one with lower G (-1 vapor, +1 liquid), as in ZMAX.
!	iGues =  0: no guess (robust path);
!	        >0: Z(1) (vapor) or Z(2) (liquid) carry a guess (fast path).
!	IC    =  1: the requested phase was found (or the root is unique: isotherms B and C);
!	        -1: the requested phase does not exist (isotherm A); the other one is returned.
!	label(1:2): label of Z(1) and Z(2): -1 vapor, +1 liquid, 0 fluid.
!	var   (optional): variable of the Halley steps (VAR_*); default VAR_ETA.
!	nEval (optional): number of model evaluations.
!
subroutine Z_TP (model, NC, T, P, n, iTyp, iGues, Z, label, IC, var, nEval, work, V)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, iTyp, iGues
	real(pr), intent(in)              :: T, P, n(NC)
	real(pr), intent(inout)           :: Z(2)
	integer, intent(out)              :: label(2), IC
	integer, intent(in), optional     :: var
	integer, intent(out), optional    :: nEval
	type(thermo_work), intent(inout), optional :: work    ! work area of the caller (reset by the caller)
	real(pr), intent(out), optional   :: V(2)             ! V [L] exactly as evaluated

	type(thermo_work) :: wsl                     ! own work area if none is passed
	real(pr)          :: Vr(2)

	Vr = 0
	if (present(work)) then
	  call Z_TP_ws (model, NC, T, P, n, iTyp, iGues, Z, label, IC, var, nEval, work, Vr)
	else
	  call thermo_work_reset (wsl)
	  call Z_TP_ws (model, NC, T, P, n, iTyp, iGues, Z, label, IC, var, nEval, wsl, Vr)
	endif
	if (present(V)) V = Vr

endsubroutine Z_TP
!-------------------------------------------------------------------------------
!	Body of Z_TP, with the work area as a mandatory argument.
subroutine Z_TP_ws (model, NC, T, P, n, iTyp, iGues, Z, label, IC, var, nEval, ws, Vr)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, iTyp, iGues
	real(pr), intent(in)              :: T, P, n(NC)
	real(pr), intent(inout)           :: Z(2)
	integer, intent(out)              :: label(2), IC
	integer, intent(in), optional     :: var
	integer, intent(out), optional    :: nEval
	type(thermo_work), intent(inout)  :: ws
	real(pr), intent(inout)           :: Vr(2)

	type(isotherm_data) :: iso
	integer  :: iv, ne, k, k1, k2, lab(2)
	logical  :: ok, conv(2), probada(2), hay(2), conAr(2), hayf20
	real(pr) :: b, eta, etaG, nRT, G(2), etaR(2), ArR(2), f1, f2, f2_0, Pc

	iv = VAR_ETA
	if (present(var)) iv = var
	ne = 0
	nRT = sum(n(:NC))*R_gas*T
	call thermo_covolume (model, NC, T, n, b)
	label = 0
	IC = 1
	k1 = 1; k2 = 2
	if (iTyp < 0) k2 = 1
	if (iTyp > 0) k1 = 2

!	1. Fast path for each requested phase, from the given guess (iGues > 0) or from a
!	   physical estimate (ideal gas for the vapor; eta = 0.5 for the liquid).
!	   Under the single-inflection assumption, a root with dP/deta > 0 and d2P/deta2 < 0
!	   is THE vapor root (increasing branch below the inflection), and one with
!	   d2P/deta2 > 0 is THE liquid root (above the liquid spinodal) or the only one of a
!	   type C isotherm: in those cases no classification is needed ("proven").
	conv = .false.; probada = .false.; conAr = .false.; hayf20 = .false.
	etaR = 0; lab = 0
	do k = k1, k2
	  if (iGues > 0 .and. iTyp /= 0) then
	    etaG = b*P/(Z(k)*nRT)
	  elseif (k == 1) then
	    etaG = b*P/nRT
	  else
	    etaG = 0.5_pr
	  endif
	  if (.not. (etaG > 0 .and. etaG < 1)) cycle
	  call root_eta (model, NC, T, n, b, P, 0.0_pr, 1.0_pr, etaG, iv, eta, f1, f2, ne, ok, ws, Ar_out = ArR(k))
	  if (.not. (ok .and. f1 > 0)) cycle
	  conv(k) = .true.
	  conAr(k) = .true.
	  etaR(k) = eta
	  if (f2 < 0) then
	    lab(k) = -1
	  else
	    if (.not. hayf20) then
	      call eval_P (model, NC, T, n, b, eta0, Pc, f1, f2_0, G(1), ne, ws)
	      hayf20 = .true.
	    endif
	    lab(k) = 1
	    if (f2_0 >= 0) lab(k) = 0               ! type C isotherm: single root
	  endif
	  probada(k) = (k == 1 .and. lab(k) <= 0) .or. (k == 2 .and. lab(k) >= 0)
	enddo

!	A proven root of the "other" type is also useful: if the vapor search converged to a
!	root with d2P/deta2 > 0, that is THE liquid root (and vice versa).
	if (conv(1) .and. lab(1) == 1 .and. .not. probada(2)) then
	  probada(2) = .true.; conv(2) = .true.; etaR(2) = etaR(1); ArR(2) = ArR(1); conAr(2) = .true.; lab(2) = 1
	  conv(1) = .false.
	endif
	if (conv(2) .and. lab(2) == -1 .and. .not. probada(1)) then
	  probada(1) = .true.; conv(1) = .true.; etaR(1) = etaR(2); ArR(1) = ArR(2); conAr(1) = .true.; lab(1) = -1
	  conv(2) = .false.
	endif

	if (all(probada(k1:k2))) then
	  hay = probada
	  if (iTyp == 0 .and. (lab(1) == 0 .or. lab(2) == 0)) then
	    hay = .false.; hay(1) = .true.          ! type C: a single root
	    etaR = etaR(1); ArR = ArR(1)
	  endif
	  call resultado ()
	  return
	endif

!	2. Classification (only if some root was not proven)
	call classify_ws (model, NC, T, n, iso, ne, ws, spinodals = .false.)
	if (iso%tipo /= ISO_A .and. any(conv)) then
!	  Isotherm B or C: the root is unique; any of those already found is valid
	  k = 1
	  if (.not. conv(1)) k = 2
	  etaR = etaR(k); ArR = ArR(k); conAr = conAr(k)
	  hay = .false.
	  if (iTyp < 0) then
	    hay(1) = .true.
	  elseif (iTyp > 0) then
	    hay(2) = .true.
	  elseif (label_iso(iso, etaR(1)) > 0) then
	    hay(2) = .true.
	  else
	    hay(1) = .true.
	  endif
	  call resultado ()
	  return
	endif

!	3. Robust path (reuses the roots already proven)
	call roots_robust (model, NC, T, n, P, iso, iv, iTyp, hay, etaR, ne, ws, probada, iGues == 0)
	where (.not. probada) conAr = .false.
	call resultado ()

contains

!	Builds Z, label and IC from hay and etaR
	subroutine resultado ()

		integer :: kk
		real(pr) :: f1x, f2x

		if (iTyp /= 0) then
		  kk = k1
		  if (hay(kk)) then
		    Z(kk) = b*P/(etaR(kk)*nRT)
		    Vr(kk) = b/etaR(kk)
		    label(kk) = etiqueta(etaR(kk))
		  else
!		    The requested phase does not exist (isotherm A): the other one is returned
		    Z(kk) = b*P/(etaR(3-kk)*nRT)
		    Vr(kk) = b/etaR(3-kk)
		    label(kk) = etiqueta(etaR(3-kk))
		    IC = -1
		  endif
		else
		  do kk = 1, 2
		    if (.not. hay(kk)) then
		      etaR(kk) = etaR(3-kk); ArR(kk) = ArR(3-kk); conAr(kk) = conAr(3-kk)
		    endif
		    Z(kk) = b*P/(etaR(kk)*nRT)
		    Vr(kk) = b/etaR(kk)
		    label(kk) = etiqueta(etaR(kk))
		  enddo
		  if (hay(1) .and. hay(2)) then
!		    Comparison of residual G: G/(nRT) = A/(nRT) + Z - 1 - ln Z
		    do kk = 1, 2
		      if (.not. conAr(kk)) call eval_P (model, NC, T, n, b, etaR(kk), Pc, f1x, f2x, ArR(kk), ne, ws)
		      G(kk) = ArR(kk)/nRT + Z(kk) - 1 - log(Z(kk))
		    enddo
		    IC = 1
		    if (G(1) < G(2)) IC = -1
		  else
		    IC = 1
		    if (label(1) <= 0) IC = -1
		  endif
		endif
		if (present(nEval)) nEval = ne

	endsubroutine resultado

!	Label: with the classified isotherm, by the position relative to the inflection;
!	otherwise, the one from the fast path
	integer function etiqueta (e)
		real(pr), intent(in) :: e
		if (iso%tipo > 0) then
		  etiqueta = label_iso(iso, e)
		elseif (e == etaR(1) .and. conv(1)) then
		  etiqueta = lab(1)
		else
		  etiqueta = lab(2)
		endif
	endfunction etiqueta

endsubroutine Z_TP_ws
!-------------------------------------------------------------------------------
!
!	Classification of the isotherm P(eta) at T and n (independent of P). With spinodals =
!	.false. the spinodals of type A are not calculated (the solver asks for them only if needed).
!
subroutine isotherm_classify (model, NC, T, n, iso, ne, spinodals)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, n(NC)
	type(isotherm_data), intent(out)  :: iso
	integer, intent(inout)            :: ne
	logical, intent(in), optional     :: spinodals

	type(thermo_work) :: ws                      ! own work area

	call thermo_work_reset (ws)
	call classify_ws (model, NC, T, n, iso, ne, ws, spinodals)

endsubroutine isotherm_classify
!-------------------------------------------------------------------------------
subroutine classify_ws (model, NC, T, n, iso, ne, ws, spinodals)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, n(NC)
	type(isotherm_data), intent(out)  :: iso
	integer, intent(inout)            :: ne
	logical, intent(in), optional     :: spinodals

	integer  :: k
	real(pr) :: P, f1, f2, Ar, f2_0, f1_inf, f2_hi

	call thermo_covolume (model, NC, T, n, iso%b)

!	Curvature at eta -> 0 (sign of B2): if it is >= 0 there is no inflection (type C)
	call eval_P (model, NC, T, n, iso%b, eta0, P, f1, f2_0, Ar, ne, ws)

!	Upper bound: dP/deta > 0 and d2P/deta2 > 0 (eta = 0.4, 0.7, 0.85, ...)
	do k = 0, 50
	  iso%eta_hi = 1 - 0.6_pr*0.5_pr**k
	  call eval_P (model, NC, T, n, iso%b, iso%eta_hi, P, f1, f2, Ar, ne, ws)
	  if (f1 > 0 .and. f2 > 0) exit
	enddo
	f2_hi = f2

	if (f2_0 >= 0) then
	  iso%tipo = ISO_C
	  return
	endif

!	Inflection: zero of d2P/deta2 in (eta0, eta_hi)
	call zero_f2 (model, NC, T, n, iso%b, eta0, iso%eta_hi, f2_0, f2_hi, iso%eta_inf, f1_inf, iso%P_inf, ne, ws)
	if (f1_inf > 0) then
	  iso%tipo = ISO_B
	  return
	endif

!	Type A: spinodals (zeros of dP/deta) on each side of the inflection
	iso%tipo = ISO_A
	if (present(spinodals)) then
	  if (.not. spinodals) return
	endif
	call spinodals_A (model, NC, T, n, iso, ne, ws)

endsubroutine classify_ws
!-------------------------------------------------------------------------------
!	Spinodals of a type A isotherm (zeros of dP/deta on each side of the inflection).
subroutine spinodals_A (model, NC, T, n, iso, ne, ws)

	type(thermo_model), intent(inout)  :: model
	type(thermo_work), intent(inout)  :: ws         ! work area of the calculation
	integer, intent(in)                :: NC
	real(pr), intent(in)               :: T, n(NC)
	type(isotherm_data), intent(inout) :: iso
	integer, intent(inout)             :: ne

	if (iso%spin) return
	call zero_f1 (model, NC, T, n, iso%b, eta0, iso%eta_inf, 1.0_pr, iso%eta_max, iso%P_max, ne, ws)
	call zero_f1 (model, NC, T, n, iso%b, iso%eta_inf, iso%eta_hi, -1.0_pr, iso%eta_min, iso%P_min, ne, ws)
	iso%spin = .true.

endsubroutine spinodals_A
!-------------------------------------------------------------------------------
!
!	Roots of the robust path in intervals where P is monotonically increasing.
!	hay(1): a vapor root exists; hay(2): a liquid root exists (in types B and C the single
!	root is assigned to the requested phase, or to both if iTyp = 0).
!
subroutine roots_robust (model, NC, T, n, P, iso, iv, iTyp, hay, etaR, ne, ws, probada, yaIntentoIG)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! work area of the calculation
	integer, intent(in)               :: NC, iv, iTyp
	real(pr), intent(in)              :: T, n(NC), P
	type(isotherm_data), intent(inout) :: iso
	logical, intent(out)              :: hay(2)
	real(pr), intent(inout)           :: etaR(2)      ! input: roots already proven (if probada)
	logical, intent(in)               :: probada(2)
	logical, intent(in)               :: yaIntentoIG  ! the vapor was already tried from the ideal gas
	integer, intent(inout)            :: ne

	real(pr) :: hi, Phi, f1, f2, Ar, eta, etaIG
	logical  :: ok
	integer  :: k

!	Upper bound with P(hi) > P
	hi = iso%eta_hi
	do k = 1, 60
	  call eval_P (model, NC, T, n, iso%b, hi, Phi, f1, f2, Ar, ne, ws)
	  if (Phi > P .and. f1 > 0) exit
	  hi = 1 - (1 - hi)/2
	enddo

	hay = probada
	where (.not. probada) etaR = 0
!	Ideal-gas guess for the roots on the low-density side
	etaIG = iso%b*P/(sum(n(:NC))*R_gas*T)
	if (iso%tipo /= ISO_A) then

!	  Single root in (0, hi)
	  call root_eta (model, NC, T, n, iso%b, P, 0.0_pr, hi, min(etaIG, 0.5_pr*hi), iv, eta, f1, f2, ne, ok, ws)
	  etaR = eta
	  if (iTyp < 0) then
	    hay(1) = .true.
	  elseif (iTyp > 0) then
	    hay(2) = .true.
	  else
	    if (label_iso(iso, eta) > 0) then
	      hay(2) = .true.
	    else
	      hay(1) = .true.
	    endif
	  endif
	  return

	endif

!	Type A. The spinodals are calculated only if needed: if P(eta_inf) >= P, there is a
!	single root in (0, eta_inf) (the vapor one); if P(eta_inf) <= P, there is a single root
!	in (eta_inf, hi) (the liquid one). Otherwise, the extremum of P is needed to know whether
!	the root exists.
	if (iTyp <= 0 .and. .not. probada(1)) call raiz_vapor ()
	if (iTyp >= 0 .and. .not. probada(2)) call raiz_liquido ()
	if (iTyp < 0 .and. .not. hay(1) .and. .not. probada(2)) call raiz_liquido ()
	if (iTyp > 0 .and. .not. hay(2) .and. .not. probada(1)) call raiz_vapor ()

contains

	subroutine raiz_vapor ()
		real(pr) :: Pc, Arx
		if (iso%P_inf < P .and. .not. iso%spin .and. .not. yaIntentoIG) then
!		  Direct attempt from the ideal gas: if it converges with dP/deta > 0 below the
!		  inflection, it is the vapor root (the only one on the increasing branch (0, eta_max)).
		  call root_eta (model, NC, T, n, iso%b, P, 0.0_pr, iso%eta_inf, min(etaIG, 0.5_pr*iso%eta_inf), iv, &
		                 etaR(1), f1, f2, ne, ok, ws, itMax = 12)
		  if (ok .and. f1 > 0) then
		    call eval_P (model, NC, T, n, iso%b, etaR(1), Pc, f1, f2, Arx, ne, ws)
		    if (f1 > 0 .and. abs(Pc - P) <= 1E-9_pr*max(P, sum(n(:NC))*R_gas*T*etaR(1)/iso%b)) then
		      hay(1) = .true.
		      return
		    endif
		  endif
		endif
		if (iso%P_inf >= P) then
		  call root_eta (model, NC, T, n, iso%b, P, 0.0_pr, iso%eta_inf, min(etaIG, 0.5_pr*iso%eta_inf), iv, &
		                 etaR(1), f1, f2, ne, ok, ws)
		  hay(1) = .true.
		else
		  call spinodals_A (model, NC, T, n, iso, ne, ws)
		  if (P <= iso%P_max) then
		    call root_eta (model, NC, T, n, iso%b, P, 0.0_pr, iso%eta_max, min(etaIG, 0.5_pr*iso%eta_max), iv, &
		                   etaR(1), f1, f2, ne, ok, ws)
		    hay(1) = .true.
		  endif
		endif
	endsubroutine raiz_vapor

	subroutine raiz_liquido ()
		if (iso%P_inf <= P) then
		  call root_eta (model, NC, T, n, iso%b, P, iso%eta_inf, hi, -1.0_pr, iv, etaR(2), f1, f2, ne, ok, ws)
		  hay(2) = .true.
		else
		  call spinodals_A (model, NC, T, n, iso, ne, ws)
		  if (P >= iso%P_min) then
		    call root_eta (model, NC, T, n, iso%b, P, iso%eta_min, hi, -1.0_pr, iv, etaR(2), f1, f2, ne, ok, ws)
		    hay(2) = .true.
		  endif
		endif
	endsubroutine raiz_liquido

endsubroutine roots_robust
!-------------------------------------------------------------------------------
!
!	Root of P(eta) = Ps in (lo, hi) with g(lo) < 0 < g(hi): Halley in the chosen variable
!	u = phi(eta), safeguarded by bisection in eta. If etaIni is not in (lo, hi), it starts
!	from the midpoint (or from the geometric mean if the interval spans several orders).
!
subroutine root_eta (model, NC, T, n, b, Ps, lo_in, hi_in, etaIni, iv, eta, f1, f2, ne, ok, ws, itMax, Ar_out)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! work area of the calculation
	integer, intent(in)               :: NC, iv
	real(pr), intent(in)              :: T, n(NC), b, Ps, lo_in, hi_in, etaIni
	real(pr), intent(out)             :: eta, f1, f2
	integer, intent(inout)            :: ne
	logical, intent(out)              :: ok
	integer, intent(in), optional     :: itMax          ! maximum number of iterations (default maxIt)
	real(pr), intent(out), optional   :: Ar_out         ! A^r at the last evaluation

	integer  :: it, ivx, nIt
	real(pr) :: lo, hi, P, Ar, g, gp, gpp, d1, d2, u, du, den, etaN

	lo = lo_in
	hi = hi_in
	eta = etaIni
	if (.not. (eta > lo .and. eta < hi)) eta = punto_medio(lo, hi)
	ok = .false.
	nIt = maxIt
	if (present(itMax)) nIt = itMax

	do it = 1, nIt

	  call eval_P (model, NC, T, n, b, eta, P, f1, f2, Ar, ne, ws)
	  if (present(Ar_out)) Ar_out = Ar
	  if (P < Ps) then
	    lo = eta
	  else
	    hi = eta
	  endif
!	  Convergence: residual relative to the scale of the terms being subtracted (in a
!	  liquid at very low P, P = nRT/V - ArV cannot be solved better than ~eps*nRT/V)
	  if (abs(P - Ps) <= 1E-13_pr*max(Ps, sum(n(:NC))*R_gas*T*eta/b)) then
	    ok = .true.
	    return
	  endif

!	  Function and derivatives in eta
	  ivx = iv
	  if (iv == VAR_LNETA_LNP .and. P <= 0) ivx = VAR_LNETA
	  if (ivx == VAR_LNETA_LNP) then
	    g = log(P/Ps)
	    gp = f1/P
	    gpp = f2/P - gp*gp
	  else
	    g = P - Ps
	    gp = f1
	    gpp = f2
	  endif

!	  Change of variable: g_u = g'/phi', g_uu = (g'' - g' phi''/phi')/phi'^2
	  call phi_derivs (ivx, eta, u, d1, d2)
	  gpp = (gpp - gp*d2/d1)/d1**2
	  gp = gp/d1

!	  Halley step (Newton if the denominator is not favorable)
	  du = -g/gp
	  den = 2*gp*gp - g*gpp
	  if (den*gp*gp > 0) then
	    if (abs(g*gpp/den) < 0.5_pr) du = -2*g*gp/den
	  endif
	  etaN = phi_inv(ivx, u + du)

	  if (.not. (etaN > lo .and. etaN < hi) .or. gp <= 0) etaN = punto_medio(lo, hi)
	  if (abs(etaN - eta) <= 1E-14_pr*eta) then
	    eta = etaN
	    ok = .true.
	    return
	  endif
	  eta = etaN

	enddo

endsubroutine root_eta
!-------------------------------------------------------------------------------
!
!	Zero of d2P/deta2 (inflection) in (lo, hi) with f2(lo) < 0 < f2(hi) (values already
!	known): safeguarded Illinois (modified regula falsi); there is no derivative of f2
!	(it would need ArV4). A moderate precision is enough: the inflection only separates
!	the branches and gives the sign of dP/deta there (the spinodals are refined later).
!
subroutine zero_f2 (model, NC, T, n, b, lo_in, hi_in, flo_in, fhi_in, eta, f1, P, ne, ws)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! work area of the calculation
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, n(NC), b, lo_in, hi_in, flo_in, fhi_in
	real(pr), intent(out)             :: eta, f1, P
	integer, intent(inout)            :: ne

	integer  :: it, lado
	real(pr) :: lo, hi, flo, fhi, f2, Ar, f1x

	lo = lo_in; hi = hi_in
	flo = flo_in; fhi = fhi_in
	lado = 0
!	First evaluation at a packing fraction typical of the critical point; then regula falsi
!	(Illinois) in ln(eta), because f2 varies several orders between eta -> 0 and the liquid.
	eta = 0.13_pr
	do it = 1, maxIt
	  if (it > 1) eta = exp((log(lo)*fhi - log(hi)*flo)/(fhi - flo))
	  if (.not. (eta > lo .and. eta < hi)) eta = punto_medio(lo, hi)
	  call eval_P (model, NC, T, n, b, eta, P, f1x, f2, Ar, ne, ws)
	  f1 = f1x
	  if (abs(hi - lo) <= 1E-3_pr*eta .or. f2 == 0) return
	  if (f2 < 0) then
	    lo = eta; flo = f2
	    if (lado == -1) fhi = fhi/2
	    lado = -1
	  else
	    hi = eta; fhi = f2
	    if (lado == 1) flo = flo/2
	    lado = 1
	  endif
	enddo

endsubroutine zero_f2
!-------------------------------------------------------------------------------
!
!	Zero of dP/deta (spinodal) in (lo, hi), with a sign change of f1 in the interval
!	(sgnLo = sign of f1 at lo, known): Newton with derivative d2P/deta2 (ArV3),
!	safeguarded by bisection. It starts at the arithmetic midpoint.
!
subroutine zero_f1 (model, NC, T, n, b, lo_in, hi_in, sgnLo, eta, Pe, ne, ws)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! work area of the calculation
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, n(NC), b, lo_in, hi_in, sgnLo
	real(pr), intent(out)             :: eta, Pe
	integer, intent(inout)            :: ne

	integer  :: it
	real(pr) :: lo, hi, f1, f2, Ar, flo, etaN

	lo = lo_in; hi = hi_in
	flo = sgnLo
	eta = (lo + hi)/2
	do it = 1, maxIt
	  call eval_P (model, NC, T, n, b, eta, Pe, f1, f2, Ar, ne, ws)
	  if (f1*flo > 0) then
	    lo = eta; flo = f1
	  else
	    hi = eta
	  endif
	  etaN = eta - f1/f2
	  if (.not. (etaN > lo .and. etaN < hi)) etaN = punto_medio(lo, hi)
	  if (abs(etaN - eta) <= 1E-12_pr*eta) return
	  eta = etaN
	enddo

endsubroutine zero_f1
!-------------------------------------------------------------------------------
!
!	Label in the fast path (without classification): d2P/deta2 < 0 -> vapor; if > 0, it is
!	liquid unless the isotherm is type C (curvature >= 0 also at eta -> 0).
!
subroutine label_fast (model, NC, T, n, b, f2, lab, ne, ws)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! work area of the calculation
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, n(NC), b, f2
	integer, intent(out)              :: lab
	integer, intent(inout)            :: ne

	real(pr) :: P, f1, f2_0, Ar

	if (f2 < 0) then
	  lab = -1
	else
	  call eval_P (model, NC, T, n, b, eta0, P, f1, f2_0, Ar, ne, ws)
	  lab = 1
	  if (f2_0 >= 0) lab = 0
	endif

endsubroutine label_fast
!-------------------------------------------------------------------------------
integer function label_iso (iso, eta)

	type(isotherm_data), intent(in) :: iso
	real(pr), intent(in)            :: eta

	if (iso%tipo == ISO_C) then
	  label_iso = 0
	elseif (eta > iso%eta_inf) then
	  label_iso = 1
	else
	  label_iso = -1
	endif

endfunction label_iso
!-------------------------------------------------------------------------------
!
!	P, dP/deta and d2P/deta2 at eta (one model evaluation).
!
subroutine eval_P (model, NC, T, n, b, eta, P, f1, f2, Ar, ne, ws)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! work area of the calculation
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, n(NC), b, eta
	real(pr), intent(out)             :: P, f1, f2, Ar
	integer, intent(inout)            :: ne

	real(pr) :: V, nRT, ArV, ArT, ArTV, ArV2, ArT2, ArV3
	real(pr) :: Arn(NC), ArVn(NC), ArTn(NC), Arn2(NC,NC)

	V = b/eta
	call thermo_Ar (model, NC, 0, 0, T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3, ws)
	ne = ne + 1
	nRT = sum(n(:NC))*R_gas*T
	P = nRT/V - ArV
	f1 = (nRT + V*V*ArV2)/b
	f2 = -(V**3/b**2)*(2*ArV2 + V*ArV3)

endsubroutine eval_P
!-------------------------------------------------------------------------------
!
!	Transformations u = phi(eta): value, phi' and phi''; and inverse.
!
subroutine phi_derivs (iv, eta, u, d1, d2)

	integer, intent(in)   :: iv
	real(pr), intent(in)  :: eta
	real(pr), intent(out) :: u, d1, d2

	select case (iv)
	case (VAR_LN1ME)
	  u = -log(1 - eta); d1 = 1/(1 - eta); d2 = d1*d1
	case (VAR_INV1ME3)
	  u = (1 - eta)**(-3); d1 = 3*(1 - eta)**(-4); d2 = 12*(1 - eta)**(-5)
	case (VAR_LNETA, VAR_LNETA_LNP)
	  u = log(eta); d1 = 1/eta; d2 = -d1*d1
	case default
	  u = eta; d1 = 1; d2 = 0
	end select

endsubroutine phi_derivs

real(pr) function phi_inv (iv, u)

	integer, intent(in)  :: iv
	real(pr), intent(in) :: u

	select case (iv)
	case (VAR_LN1ME)
	  phi_inv = 1 - exp(-u)
	case (VAR_INV1ME3)
	  phi_inv = -1                       ! out of range -> bisection
	  if (u > 0) phi_inv = 1 - u**(-1.0_pr/3)
	case (VAR_LNETA, VAR_LNETA_LNP)
	  phi_inv = exp(min(u, 0.0_pr))
	case default
	  phi_inv = u
	end select

endfunction phi_inv
!-------------------------------------------------------------------------------
!	Midpoint in eta; geometric mean if the interval spans more than one order.
real(pr) function punto_medio (lo, hi)

	real(pr), intent(in) :: lo, hi

	if (lo > 0 .and. hi > 10*lo) then
	  punto_medio = sqrt(lo*hi)
	elseif (lo <= 0 .and. hi > 1E-3_pr) then
	  punto_medio = hi/2
	elseif (lo <= 0) then
	  punto_medio = hi/10
	else
	  punto_medio = (lo + hi)/2
	endif

endfunction punto_medio
!-------------------------------------------------------------------------------

endmodule volume_solver
