!===============================================================================
!  volume_solver: factor de compresibilidad a T, P y n dados, agnóstico del modelo.
!
!  Diseño (ver docs/solver_volumen.md):
!    - Variable: eta = b/V (b de thermo_covolume; en la GCA es la fracción de
!      empaquetamiento, en (0, 1)).
!    - Camino robusto (Topliss, Dimitrelis y Prausnitz, 1988): clasifica la isoterma
!      P(eta) (tipo A con lazo, B monótona con inflexión, C sin inflexión), ubica la
!      inflexión y las espinodales, decide si existe la raíz pedida y la resuelve en un
!      intervalo donde P es monótona creciente.
!    - Camino rápido (con estimación de Z): método de Halley salvaguardado por intervalo;
!      si falla o la raíz no es del tipo pedido, se pasa al camino robusto.
!    - Etiquetas (referenciales): -1 vapor, +1 líquido (lado de la inflexión de P(eta)),
!      0 fluido (isoterma tipo C: sin inflexión, T > T_Boyle de esa composición).
!
!  Derivadas usadas (V = b/eta, P = nRT/V - ArV):
!      dP/deta    = (nRT + V^2 ArV2)/b
!      d2P/deta2  = -(V^3/b^2) (2 ArV2 + V ArV3)      (el gas ideal se cancela)
!
!  Unidades: T [K], P [bar], V [L], n [mol].
!===============================================================================
module volume_solver

	use thermo_models, only: pr, thermo_model, thermo_work, thermo_work_reset, thermo_Ar, thermo_covolume
	implicit none

	private
	public :: R_gas, ISO_A, ISO_B, ISO_C, isotherm_data, isotherm_classify, Z_TP
	public :: VAR_ETA, VAR_LN1ME, VAR_INV1ME3, VAR_LNETA, VAR_LNETA_LNP

!	Constante de los gases consistente con la GCA (Ar en bar L)
	real(pr), parameter :: R_gas = 0.08314472_pr

!	Tipos de isoterma
	integer, parameter :: ISO_A = 1, ISO_B = 2, ISO_C = 3

!	Variable de los pasos de Halley (el intervalo se mantiene siempre en eta)
	integer, parameter :: VAR_ETA       = 1    ! u = eta
	integer, parameter :: VAR_LN1ME     = 2    ! u = -ln(1 - eta)
	integer, parameter :: VAR_INV1ME3   = 3    ! u = (1 - eta)^-3
	integer, parameter :: VAR_LNETA     = 4    ! u = ln(eta)          (= -ln V + cte)
	integer, parameter :: VAR_LNETA_LNP = 5    ! u = ln(eta), función ln(P/Ps)

	real(pr), parameter :: eta0 = 1E-6_pr      ! "eta -> 0" para clasificar
	integer,  parameter :: maxIt = 60

	type isotherm_data
	  integer  :: tipo = 0
	  real(pr) :: b                ! co-volumen [L]
	  real(pr) :: eta_hi           ! cota superior con dP/deta > 0 y d2P/deta2 > 0
	  real(pr) :: eta_inf = 0      ! inflexión de P(eta) (tipos A y B)
	  real(pr) :: P_inf = 0        ! P en la inflexión
	  logical  :: spin = .false.   ! .true. si eta_max, eta_min, P_max, P_min están calculados
	  real(pr) :: eta_max = 0      ! espinodal del vapor (máximo de P), tipo A
	  real(pr) :: eta_min = 0      ! espinodal del líquido (mínimo de P), tipo A
	  real(pr) :: P_max = 0, P_min = 0
	end type isotherm_data

contains

!-------------------------------------------------------------------------------
!
!	Z a T, P y n.
!
!	iTyp  = -1: vapor (resultado en Z(1));  +1: líquido (en Z(2));
!	         0: ambas raíces si existen (Z(1) vapor, Z(2) líquido) e IC indica la de
!	            menor G (-1 vapor, +1 líquido), como en ZMAX.
!	iGues =  0: sin estimación (camino robusto);
!	        >0: Z(1) (vapor) o Z(2) (líquido) traen una estimación (camino rápido).
!	IC    =  1: se encontró la fase pedida (o la raíz es única: isotermas B y C);
!	        -1: la fase pedida no existe (isoterma A); se devuelve la otra.
!	label(1:2): etiqueta de Z(1) y Z(2): -1 vapor, +1 líquido, 0 fluido.
!	var   (opcional): variable de los pasos de Halley (VAR_*); por defecto VAR_ETA.
!	nEval (opcional): número de evaluaciones del modelo.
!
subroutine Z_TP (model, NC, T, P, n, iTyp, iGues, Z, label, IC, var, nEval, work, V)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC, iTyp, iGues
	real(pr), intent(in)              :: T, P, n(NC)
	real(pr), intent(inout)           :: Z(2)
	integer, intent(out)              :: label(2), IC
	integer, intent(in), optional     :: var
	integer, intent(out), optional    :: nEval
	type(thermo_work), intent(inout), optional :: work    ! área de trabajo de quien llama (reiniciada por él)
	real(pr), intent(out), optional   :: V(2)             ! V [L] exactamente como se evaluó

	type(thermo_work) :: wsl                     ! área de trabajo propia si no se pasa una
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
!	Cuerpo de Z_TP, con el área de trabajo como argumento obligatorio.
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

!	1. Camino rápido para cada fase pedida, desde la estimación dada (iGues > 0) o desde
!	   una estimación física (gas ideal para el vapor; eta = 0.5 para el líquido).
!	   Bajo el supuesto de una sola inflexión, una raíz con dP/deta > 0 y d2P/deta2 < 0
!	   es LA raíz de vapor (rama creciente por debajo de la inflexión), y una con
!	   d2P/deta2 > 0 es LA de líquido (por encima de la espinodal líquida) o la única de
!	   una isoterma tipo C: en esos casos no hace falta clasificar ("probada").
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
	    if (f2_0 >= 0) lab(k) = 0               ! isoterma tipo C: raíz única
	  endif
	  probada(k) = (k == 1 .and. lab(k) <= 0) .or. (k == 2 .and. lab(k) >= 0)
	enddo

!	Una raíz probada del "otro" tipo también sirve: si la búsqueda del vapor convergió a
!	una raíz con d2P/deta2 > 0, esa es LA raíz líquida (y viceversa).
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
	    hay = .false.; hay(1) = .true.          ! tipo C: una sola raíz
	    etaR = etaR(1); ArR = ArR(1)
	  endif
	  call resultado ()
	  return
	endif

!	2. Clasificación (solo si alguna raíz no quedó probada)
	call classify_ws (model, NC, T, n, iso, ne, ws, spinodals = .false.)
	if (iso%tipo /= ISO_A .and. any(conv)) then
!	  Isoterma B o C: la raíz es única; sirve cualquiera de las ya encontradas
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

!	3. Camino robusto (reusa las raíces ya probadas)
	call roots_robust (model, NC, T, n, P, iso, iv, iTyp, hay, etaR, ne, ws, probada, iGues == 0)
	where (.not. probada) conAr = .false.
	call resultado ()

contains

!	Arma Z, label e IC a partir de hay y etaR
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
!		    La fase pedida no existe (isoterma A): se devuelve la otra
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
!		    Comparación de G residual: G/(nRT) = A/(nRT) + Z - 1 - ln Z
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

!	Etiqueta: con la isoterma clasificada, por la posición respecto de la inflexión;
!	si no, la del camino rápido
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
!	Clasificación de la isoterma P(eta) a T y n (no depende de P). Con spinodals =
!	.false. no calcula las espinodales del tipo A (el solver las pide solo si hacen falta).
!
subroutine isotherm_classify (model, NC, T, n, iso, ne, spinodals)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, n(NC)
	type(isotherm_data), intent(out)  :: iso
	integer, intent(inout)            :: ne
	logical, intent(in), optional     :: spinodals

	type(thermo_work) :: ws                      ! área de trabajo propia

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

!	Curvatura en eta -> 0 (signo de B2): si es >= 0 no hay inflexión (tipo C)
	call eval_P (model, NC, T, n, iso%b, eta0, P, f1, f2_0, Ar, ne, ws)

!	Cota superior: dP/deta > 0 y d2P/deta2 > 0 (eta = 0.4, 0.7, 0.85, ...)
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

!	Inflexión: cero de d2P/deta2 en (eta0, eta_hi)
	call zero_f2 (model, NC, T, n, iso%b, eta0, iso%eta_hi, f2_0, f2_hi, iso%eta_inf, f1_inf, iso%P_inf, ne, ws)
	if (f1_inf > 0) then
	  iso%tipo = ISO_B
	  return
	endif

!	Tipo A: espinodales (ceros de dP/deta) a cada lado de la inflexión
	iso%tipo = ISO_A
	if (present(spinodals)) then
	  if (.not. spinodals) return
	endif
	call spinodals_A (model, NC, T, n, iso, ne, ws)

endsubroutine classify_ws
!-------------------------------------------------------------------------------
!	Espinodales de una isoterma tipo A (ceros de dP/deta a cada lado de la inflexión).
subroutine spinodals_A (model, NC, T, n, iso, ne, ws)

	type(thermo_model), intent(inout)  :: model
	type(thermo_work), intent(inout)  :: ws         ! área de trabajo del cálculo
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
!	Raíces del camino robusto en intervalos donde P es monótona creciente.
!	hay(1): existe raíz de vapor; hay(2): existe raíz de líquido (en tipos B y C la
!	raíz única se asigna a la fase pedida, o a ambas si iTyp = 0).
!
subroutine roots_robust (model, NC, T, n, P, iso, iv, iTyp, hay, etaR, ne, ws, probada, yaIntentoIG)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! área de trabajo del cálculo
	integer, intent(in)               :: NC, iv, iTyp
	real(pr), intent(in)              :: T, n(NC), P
	type(isotherm_data), intent(inout) :: iso
	logical, intent(out)              :: hay(2)
	real(pr), intent(inout)           :: etaR(2)      ! entrada: raíces ya probadas (si probada)
	logical, intent(in)               :: probada(2)
	logical, intent(in)               :: yaIntentoIG  ! el vapor ya se intentó desde el gas ideal
	integer, intent(inout)            :: ne

	real(pr) :: hi, Phi, f1, f2, Ar, eta, etaIG
	logical  :: ok
	integer  :: k

!	Cota superior con P(hi) > P
	hi = iso%eta_hi
	do k = 1, 60
	  call eval_P (model, NC, T, n, iso%b, hi, Phi, f1, f2, Ar, ne, ws)
	  if (Phi > P .and. f1 > 0) exit
	  hi = 1 - (1 - hi)/2
	enddo

	hay = probada
	where (.not. probada) etaR = 0
!	Estimación de gas ideal para las raíces del lado de baja densidad
	etaIG = iso%b*P/(sum(n(:NC))*R_gas*T)
	if (iso%tipo /= ISO_A) then

!	  Raíz única en (0, hi)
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

!	Tipo A. Las espinodales se calculan solo si hacen falta: si P(eta_inf) >= P, en
!	(0, eta_inf) hay una única raíz (la de vapor); si P(eta_inf) <= P, en (eta_inf, hi)
!	hay una única raíz (la de líquido). Si no, hace falta el extremo de P para saber si
!	la raíz existe.
	if (iTyp <= 0 .and. .not. probada(1)) call raiz_vapor ()
	if (iTyp >= 0 .and. .not. probada(2)) call raiz_liquido ()
	if (iTyp < 0 .and. .not. hay(1) .and. .not. probada(2)) call raiz_liquido ()
	if (iTyp > 0 .and. .not. hay(2) .and. .not. probada(1)) call raiz_vapor ()

contains

	subroutine raiz_vapor ()
		real(pr) :: Pc, Arx
		if (iso%P_inf < P .and. .not. iso%spin .and. .not. yaIntentoIG) then
!		  Intento directo desde el gas ideal: si converge con dP/deta > 0 por debajo de
!		  la inflexión, es la raíz de vapor (la única en la rama creciente (0, eta_max)).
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
!	Raíz de P(eta) = Ps en (lo, hi) con g(lo) < 0 < g(hi): Halley en la variable u = phi(eta)
!	elegida, salvaguardado por bisección en eta. Si etaIni no está en (lo, hi), arranca del
!	punto medio (o de la media geométrica si el intervalo abarca varios órdenes).
!
subroutine root_eta (model, NC, T, n, b, Ps, lo_in, hi_in, etaIni, iv, eta, f1, f2, ne, ok, ws, itMax, Ar_out)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! área de trabajo del cálculo
	integer, intent(in)               :: NC, iv
	real(pr), intent(in)              :: T, n(NC), b, Ps, lo_in, hi_in, etaIni
	real(pr), intent(out)             :: eta, f1, f2
	integer, intent(inout)            :: ne
	logical, intent(out)              :: ok
	integer, intent(in), optional     :: itMax          ! máximo de iteraciones (por defecto maxIt)
	real(pr), intent(out), optional   :: Ar_out         ! A^r en la última evaluación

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
!	  Convergencia: residuo relativo a la escala de los términos que se restan (en un
!	  líquido a P muy baja, P = nRT/V - ArV no puede resolverse mejor que ~eps*nRT/V)
	  if (abs(P - Ps) <= 1E-13_pr*max(Ps, sum(n(:NC))*R_gas*T*eta/b)) then
	    ok = .true.
	    return
	  endif

!	  Función y derivadas en eta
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

!	  Cambio de variable: g_u = g'/phi', g_uu = (g'' - g' phi''/phi')/phi'^2
	  call phi_derivs (ivx, eta, u, d1, d2)
	  gpp = (gpp - gp*d2/d1)/d1**2
	  gp = gp/d1

!	  Paso de Halley (Newton si el denominador no es favorable)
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
!	Cero de d2P/deta2 (inflexión) en (lo, hi) con f2(lo) < 0 < f2(hi) (valores ya
!	conocidos): Illinois (regula falsi modificada) salvaguardado; no hay derivada de f2
!	(requeriría ArV4). Basta una precisión moderada: la inflexión solo separa las ramas
!	y da el signo de dP/deta en ella (las espinodales se refinan después).
!
subroutine zero_f2 (model, NC, T, n, b, lo_in, hi_in, flo_in, fhi_in, eta, f1, P, ne, ws)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! área de trabajo del cálculo
	integer, intent(in)               :: NC
	real(pr), intent(in)              :: T, n(NC), b, lo_in, hi_in, flo_in, fhi_in
	real(pr), intent(out)             :: eta, f1, P
	integer, intent(inout)            :: ne

	integer  :: it, lado
	real(pr) :: lo, hi, flo, fhi, f2, Ar, f1x

	lo = lo_in; hi = hi_in
	flo = flo_in; fhi = fhi_in
	lado = 0
!	Primera evaluación en una compacidad típica del punto crítico; después, regula falsi
!	(Illinois) en ln(eta), porque f2 varía varios órdenes entre eta -> 0 y el líquido.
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
!	Cero de dP/deta (espinodal) en (lo, hi), con cambio de signo de f1 en el intervalo
!	(sgnLo = signo de f1 en lo, conocido): Newton con derivada d2P/deta2 (ArV3),
!	salvaguardado por bisección. Arranca en el punto medio aritmético.
!
subroutine zero_f1 (model, NC, T, n, b, lo_in, hi_in, sgnLo, eta, Pe, ne, ws)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! área de trabajo del cálculo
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
!	Etiqueta en el camino rápido (sin clasificar): d2P/deta2 < 0 -> vapor; si > 0, es
!	líquido salvo que la isoterma sea tipo C (curvatura >= 0 también en eta -> 0).
!
subroutine label_fast (model, NC, T, n, b, f2, lab, ne, ws)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! área de trabajo del cálculo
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
!	P, dP/deta y d2P/deta2 en eta (una evaluación del modelo).
!
subroutine eval_P (model, NC, T, n, b, eta, P, f1, f2, Ar, ne, ws)

	type(thermo_model), intent(inout) :: model
	type(thermo_work), intent(inout)  :: ws         ! área de trabajo del cálculo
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
!	Transformaciones u = phi(eta): valor, phi' y phi''; e inversa.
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
	  phi_inv = -1                       ! fuera de rango -> bisección
	  if (u > 0) phi_inv = 1 - u**(-1.0_pr/3)
	case (VAR_LNETA, VAR_LNETA_LNP)
	  phi_inv = exp(min(u, 0.0_pr))
	case default
	  phi_inv = u
	end select

endfunction phi_inv
!-------------------------------------------------------------------------------
!	Punto medio en eta; media geométrica si el intervalo abarca más de un orden.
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
