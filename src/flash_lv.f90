!===============================================================================
!  flash_lv: flash líquido-vapor con fracción vaporizada beta especificada y T o P
!  especificada, agnóstico del modelo (porte de TPfractionFlash v0.5.3).
!
!  Ecuaciones (ver TPfractionFlash/Basic equations.pdf):
!     F_i     = ln K_i + ln phi_i^V - ln phi_i^L = 0,   i = 1..NC
!     F_NC+1  = sum(y - x) = 0
!  con x_i = z_i/(1 - beta + beta K_i), y_i = K_i x_i, y variables
!     xi = (ln K_1, ..., ln K_NC, ln T o ln P).
!  Newton con jacobiano analítico en la formulación en moles (ecs. 18-19), paso
!  máximo en ln T o ln P, anti-oscilación y búsqueda lineal, como TPF.
!
!  Componentes especiales (opcionales): gases permanentes (solo en el vapor, K -> inf),
!  pesados no volátiles (solo en el líquido, K -> 0) y trazas (en cantidad despreciable:
!  K = phi^L/phi^V sin ecuación propia).
!
!  Diferencias con TPF: sin E/S; sin "stop" (T > máx(Tc) con T especificada devuelve un
!  error); la falta de convergencia, el error de la inicialización y la falla de la
!  termodinámica en el punto inicial se informan (TPF seguía con valores sin definir); la K
!  de las trazas se calcula con el ln phi de la solución.
!
!  Unidades: T [K], P [bar].
!===============================================================================
module flash_lv

	use thermo_models, only: pr, thermo_model, thermo_work, thermo_work_reset, thermo_critical
	use fugacity,      only: lnphi_TP
	use linalg,        only: lu_factor, lu_solve
	implicit none

	private
	public :: flash_beta, FLASH_OK, FLASH_NO_CONV, FLASH_THERMO, FLASH_INIT, FLASH_T_SC

!	Códigos de salida (info)
	integer, parameter :: FLASH_OK      = 0   ! convergió
	integer, parameter :: FLASH_NO_CONV = 1   ! sin convergencia en maxIt iteraciones
	integer, parameter :: FLASH_THERMO  = 2   ! sin equilibrio L-V (ambas fases fallan, o solución
	                                          ! trivial, también tras acortar el paso)
	integer, parameter :: FLASH_INIT    = 3   ! la inicialización no encontró ninguna fase
	integer, parameter :: FLASH_T_SC    = 4   ! T especificada mayor que el máximo Tc

	integer, parameter  :: V = 1, L = 2
	integer, parameter  :: maxIt = 50, max_alpha_iter = 10
	real(pr), parameter :: tolerance = 1.E-8_pr, delta_xi_NDim_max = 0.25_pr
	real(pr), parameter :: Kgas = 1E100_pr, Kheavy = 1E-100_pr

!	Estado de las evaluaciones de la termodinámica (para no pasar 15 argumentos)
	type phase_eval
	  real(pr), allocatable :: lnPhi(:,:), dlnPhi_dT(:,:), dlnPhi_dP(:,:), n_dlnPhi_dn(:,:,:), w(:,:)
	  real(pr)              :: Zv(2), Zl(2)
	  integer               :: IC(2)
	end type phase_eval

contains

!-------------------------------------------------------------------------------
!
!	spec = 'P': P especificada, se calcula T;  'T': T especificada, se calcula P.
!	T, P (inout): estimación inicial de la variable calculada y resultado.
!	z(NC): alimentación (fracciones molares); beta en [0,1].
!	K (out): constantes de equilibrio; x, y (out): composiciones; Zf(2) (out): Z del vapor y
!	del líquido.
!	gas, heavy, trace (opcionales): componentes especiales (ver encabezado). Si trace no
!	se pasa, se toman como traza los z_i <= 0 (y se usa z_i = 1/6.02e23).
!	nIter (opcional): iteraciones de Newton.
!
subroutine flash_beta (model, NC, spec, T, P, z, beta, K, x, y, Zf, info, gas, heavy, trace, nIter)

	type(thermo_model), intent(inout) :: model
	integer, intent(in)               :: NC
	character, intent(in)             :: spec
	real(pr), intent(inout)           :: T, P
	real(pr), intent(in)              :: z(NC), beta
	real(pr), intent(out)             :: K(NC), x(NC), y(NC), Zf(2)
	integer, intent(out)              :: info
	logical, intent(in), optional     :: gas(NC), heavy(NC), trace(NC)
	integer, intent(out), optional    :: nIter

	type(thermo_work) :: ws(2)
	type(phase_eval)  :: ev
	logical  :: gs(NC), hv(NC), tr(NC), error_thermo, error_init
	integer  :: NDim, i, j, iteration, alpha_iteration, guess, piv(NC+1), inf
	real(pr) :: feed(NC), xi(NC+1), xi_new(NC+1), delta_xi(NC+1), delta_xi_old(NC+1), F(NC+1)
	real(pr) :: jac(NC+1,NC+2), alpha, alpha_old, d, error, error_new, Pold

	gs = .false.; hv = .false.
	if (present(gas)) gs = gas
	if (present(heavy)) hv = heavy
!	Un compuesto marcado como gas y como pesado se trata como normal (como TPF)
	where (gs .and. hv)
	  gs = .false.; hv = .false.
	endwhere
	feed = z
	if (present(trace)) then
	  tr = trace
	else
	  tr = z <= 0
	  where (tr) feed = 1/6.02E23_pr
	endif
	allocate (ev%lnPhi(NC,2), ev%dlnPhi_dT(NC,2), ev%dlnPhi_dP(NC,2), ev%n_dlnPhi_dn(NC,NC,2), ev%w(NC,2))
	call thermo_work_reset (ws(V))
	call thermo_work_reset (ws(L))
	ev%Zv = 0; ev%Zl = 0
	info = FLASH_OK
	error_thermo = .false.
	if (present(nIter)) nIter = 0

!	Inicialización de K
	guess = 0
	alpha_old = 1
	call initialization (inf)
	if (inf /= 0) then
	  info = inf
	  call salida ()
	  return
	endif

!	Tamaño del problema: los gases y pesados del final de la lista se excluyen
	NDim = NC + 1
	do j = NC, 1, -1
	  if (gs(j) .or. hv(j)) then
	    NDim = NDim - 1
	    if (gs(j)) K(j) = Kgas
	    if (hv(j)) K(j) = Kheavy
	  else
	    exit
	  endif
	enddo
	delta_xi = 0
	do i = 1, NDim - 1
	  if (gs(i)) K(i) = Kgas
	  if (hv(i)) K(i) = Kheavy
	  xi(i) = log(K(i))
	enddo
	if (spec == 'P') then
	  xi(NDim) = log(T)
	else
	  xi(NDim) = log(P)
	endif
	call Func (xi, F, error)
	if (error_thermo) then
	  info = FLASH_THERMO
	  call salida ()
	  return
	endif

!	Newton
	do iteration = 1, maxIt + 1
	  if (present(nIter)) nIter = iteration - 1
	  delta_xi_old = delta_xi
	  call lu_factor (NDim, jac(:NDim,:NDim), piv(:NDim), inf)
	  if (error < tolerance) exit
	  if (iteration > maxIt) then
	    info = FLASH_NO_CONV
	    exit
	  endif
	  delta_xi(:NDim) = -F(:NDim)
	  call lu_solve (NDim, jac(:NDim,:NDim), piv(:NDim), delta_xi(:NDim))

!	  Paso máximo en ln T o ln P
	  if (abs(delta_xi(NDim)) < delta_xi_NDim_max) then
	    alpha = 1
	  else
	    alpha = delta_xi_NDim_max/abs(delta_xi(NDim))
	  endif
!	  Anti-oscilación: dos pasos consecutivos que se cancelan
	  d = norm2(delta_xi(:NDim)*alpha + delta_xi_old(:NDim)*alpha_old)/error
	  if (d < 0.1_pr) alpha = alpha/2

!	  Búsqueda lineal: se acepta si la termodinámica no falla y el error no crece más de 10 veces
	  alpha_iteration = 0
	  do
	    alpha_iteration = alpha_iteration + 1
	    do i = 1, NDim - 1
	      if (.not. gs(i) .and. .not. hv(i)) then
	        if (tr(i)) then
	          xi_new(i) = ev%lnPhi(i,L) - ev%lnPhi(i,V)
	        else
	          xi_new(i) = xi(i) + delta_xi(i)*alpha
	        endif
	        K(i) = exp(xi_new(i))
	      endif
	    enddo
	    xi_new(NDim) = xi(NDim) + delta_xi(NDim)*alpha
	    Pold = P
	    if (spec == 'T') then
	      P = exp(xi_new(NDim))
	    else
	      T = exp(xi_new(NDim))
	    endif
!	    Z anterior como estimación, solo después de 5 iteraciones o con error < 1
	    if ((iteration > 5 .or. error < 1) .and. .not. error_thermo) then
	      guess = 2
	      if (spec == 'T') ev%Zl(2) = ev%Zl(2)*P/Pold
	    endif
	    call Func (xi_new, F, error_new)
	    if (.not. error_thermo .and. error_new < 10*error) then
	      xi(:NDim) = xi_new(:NDim)
	      error = error_new
	      alpha_old = alpha
	      exit
	    elseif (alpha_iteration > max_alpha_iter) then
	      info = FLASH_THERMO
	      call salida ()
	      return
	    endif
	    alpha = alpha/3.1622777_pr
	    if (error_thermo) guess = 0
	  enddo

	enddo
!	Trazas: K con el ln phi de la solución (TPF usaba el de la iteración anterior, que
!	depende del camino de convergencia)
	if (info == FLASH_OK) then
	  do i = 1, NDim - 1
	    if (tr(i) .and. .not. gs(i) .and. .not. hv(i)) K(i) = exp(ev%lnPhi(i,L) - ev%lnPhi(i,V))
	  enddo
	endif
	call salida ()

contains

!	Composiciones y Z de salida
	subroutine salida ()
		x = ev%w(:,L); y = ev%w(:,V)
		Zf(V) = ev%Zv(V); Zf(L) = ev%Zl(L)
	endsubroutine salida

!-------------------------------------------------------------------------------
!	x (w(:,L)) e y (w(:,V)) a partir de K, beta y la alimentación; den = 1 - beta + beta K
	subroutine molar_fractions (den)
		real(pr), intent(out) :: den(NC)
		integer :: i
		do i = 1, NC
		  if (tr(i)) then
		    den(i) = 1
		    ev%w(i,L) = feed(i); ev%w(i,V) = feed(i)
		  elseif (gs(i)) then
		    ev%w(i,V) = feed(i)/beta; ev%w(i,L) = 0
		    den(i) = 6.02E23_pr
		  elseif (hv(i)) then
		    ev%w(i,V) = 0
		    den(i) = 1 - beta
		    ev%w(i,L) = feed(i)/den(i)
		  else
		    den(i) = 1 - beta + beta*K(i)
		    ev%w(i,L) = feed(i)/den(i)
		    ev%w(i,V) = K(i)*ev%w(i,L)
		  endif
		enddo
	endsubroutine molar_fractions

!-------------------------------------------------------------------------------
!	ln phi de ambas fases con derivadas
	subroutine fases (iGues, derivadas)
		integer, intent(in) :: iGues
		logical, intent(in) :: derivadas
		integer :: lab(2)
		if (derivadas) then
		  call lnphi_TP (model, NC, T, P, ev%w(:,L), +1, iGues, ev%Zl, lab, ev%IC(L), ev%lnPhi(:,L), &
		                 ev%dlnPhi_dT(:,L), ev%dlnPhi_dP(:,L), ev%n_dlnPhi_dn(:,:,L), work = ws(L))
		  call lnphi_TP (model, NC, T, P, ev%w(:,V), -1, iGues, ev%Zv, lab, ev%IC(V), ev%lnPhi(:,V), &
		                 ev%dlnPhi_dT(:,V), ev%dlnPhi_dP(:,V), ev%n_dlnPhi_dn(:,:,V), work = ws(V))
		else
		  call lnphi_TP (model, NC, T, P, ev%w(:,L), +1, iGues, ev%Zl, lab, ev%IC(L), ev%lnPhi(:,L), &
		                 ev%dlnPhi_dT(:,L), work = ws(L))
		  call lnphi_TP (model, NC, T, P, ev%w(:,V), -1, iGues, ev%Zv, lab, ev%IC(V), ev%lnPhi(:,V), &
		                 ev%dlnPhi_dT(:,V), work = ws(V))
		endif
	endsubroutine fases

!-------------------------------------------------------------------------------
!	Residuos F, jacobiano jac (columna NDim+1: derivada respecto de la otra variable,
!	ln P o ln T, para la sensibilidad) y error = ||F||_2
	subroutine Func (xi, F, error)
		real(pr), intent(in)  :: xi(NC+1)
		real(pr), intent(out) :: F(NC+1), error
		integer  :: i, j
		real(pr) :: den(NC), dxdxi(NC), dydxi(NC)

		call molar_fractions (den)
		call fases (guess, .true.)
		where (ev%lnPhi > 308) ev%lnPhi = 308
		if (ev%IC(L) /= 1 .and. ev%IC(V) /= 1 .or. abs(ev%Zv(V) - ev%Zl(L)) < 1E-6_pr) then
		  error_thermo = .true.
		  return
		endif
		error_thermo = .false.
		do j = 1, NDim - 1
		  if (.not. gs(j) .and. .not. hv(j)) then
		    dxdxi(j) = -ev%w(j,V)*beta/den(j)
		    dydxi(j) = ev%w(j,V) + dxdxi(j)*K(j)
		    do i = 1, NDim - 1
		      if (.not. gs(i) .and. .not. hv(i)) then
!		        Formulación en moles (L x_i y V y_i), ecs. 18-19
		        jac(i,j) = ev%n_dlnPhi_dn(i,j,V)*dydxi(j) - ev%n_dlnPhi_dn(i,j,L)*dxdxi(j)
		      else
		        jac(i,j) = 0
		      endif
		    enddo
		    jac(j,j) = jac(j,j) + 1
		    if (tr(j)) then
		      F(j) = 0
		    else
		      F(j) = xi(j) + ev%lnPhi(j,V) - ev%lnPhi(j,L)
		    endif
		    if (spec == 'T') then
		      jac(j,NDim) = (ev%dlnPhi_dP(j,V) - ev%dlnPhi_dP(j,L))*P
		      jac(j,NDim+1) = (ev%dlnPhi_dT(j,V) - ev%dlnPhi_dT(j,L))*T
		    else
		      jac(j,NDim) = (ev%dlnPhi_dT(j,V) - ev%dlnPhi_dT(j,L))*T
		      jac(j,NDim+1) = (ev%dlnPhi_dP(j,V) - ev%dlnPhi_dP(j,L))*P
		    endif
		    jac(NDim,j) = dydxi(j) - dxdxi(j)
		  else
		    F(j) = 0
		    jac(:NDim,j) = 0
		    jac(j,j) = 1
		    jac(j,NDim) = 0
		    jac(j,NDim+1) = 0
		  endif
		enddo
		F(NDim) = sum(ev%w(:,V) - ev%w(:,L))
		jac(NDim,NDim) = 0
		jac(NDim,NDim+1) = 0
		error = norm2(F(:NDim))
	endsubroutine Func

!-------------------------------------------------------------------------------
!	K de Wilson y 4 pasos de sustitución sucesiva con corrección de P (T especificada) o
!	de T (P especificada, con ln K_ref = A + B/T de un compuesto de referencia)
	subroutine initialization (inf)
		integer, intent(out) :: inf
		integer  :: i, it, ref
		real(pr) :: Tc(NC), Pc(NC), omega(NC), den(NC), A, B, lnKR, Tmax, s, sumV, sumL

		inf = 0
		call thermo_critical (model, NC, Tc, Pc, omega)
		do i = 1, NC
		  if (gs(i)) then
		    K(i) = 6.02E23_pr
		  elseif (hv(i)) then
		    K(i) = 0
		  else
		    K(i) = exp(-log(P/Pc(i)) + 5.373_pr*(1 + omega(i))*(1 - Tc(i)/T))
		  endif
		enddo
		Tmax = maxval(Tc)
		if (T > Tmax) then
		  if (spec == 'T') then
		    inf = FLASH_T_SC
		    return
		  else
		    T = 0.9_pr*Tmax
		  endif
		endif
		ref = 0
		if (spec == 'P') then
!		  Compuesto de referencia: el de mayor z; si es supercrítico, el de ln K más cercano
!		  al promedio de los extremos
		  ref = maxloc(feed, 1)
		  if (Tc(ref) < T) then
		    Tmax = log(maxval(K))
		    lnKR = (Tmax + log(minval(K)))/2
		    do i = 1, NC
		      s = abs(lnKR - log(K(i)))
		      if (s < Tmax) then
		        ref = i
		        Tmax = s
		      endif
		    enddo
		  endif
		endif
		call molar_fractions (den)
		B = 0
		do it = 1, 4
		  call fases (0, .false.)
		  if (ev%IC(L) < 0 .and. ev%IC(V) < 0) then
		    inf = FLASH_INIT
		    return
		  elseif (ev%IC(L) > 0 .and. ev%IC(V) < 0) then
		    ev%lnPhi(:,V) = 0
		  endif
		  if (it < 3 .and. spec == 'P') B = -T*T*(ev%dlnPhi_dT(ref,L) - ev%dlnPhi_dT(ref,V))
		  do i = 1, NC
		    if (gs(i)) then
		      K(i) = 6.02E23_pr
		    elseif (hv(i)) then
		      K(i) = 0
		    else
		      A = ev%lnPhi(i,L) - ev%lnPhi(i,V)
		      if (abs(A) > 308) A = sign(308.0_pr, A)
		      K(i) = exp(A)
		    endif
		  enddo
		  call molar_fractions (den)
		  sumV = log(sum(ev%w(:,V)))
		  sumL = -log(sum(ev%w(:,L)))
		  if (spec == 'T') then
		    P = exp(log(P) + sumV + sumL)
		  else
		    lnKR = log(K(ref))
		    A = lnKR - B/T
		    lnKR = lnKR - (sumV + sumL)
		    T = B/(lnKR - A)
		  endif
		enddo
	endsubroutine initialization

endsubroutine flash_beta
!-------------------------------------------------------------------------------

endmodule flash_lv
