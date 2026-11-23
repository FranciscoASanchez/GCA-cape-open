!===============================================================================
!  thermo_models: contenedor de modelos y despachador.
!
!  Los algoritmos (volumen, flash, estabilidad, saturación, críticos) reciben
!  type(thermo_model) y llaman solo a las rutinas de este módulo; nunca a un
!  modelo concreto.
!
!  Agregar un modelo:
!    1. sumar su constante MODEL_xxx;
!    2. sumar su componente de datos al tipo thermo_model;
!    3. sumar un "case" en cada rutina despachadora.
!
!  El modelo se pasa intent(inout) porque puede guardar un caché (por ejemplo,
!  lo que depende de T en la GCA).
!
!  Unidades: T [K], V [L], n [mol], P [bar]; Ar [bar L].
!===============================================================================
module thermo_models

	use gca_model, only: pr, NCM, gca_data, gca_work, gca_work_reset, gca_Ar, gca_covolume
	implicit none

	private
	public :: pr, NCM, MODEL_NONE, MODEL_GCA, thermo_model, thermo_work, thermo_work_reset, thermo_Ar, thermo_covolume, thermo_has_ArV3, &
	          thermo_critical, atm2bar

	integer, parameter :: MODEL_NONE = 0, MODEL_GCA = 1

!	Conversión atm -> bar consistente con las constantes de la GCA (R = 82.05 atm cm3/(mol K)
!	y 0.08314472 bar L/(mol K)): para el modelo, 1 atm = 1.013342 bar
	real(pr), parameter :: atm2bar = 0.08314472_pr*1000/82.05_pr

	type thermo_model
	  integer        :: id = MODEL_NONE      ! qué modelo es
	  type(gca_data) :: gca                  ! datos si id == MODEL_GCA
	end type thermo_model

!	Área de trabajo de un cálculo (solver de volumen, flash, ...). NO es estado del
!	modelo: quien hace el cálculo la declara como variable local, la reinicia con
!	thermo_work_reset al empezar y la pasa a thermo_Ar. Cada modelo
!	guarda ahí lo que le sirva entre evaluaciones del mismo cálculo (en la GCA, la
!	continuación de las fracciones no asociadas).
	type thermo_work
	  type(gca_work) :: gca
	end type thermo_work

contains

!-------------------------------------------------------------------------------
!	Reinicia el área de trabajo (al empezar un cálculo).
subroutine thermo_work_reset (work)

	type(thermo_work), intent(inout) :: work

	call gca_work_reset (work%gca)

endsubroutine thermo_work_reset
!-------------------------------------------------------------------------------
!
!	Energía de Helmholtz residual y derivadas.
!
!	iDer  = 0: sin derivadas en n; 1: 1as (Arn, ArVn y, si iTemp > 0, ArTn); 2: también Arn2
!	iTemp = 0: sin derivadas en T; 1: ArT, ArTV (y ArTn); 2: también ArT2
!	Ar, ArV, ArV2 siempre. ArV3 solo si thermo_has_ArV3(model); si no, se devuelve 0.
!	work (opcional): área de trabajo del cálculo en curso (ver thermo_work).
!
!	Nota: se llama thermo_Ar y no Ar para no chocar con variables Ar de los
!	programas que usan este módulo.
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
	  write (*, '(A, I0)') 'thermo_Ar: modelo no definido, id = ', model%id
	  stop 1

	end select

endsubroutine thermo_Ar
!-------------------------------------------------------------------------------
!
!	Cota inferior del volumen (co-volumen) de la mezcla [L]: el volumen debe
!	cumplir V > b. Depende del modelo (b en cúbicas; esfera dura con d(T) en la GCA).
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
	  write (*, '(A, I0)') 'thermo_covolume: modelo no definido, id = ', model%id
	  stop 1

	end select

endsubroutine thermo_covolume
!-------------------------------------------------------------------------------
!
!	¿El modelo provee ArV3 analítica? Si no, el algoritmo debe usar otro
!	método (por ejemplo, Newton de 2º orden o una aproximación numérica).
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
!	Propiedades críticas y factor acéntrico de los compuestos puros (para estimaciones
!	iniciales, p. ej. la ecuación de Wilson). Tc [K], Pc [bar].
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
