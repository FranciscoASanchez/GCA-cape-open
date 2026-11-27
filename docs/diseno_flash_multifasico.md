# Diseño del flash multifásico (porte de GC3)

Fecha: 2026-11-26. Estado: **propuesta para revisar**. Las decisiones abiertas están en la sección 9.

Antecedentes: `docs/gc3_dsub.md`, `docs/gc3_estabilidad.md`, `docs/gc3_onedir.md` (análisis de GC3); Michelsen y Mollerup (2007), caps. 9 y 11; regresión `test/gc3` (32 entradas, 46 puntos trifásicos, 5 con sólido; 6 entradas con ciclo infinito en `entradas_ciclo/`).

## 1. Objetivo y alcance

Flash isotérmico (T, P, z) con número de fases desconocido, agnóstico del modelo:

- hasta `NFLM` fases fluidas (vapor y líquidos) y sólidos puros;
- análisis de estabilidad por plano tangente, con la búsqueda sobre el autovector para fases casi críticas (`ONEDIR`);
- reparto por sustitución sucesiva acelerada y método de 2º orden;
- sin E/S en el núcleo; códigos de salida explícitos; sin ciclos infinitos.

Consumidores:

1. **`apps/gc3`**: mismo formato de entrada que GC3 (`GCTHREE.DAT`) y la misma salida tabulada (`datter.dat`), para validar contra `test/gc3` y reemplazar a GC3 en el uso diario.
2. **CAPE-OPEN**: `CalcEquilibrium` con especificación TP (y después PH/PS con un lazo externo).
3. Programas futuros (curvas de destilación, flash reactivo) que necesiten estabilidad o reparto.

Fuera de alcance por ahora: flash con β especificada en multifásico (el L-V ya está en `flash_lv`), soluciones sólidas, modelos γ-φ.

## 2. Principios (de `CLAUDE.md`)

- F90 con módulos; tipos derivados solo como contenedores; `select case`; `intent` y `optional` explícitos.
- Dimensiones fijas (`NCM` ya existe en `thermo_models`; se agregan `NFLM`, `NSOLM`, `NPM`).
- Toda evaluación termodinámica pasa por `lnphi_TP` (ln φ y n ∂ln φ/∂n, con `iTyp` −1/+1/0); nada depende de la GCA.
- Unidades del núcleo: T [K], P [bar], cantidades en mol (fracciones normalizadas); etiquetas de fase −1 vapor, +1 líquido, 0 fluido (isoterma tipo C), 2 sólido.
- Cada fase fluida con su propia área de trabajo (`thermo_work`), como en `flash_lv`.
- Sin procedimientos pasados como argumento: GC3 pasa `FSTAB`/`PHASN` a `MURML` como `EXTERNAL`; aquí cada problema (estabilidad, reparto) tiene su propio lazo corto, y lo común (factorización modificada, paso de región de confianza) va a rutinas de álgebra lineal compartidas.
- Comentarios en inglés; se conservan los comentarios explicativos de GC3 que sigan valiendo.

## 3. Estructuras de datos

```fortran
module multiphase_types
  use thermo_models, only: pr, NCM
  integer, parameter :: NFLM = 4            ! fluid phases
  integer, parameter :: NSOLM = 6           ! pure solid phases
  integer, parameter :: NPM = NFLM + NSOLM

  ! Pure-solid data (not part of the EOS model): one entry per component
  type solid_data
    integer  :: n = 0                       ! number of components that can form a solid
    logical  :: can_form(NCM)               ! component i may form a pure solid
    real(pr) :: Tfus(NCM), Ptr(NCM)         ! fusion temperature [K], triple-point P [bar]
    real(pr) :: dHfus(NCM), dvfus(NCM)      ! [J/mol], [L/mol]
    real(pr) :: ACp(NCM), BCp(NCM)          ! DCp = A + B T [J/(mol K)]
  end type

  ! State of a multiphase calculation (also the result)
  type phase_set
    integer  :: NF                          ! number of phases present (fluid + solid)
    integer  :: kind(NPM)                   ! label: -1, +1, 0 (fluid) or 2 (solid)
    integer  :: solid_of(NPM)               ! component of a solid phase (0 for fluids)
    real(pr) :: beta(NPM)                   ! phase amounts per mol of feed
    real(pr) :: x(NCM,NPM)                  ! compositions
    real(pr) :: Z(NPM)                      ! compressibility factors (fluids)
    real(pr) :: lnphi(NCM,NPM)              ! ln phi (fluids); ln(f/P) of the pure solid
    real(pr) :: lnf(NCM)                    ! common ln(f_i/P) at equilibrium (eq. 33)
  end type

  ! Options with defaults (tolerances, limits, switches)
  type multiflash_options
    real(pr) :: tol_split    = 1E-10        ! norm of the chemical potential differences
    real(pr) :: tol_tpd      = 1E-10        ! tpd below -tol_tpd is instability
    integer  :: max_cycles   = 10           ! stability <-> split cycles (protection)
    logical  :: pure_trials  = .true.       ! pure-component trial phases
    real(pr) :: pure_P_factor = 1.2_pr      ! pure liquids evaluated at 1.2 P (book ch. 11 sec. 7)
    logical  :: eigen_search = .true.       ! ONEDIR as last resort
    integer  :: gdem_cycles  = 4, gdem_steps = 5
  end type
end module
```

Los sólidos van como **fases separadas, una por componente** (el libro, cap. 11 §2, y la salida de CAPE-OPEN lo piden así; GC3 los junta en una sola "fase" con fracciones que indican sus cantidades relativas). Ver decisión 9.1.

Códigos de salida (`info`): `MF_OK`, `MF_NO_CONV` (el reparto no convergió), `MF_CYCLE` (se alcanzó `max_cycles`: se devuelve el mejor resultado con menor G), `MF_THERMO` (falla de `lnphi_TP`), `MF_MAX_PHASES`.

## 4. Módulos y rutinas

### 4.1 `pure_solids` (de `SRKPUR`)

```fortran
subroutine solid_lnf (model, NC, T, P, sol, i, lnf_s, can, ws)
  ! ln(f/P) of pure solid i from the pure liquid (lnphi_TP with iTyp = +1) and the fusion
  ! data: ln f_S = ln f_L - dHfus/R (1/T - 1/Tfus) - dvfus (P - Ptr)/RT + DCp terms.
  ! can = .false. if T and P are on the liquid side of the fusion curve.
```

Se calcula una vez por (T, P) para todos los componentes que pueden formar sólido.

### 4.2 `rr_multiphase` (de `PITON`)

```fortran
subroutine rr_multi (NC, NFL, z, lnphi, beta, active, info, NS, lnf_s, solid_of, beta_s, x)
  ! Minimizes Q(beta) = sum_j beta_j - sum_i z_i ln E_i, E_i = sum_j beta_j/phi_ij, beta >= 0
  ! (book ch. 11 eqs. 10-17), for composition-independent fugacity coefficients. Newton with
  ! line search (step halving if Q does not decrease) and cut so that exactly one beta
  ! becomes zero; inactive phases decoupled; reactivation of one phase at a time at the
  ! end (gradient < 0). Pure solids (eqs. 18-26): solid amounts from eq. 23, modified
  ! objective eq. 24. Output: beta, beta_s, compositions x_ij = z_i/(E_i phi_ij).
```

Sirve también para F = 2 (es el Rachford-Rice bifásico como caso particular) y para el flash reactivo.

### 4.3 `phase_split` (de `DSUB`, `NTOPI`, `PHASN`)

```fortran
subroutine split_ss_gdem (model, NC, T, P, z, ps, info, opts, sol, ws)
  ! Successive substitution on ln K with GDEM acceleration of order 2 (book ch. 11 sec. 3):
  ! cycles of 5 steps, extrapolation, mandatory check of the decrease of G after each
  ! extrapolation; phases whose amount goes to zero are removed; new solids detected.

subroutine split_newton (model, NC, T, P, z, ps, info, opts, sol, ws)
  ! Second-order minimization of G in theta_ij = n_ij/z_i with one dependent phase per
  ! component (the one with the largest amount; Michelsen 1982b, book eqs. 31-32); trace
  ! components by successive substitution; Hessian from n dlnphi/dn; positive-definite
  ! step (decision 9.2); removal of a phase when two phases merge.

subroutine phase_properties (model, NC, T, P, z, ps, G, gnorm, lnK, ws)
  ! (NTOPI) ln phi of all phases, Delta G/RT, convergence norm, new ln K.
```

### 4.4 `stability` (de `PURE`, `FSTAB`/`MURML`, `ONEDIR`)

```fortran
subroutine stability_test (model, NC, T, P, ps, z, tpd_min, w, unstable, opts, sol, ws)
  ! Stability of the current phase set (or of the feed if ps%NF = 1) against a new phase:
  ! d_i = ps%lnf (eq. 33). In order: explicit pure-solid and pure-phase tests; screening
  ! (trial_phases); minimization of the best trial phase (tpd_minimize); eigenvector
  ! search (tpd_eigen_search) as last resort. Output: tpd_min, composition w of the new
  ! phase and its kind (fluid label or solid).

subroutine trial_phases (...)      ! PURE: C+1 trial phases (ideal vapour + pure liquids at
                                   ! pure_P_factor*P), plus an intermediate one for NF > 1;
                                   ! 3 parallel successive substitution steps; ratio U;
                                   ! "reflection" of the author (2014)
subroutine tpd_minimize (...)      ! FSTAB + MURML: Newton on tm*(W) (decision 9.3)
subroutine tpd_eigen_search (...)  ! ONEDIR, ported faithfully (structured; XMAX typo fixed)
```

### 4.5 `multiflash` (programa principal de GC3)

```fortran
subroutine flash_tp_multi (model, NC, T, P, z, ps, info, opts, sol, nCycles)
  ! ps (out): equilibrium phase set. Loop:
  !   d = ln z + ln phi(z); ps = feed
  !   do cycle = 1, opts%max_cycles
  !     call stability_test (...)            ! against the current phase set
  !     if (.not. unstable) exit             ! stable: done
  !     add the new phase (amount ~0, composition w), split_ss_gdem, then split_newton
  !     if the added phase vanished and the trial composition repeats: mark it and exit
  !   enddo                                  ! info = MF_CYCLE if the loop is exhausted
```

La protección contra el ciclo infinito tiene dos partes: el contador `max_cycles` y una lista corta de composiciones de prueba que ya llevaron a la solución trivial; si la estabilidad vuelve a proponer una de ellas, se descarta y se sigue con la siguiente fase de prueba.

### 4.6 Álgebra lineal (`linalg`)

Se agregan, para los dos minimizadores:

- `chol_modified(n, H, L, E)`: Cholesky modificada de Gill y Murray (`SPLIT` de GC3, estructurada);
- `trust_region_step(n, H, g, delta, s)`: paso de región de confianza (H + ηS) s = −g con η ≥ 0 tal que |s| ≤ δ (libro, cap. 9, ec. 20).

## 5. Rutinas de E/S (fuera del núcleo)

- `apps/gc3`: lector de `GCTHREE.DAT` (con `gca_load_legacy` para los compuestos y el reajuste de d_c, y un lector de los datos de sólidos como el de `INDATA`), escritura de `datter.dat` con el mismo formato que GC3 1.5.3.1. Mientras tanto, un `GCTHREE.SAL` simplificado.
- El formato de entrada de GC3 difiere del de TPF en la primera línea (`model NC solid`) y en el bloque de sólidos.

## 6. Validación

Por módulo, contra la rutina vieja con los mismos datos (como se hizo con `ZMAX` y `GCEOS`): un programa de prueba que llena los `common` de GC3 y llama a la rutina vieja y a la nueva.

| módulo | contra | criterio |
|---|---|---|
| `solid_lnf` | `SRKPUR` (`FUGAR`) | ~1e-12 |
| `rr_multi` | `PITON` con los mismos K | mismas fases activas; β y x a la tolerancia de convergencia |
| `phase_properties` | `NTOPI` | G y `GNORM` ~1e-12 |
| `trial_phases` | `PURE` | misma fase de prueba elegida y mismo `YV1` en los puntos de `test/gc3` |
| `tpd_eigen_search` | `ONEDIR` | mismo g\* mínimo (con el error de `XMAX` corregido, puede diferir el filtro) |
| `split_newton` | `PHASN` (función, gradiente, hessiano) | ~1e-12; derivadas contra diferencias finitas |
| `flash_tp_multi` | `test/gc3` (`datter.dat`) | mismo número y tipo de fases; x ≤ 1e-7, β ≤ 1e-7, ln φ ≤ 1e-8 |

Además: las 6 entradas de `test/gc3/entradas_ciclo/` tienen que terminar (estables, con más fases, o con `MF_CYCLE` y el mejor resultado); identidades (balance de masa, igualdad de ln f entre fases, tpd ≥ 0 de la solución final con todas las fases de prueba); comparación de etiquetas de fase con el solver de volumen nuevo (caso de ácidos grasos).

## 7. Orden de implementación

1. `multiphase_types`, `solid_lnf`, `rr_multi` (autocontenidos) con sus pruebas contra `SRKPUR` y `PITON`.
2. `phase_properties` y `split_ss_gdem`; prueba: reparto desde las fases de GC3 en los puntos bifásicos y trifásicos de `test/gc3`.
3. `trial_phases`, `tpd_minimize`, `tpd_eigen_search`, `stability_test`.
4. `split_newton` y `flash_tp_multi`.
5. `apps/gc3` y la regresión completa contra `test/gc3`; los casos de ciclo.

## 8. Relación con lo existente

- `flash_lv` (β especificada, T o P) queda separado: es otro problema (dos fases dadas). Puede usar `rr_multi` como Rachford-Rice bifásico más adelante, si conviene.
- `lnphi_TP` ya da todo lo necesario (ln φ, n ∂ln φ/∂n, con área de trabajo por fase).
- El test de estabilidad del flash reactivo del autor (`FlashMultiFas`: `phases`, `pureTest`, `TangM`, `fTM`) se compara con `trial_phases` + `tpd_minimize` en el paso 3.

## 9. Decisiones abiertas

1. **Sólidos**: ¿una fase por sólido (propuesto) o una sola fase sólida como en GC3? Afecta la salida (`datter.dat` de GC3 los junta).
2. **Minimizador del reparto de 2º orden**: ¿Murray, como GC3 (robusto, probado), o región de confianza? Propuesta: portar Murray primero (para reproducir GC3) y probar región de confianza después, comparando iteraciones.
3. **Minimización de tm**: ¿variables ln W (GC3) o α = 2√W (libro), con región de confianza? Propuesta: α con región de confianza, comparando con `MURML(FSTAB)` en `test/gc3`.
4. **Líquido puro a 1.2 P** en las fases de prueba (libro §7): mejora la detección de líquidos ricos en CO2 o CH4, pero cambia los resultados respecto de GC3 en algunos casos. Propuesta: opción, desactivada para la regresión y activada por defecto después.
5. **Número máximo de fases fluidas** (`NFLM` = 4, como GC3) y de sólidos (`NSOLM` = 6).
6. **Salida de `apps/gc3`**: ¿clon exacto de `datter.dat` y de `GCTHREE.SAL`, o solo `datter.dat` y una salida nueva más clara?
7. **Umbrales**: GC3 usa −0.01, −1e-5, −1e-7 y −1e-10 según el camino; propuesta: un solo umbral de inestabilidad (`tol_tpd`), salvo el atajo de −0.01 para saltar la minimización.
