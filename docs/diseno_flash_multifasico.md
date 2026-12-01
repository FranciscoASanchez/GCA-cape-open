# Diseño del flash multifásico (porte de GC3)

Fecha: 2026-11-26; decisiones del autor incorporadas el 2026-11-28 (sección 9). Estado: diseño acordado salvo lo marcado como pendiente.

## 0. Nomenclatura

Regla (decisión del autor): **nombres lo más cercanos posible a los del libro y los artículos; una variable por cantidad física** (GC3 reutiliza variables: `YVAL` es ln W en la estabilidad, φ en el programa principal y nᵢⱼ/zᵢ en el reparto; `FR` es dᵢ de la alimentación y después ln f de la fase de referencia; `RAT` tiene tres significados en `ONEDIR`). Lo que no esté en el libro lleva un nombre claro o, en último caso, un comentario con su significado físico.

| libro / artículo | Fortran | significado |
|---|---|---|
| C | `NC` | número de componentes (convención del proyecto) |
| F | `NF` | número de fases presentes |
| zᵢ | `z(i)` | composición de la alimentación |
| βⱼ | `beta(j)` | moles de la fase j por mol de alimentación |
| yᵢⱼ | `y(i,j)` | fracción molar de i en la fase j (cap. 11, ec. 1) |
| nᵢⱼ | `n(i,j)` | moles de i en la fase j por mol de alimentación |
| θᵢⱼ = nᵢⱼ/zᵢ | `theta(i,j)` | variables del reparto de 2º orden (ec. 32) |
| φᵢⱼ, ln φᵢⱼ | `lnphi(i,j)` | coeficiente de fugacidad |
| Kᵢⱼ = φᵢF/φᵢⱼ | `lnK(i,j)` | factor de equilibrio respecto de la fase de referencia F (ec. 5) |
| Eᵢ = Σⱼ βⱼ/φᵢⱼ | `E(i)` | Rachford-Rice multifásico (ec. 11) |
| Q(β), gⱼ, Hⱼₖ | `Q`, `g(j)`, `H(j,k)` | función, gradiente y hessiano del Rachford-Rice multifásico (ecs. 10, 13, 17) |
| β_s, φ_ss | `beta_s(i)`, `lnphi_s(i)` | cantidad del sólido puro i y ln(f_S/P) del sólido puro (ecs. 18–23) |
| ln(fᵢ/P) | `lnf(i)` | ln de la fugacidad común en el equilibrio (ec. 33) |
| dᵢ | `d(i)` | ln zᵢ + ln φᵢ(z) para la alimentación; ln fᵢ/P de la solución actual en multifásico |
| G/RT | `G` | energía de Gibbs del reparto respecto de la alimentación |
| Wᵢ, wᵢ | `W(i)`, `w(i)` | "moles" y fracciones molares de la fase de prueba |
| αᵢ = 2√Wᵢ | `alpha(i)` | variables de la minimización de tm (cap. 9, ec. 21) |
| tm, tpd | `tm`, `tpd` | distancia al plano tangente modificada y normalizada |
| U = 2tm/(s·g) | `U` | cociente del filtrado de fases de prueba (cap. 11, §6) |
| B, λ_min, u | `B`, `lambda_min`, `u` | hessiano de tm en la solución trivial, su menor autovalor y su autovector (`ONEDIR`) |
| Δₖ, cₖ | `Delta(:,k)`, `c(k)` | diferencias de iteraciones sucesivas y coeficientes del GDEM |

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
  integer, parameter :: NFLM = 4            ! fluid phases (1 vapour + 3 liquids)
  integer, parameter :: NSOLM = NCM         ! pure solids: at most one per component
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
    real(pr) :: y(NCM,NPM)                  ! mole fractions y_ij (book ch. 11 notation)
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

Los sólidos van **internamente como fases separadas, una por componente** (libro, cap. 11 §2; CAPE-OPEN). Como cada componente forma a lo sumo un sólido puro, `NSOLM` = `NCM` y no hay límite práctico. **En la salida de `apps/gc3` se agrupan en una sola línea "sólido"**, como GC3 (decisión 9.1).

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
subroutine rr_multi (NC, NFL, z, lnphi, beta, active, info, NS, lnphi_s, solid_of, beta_s, y)
  ! Minimizes Q(beta) = sum_j beta_j - sum_i z_i ln E_i, E_i = sum_j beta_j/phi_ij, beta >= 0
  ! (book ch. 11 eqs. 10-17), for composition-independent fugacity coefficients. Newton with
  ! line search (step halving if Q does not decrease) and cut so that exactly one beta
  ! becomes zero; inactive phases decoupled; reactivation of one phase at a time at the
  ! end (gradient < 0). Pure solids (eqs. 18-26): solid amounts from eq. 23, modified
  ! objective eq. 24. Output: beta, beta_s, mole fractions y_ij = z_i/(E_i phi_ij) (eq. 14).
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

- `apps/gc3`: lector de `GCTHREE.DAT` (con `gca_load_legacy` para los compuestos y el reajuste de d_c, y un lector de los datos de sólidos como el de `INDATA`), escritura de `datter.dat` con el mismo formato de líneas que GC3 1.5.3.1, salvo el espaciado: **cada punto ocupa un bloque de 6 líneas** (NF líneas de fases + 6 − NF líneas en blanco; con 5 fases, 1 línea en blanco), para que la primera fase de cada cálculo quede siempre a la misma distancia. La línea del sólido agrupado: composición = cantidades relativas de los sólidos, β = suma de sus cantidades, ln φ = ln(f_S,i/P) del sólido puro i para los componentes presentes como sólido (en su fase pura x = 1, así que es φ = f/P y coincide con el ln fᵢ/P del equilibrio) y 0 para los demás (como GC3). `GCTHREE.SAL`: salida nueva, más clara (no es clon).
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
| `flash_tp_multi` | `test/gc3` (`datter.dat`) | mismo número y tipo de fases; y ≤ 1e-7, β ≤ 1e-7, ln φ ≤ 1e-8 |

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

## 9. Decisiones (2026-11-28)

0. **Nomenclatura**: la del libro y los artículos; una variable por cantidad física (sección 0).
1. **Sólidos**: internamente una fase por sólido puro (`NSOLM` = `NCM`, sin límite práctico); en `datter.dat`, una sola línea con los sólidos agrupados (máximo 5 líneas por punto), con ln φ del sólido puro para cada componente presente como sólido y 0 para los demás. El "ln φ promedio" de los sólidos no tiene significado físico (son fases distintas, no una mezcla).
2. **Reparto de 2º orden**: portar Murray primero (reproduce GC3) y probar región de confianza después, comparando iteraciones. Diferencia entre ambos:
   - *Murray* (Gill y Murray; Murray 1972): factorización de Cholesky modificada; durante la factorización de H se suma a cada pivote lo necesario para que la matriz quede definida positiva, y se resuelve (H + E) s = −g con E diagonal elegida elemento por elemento; luego búsqueda lineal. Es una técnica específica; el libro la califica de modificación "esencialmente empírica".
   - *Región de confianza*: familia de métodos que confían en el modelo cuadrático solo dentro de un radio Δ; el paso resuelve (H + ηS) s = −g con η ≥ 0 tal que la matriz sea definida positiva y |s| ≤ Δ; Δ se ajusta según la coincidencia entre la disminución real y la predicha (Levenberg-Marquardt es un caso). Libro, cap. 9, ec. 20.
3. **Minimización de tm**: variables α = 2√W (libro) con región de confianza; se compara con `MURML(FSTAB)` en `test/gc3`.
4. **Líquido puro a P mayor** (libro §7): GC3 no lo hace. Opción apagada; a probar al final (1.2 parece mucho; candidato: un caso reactivo VL del autor en que la estabilidad no detectaba el líquido).
5. **Fases**: `NFLM` = 4 (1 vapor + 3 líquidos).
6. **Salida**: `datter.dat` con el formato de GC3 y bloques de 6 líneas por punto (sección 5); `GCTHREE.SAL` nuevo.
7. **Umbrales**: un solo criterio de inestabilidad (`tol_tpd`, ligado al ruido de ln φ) y el atajo de −0.01 para inestabilidades grandes.

### Notas sobre álgebra lineal (pregunta del autor)

- La **Cholesky modificada no es un método general para resolver sistemas lineales**: cambia la matriz y resuelve otro sistema. Sirve para obtener una dirección de descenso en una minimización, no donde hace falta la solución exacta: las derivadas de Xs (H ∂X/∂θ = b) necesitan la solución exacta.
- En la **asociación** el hessiano de Q es definido en todo el dominio (Q tiene un único punto estacionario), así que **Murray no aporta** en `OptiNewton`: el Newton con control de paso ya es seguro. Lo que sí podría convenir es la **Cholesky común** sobre −H en lugar de LU (la mitad de operaciones, sin pivoteo); con NST ≤ 4 la ganancia es chica y cambia el redondeo, así que queda para una limpieza posterior, avisada.
- **Módulo numérico común**: LU, Cholesky, Cholesky modificada, paso de región de confianza y Rachford-Rice multifásico en un módulo propio (`numerics`, o ampliando `linalg`); las rutinas privadas de `gca_model` (`LUDcmp`, `LUBksb`) migrarían más adelante (cambia el redondeo: avisar y regresión con tolerancia).

## 10. Paso 4 (hecho, 2026-11-29): `split_newton` y `flash_tp_multi`

**`split_newton`** (`src/phase_split.f90`): porte de `MURML` + `PHASN`. Variables θᵢⱼ = nᵢⱼ/zᵢ con una fase dependiente por componente (la de mayor θ), trazas (fracción molar < `eps_trace`) fuera de las variables y corregidas con los K de la evaluación anterior, fusión de dos fases cuando G no aumenta, sólidos puros como el "grupo de sólidos" de GC3 (última fase). Minimización de Murray: `chol_modified` en `linalg` (porte estructurado de `SPLIT`; `LINE` es `chol_solve`), hasta 5 pasos con la misma factorización, paso limitado a `step_max` y reducido por 3. Diferencias con GC3: solo se fusionan fases fluidas; las cantidades con que se clasifican las trazas son las del estado evaluado; el resultado es el mejor estado (GC3 imprimía el último evaluado).

Validación llamada por llamada (`make -C test/gc3 newton`, `newton_dc` con los d_c de GC3; `newton_vs_murml.f90` con los registros `SPLIT_IN`/`SPLIT_OUT` de la copia instrumentada, que vuelca `VBEST`/`GMIN` de `COMMON /OPTIM1/` con una subrutina auxiliar): **207 llamadas, todas con el mismo resultado**: mismo número de fases, ambos convergidos, G ≤ 4.3e-11 y θ ≤ 4.2e-10.

**`flash_tp_multi`** (`src/multiflash.f90`): el lazo de GC3 (estabilidad → fase nueva → `split_ss_gdem` → `split_newton` si no convergió → d de la última fase fluida), con `multiflash_options` (`glim` = 1e-16 y `newton_iter` = 10 como GC3; `gc3_constants`). Tres cambios respecto de GC3, todos motivados por sus ciclos infinitos:

1. **Prueba explícita de fase pura** (`JPUR`, tpd = −1): GC3 agrega la fase pura sin minimizar tm. Si ln(fᵢ(z)/fᵢ,puro) ≥ 0 por una fase rica en i pero no pura (agua + alcoxialcohol a 255 K: el mínimo está en x_agua = 0.987), el reparto desde el componente puro vuelve a la solución trivial, una y otra vez; y con alimentación pura la razón es exactamente 0 y la fase agregada es la alimentación. Ahora se minimiza tm desde la fase pura (`stability_test`) y la fase nueva es el mínimo; si el mínimo es la solución trivial, estable.
2. **Reintento del reparto**: si la fase agregada desaparece habiendo tm < 0, se reintenta una vez desde un estado que respeta el balance de materia (β = ½ minᵢ(β_ref y_ref,i/wᵢ) de la fase de prueba, restada de la fase de referencia; G ≈ β·tm < 0) con `split_newton` (3·`newton_iter`). Caso: H2 + PPP + C3 a 623 K y 148 atm (tm = −3.9; con los K de la fase de prueba el primer Rachford-Rice da toda la alimentación a una fase y la sustitución sucesiva vuelve a la trivial).
3. **Fases idénticas**: dos fases fluidas con la misma composición (máx |Δy| < 1e-8) se fusionan (GC3 imprimía pares con β = 1e-16).

Protección final: memoria de las composiciones de prueba (y sólidos) cuya fase desapareció y límite `max_cycles`; si se repiten, `MF_CYCLE` con el conjunto actual.

**Resultados** (`make -C test/gc3 flash`, `flash_gc3.f90`: lee `GCTHREE.DAT` y escribe `datter.dat` con las columnas de GC3, Z con Peneloux; `compara_gc3.py` contra `referencia/`): en las 32 entradas, los mismos puntos; **3 puntos con distinto número de fases**, explicados: dos de `H2O_1_DeNaph` en que GC3 imprime dos fases idénticas (β = 1e-16 y 4e-9), y uno de esterificación con MEG (330 K, 150 atm) en que el nuevo encuentra un segundo líquido con β = 1.1e-6 porque tm está entre −1e-5 y −1e-6: GC3 lo declara estable por su umbral (−1e-5), el nuevo usa −1e-10 (decisión 7). Las demás diferencias son del orden de la precisión de impresión de GC3 (`E11.4` en β, `E12.5` en ln φ, `F10.8` en x), salvo cannabinoides, ácidos grasos y ketoprofeno (d_c, hallazgo 18). **Las 6 entradas de `entradas_ciclo/` terminan, todas con `info` = 0.** Tiempo: 0.03–0.8 s por entrada.

Pendiente: un criterio de aceptación que tenga en cuenta la precisión de impresión de `datter.dat` (para incluir `flash`, `split`, `stab` y `newton` en `make pruebas`); `apps/gc3` con el formato completo de GC3 (paso 5).

## 10b. Paso 5 (hecho, 2026-11-29): `apps/gc3` y la regresión

**`apps/gc3`** (`gc3.exe`; `make gc3` desde la raíz): lee `GCTHREE.DAT` como GC3 (modelo 1, GCA; bloque de sólidos; puntos z, T, P) y escribe `datter.dat` con los formatos de línea de GC3 1.5.3.1 (Z con Peneloux, P, T, β, H, x, número de punto, ln φ), en bloques de 6 líneas por punto; los sólidos agrupados en una línea. Etiquetas: −1 vapor, +1 líquido, 0 fluido (isoterma supercrítica), **2 sólido** (GC3: el tipo de la raíz de menor G, y 0 para el sólido). `GCTHREE.SAL`: eco de la entrada (parámetros de la GCA, sólidos) y, por punto, alimentación, resultado (fases, `info`, pruebas de estabilidad) y tabla de fases; resumen final con los códigos de salida. Opción `-gc3`: constantes de GC3 (fusión, Peneloux, conversión de Passut-Danner) para reproducirlo; por defecto, las precisas (H difiere ~20–50 J/mol de GC3 por el factor de BTU/lb: 2.326 exacto contra 2.3238).

**Entalpía** (nuevo): `src/ideal_gas.f90` (Passut-Danner, separado del modelo residual, con los coeficientes `CpCoef` de la entrada) y `src/enthalpy.f90` (`fluid_enthalpy`: H = Σ yᵢ Hᵢᵍⁱ − RT² Σ yᵢ ∂ln φᵢ/∂T; `solid_enthalpy`: H del líquido puro menos ΔH_fus y los términos de ΔCp, como GC3, sin el término de Δv). Sin coeficientes de Cp en la entrada no se calculan entalpías (H = 0; GC3 dejaba en el sólido solo los términos de fusión).

**Regresión** (`make -C test/gc3 nuevo`, en `make pruebas`): `apps/gc3 -gc3` en las 32 entradas contra `referencia/` con `compara_gc3.py --strict`: cada valor impreso igual al de GC3 a una unidad de su último dígito, con pisos por la convergencia de GC3 (x ≤ 1e-6: el reparto converge a `GLIM` = 1e-16 sobre la suma de cuadrados de zᵢ(μᵢⱼ − μᵢ,M), ~1e-8 en general y ~1e-7 en fases chicas o casi críticas; H ≤ máx(1e-3, 1e-6·|H|), coherente; ln φ ≤ 1e-8 absoluto), mismo número de fases, salvo `test/gc3/excepciones.txt` (las dos entradas del hallazgo 18 y los 3 puntos explicados en §10). **Las 32 pasan.** `make -C test/gc3 ciclo` (en `make pruebas`): las 6 entradas de `entradas_ciclo/` terminan con todos los puntos estables. `flash_gc3.f90` (paso 4) se eliminó: lo reemplaza `apps/gc3`.

No reproducido de GC3: `Compres.dat` y la salida por pantalla.

## 10c. Barrido de robustez (hecho, 2026-11-29)

`test/barrido/barrido.f90`: para cada sistema de `test/gc3` (32 entradas y 6 de ciclo), hasta 3 alimentaciones de la entrada, grilla de T (Tmin − 20 a Tmax + 20 K, o ±40 K) y P (logarítmica, Pmin/3 a 3·Pmax); por defecto 12 × 12. Verificaciones independientes de la implementación del flash: `info` = `MF_OK`; balance de materia ≤ 1e-10 y β ≥ 0; igualdad de fugacidades con ln φ recalculado por `lnphi_TP` (tolerancia máx(1e-6, 1e-8/zᵢ): la convergencia del reparto es sobre zᵢ·Δμᵢ); estabilidad sin `stability_test` (tpd ≥ −1e-7 en los componentes puros presentes, la alimentación y 100 composiciones aleatorias con semilla fija; los componentes ausentes conservan su traza; ningún sólido ausente con ln φ_s < ln f − 1e-7); G ≤ 1e-10. Las fallas se escriben en `build/<sistema>_fallas.txt` con la composición de la alimentación, el componente y la fase del mayor error de fugacidad y la composición del tpd mínimo.

Primera pasada: 2075 flashes de prueba, 4 sistemas con fallas; después de cada arreglo, el barrido completo. **Resultado final: 11376 flashes, 0 fallas.** Arreglos (en orden):

1. **Trazas en `split_newton`**: no son variables y el criterio de convergencia (gradiente con factor zᵢ) no las ve; quedaban con la fugacidad errada hasta 1.7e-3 (tripalmitina en la fase rica en H2). Ahora, al final, sustitución sucesiva solo de las trazas con los ln φ actuales hasta que no cambien.
2. **Límite de fases de GC3** (4 contando el grupo de sólidos): ahora `NFLM` = 4 fases fluidas más los sólidos.
3. **Fases muertas**: una fase agregada con β = 1e-16 que el reparto no mueve quedaba (la norma ignora cantidades < 1e-15) y se acumulaban hasta `NFLM`; ahora β < 1e-12 es una fase desaparecida.
4. **Componentes ausentes de la alimentación** (z = 0, reemplazado por 1e-20): su fase pura de prueba encontraba la sobresaturación de esa traza artificial (solubilidad de un compuesto pesado en el vapor ~1e-21) y proponía una fase con β ~ 1e-21, una y otra vez; ahora no se usan como fase de prueba (`NOTRY` de GC3).
5. **Hallazgo 21** (umbrales absolutos en la GCA): ln φ errado con moles totales minúsculos (las fases de prueba sin normalizar).
6. **Sólidos ya presentes**: la prueba de sólidos los volvía a proponer porque la diferencia de fugacidad que deja la convergencia del reparto (~1e-8) supera `tol_tpd`; ahora solo se prueban los sólidos ausentes.
7. **Avance del reparto juzgado por G**, no por el número de fases: en un ELLV binario el reparto con la fase nueva elimina otra (líquido-líquido reemplaza a vapor-líquido) y el código lo tomaba como "la fase agregada desapareció".
8. **Fase donante del reintento**: la que permite la mayor cantidad inicial de la fase nueva (no la última).
9. **Estabilidad** (dos mejoras al filtrado de GC3, opciones `reinit_pure_trials` y `multistart` de `trial_state`, activadas en el flash y desactivadas para las comparaciones con `PURE`): (a) las fases de prueba puras se reinician desde el equilibrio actual también en estados multifásicos (GC3 solo con una fase: se perdía un líquido rico en CBD junto a su sólido); (b) si la minimización desde la mejor fase de prueba termina en la solución trivial, se minimiza también desde cada fase pura y desde el vapor ideal (se perdía una fase de CO2 cercana a otra, a 300.66 K y 66 atm, ni filtrada ni casi crítica para `ONEDIR`).

Regresión estricta contra GC3 y entradas de ciclo: sin cambios después de estos arreglos.

**Ampliación (2026-11-29)**: sistemas del autor en `test/barrido/sistemas/` (origen en `test/barrido/origen_sistemas.txt`): EtOH + ácido acético + acetato de etilo + agua (GCA 1996 y parámetros nuevos) y 1-hexanol + ácido acético + acetato de hexilo + agua, con equilibrio líquido-líquido cerca del punto crítico (plait point); propano + ácido acético + MEG + agua + acetatos de MEG a 473 K. Con GC3 viejo y `apps/gc3 -gc3`, mismo número de fases en todos los puntos de sus entradas (en el de acetatos de MEG difieren 4 puntos, 261–291 atm, en β y x, donde la β de GC3 no es monótona y la nueva sí: **verificado que GC3 no está convergido** — con las composiciones que imprime, ln yᵢ + ln φᵢ difiere entre sus dos fases en 1.6e-3 a 2.5e-3, contra ~1e-7 en las del nuevo, y la G del nuevo, con β por balance de materia, es menor en los cuatro puntos; `MURML` corta a 10 iteraciones). Modo **camino** del barrido (5.º argumento `nsub`: la poligonal de los puntos de la entrada) y grillas finas en el plano ternario de los primeros bloques (ácido + éster + agua, 60 × 60): 9832 flashes sin fallas, distancia mínima entre las dos fases líquidas 0.012 (el paso de la grilla). Dos arreglos más: (10) `lnphi_TP` evalúa con la composición normalizada (hallazgo 21, segunda parte: W ~ 1e-300 en la minimización de tm); (11) `flash_tp_multi` rechaza una alimentación con cantidades negativas (`MF_BAD_INPUT`). **Barrido completo final: 42 sistemas, 12816 flashes, 0 fallas.**

## 11. Memoria y extrapolación por sensibilidad (diseño, 2026-11-29)

Requisito del autor (CLAUDE.md). Diseño para el flash multifásico (y después `flash_beta`):

- `type flash_memory` (dimensiones fijas, `inout`, uno por corriente, unidad o hilo; sin estado de módulo): `valid`; T, P, z de la última solución; el conjunto de fases (`phase_set`); por fase, V y sus derivadas (∂V/∂nᵢ, ∂V/∂T, ∂V/∂P); la sensibilidad de la solución respecto de T, P y z; contadores.
- Modos (`multiflash_options%memory_mode`): 0 siempre resolver; 1 la extrapolación solo como inicialización (por defecto en CAPE-OPEN); 2 devolver la extrapolación si el cambio es pequeño. Criterio del modo 2: (a) umbral sobre el cambio de T, P y z, o (b) verificación del residuo (una evaluación por fase); (b) por defecto.
- Sensibilidad: en la solución, el gradiente de G en θ es nulo; derivando respecto de un parámetro p (T, P, zₖ), H·dθ/dp = −∂g/∂p, con el hessiano de `split_newton` ya armado en la solución (factorizarlo una vez) y ∂g/∂p de ∂ln φ/∂T, ∂ln φ/∂P (que `lnphi_TP` ya calcula) y de la dependencia explícita de g en z. Con la cantidad de fases fija (en modo 2 se saltea la estabilidad; con un cambio grande se inicializa con la extrapolación y se hace la estabilidad).
- Volumen: con los V guardados y sus derivadas, cada fase arranca `Z_TP` con estimación (iGues > 0), entre llamadas y dentro de las iteraciones (también en `tpd_minimize`). Asociación: extrapolar Xs (módulo `association`).

### Implementación, modo 1 (2026-12-01)

- `multiflash_memory` en `multiphase_types` (no guarda todavía V ni la sensibilidad); `flash_tp_multi` envoltorio de `flash_tp_multi_core`. Detalle y resultados en CLAUDE.md ("Memoria del flash multifásico, modo 1").
- Resultado del barrido: el arranque desde la memoria siempre converge al mismo conjunto de fases, pero la ganancia es de 21 %: la prueba de estabilidad de confirmación domina el costo (en un punto estable todas las minimizaciones de tm terminan en la solución trivial y corren los arranques múltiples y `ONEDIR`). Opciones: (1) abaratar esa prueba usando la memoria (p. ej. arranques múltiples y `ONEDIR` solo si el conjunto de fases cambió o si la prueba desde las fases de prueba guardadas no es concluyente); (2) modo 2 con la sensibilidad del reparto, sin prueba de estabilidad para cambios chicos (criterio (b): residuo y, para no perder la aparición de una fase, tpd de las fases de prueba guardadas en sus mínimos anteriores).
- Hallazgo 22 (CLAUDE.md): `MF_OK` con reparto no convergido; corregido con `dmu_norm` y `MF_NO_CONV`.
### Implementación, modo 2 (2026-12-01)

- Sensibilidad (`split_sensitivity`) en las variables ln nᵢⱼ de todas las fases (no en θ de `PHASN`: el sistema lineal se arma con Φ = n ∂ln φ/∂n de `lnphi_TP`, sin depender del hessiano de `split_newton`, que trabaja con fase dependiente por componente).
- Extrapolación (`try_extrapolation`) en ln z y con balance de materia exacto (fase dependiente por componente); criterio 2 con residuo de μ y tpd de las fases de prueba guardadas. Resultados en CLAUDE.md ("Memoria del flash multifásico, modo 2").
- La aparición de una fase solo se detecta por el tpd de las fases de prueba guardadas (las de la última prueba de estabilidad, después de su filtrado): una fase que aparece lejos de ellas no se ve hasta que la extrapolación se rechaza por otro motivo o se resuelve un flash (modo 1). En la prueba de perturbaciones (15012) no cambió el número de fases en ningún caso aceptado.
### Niveles del reparto en GC3 (aclaración)

- `PITON`: Rachford-Rice multifásico, minimización de Q(β) **con φ constantes** (paso interno).
- `DSUB`: **sustitución sucesiva** (lazo externo): φ de las fases actuales (`NTOPI`) → K → `PITON` → nuevas composiciones → …; cada 5 pasos extrapola con las últimas diferencias (GDEM) para acelerar. Converge linealmente.
- `MURML` + `PHASN`: **minimización de G de 2º orden**: `PHASN` da G, gradiente y hessiano (con la variación de φ con la composición, n ∂ln φ/∂n); `MURML` hace el Newton con la modificación de Murray. Converge cuadráticamente.
