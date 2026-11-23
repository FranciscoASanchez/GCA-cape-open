# TPfractionFlash: análisis y diseño del porte

Fecha: 2026-11-23. Fuentes: `~/Dropbox/Fortran/TPfractionFlash/src/TPF-v0.5.3.f90` (con `thermopack-v0.4.1`, `GCA-v1.14.0.0`), y el intento de modularización en `~/Dropbox/Fortran/RayleighDistillation/src/` (`tpfClass-v0.1.2.f90`, `rayleighDist-v0.0.6.f90`, sobre `TPF-v0.5.0`).

---

## 1. Qué resuelve

Flash L-V con fracción vaporizada β especificada (β = 0: burbuja; β = 1: rocío; intermedias) y **T o P especificada** (`calc_type`: `'P'` = P dada, se busca T; `'T'` = T dada, se busca P). Admite componentes **gaseosos permanentes** (solo en el vapor, K → ∞) y **pesados no volátiles** (solo en el líquido, K → 0), y componentes **en traza** (cantidad 0 en la alimentación).

## 2. Estructura

| Rutina | Función |
|---|---|
| programa `fractionFlash` | Lee `input.txt` (nombre, `model NC`, parámetros del modelo vía `ReadParameters`, gases, pesados) y luego una línea por cálculo `n(1..NC) T P β calc_type`, hasta error de lectura o T, P, Σn ≤ 0. Escribe `output.<nombre>.txt`, `thermoOut.<nombre>.txt`, `log.txt` y `fort.151` (tabla con tabuladores). Solo procesa el primer bloque del archivo. |
| `flash` | Newton en ξ = (ln K₁…ln K_{NC}, ln T o ln P) con control de paso. |
| `Func` | Residuos y jacobiano: llama a `THERMO` para el líquido y el vapor (ln φ, n·∂ln φ/∂n, ∂ln φ/∂T, ∂ln φ/∂P). |
| `initialization` | K de Wilson + 4 pasos de sustitución sucesiva con corrección de P o T. |
| `molar_fractions` | x, y a partir de K, β, z (con los casos gas/pesado/traza). |
| `sensitivity_vector` | dξ/dS para métodos de continuación (usado por la destilación de Rayleigh). |
| `writeResuls`, `writeLog` | Salida. |

## 3. Algoritmo

### 3.1 Ecuaciones

Para cada componente i que se distribuye: Fᵢ = ln Kᵢ + ln φᵢⱽ − ln φᵢᴸ = 0; y F_{NDim} = Σ(yᵢ − xᵢ) = 0, con xᵢ = zᵢ/(1 − β + βKᵢ), yᵢ = Kᵢ xᵢ. Variables: ξᵢ = ln Kᵢ y ξ_{NDim} = ln T (si P está especificada) o ln P (si T lo está).

### 3.2 Jacobiano

J(i,j) = n·∂ln φᵢⱽ/∂nⱼ · ∂yⱼ/∂ξⱼ − n·∂ln φᵢᴸ/∂nⱼ · ∂xⱼ/∂ξⱼ + δᵢⱼ, con ∂xⱼ/∂ξⱼ = −yⱼβ/denⱼ, ∂yⱼ/∂ξⱼ = yⱼ + Kⱼ ∂xⱼ/∂ξⱼ. Última columna: (∂ln φⱽ/∂P − ∂ln φᴸ/∂P)·P o (∂ln φⱽ/∂T − ∂ln φᴸ/∂T)·T. Última fila: ∂yⱼ/∂ξⱼ − ∂xⱼ/∂ξⱼ.

**Observación**: usa n·∂ln φ/∂n como si fuera ∂ln φ/∂xⱼ, lo que vale si Σw = 1. Durante las iteraciones Σx y Σy difieren de 1 (solo convergen a 1 en la solución), así que el jacobiano es aproximado: ∂ln φᵢ/∂wⱼ = (n·∂ln φᵢ/∂nⱼ)/Σw. Converge igual (cuasi-Newton), pero el jacobiano exacto es igual de barato.

### 3.3 Control de paso

- Paso máximo en ξ_{NDim}: 0.25 (en ln T o ln P).
- Anti-oscilación: si ‖αΔξ + α_ant Δξ_ant‖/‖F‖ < 0.1, α se reduce a la mitad.
- Búsqueda lineal: se acepta si no hubo error termodinámico y ‖F_nuevo‖ < 10‖F‖; si no, α ← α/√10 (hasta 10 veces); si sigue fallando, error.
- Componentes en traza: Kᵢ = exp(ln φᵢᴸ − ln φᵢⱽ) en cada paso (fuera del Newton), Fᵢ = 0.
- ln φ acotado a 308.
- Estimación de Z para el solver: `guess = 0` (sin estimación) las primeras 5 iteraciones o hasta ‖F‖ < 1, luego `guess = 2` (Z anterior); con T especificada, Z_L se escala con P/P_ant.
- Convergencia: ‖F‖₂ < 1e-8; máximo 50 iteraciones.

### 3.4 Inicialización

K de Wilson con Tc, Pc, ω del modelo. Si T > máx(Tc): con T especificada **termina el programa** (`stop`); con P especificada, T = 0.9·máx(Tc). Con P especificada se elige un componente de referencia (el de mayor zᵢ, u otro si es supercrítico) y se usa ln K_ref = A + B/T con B = −T²(∂ln φᴸ/∂T − ∂ln φⱽ/∂T). Luego 4 pasos de sustitución sucesiva: K = φᴸ/φⱽ, x e y, y corrección de P (P ← P·Σy/Σx) o de T (vía ln K_ref).

### 3.5 Error termodinámico

`error_thermo` si **ambas** fases fallan (`outCond` ≠ 1) **o** |Z_V − Z_L| < 1e-6 (solución trivial). La condición es `(A .and. B) .or. C`, aunque el comentario dice "error en cualquier fase".

## 4. Problemas detectados

1. **No se informa la falta de convergencia**: si se agotan las 50 iteraciones sin llegar a ‖F‖ < 1e-8, el punto se escribe como si hubiera convergido.
2. **`initialization` devuelve `error_init`, pero `flash` lo ignora.**
3. **`stop` dentro de la inicialización** (T > máx(Tc) con T especificada): termina todo el programa en lugar de marcar el punto.
4. Jacobiano aproximado (3.2) mientras Σw ≠ 1.
5. Precedencia de la condición de error (3.5): probablemente se quería "cualquier fase" o es intencional; a decidir.
6. Gases/pesados reducen la dimensión del sistema solo si están al **final** de la lista; en el medio se resuelven con filas de identidad (funciona, pero es asimétrico).
7. K de los gases: 6.02e23 en la inicialización y 1e100 en el flash.
8. `norm(..., 'i')` usa `maxval(v)` en lugar de `maxval(abs(v))` (no se usa).
9. **Sensibilidad (`sensitivity_vector`)**: las columnas de composición son derivadas respecto de **ln zⱼ** (el factor `/z(j)` está comentado: zⱼ·∂F/∂zⱼ), pero `tpfClass` extrapola con Δzⱼ (no Δln zⱼ). Si es así, la extrapolación de la destilación de Rayleigh está escalada por zⱼ. A verificar.
10. **Reajuste de d_c en la lectura**: el `PARMOL` viejo reajusta d_c para reproducir Psat a Tsat cuando Tsat > 0.1 (o ω > 0). El lector nuevo (`gca_read`, formato de `gcaeosv.f90`) no lo hace, y además el formato de entrada de TPF/GC3 tiene una línea `nUnit` y una línea extra por compuesto (M, Peneloux, Passut-Danner). **Para reproducir TPF hace falta un lector con ese formato y el reajuste de d_c** (que en el `CLAUDE.md` figuraba como "opción futura": es práctica actual).
11. Errores de los casos del barrido (`docs/tpf_barrido.md`): violación de segmento en `GasNatural.txt` y `HF + H2O.txt` (a investigar al portar).

## 5. Qué se conserva

| Elemento | Decisión |
|---|---|
| Variables ξ = (ln K, ln T o ln P) y ecuaciones | Sí |
| Newton con jacobiano analítico | Sí, con el jacobiano exacto (∂ln φ/∂w = n·∂ln φ/∂n / Σw) |
| Paso máximo en ln T/ln P, anti-oscilación, búsqueda lineal | Sí (revisar valores con la regresión) |
| Inicialización (Wilson + sustitución sucesiva con corrección de P o T) | Sí, sin `stop`; error devuelto |
| Gases, pesados y trazas | Sí; tratamiento simétrico (sin depender de la posición en la lista) |
| `guess` 0/2 manual | No: la estimación de Z es siempre la del paso anterior (el solver nuevo tiene respaldo robusto) |
| Sensibilidad dξ/dS | Sí, como salida opcional, documentada (derivadas respecto de ln zⱼ, ln T o ln P y β, como en `tpfClass`) |
| E/S dentro del algoritmo | No: el algoritmo devuelve resultados y un código; la lectura, la salida y el registro de iteraciones quedan en el programa |
| `tpfClass` (orientado a objetos) | No en el núcleo; su idea (estado del flash + extrapolación) se recupera con un tipo contenedor y rutinas F90 |

## 6. Diseño propuesto

### 6.1 Módulo `flash_lv` (F90, agnóstico)

```fortran
subroutine flash_beta (model, NC, spec, T, P, z, beta, gas, heavy, K, x, y, Z, info, ws, sens, nIter)
  ! spec = 'T' (T dada, se busca P) o 'P' (P dada, se busca T); T, P inout (estimación/resultado)
  ! z(NC): alimentación; gas, heavy: lógicos (opcionales); K inout (estimación si info_in lo indica)
  ! x, y: composiciones; Z(2): Z vapor y líquido; info: 0 ok, >0 error (no converge, trivial, inicialización...)
  ! ws(2): áreas de trabajo (vapor, líquido) de quien llama (opcional): continuación de Xs entre iteraciones
  ! sens(NC+1, NC+2): dξ/dS (opcional)
```

- ln φ de cada fase con `lnphi_TP(..., iTyp = -1 / +1, iGues = 1)` y la Z de la iteración anterior; cada fase con su área de trabajo (la etapa V y la continuación de Xs se aprovechan entre iteraciones).
- Datos críticos para Wilson: despachador nuevo `thermo_critical(model, NC, Tc, Pc, omega)`.
- Sin E/S; el registro de iteraciones, si hace falta, con una unidad opcional.

### 6.2 Programa `tpf` (consumidor)

- Lee el **mismo formato de entrada** que TPF (para usar las entradas existentes y la regresión de `test/tpf/`).
- Lector GCA con el formato de TPF/GC3 (`nUnit`, línea extra por compuesto con M y coeficientes de Passut-Danner, que luego sirven para el gas ideal) y **reajuste de d_c** a (Tsat, Psat), que requiere un cálculo de presión de saturación de compuesto puro sobre `lnphi_TP` (de paso, primera rutina de saturación agnóstica).
- Misma salida (`output.<nombre>.txt`) para comparar con la referencia.

### 6.3 Orden

1. `thermo_critical` y el lector GCA con formato TPF/GC3, con presión de saturación y reajuste de d_c; validar los d_c contra los de `thermoOut` de TPF.
2. `flash_lv` y el programa `tpf`; regresión contra `test/tpf/referencia` (tolerancia a definir: TPF converge a ‖F‖ < 1e-8 y `ZMAX` tiene su propia tolerancia).
3. Sensibilidad y comparación de rendimiento.

## 7. Preguntas

1. Condición de error (4.5): ¿"ambas fases fallan" o "cualquiera"?
2. ¿Se mantiene el reajuste de d_c como comportamiento por defecto cuando la entrada trae Tsat > 0 (compatibilidad), o pasa a ser una opción explícita?
3. ¿La sensibilidad (4.9) se usa hoy en algún cálculo vigente además de la destilación de Rayleigh?
