# Solver de volumen: análisis de ZMAX, CEOS, VCALC y Topliss y col. (1988), y plan

Fecha: 2026-11-22. Fuentes revisadas:

- `ZMAX` en `GC3/src/GCA-v1.13.6.2.f90` (líneas 2361–3242), incluido el bloque comentado con la versión con `goto` (líneas 3055–3229).
- `ZMAX` original en F77: `~/Dropbox/Fortran/GCA-v1.0.0-2.for` (líneas 902–1164).
- `CUBIC` y `third_Order_Newton` en `CEOS-0.3.5.0.f90`.
- `VCALC` en `thermopack-v0.4.1.f90` (solver genérico de los modelos 4–7).
- R. J. Topliss, D. Dimitrelis, J. M. Prausnitz, *Computational aspects of a non-cubic equation of state for phase-equilibrium calculations. Effect of density-dependent mixing rules*, Comput. Chem. Eng. 12 (1988) 483–489.

Notación: ρ densidad molar, η = b/V (fracción de empaquetamiento en la GCA: b = π/6 Σ nᵢ dᵢ³, polo en η = 1), g = P(ρ) − Pˢ.

---

## 1. Resumen

- `ZMAX` es un Newton en ρ con un "modo búsqueda" previo que intenta asegurar que se converge a la raíz del tipo pedido. Su lógica útil se puede resumir en cinco ideas: (i) estimaciones iniciales físicas (virial para el gas, Rackett para el líquido); (ii) exigir dP/dρ > 0 en la raíz aceptada; (iii) para el líquido, marchar en ρ hasta encerrar la raíz por cambio de signo y luego secante + Newton; (iv) detectar que la fase pedida no existe (residuo grande o dP/dρ < 0 al terminar, o la iteración líquida que se va hacia el volumen del gas); (v) si la fase pedida no existe, devolver la otra raíz marcada con `IC = −1`.
- Topliss y col. formalizan lo mismo de forma rigurosa: clasifican la isoterma P(ρ) (tipos A, B, C) encontrando la inflexión y los extremos, deciden si la raíz pedida existe comparando con P en el extremo, y recién entonces resuelven P(ρ) = Pˢ en un intervalo donde P es monótona. **Dos de sus tres etapas usan d²P/dρ², que requiere ArV3.**
- Propuesta: un solver en η con (a) un camino rápido (Halley/Chebyshev de 3er orden salvaguardado con intervalo) cuando hay una buena estimación, y (b) un camino robusto tipo Topliss cuando no la hay o el rápido falla. Etiqueta de fase por el signo de d²P/dρ² (o, equivalente, posición respecto de la inflección de P(ρ)), con las salvedades de la sección 6.

---

## 2. ZMAX: lógica completa

### 2.1 Interfaz

`ZMAX(Z, iTyp, T, P, XN, iGues, NC, NG, NST, IC)`; `Z(1)` es el Z del vapor, `Z(2)` el del líquido.

| `iTyp` | `iGues` | Qué hace |
|---|---|---|
| −1 | cualquiera | Vapor. Si no hay raíz de vapor, calcula el líquido y lo devuelve en `Z(1)` con `IC = −1`. |
| 1 | 0 ó 1 | Vapor y líquido (en ese orden). |
| 1 | 2 | Solo líquido, con la búsqueda robusta del líquido (marcha + secante). |
| 1 | ≥ 3 (o < 0) | Solo líquido, Newton directo desde el Z dado (modo rápido). |
| 0 | (se fuerza 0) | Vapor y líquido, y `IC` indica cuál tiene menor G (−1 vapor, 1 líquido). |

`iGues` codifica el compromiso robustez/eficiencia: 0 = todo automático; 1 = el usuario da un buen Z (para `iTyp = −1` se conserva `Z(1)`; para `iTyp = 1` se conserva `Z(2)`); 2 = líquido con búsqueda robusta; ≥ 3 = solo Newton. Con `iGues ≥ 2` además se omite el diagnóstico final de "fase inexistente" (2.5).

`IC` = 1 fase correcta, −1 fase incorrecta (o, con `iTyp = 0`, la de menor G).

Efectos laterales: deja en `COMMON` (`/ZZZ/`, `/ZZZAs/`, `/GrupAs3/`, `/GrupAs5/`, `/EXTREM/`, `/itervolumen/`) momentos del término atractivo, `E`, `PREP`, `DPDV`, `Xs`, `dXs_dV`, el Hessiano de la asociación factorizado, etc., para que `GCEOS` calcule ln φ sin recalcular. En el código nuevo esto no hace falta (`gca_Ar` recalcula todo) y no se debe reproducir.

### 2.2 Cantidades independientes del volumen

Fracciones molares, θ de grupos, λ₁, λ₂, λ₃ (con d(T) ya calculado por `PARAGC`), s_m de sitios. Para NST = 2 con asociación cruzada pura determina cuál sitio es mayoritario (para la solución analítica).

### 2.3 Estimaciones iniciales

- **Vapor** (1.13.6.2; en F77 era Z = 1): con B de `GCAvirial`,
  - si B > 0 o P < −RT/(4B) (hay raíz real de Z = 1 + B/v): Z = 1 + 2BP/(RT + √(RT² + 4RTBP)) (forma numéricamente estable de la raíz de Z² − Z − BP/RT = 0);
  - si no, y BP/RT > −0.9: Z = 1 + BP/RT;
  - si no: Z = 1.
- **Líquido**: Rackett con Z_RA = 0.29 y Tc, Pc propios del modelo: vᵢ = 0.29·R·Tcᵢ/Pcᵢ · 0.29^((1 − Tr)^0.2857), con Tr = 1 si T > 0.99 Tcᵢ; v = Σ xᵢ vᵢ **solo sobre xᵢ ≥ 0.01** (sin renormalizar: subestima v si hay trazas).
- **Corrección por empaquetamiento** (1.13.6.2): si η inicial > 0.9999999, vapor: ρ = P/(RT + P·b) (gas ideal + covolumen); líquido: η = 0.7.
- **Asociación** (caso general): 3 pasos de sustitución directa para Xs.

### 2.4 Iteración

Variable: ρ (molar). En cada evaluación: término atractivo (momentos H2, H4, H5, H6, H7, H15), repulsivo, asociativo (analítico para 1A y para 2 sitios con asociación cruzada; general con `OptiNewton`, inicializado por **continuación** Xs ← Xs + dXs/dV·ΔV, acotado a (0, 1]). Resultado: g = P(ρ) − Pˢ y g′ = dP/dρ = RT(1 + F_VV/ρ²).

Control (por orden de prioridad):

1. **Inestabilidad mecánica tras un paso** (g′ ≤ 0 y no es la primera iteración): retrocede medio paso (ρ ← ρ − Δρ/2).
2. **Modo búsqueda** (`NHelp ≤ 1`, todavía no se encerró la raíz):
   - **Líquido** (solo si 0 ≤ `iGues` ≤ 2):
     - si hubo un paso de búsqueda previo y g·g_old < 0 (cambio de signo): **secante** entre los dos últimos ρ y pasa a modo Newton;
     - si g > g_old con g′ < 0 (se bajó ρ y P sigue subiendo: se cruzó el mínimo de P(ρ), la espinodal líquida, sin cambio de signo): **no hay raíz líquida**, termina;
     - si `iGues = 0` y g ≥ 0: predice el destino de Newton ρ_N = ρ − g/g′; si Z(ρ_N) > Z_vapor (la iteración líquida se va hacia el volumen del gas): **no hay raíz líquida**, termina;
     - si |g|/g′ < ε: convergió;
     - si |g| > 1 atm: **marcha** ρ ← ρ(1 − 0.04·sign g) (baja ρ si P es demasiado alta, la sube si es baja) y vuelve a evaluar sin contar iteración;
     - si no, pasa a Newton.
   - **Vapor**, solo si g′ ≤ 0 (posible únicamente en la primera evaluación, es decir, la estimación inicial cayó en la zona inestable): si el destino de Newton es ρ < 0 termina; si no, ρ ← 0.9ρ (hasta 25 veces) para alcanzar la rama estable del gas.
3. **Newton** limitado: Δρ = −g/g′, con |Δρ| ≤ 5 % de ρ (líquido) o 20 % (vapor).
4. **Fin**: |Δρ| < 10⁻¹⁶ (absoluto, en mol/cm³) o más de 20 iteraciones (error 100 + iCyc).

### 2.5 Diagnóstico de fase inexistente (`iGues ≤ 1`)

- Si 1000·|g| > P → `IEXT(iCyc) = 1` (la iteración quedó estancada en un extremo de P(ρ) sin alcanzar Pˢ).
- Si g′ < 0 o `IEXT = 1` → error 99 (vapor) o 199 (líquido).

### 2.6 Secuencia y resultado

- `iTyp = 1`: calcula vapor y luego líquido. Si el líquido falla, `Z(2) = Z(1)` e `IC = −1`. Si ambos convergen al mismo Z (|ΔZ| ≤ 10⁻¹⁰) se marca el líquido como inexistente (199).
- `iTyp = −1`: si el vapor falla, calcula el líquido, lo devuelve en `Z(1)` y `IC = −1`.
- `iTyp = 0`: si hay dos raíces distintas, compara Gʳ/RT = Aʳ/(nRT) + Z − 1 − ln Z (con atractivo, asociativo y repulsivo) e `IC = −1` si el vapor tiene menor G.

### 2.7 Diferencias entre F77 y 1.13.6.2 (y problemas detectados)

| Punto | F77 | 1.13.6.2 | Comentario |
|---|---|---|---|
| Estimación del vapor | Z = 1 | virial | mejora |
| Marcha del líquido | siempre 4 % hasta cambio de signo | solo si \|g\| > 1 atm; si no, Newton | **cambio de comportamiento** introducido al quitar los `goto`; con \|g\| ≤ 1 atm y g′ < 0 en la primera iteración, Newton puede ir en la dirección equivocada |
| Test de convergencia en búsqueda | no | \|g\|/g′ < ε | agregado |
| Código de error por máximo de iteraciones | 100·iCyc | 100 + iCyc | cambio de semántica (101/102 vs 100/200) |
| Gʳ para `iTyp = 0` | `HELP2/HELP4` (doble normalización) y `(P/Z/RT)**2` en Y | corregido | errores del F77 |
| Retroceso con g′ < 0 | no guarda ρ_old | guarda ρ_old | — |

Riesgos en ambas versiones:

- La marcha de 4 % hacia densidades altas no controla el polo η = 1: desde η ≈ 0.97 un paso de 4 % lo cruza (Y < 0).
- La marcha del líquido no tiene límite de pasos (el vapor sí: 25).
- Tolerancia absoluta en ρ (10⁻¹⁶ mol/cm³): depende de unidades; en gas a baja presión equivale a una tolerancia relativa mucho más laxa que en líquido.
- Estimación del líquido que ignora trazas (xᵢ < 0.01) sin renormalizar.

---

## 3. CEOS (SRK/PR): `CUBIC` + `third_Order_Newton`

- Resuelve el polinomio cúbico F(Z) (más la contribución asociativa, si la hay) con un método de 3er orden de tipo **Chebyshev**: ΔZ = (F/F′)·(1 + c), c = (F/F′)·(½F″/F′), con c recortado (c < −0.5 → −0.5; |c| > 1 → 0, es decir, Newton). Referencia citada en el código: Michelsen & Mollerup, *Thermodynamic Models: Fundamentals & Computational Aspects*, 2ª ed., pp. 93–94.
- Salvaguarda Z > B reduciendo el paso por √10.
- Tras 20 iteraciones sin converger: barrido logarítmico de F en (B, 2), elige el intervalo con cambio de signo más cercano a Z₀ y hace 3 bisecciones.
- **Etiqueta**: en la raíz convergida, el signo de F″(Z): F″ < 0 → líquido, F″ > 0 → vapor. Para un cúbico con tres raíces reales, F″ = 0 en el promedio de las raíces, así que la menor (líquido) tiene F″ < 0 y la mayor (vapor) F″ > 0. Con una sola raíz, compara la raíz con el punto de inflexión del polinomio, Z = X₂/3, que **depende de Pˢ**; no es una propiedad de la isoterma.
- Si se encontró la "otra" fase (`mTyp·F″ ≥ 0`): sin asociación, deflación del cúbico para obtener las otras raíces; con asociación, segunda resolución desde otro Z₀. Con `mTyp = 0` compara G de ambas.

## 4. VCALC (thermopack, modelos 4–7)

- Variable ζ = b/v ∈ (0, 1). Estimación: líquido ζ = 0.5; vapor ζ = min(0.5, bP/RT). Newton en ζ con paso recortado a ±0.1, intervalo [ζ_min, ζ_max] actualizado por el signo de P − Pˢ (con un factor 1.05 que lo afloja), amortiguación de oscilaciones, y barrido + bisección tras 30 iteraciones. `ITYP = 0`: resuelve vapor y líquido y compara un G aproximado.
- **No verifica dP/dρ > 0 ni la existencia de la raíz pedida**: si se pide líquido y solo existe el vapor, converge al vapor y devuelve `IC = 1` igual. Es el esquema "a la Michelsen" pero sin clasificación.

---

## 5. Topliss, Dimitrelis y Prausnitz (1988)

### 5.1 Supuestos

P(0) = 0, (dP/dρ)₀ = RT (límite de gas ideal), y **dP/dρ tiene a lo sumo un mínimo y ningún máximo** en (0, ρ_lim). Con eso, P(ρ) es de uno de tres tipos:

- **A**: con un máximo y un mínimo (lazo de van der Waals): hasta tres raíces.
- **B**: monótona con una inflexión (dP/dρ > 0 en su mínimo).
- **C**: monótona sin inflexión: (d²P/dρ²)₀ > 0, es decir, T por encima de la temperatura de Boyle de esa composición (B₂ > 0).

### 5.2 Algoritmo (tres etapas tras una preliminar)

0. **Cota superior** ρ_ub: desde 0.4 ρ_lim hacia ρ_lim hasta que dP/dρ > 0 y P(ρ_ub) > Pˢ. Cota inferior ρ_lb = 0.
1. **Preliminar**: (d²P/dρ²)₀ por diferencia con dP/dρ en 10⁻⁴ ρ_lim. Si > 0 → tipo C → etapa 3.
2. **Etapa 1**: hallar ρ_inf, la inflexión de P(ρ) (mínimo de dP/dρ, cero de d²P/dρ²). Si (dP/dρ)(ρ_inf) > 0 → tipo B → etapa 3. Si < 0 → tipo A: el máximo de P está en (0, ρ_inf) y el mínimo en (ρ_inf, ρ_ub).
3. **Etapa 2** (solo tipo A): hallar el extremo correspondiente a la fase pedida (cero de dP/dρ): vapor → máximo, líquido → mínimo. Si P(máx) < Pˢ (vapor) o P(mín) > Pˢ (líquido), **la raíz pedida no existe** ("wrong root") y se termina. Si existe, el extremo pasa a ser cota del intervalo.
4. **Etapa 3**: resolver P(ρ) = Pˢ en un intervalo donde P es monótona creciente y hay un solo cero, con aproximaciones cuadráticas (orden alto incluso cerca de raíces dobles). Típicamente 5–7 evaluaciones en total.

Cada etapa trabaja en un intervalo acotado con un único cero: ahí está la robustez.

### 5.3 Observaciones del artículo que importan para el diseño

- Una raíz de vapor de equilibrio **puede estar a cualquier lado de la inflexión** de P(ρ) y del "punto pseudo-crítico" (en su Fig. 2, metano/propano). Es decir: el criterio de la curvatura **no es una etiqueta termodinámica rigurosa** cerca del punto crítico de la mezcla.
- **Punto pseudo-crítico** (nota 1): para una composición fija, la temperatura T′ donde la isoterma tiene dP/dρ = d²P/dρ² = 0. No es el punto crítico de la mezcla (que involucra la estabilidad material), sino el "crítico mecánico".
- **Heurísticas** para descartar raíces "incorrectas" dentro del solver pueden excluir raíces válidas cerca del crítico; deben ir en el nivel superior (estabilidad). El solver solo debe excluir: raíces incorrectas en curvas tipo A y raíces con dP/dρ < 0.
- El costo de resolver el volumen es menor que el de las reglas de mezcla (salvo EOS cuyas "constantes" dependen de la densidad: ahí cada evaluación de P es cara). **La GCA es de este tipo**: el término atractivo tiene no aleatoriedad dependiente de la densidad (τ = exp(α Δg q̃/(VRT))) y la asociación requiere resolver Xs en cada evaluación. Conviene, entonces, minimizar evaluaciones.

### 5.4 Dónde entra ArV3 (además de Newton de 3er orden)

Con P = nRT/V − ArV:

- dP/dρ = RT + V²·ArV2/n
- **d²P/dρ² = −(V³/n²)·(2·ArV2 + V·ArV3)** (el término de gas ideal se cancela)

Usos:

1. **Etapa 1**: la función a anular es d²P/dρ² → necesita ArV3 (y Newton sobre ella necesitaría ArV4; con ArV3 se hace secante/bisección salvaguardada, o una cuadrática sobre dP/dρ).
2. **Etapa 2**: Newton sobre dP/dρ = 0 (espinodales) → su derivada es d²P/dρ² → ArV3.
3. **Etiqueta de fase**: signo de d²P/dρ² en la raíz → ArV3.
4. **Etapa 3**: método de 3er orden sobre P(ρ) = Pˢ → ArV3.
5. **Puntos críticos**: el crítico mecánico (pseudo-crítico) es dP/dρ = d²P/dρ² = 0; el crítico de mezcla de Michelsen usa derivadas de orden superior en composición, pero las espinodales de la etapa 2 sirven para inicializaciones y para detectar si una isoterma tiene lazo.

---

## 6. Etiquetado de fases (−1 vapor / +1 líquido)

### 6.1 Qué derivada usar

Lo que separa las ramas es la curvatura de **P(ρ)**, no la de P(V):

- En una isoterma subcrítica tipo A, P(ρ) es cóncava en la rama de vapor (d²P/dρ² < 0, porque B₂ < 0) y convexa en la del líquido (d²P/dρ² > 0); la inflexión está entre las dos espinodales.
- En cambio, d²P/dV² = (2n/V³)·dP/dρ + (n²/V⁴)·d²P/dρ² es **positiva en ambas ramas estables**: el primer término domina donde dP/dρ es grande (en el gas ideal, d²P/dV² = 2nRT/V³ > 0 con d²P/dρ² = 0). Por eso el criterio debe formularse con d²P/dρ², que en términos de ArV2 y ArV3 es simplemente el signo de −(2·ArV2 + V·ArV3).

Para el cúbico, el F″(Z) de `CEOS` coincide con este criterio cuando hay tres raíces, pero no en general (compara con un punto que depende de Pˢ).

### 6.2 Criterio propuesto

- Tipos A y B: **líquido si ρ > ρ_inf** (equivalente a d²P/dρ² > 0 en la raíz, si hay una sola inflexión). La frontera es la curva de inflexiones, que nace en el punto pseudo-crítico y se prolonga a T mayores: una línea "tipo Widom" mecánica.
- Tipo C (T > T_Boyle de esa composición): d²P/dρ² > 0 en todo el rango; por continuidad con ρ → 0 propondría **vapor**. Hay un salto inevitable cuando T cruza T_Boyle (la inflexión tiende a ρ → 0 por debajo y desaparece por encima); a esas temperaturas no debería haber equilibrio L-V para esa composición, así que el salto no afecta el equilibrio, pero sí lo que se reporta.

### 6.3 Salvedades

- La etiqueta es **mecánica**, no termodinámica: cerca del crítico de la mezcla una fase de vapor de equilibrio puede salir etiquetada como líquido (Topliss, Fig. 2). Los algoritmos de equilibrio deberían usar la etiqueta para elegir estimaciones y raíces, pero decidir con G y estabilidad.
- Con asociación (y con la no aleatoriedad dependiente de la densidad de la GCA) **no está garantizado** el supuesto de Topliss (un solo mínimo de dP/dρ). Para PC-SAFT se reportaron isotermas con más de tres raíces a baja T (Privat, Gani y Jaubert, Fluid Phase Equilib., 2010). Hay que verificarlo para la GCA (ver plan, pruebas) y prever un barrido de respaldo.

---

## 7. Qué se rescata

| Elemento | Origen | Decisión |
|---|---|---|
| Estimación de vapor por virial (forma estable) | ZMAX 1.13.6.2 | **Sí** (necesita B₂ de la GCA: está en `GCAvirial`; o d²P/dρ² en ρ → 0) |
| Estimación de líquido por Rackett con Tc, Pc propios | ZMAX | **Sí**, renormalizando sobre los componentes considerados; con respaldo η₀ = 0.5–0.7 |
| Exigir dP/dρ > 0 en la raíz | ZMAX, Topliss | **Sí**, invariante de toda raíz aceptada |
| Detección de fase inexistente | ZMAX (residuo/g′ < 0/marcha) | **Sí, pero con el test de Topliss** (comparar Pˢ con P en la espinodal) |
| Devolver la otra raíz con `IC = −1` | ZMAX, CEOS | **Sí** (los programas de equilibrio dependen de esto; ver preguntas) |
| Comparación de Gʳ para la opción 0 | ZMAX, CEOS, VCALC | **Sí**, con Gʳ/RT = Aʳ/(nRT) + Z − 1 − ln Z vía `thermo_Ar` |
| Modos robusto/rápido (`iGues`) | ZMAX | **Sí**, como argumento explícito (con estimación ⇒ rápido; sin ella o si falla ⇒ robusto) |
| Marcha de 4 %, retroceso 10 %, recortes de paso 5/20 % | ZMAX | **No**: se reemplaza por intervalos acotados (Topliss) + paso salvaguardado |
| Método de 3er orden con recorte del término de corrección | CEOS | **Sí**, en η (o ρ), salvaguardado con intervalo |
| Variable acotada ζ = b/V | VCALC | **Sí**: en la GCA η = b/V es la fracción de empaquetamiento, ∈ (0, 1) |
| Barrido + bisección como último recurso | CEOS, VCALC | **Sí**, como respaldo y como herramienta de diagnóstico |
| Continuación de Xs entre iteraciones | ZMAX | **Sí, en un área de trabajo explícita** (variable local del solver, reiniciada en cada llamada y pasada a `thermo_Ar`). No es estado oculto: el problema de la versión vieja era guardarla en `COMMON`, donde sobrevivía entre llamadas e instancias. Corregido 2026-11-22 (la primera versión de este informe decía "no, sería estado oculto") |
| Soluciones analíticas de Xs para 1A y 2 sitios cruzados | ZMAX | **Sí, más adelante, dentro de `gca_Ar`** (solo velocidad, no cambia el modelo) |
| Resultados intermedios en `COMMON` para `GCEOS` | ZMAX | **No** |

---

## 8. Plan de cálculo propuesto

### 8.1 Interfaz (módulo `volume_solver`, F90, agnóstico del modelo)

```fortran
subroutine volume_TP (model, NC, T, P, n, phase, V, label, info, V0)
  type(thermo_model), intent(inout) :: model
  integer,  intent(in)  :: NC, phase      ! -1 vapor, +1 líquido, 0 estable (mín. G)
  real(pr), intent(in)  :: T, P, n(NC)    ! K, bar, mol
  real(pr), intent(out) :: V              ! L
  integer,  intent(out) :: label          ! -1 / +1 (criterio de la sección 6)
  integer,  intent(out) :: info           ! 0 ok; 1 la fase pedida no existe (se devuelve la otra); <0 error
  real(pr), intent(in), optional :: V0    ! estimación: activa el camino rápido

subroutine isotherm_classify (model, NC, T, n, iso)   ! tipo A/B/C, η_inf, espinodales, P en ellas
```

`isotherm_classify` se separa porque sirve también para inicializar flash, saturación y críticos.

### 8.2 Variable y función

η = b/V ∈ (0, 1) con b de `thermo_covolume`; g(η) = P(η) − Pˢ. Como η es ρ escalada por b/n (constante a T y n fijos), la forma de la isoterma es la misma y las derivadas son las de la sección 5.4 con n → b.

### 8.3 Camino rápido (con V0)

Método de 3er orden (Halley o Chebyshev con recorte, como CEOS) desde η₀, manteniendo un intervalo [η_lo, η_hi] con cambio de signo en cuanto aparezca; si un paso sale del intervalo o dP/dη ≤ 0, bisección/secante. Aceptar si converge con dP/dη > 0 y la etiqueta coincide con la pedida; si no, pasar al camino robusto.

### 8.4 Camino robusto (Topliss en η)

1. η_ub: desde 0.4 hacia 1 (p. ej. η_k = 1 − 0.6·2⁻ᵏ) hasta dP/dη > 0 y P > Pˢ.
2. (d²P/dη²)₀ analítica (∝ B₂) o evaluada en η ≈ 10⁻⁶. Si > 0 → tipo C.
3. η_inf: cero de d²P/dη² en (0, η_ub), con método salvaguardado (Brent/Illinois) sobre la función analítica (ArV3).
4. Tipo A: espinodal de la fase pedida, Newton salvaguardado sobre dP/dη = 0 con derivada d²P/dη² (ArV3). Test de existencia.
5. Raíz en el intervalo monótono con el método de 3er orden salvaguardado.
6. `phase = 0`: ambas raíces (si es tipo A) y comparación de Gʳ.
7. Respaldo: si alguna etapa detecta violación de los supuestos (p. ej., d²P/dη² cambia de signo más de una vez en un barrido), barrido de P(η) en una grilla y tratamiento por intervalos.

### 8.5 Tolerancias

Relativas: |Δη|/η < 10⁻¹² y |g| < 10⁻¹⁰·max(Pˢ, …), con máximo de evaluaciones; reportar el número de evaluaciones de `thermo_Ar` (la GCA es cara por evaluación).

### 8.6 Pruebas

- **Barridos**: compuestos puros (agua, metanol, etanol, n-alcanos, CO₂) y las mezclas de `test/`, Tr de 0.4 a 3, P de 10⁻⁶ a 10³ bar. En cada punto: |P(V) − Pˢ|, dP/dρ > 0, etiqueta, existencia de la otra raíz, número de evaluaciones.
- **Supuestos de Topliss para la GCA**: barrido fino de dP/dρ y d²P/dρ² en η ∈ (0, 0.99) para sistemas asociativos a baja T; contar mínimos de dP/dρ.
- **Comparación con ZMAX**: mismos Z que `GCA-v1.13.6.2` (vía GC3) donde ZMAX converge; casos donde ZMAX falla o marca mal.
- Más adelante, con el adaptador GCA → yaeos: comparar con el solver de volumen de yaeos.

---

## 9. Decisiones (2026-11-22)

1. **La etiqueta es referencial**, no termodinámica; no hay problema con que sea mecánica.
2. **Etiquetas**: −1 vapor, +1 líquido (tipos A y B, según el lado de la inflexión de P(ρ)), **0 = fluido** (isoterma tipo C, sin inflexión: T > T_Boyle de esa composición). **2 = sólido** (solo GC3, "sólido puro"; no lo produce el solver de volumen).
3. **Errores de fase**: solo en isotermas tipo A, cuando la rama pedida no existe (se devuelve la otra con `IC = −1`). En tipos B y C la raíz es única y se devuelve sin error. Caso práctico: la fase gas rica en H₂ (T_Boyle ≈ 110 K) puede ser tipo C a temperatura ambiente y es un vapor de equilibrio legítimo.
4. **Uso actual**: GC3 llama siempre con `iTyp = 0`, `iGues = 0` (trabaja con la fase de menor Gʳ; la etiqueta solo ordena y distingue fases en la salida de texto). TPfractionFlash es siempre L-V y busca la raíz L o V por separado.
5. **Interfaz**: se mantiene la semántica de `ZMAX` (`iTyp`, `iGues`, estimación y resultado de **Z** en el mismo arreglo `inout`, devolver la otra raíz con `IC = −1`), más la etiqueta. Todos los programas usan Z.
6. **Variable**: η = b/V para el intervalo. Para los pasos abiertos, estudiar transformaciones: u = η, ln(1 − η), (1 − η)⁻ⁿ (n ≈ 3: P casi lineal en u cerca del empaquetamiento), ln V (con función ln P − ln Pˢ: lineal para el gas ideal). Como el intervalo se mantiene en η, cualquier transformación monótona lo preserva. Elegir por número de evaluaciones de `thermo_Ar` en los barridos.
7. **Origen del método de 3er orden de CEOS**: el código original es de M. L. Michelsen; las modificaciones siguen su libro (Michelsen & Mollerup); el comentario es para el lector humano.

## 10. Xs analíticas (1A y dos sitios con asociación cruzada)

- En `ZMAX` (1.13.x) los valores de Xs son correctos (raíz de a·X² + (1 + b − a)·X − 1 = 0, con a, b = ρ·s·Δ de cada sitio). El error conocido de esa versión ("en algún lugar") debe estar en las derivadas analíticas (p. ej. `dXs_dV` de 2 sitios) o en su uso posterior en `GCEOS`.
- Plan en `gca_Ar`: Xs analítica para NST = 1 (1A) y NST = 2 sin autoasociación; las derivadas por la vía general ya validada (Hessiano de `Qfunction` + `LUDcmp`, triviales para NST ≤ 2). Validar contra la vía general (misma Xs a redondeo) y contra diferencias finitas.
- **Verificado (2026-11-22)**: ver hallazgo 8c en `CLAUDE.md`. Errores en `dXs_dV` (1A y sitio minoritario) y `dXs_ds` (sitio minoritario); ln φ correcto, derivadas mal. Parche en `test/verif_gca_vieja/`.

## 11. Implementación y resultados (2026-11-22)

Implementado en `src/volume_solver.f90` según las secciones 8 y 9 (resumen y números en `CLAUDE.md`, sección "Solver de volumen"). Diferencias respecto del plan de la sección 8:

- La inflexión se busca con regula falsi (Illinois) en ln η, arrancando en η = 0.13, con tolerancia 1e-3 (dP/dη es plana en su mínimo: el error en su signo es de segundo orden).
- Las espinodales se calculan solo si hacen falta: si P(η_inf) ≥ Pˢ la raíz de vapor es única en (0, η_inf); si P(η_inf) ≤ Pˢ la de líquido es única en (η_inf, η_hi). Para el vapor, además, se intenta primero la raíz directamente desde el gas ideal (12 iteraciones como máximo); si converge con dP/dη > 0 por debajo de la inflexión, es la raíz de vapor.
- Criterio de convergencia: |P − Pˢ| ≤ 1e-13·max(Pˢ, nRT/V) (en un líquido a P muy baja, P = nRT/V − ArV no puede resolverse mejor que ~ε·nRT/V), o |Δη| ≤ 1e-14·η.
- Variables de paso (sección 9.6): las transformaciones ln(1 − η) y (1 − η)⁻³ resultaron peores que η también para el líquido; η, ln η y ln η con ln(P/Pˢ) son equivalentes. Se deja η por defecto.
- El supuesto de Topliss (una sola inflexión) se cumplió en todos los barridos, incluida el agua pura de 280 a 900 K; el barrido de la prueba lo sigue verificando.
