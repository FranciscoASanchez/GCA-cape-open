# Estabilidad y método de 2º orden en GC3: `PURE`, `SRKPUR`, `FSTAB`, `MURML`, `PHASN`, `OUT`

Fecha: 2026-11-26. Fuente: `~/Dropbox/Fortran/GC3/src/GC3-1.5.3.1.f90`: `INDATA` (l. 496–572), `MURML` (l. 653–851), `FSTAB` (l. 858–908), `SPLIT` (l. 916–963), `LINE` (l. 969–1007), `SRK` (l. 1018–1055), `PHASN` (l. 1710–2021), `SRKPUR` (l. 2424–2533), `PURE` (l. 2540–2793), `OUT` (l. 2802–2880).

Referencias: Michelsen y Mollerup (2007), cap. 11: §4 *Gibbs energy minimization by second order methods* (pp. 289–290, ecs. 27–32), §5–7 estabilidad (pp. 290–294, ec. 33 y siguientes); cap. 9 (tangent plane distance, tm, ec. 16 de p. 235); Michelsen (1982a) parte I (estabilidad) y (1982b) parte II (reparto de fases); Murray (1972), *Second derivative methods*, en Murray (ed.), *Numerical Methods for Unconstrained Optimization*, Academic Press.

Ver también `docs/gc3_dsub.md` (programa principal, `DSUB`, `PITON`, `NTOPI`) y `docs/gc3_onedir.md` (`ONEDIR`).

## 1. Dónde entra cada rutina

```
para cada punto: d = ln z + ln φ(z) (FR), NF = 1
repetir:
    PURE  (llama a SRKPUR la primera vez): fases de prueba en paralelo, 3 pasos de
          sustitución -> YV1 (tm o U más negativo) y la mejor composición de prueba
    si YV1 < -0.01: agregar fase
    si no: MURML(FSTAB): minimización de tm desde esa composición
           si tm < -1e-5: agregar fase; si no: sólidos; si no: ONEDIR; si no: estable
    agregar fase -> DSUB -> (si no convergió) MURML(PHASN) -> OUT
    OUT actualiza d con la fugacidad de las fases en equilibrio (la próxima
    estabilidad se hace respecto de la solución multifásica actual)
```

`OUT` (l. 2853–2858) reemplaza `FR(i)` por ln(fᵢ/P) de la última fase fluida (o por la del sólido, si no hay fases fluidas). Es la ec. 33 del libro: en el equilibrio todas las fases tienen el mismo ln fᵢ, y el plano tangente se toma en ese valor común. Por eso la estabilidad de una solución de F fases se prueba con el mismo código que la de la alimentación.

## 2. `SRK`: interfaz con el paquete termodinámico

`SRK(INDIC, MTYP, IC, T, P, Z, X, FUG, FUGP, FUGX)` llama a `THERMO`: ln φ (`FUG`) y, si `INDIC` > 2, n ∂ln φᵢ/∂nⱼ (`FUGX`); `MTYP` = −1/+1/0 vapor/líquido/menor G, `IC` el tipo encontrado. Sin derivadas en T (no hacen falta para el flash PT). Es el equivalente de `lnphi_TP`.

## 3. `SRKPUR`: componentes puros y sólidos

Se llama una vez por punto (desde `PURE`, con `NF` = 1 y sin sólido activo). Para cada componente i:

- **¿Puede haber sólido?** `ISOLC(i)` = 1 salvo que T ≥ T_fus (si no hay dato de Δv_fus) o que la presión esté del lado del líquido de la curva de fusión, P_fus(T) = Ψ·T/Δv_fus + P_tr con Ψ = −(ΔH_fus/(R T_fus))(T_fus/T − 1) + términos de ΔCp. Si P < 1 atm y el puro no es líquido, tampoco.
- **ln φ del líquido puro** con `SRK(1, 1, ...)` (raíz líquida) y su Z (`Zcomp_pure`).
- **Fugacidad del sólido puro** (`FUGAR(i)` = ln(f_sólido/P)):
  ln f_S/P = ln φ_L,puro − (ΔH_fus/(R T_fus))(T_fus/T − 1) − Δv_fus (P − P_tr)/(RT) + términos de ΔCp,
  la expresión habitual con la entalpía de fusión, la corrección por presión y, si hay datos, ΔCp = A + B·T. Los parámetros se leen en `INDATA` (`N solids`, sus índices, T_fus, P_tr, ΔH_fus, Δv_fus, A y B de ΔCp) y se adimensionan con R.
- **Primera fila de cada fase de prueba pura**: `OLDY(i,j)` = dⱼ − ln φⱼ(puro i), es decir, la estimación de sustitución sucesiva ln Wⱼ para la fase de prueba "i puro" (`FX(i,:)` guarda ln φ del puro i).
- **Prueba explícita de fase pura** (`JPUR`): `OLDY(i,i)` = dᵢ − ln φᵢ(puro) = ln(fᵢ(z)/f_i,puro). Si es positivo, la fase pura i tiene menor potencial químico que la mezcla: es inestable respecto de esa fase pura. Se toma el i con el mayor valor y, si alguno es positivo, `PURE` devuelve Y = (1e-10, …, 1, …, 1e-10) y `YV1` = −1 (inestable sin más cálculo). Es la "simple explicit test" del libro (cap. 11, introducción). A las demás filas se les resta `SMAX + 3` en la columna `JPUR`.

`NOTRY(i)` (fijado en `INDATA` = 1 para todos) habilita la fase de prueba pura i; hay una línea comentada para desactivarlas cuando NC es grande.

## 4. `PURE`: selección y filtrado de fases de prueba

Es la "screening procedure" del libro (§6–7) y de Michelsen (1982a).

**Fases de prueba** (filas de `OLDY` = ln W de la estimación inicial):

| fila | fase de prueba | raíz usada |
|---|---|---|
| 1..N | cada componente puro (de `SRKPUR`) | líquido (`MV` = +1) |
| N+1 (solo si NF > 1) | (3z + 2x_J)/5, entre la alimentación y la fase de mayor Z ya encontrada | líquido |
| N+1 o N+2 (`NT`) | vapor ideal: ln Wᵢ = dᵢ (φ = 1) | vapor (`MV` = −1) |

**Iteración** (lazo 140, `NA` = 3 rondas): para cada fase de prueba activa (`LIST(k)` = 1 o 2),

1. Wᵢ = exp(`OLDY(k,i)`), yᵢ = Wᵢ/ΣW; ln φ(y) con la raíz de su tipo.
2. Fase de equilibrio más cercana (distancia euclídea en fracciones molares, `DMIN`, vector `DSG` = y − x).
3. Paso de sustitución: ln Wᵢ ← dᵢ − ln φᵢ(y) (ec. 16 de p. 235).
4. tm normalizada: `VAL` = Σ yᵢ (ln Wᵢ,viejo − dᵢ + ln φᵢ − ln ΣW) = Σ yᵢ(ln yᵢ + ln φᵢ − dᵢ), y su derivada direccional hacia la fase más cercana, `GRAD`.
5. **Cociente U** (`RT`) = 2·tm/(s·g) = 2·`VAL`/`GRAD` (libro §6): tiende a 1 si la iteración converge a la solución trivial; si crece, el mínimo cercano tiene tm > 0; si decrece, tm < 0. Si `VAL` < 0, `RT` = `VAL` (inestabilidad verificada).
6. Descarte: si la fase de prueba está muy cerca de una fase existente (`DMIN` < 2e-3) y U > 0.8, se abandona. A partir de la segunda ronda, si U no disminuye, se incrementa `LIST(k)` (y otra vez si U > 1); con `LIST` ≥ 3 se abandona.
7. Se guarda la fase de prueba de menor U.

Si en alguna ronda aparece U < 0, se corta: `YV1` = U mínimo. Si no, `YV1` = 0 y se intenta además una **"reflexión"** respecto de la solución trivial más cercana (agregado del autor, 27/02/2014, "para ver si hay un error numérico"): yᵢ = xᵢ·clip(xᵢ/yᵢ, 0.5, 2) y 3 pasos de sustitución; si da tm < 0, se toma esa composición.

Salida: `Y` (composición de la mejor fase de prueba) y `YV1`. En el programa principal: si `YV1` < −0.01 se agrega la fase directamente; si no, se minimiza con `MURML(FSTAB)` desde ln Y.

## 5. `FSTAB`: plano tangente para `MURML`

Variables: Yᵢ = ln Wᵢ (log de "moles" de la fase de prueba). Función, gradiente y hessiano:

- tm\*(W) = 1 + Σ Wᵢ (ln Wᵢ + ln φᵢ(W) − dᵢ − 1);
- ∂tm\*/∂ln Wᵢ = Wᵢ (ln Wᵢ + ln φᵢ − dᵢ);
- hessiano (`IV` = 2): Hᵢⱼ = WᵢWⱼ/ΣW · (n ∂ln φᵢ/∂nⱼ) + δᵢⱼ Wᵢ.

El hessiano exacto respecto de ln W tiene además el término δᵢⱼ·Wᵢ(ln Wᵢ + ln φᵢ − dᵢ) = δᵢⱼ gᵢ, que se omite: es nulo en el estacionario, así que no afecta la convergencia final.

**Componentes en traza**: si ln Wᵢ < −15, el componente se saca de las variables activas (`IVAL`, `IVAR`, `NACT`) y se actualiza por sustitución directa (ln Wᵢ = dᵢ − ln φᵢ).

El libro (cap. 9, ec. 22) prefiere αᵢ = 2√Wᵢ, cuyo hessiano en la solución trivial es la B de `ONEDIR`; GC3 usa ln W para la minimización y α solo en `ONEDIR`.

## 6. `MURML` + `SPLIT` + `LINE`: Newton con la factorización de Murray

Minimizador genérico: recibe la función como argumento (`FSTAB` o `PHASN`), que devuelve F, gradiente y hessiano. Llamadas: estabilidad `MURML(..., N, 1, 10, 1.0, 1e-12, ...)`; reparto `MURML(..., (NF−1)·N, 1, 10, XLAM, GLIM = 1e-16, ...)` con `XLAM` = 0.5 (dos fases) o 0.2.

```
repetir hasta NMAX (10) iteraciones o |g|² < GLIM (solo variables activas):
    F, g, H = FUNC(x)
    β = sqrt(max(|Hᵢⱼ|, NACT·|Hᵢᵢ|)/NACT)
    SPLIT: factorización de Cholesky modificada (Gill y Murray): L Lᵀ = H + E, con E
           diagonal y >= 0 para que la factorización sea definida positiva
           (pivotes >= δ = 1e-7, elementos de L acotados por β); W(:,1) = E
    hasta 5 veces con la misma factorización:
        LINE: s = -(L Lᵀ)⁻¹ g     (preparado para un término de Marquardt, sin usar)
        si máx |sᵢ| > XLAM: s se escala a XLAM (paso máximo)
        α = 1; mientras F(x + α s) > F + 1e-10: α = α/3 (con |α| < 1e-4 se invierte
               el sentido; con |α| < 1e-5 se acepta)
        mejora predicha (cuadrática) y cociente real/predicha (CALPRE)
        si |g|² < GLIM: fin
        se repite con la misma factorización solo si el gradiente bajó mucho
        (RG = |g_nuevo|²/|g|² < 0.02) y la predicción fue buena (CALPRE > 0.3)
```

Libro (§4): *"the method of Murray involves essentially empirical modification of the Hessian, with a potentially adverse effect on the rate of convergence ... In spite of its drawbacks the Murray method is robust and capable of converging near-critical mixtures more efficiently than accelerated successive substitution"*. El libro menciona como alternativa el método de paso restringido (región de confianza), que en el flash bifásico funciona muy bien.

Al salir sin converger, `MURML` sobrescribe `XLAM` = |g|²/GLIM (efecto lateral sobre el argumento).

## 7. `PHASN`: energía de Gibbs del reparto para `MURML`

Variables (Michelsen 1982b; libro §4, ecs. 31–32): θᵢⱼ = nᵢⱼ/zᵢ (`XVL`), con una fase **dependiente por componente**: la fase M(i) en la que el componente i está en mayor cantidad (`INDEX(i)`), θᵢ,M = 1 − Σ_{j≠M} θᵢⱼ. Así se evita restar cantidades grandes para obtener una muy chica (redondeo) y los elementos 1/nᵢF del hessiano que lo mal condicionan. Las variables se reordenan para que la dependiente quede en la posición de la fase F (y se restituye el orden al salir).

- **Componentes en traza**: si xᵢⱼ < `EPSV` en una fase (`NCON` = −1), no es variable; se corrige con los K de la iteración anterior. Si el componente está en traza en todas las fases salvo una, no tiene variables (`IVAL` = 0). `EPSV` = 1e-4, o 1e-3·√|tm| si la estabilidad dio |tm| < 0.01.
- **Función**: G = Σₖ Σᵢ nᵢₖ(ln φᵢₖ + ln xᵢₖ − ln zᵢ) − Σ zᵢ ln φᵢ(z) (igual que `GTOT` de `NTOPI`); para una fase sólida, la contribución de cada sólido presente con su `FUGAR`.
- **Gradiente**: ∂G/∂θᵢⱼ = zᵢ(μᵢⱼ − μᵢ,M) (diferencia de potenciales químicos reducidos con la fase dependiente).
- **Hessiano**: por fase, ∂²G/∂nᵢ∂nⱼ = (n ∂ln φᵢ/∂nⱼ − 1)/βₖ + δᵢⱼ/nᵢₖ, escalado por zᵢzⱼ, ensamblado con los signos que corresponden a la variable dependiente.
- **Eliminación de una fase** (NF > 2): se busca el par de fases con energías más parecidas (`DELEN`, calculadas con las composiciones de la fase de menor cantidad) y se evalúa la G de la fase fusionada; si no es menor en más de 1e-10, se fusionan, `NF` = NF − 1, y se reinicia.
- Se guarda el mejor resultado en `VBEST`/`GMIN`.

## 8. Observaciones

1. **`PHASN` tiene una impresión de depuración** (l. 1860, `write(*,*)NARG`) que se ejecuta en cada evaluación con gradiente.
2. El libro (§7) recomienda evaluar el **líquido puro a una presión ~20 % mayor** para no perder fases líquidas ricas en un componente liviano que no puede existir como líquido puro (CH4, CO2: líquidos "blindados", ejemplo CH4 + H2S a 190 K). `SRKPUR` usa P. El caso `CO2_acidos_grasos_solidos` (CO2 a 308 K, sobre su T_c) es del tipo en que eso importa.
3. **`SRKPUR`**, l. 2452: `Pfus` solo se asigna si `vMelt` > 0, pero la condición `vMelt(i)*(P - Pfus) < 0` se evalúa siempre; con `vMelt` = 0 el producto es 0 salvo que `Pfus` sin inicializar sea Inf o NaN.
4. **`FSTAB`** omite el término δᵢⱼgᵢ del hessiano (inocuo cerca de la solución; lejos, la modificación de Murray lo compensa).
5. Umbrales distintos para "inestable": −0.01 (`PURE`, paso directo al reparto), −1e-5 (`MURML(FSTAB)`), −1e-7 (sólidos y `ONEDIR`), −1e-10 dentro de `ONEDIR`.
6. El "ciclo infinito" de las entradas de `test/gc3/entradas_ciclo/` es una estabilidad que dice "inestable" y un `DSUB` que elimina la fase agregada (G = 0), sin contador ni memoria de las fases de prueba ya intentadas. No está verificado si la inestabilidad la detecta `PURE` (salto directo con `YV1` < −0.01) o `MURML(FSTAB)`: ambos caminos imprimen el mismo mensaje ("System is still unstable, phase split performed"). A investigar con esas entradas al portar.

## 9. Para el porte

- **Fases de prueba y filtrado** (`PURE`): rutina propia, con las C + 1 fases del libro, la fase intermedia para multifásicos y el cociente U, y la opción del líquido puro a P mayor. Comparar con el test de estabilidad del flash reactivo del autor (`FlashMultiFas`: `phases`, `pureTest`, `TangM`, `fTM`).
- **Minimización de tm**: Newton con región de confianza (libro, cap. 9, ec. 20, variables α) en lugar de Murray; validar contra `MURML(FSTAB)`.
- **Reparto de 2º orden** (`PHASN`): mismas variables θ con fase dependiente por componente; minimizador con región de confianza o Murray, a decidir comparando con GC3.
- **Sólidos puros** (`SRKPUR` + `PITON`): rutina de fugacidad del sólido puro separada del flash, con los datos de fusión en un tipo propio.
- **Protección contra el ciclo infinito**: contador de vueltas estabilidad–reparto y memoria de las composiciones de prueba que llevaron a la solución trivial.

## 10. Porte (paso 3, 2026-11-29): `src/stability.f90`

Rutinas:

- `pure_trials_init` (parte de `SRKPUR`): estimación inicial de las fases de prueba puras y prueba explícita de fase pura (`JPUR`), con `P_factor` (líquido puro a P mayor; 1 como GC3).
- `trial_phases` (`PURE`): fiel, incluida la "reflexión". El estado que `PURE` conservaba en sus arreglos locales entre llamadas (`OLDY`, `LIST`, `RTOLD`; "Trial phases 1 TO N are NOT restored") va en `type(trial_state)` (`multiphase_types`), que pasa quien llama. "Estado multifásico" = más de una fase contando los sólidos (el `NF` de `PURE`): decide el reinicio de `LIST`, la fase intermedia y `SRKPUR`.
- `tpd_minimize`: tm en αᵢ = 2√Wᵢ con región de confianza (`trust_region_step` en `linalg`; cap. 9, ec. 20), en lugar de `MURML(FSTAB)`. Gradiente y hessiano con αᵢ/2 en lugar de √Wᵢ (válidos si un paso deja algún αᵢ < 0). Tolerancia en máx |gᵢ| 1e-9 (ruido de ln φ); si la región colapsa con |g| < 1e-7 se da por convergido.
- `tpd_eigen_search` (`ONEDIR`): porte fiel; `gc3_start` reproduce el arranque de la iteración de potencias en la última columna (`XMAT` por `XMAX`); por defecto, la columna del mayor elemento diagonal.
- `stability_test`: secuencia de GC3 con un solo umbral (`tol_tpd`) y el atajo de −0.01; un mínimo igual a una fase existente (máx |w − yⱼ| < 1e-5) es la solución trivial y no cuenta como inestabilidad (cap. 9).

Diferencias con GC3, por diseño: la fase intermedia se arma con la fase **fluida** de mayor Z (GC3 incluye la sólida, con el Z que guarda para ella, el del líquido puro, que no es comparable); minimización en α con región de confianza.

**Validación llamada por llamada** (`make -C test/gc3 stab`; `make -C test/gc3 stab_dc` usa los d_c de GC3, volcados por la copia instrumentada, para separar el hallazgo 18). Con los d_c de GC3, en las 32 entradas:

| rutina | llamadas | resultado |
|---|---|---|
| `ONEDIR` | 744 | todas iguales (tm ≤ 2e-11, ln W ≤ 5e-9) |
| `PURE` | 1317 | 1277 iguales (tpd ≤ 8e-11, w ≤ 3e-8); 37 inconclusas en ambos (\|tpd\| < 1e-9: una fase de prueba converge a una existente y el ruido entre la GCA vieja y la nueva decide cuál se elige); 3 distintas, explicadas abajo |
| `MURML(FSTAB)` | 792 | 610 con el mismo mínimo (\|Δtm\| < 1e-8); 162 ambos en la solución trivial (GC3 corta a 10 iteraciones con tm ~1e-7); 20 con el mínimo nuevo más bajo (GC3 cortó antes de converger), ninguna con otra conclusión de estabilidad; ninguna más alta; 1 sin converger cerca de la trivial (tm ~ −1e-10) |

Las 3 llamadas de `PURE` distintas: dos de cannabinoides con 2 fluidos + sólido (la fase intermedia; ambos concluyen "inestable"), y una de vainillina (313.2 K, 269.7 atm) en que `ZMAX` devuelve para la vainillina líquida pura un Z = 1.67755 que no es raíz (P = 343.6 bar en lugar de 273.3; la única raíz es Z = 1.68481, η = 0.59): GC3 arma la estimación inicial de esa fase de prueba con un ln φ errado en 0.43 (hallazgo 20 de CLAUDE.md: la búsqueda del vapor arranca del gas ideal junto al covolumen, agota las 20 iteraciones de Newton del lado del polo y la búsqueda del líquido aborta al compararse con ese Z sin converger). Ambos concluyen "inestable".

Sin los d_c de GC3 difieren además cannabinoides y ácidos grasos (hallazgo 18).

Durante la validación apareció el **hallazgo 19** (CLAUDE.md): `Arn2` y `ArTn` de `gca_Ar` (y del original `GCAEOS_Ar`) estaban mal si Σn ≠ 1; `tpd_minimize` lo mostró porque trabaja con W sin normalizar (hessiano indefinido en el mínimo y convergencia lineal).
