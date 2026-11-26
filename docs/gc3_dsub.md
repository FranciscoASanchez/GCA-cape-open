# `DSUB`, `PITON` y `NTOPI` (GC3): sustitución sucesiva multifásica acelerada

Fecha: 2026-11-26. Fuente: `~/Dropbox/Fortran/GC3/src/GC3-1.5.3.1.f90`: programa principal (l. 64–485), `PITON` (l. 1491–1703), `DSUB` (l. 2028–2317), `NTOPI` (l. 2324–2418).

Referencias: Michelsen y Mollerup (2007), cap. 11 *The Multiphase Isothermal Flash*: §1 *Successive substitution* (pp. 281–286, ecs. 1–17), §2 *Pure phases and solids* (pp. 286–289, ecs. 18–26), §3 *Acceleration of successive substitution* (p. 289); el cookbook del curso (`UpdatedCookbook.pdf`); Michelsen (1994), Comput. Chem. Eng. 18: 545; Crowe y Nishio (1975), AIChE J. 21: 528 (método del autovalor dominante generalizado, GDEM).

GC3 es el programa original de Michelsen: el encabezado dice *"Multiphase P/T Flash program, version 3, may 1983, Copyright: Michael L. Michelsen, Instituttet for Kemiteknik"*, con las rutinas termodinámicas de Skjold-Jørgensen. El Rachford-Rice multifásico de `PITON` ya estaba en 1983; el artículo de 1994 lo publicó después.

## 1. Lugar en el programa principal

Variables globales principales (`/KEEP/`): `Z` alimentación, `FR(i)` = dᵢ = ln zᵢ + ln φᵢ(z), `GNUL` = Σ zᵢ ln φᵢ(z), `XVL(i,j)` = nᵢⱼ/zᵢ (fracción de la alimentación del componente i que va a la fase j), `SFAS(j)` = βⱼ (cantidad de la fase j por mol de alimentación), `ZVAL(j)` = Z de la fase j, `indF(j)` = tipo de fase (−1 vapor, +1 líquido, 0 sólido), `NF` número de fases.

```
leer entrada; para cada punto (z, T, P):
    ln φ(z) con iTyp = 0 (fase de menor G), d = ln z + ln φ(z); NF = 1
    repetir:                                                    (etiqueta 90)
        PURE: estabilidad con fases de prueba puras (y otras)  -> YV1, y
        si YV1 < -0.01 (claramente inestable): ir a "agregar fase"
        si no:
            MURML(FSTAB) desde y: minimización del plano tangente  -> FUN, yVal
            si FUN < -1e-5: ir a "agregar fase"
            si hay sólidos puros con ln f_sólido - dᵢ <= -1e-7: agregar fase sólida
            si no: ONEDIR (último recurso, ver docs/gc3_onedir.md)
                   si YV1 < -1e-7: ir a "agregar fase"
                   si no: estable -> imprimir resultado; siguiente punto
        agregar fase: NF = NF + 1 (máximo 4); la nueva fase entra como fase 1,
                      con β = 1e-16 y XVL(:,1) = 1e-16·(K de la fase de prueba);
                      las demás se corren un lugar
        DSUB: sustitución sucesiva acelerada (GDEM)             (este documento)
        si GNORM >= GLIM (1e-16): MURML(PHASN): minimización de G de 2º orden
        OUT: imprimir; volver a la estabilidad (90)
```

## 2. `NTOPI`: propiedades de las fases a partir de las composiciones

Dadas las cantidades `XVL` y `SFAS`, calcula para cada fase j:

- moles nᵢⱼ = zᵢ·`XVL(i,j)`, βⱼ = Σᵢ nᵢⱼ, xᵢⱼ = nᵢⱼ/βⱼ;
- ln φᵢⱼ con `SRK(1, ...)` (también `indF(j)`, el tipo de raíz encontrada);
- `YR(i,j)` = ln φᵢⱼ + ln xᵢⱼ − ln zᵢ = ln(fᵢⱼ/(zᵢP)), el potencial químico reducido respecto de la alimentación ideal;
- la **energía de Gibbs del reparto**, `GTOT` = Σⱼ Σᵢ nᵢⱼ(ln xᵢⱼ + ln φᵢⱼ − ln zᵢ) − Σᵢ zᵢ ln φᵢ(z) = ΔG/RT respecto de la alimentación homogénea (negativa si el reparto conviene);
- la **norma de convergencia**, `GNORM` = Σⱼ Σᵢ [zᵢ(`YR(i,j)` − `YR(i,ref)`)]², la diferencia de potenciales químicos entre cada fase y la de referencia, ponderada con zᵢ (omite componentes con nᵢⱼ < 1e-15 y fases con β = 0);
- los **nuevos ln K**, `VECT(i,j)` = ln φᵢ,ref − ln φᵢⱼ, para la próxima sustitución (también para las fases inactivas, β = 0).

La fase de referencia es la última fluida (`NREF` = NF, o NF − 1 si hay sólido).

**Sólidos** (cap. 11 §2): si hay una fase sólida activa (`ISOLPC` ≠ 0), suma su contribución con ln fᵢ,sólido = `FUGAR(i)` y su ln K. Si no la hay y `GNORM` < 1e-8, busca **sólidos nuevos**: el componente i forma sólido si su potencial químico como sólido puro, `FUGAR(i)` − ln zᵢ, es menor que `YR(i,j)` en todas las fases fluidas; entonces marca `ISOLC(i)` = 2 y `NEWFS` = 1 (`DSUB` agrega la fase).

## 3. `PITON`: reparto de fases dados los K (Rachford-Rice multifásico)

Es el procedimiento del libro (cap. 11 §1, ecs. 10–17) y del cookbook, con sólidos puros (§2):

- Q(β) = Σⱼ βⱼ − Σᵢ zᵢ ln Eᵢ, Eᵢ = Σⱼ βⱼ/φᵢⱼ, con βⱼ ≥ 0;
- gradiente gⱼ = 1 − Σᵢ zᵢ/(Eᵢ φᵢⱼ); hessiano Hⱼₖ = Σᵢ zᵢ/(Eᵢ² φᵢⱼ φᵢₖ);
- en el mínimo: gⱼ = 0 si βⱼ > 0, gⱼ ≥ 0 si βⱼ = 0; composiciones xᵢⱼ = zᵢ/(Eᵢ φᵢⱼ).

En el código:

- `ALFA(i,j)` = exp(ln Kᵢⱼ − máxⱼ ln Kᵢⱼ) ∝ 1/φᵢⱼ (normalizado por el máximo de cada componente para evitar desbordes; exponentes acotados en −60). `H(i)` = 1/Eᵢ.
- **Newton sobre β** (lazo 100, hasta 20 iteraciones o máx |Δβ| < 1e-8):
  - `G(j)` = gⱼ y `XJAC` = Hⱼₖ (solo con las fases activas);
  - fase inactiva (βⱼ = 0) con gⱼ ≥ 0: fila y columna desacopladas (identidad, gⱼ = 0); con gⱼ < 0: se **reactiva** con βⱼ = 1e-16 y se reinicia la iteración (de a una por vez, como recomienda el libro);
  - diagonal + 1e-7 contra hessianos singulares (el libro usa 1e-10; caso de más fases que componentes);
  - paso de Newton con `LU`/`BACK`; **recorte**: si 5·máx |Δβ| > 1 el paso se escala a 1/(5·máx |Δβ|); si alguna β quedaría negativa, se recorta para que **exactamente una** llegue a cero (`JZM`), como el paso iii del libro.
  - A diferencia del libro, no evalúa Q para aceptar el paso (no hay búsqueda lineal por disminución de Q): confía en el recorte.
- **Sólidos** (si `ISTAT` > 0): para cada componente que puede formar sólido, la cantidad de sólido β_s = zₛ − Eₛ/αₛ (ec. 21/23). `IS(i)` = 2 si β_s > 0 (presente; la fracción de i en los fluidos queda fijada por el equilibrio con el sólido), 1 si no. Si en un paso cambia el estado de algún sólido, el paso se reduce para que cambie uno solo (interpolación con `RMIN`) y se actualiza `IS`.
- **Salida**: `XVL(i,j)` = βⱼ αᵢⱼ/Eᵢ (= nᵢⱼ/zᵢ; con β ≤ 0 se usa −1 como marca); para el sólido, `XVL(i,NF)` = β_s/zᵢ y `SFAS(NF)` = Σ β_s.

## 4. `DSUB`: sustitución sucesiva con aceleración GDEM

Variables: ln K de las NF − 1 fases respecto de la de referencia (NT = N·(NF − 1) valores, `YOLD`). Cada paso de sustitución es `PITON` (β y composiciones dados los K) seguido de `NTOPI` (nuevos φ, nuevos ln K, G y `GNORM`).

Libro (cap. 11 §3, p. 289): *"The general dominant eigenvalue method of order 2 remains our preferred choice, with about 3 acceleration cycles, each consisting of 5 successive substitution steps"*, y la verificación de que G disminuya después de cada extrapolación es *"mandatory"*. `DSUB` usa `M` = 4 (GDEM de orden M − 2 = 2), `LMAX` = 4 ciclos de M + 1 = 5 pasos.

```
inicio (etiqueta 5):
    si NF = 1: GNORM = 0; fin
    NTOPI en el estado actual -> G, ln K (YOLD); GMIN = G
    para ciclo L = 1..4:
        repetir (etiqueta 40, contadores ISO, ICOR):
            para paso KK = 1..5:
                PITON(YOLD) -> β, XVL;  NTOPI -> G, ln K nuevos (GRAD)
                si KK = 1 y G > GMIN + 1e-12:        # la extrapolación empeoró G
                    restaurar β; YOLD = (YNEW + YOLD)/2   (o YNEW, si ISO > 2 o último ciclo)
                    ICOR = ICOR + 1
                    si último ciclo o ICOR > 4: terminar el ciclo
                    si no: volver a "repetir"
                si G <= GMIN + 1e-12:
                    GMIN = G; guardar XVL como mejor resultado (YVAL)
                    si KK = 1 y hay sólido nuevo (NTOPI): agregar fase sólida; volver a inicio
                    quitar fases con β = 0 (si se quitó alguna: volver a inicio)
                    si GNORM < GLIM: fin (convergido)
                    si último ciclo: terminar el ciclo
                guardar el paso: WORK(:,KK-1) = GRAD (KK >= 2); YOLD = GRAD
        # extrapolación GDEM con las 4 iteraciones guardadas
        ΔW_k = WORK(:,k+1) - WORK(:,k),  k = 1..3
        B(i,j) = ΔW_i·ΔW_j;  si B(3,3) < 1e-20: fin (convergido, evita underflow)
        resolver para c: filas 1..2 de B·c = 0, c₃ = 1
        YOLD = Σ c_j WORK(:,j+1) / Σ c_j          # extrapolación
        salvaguardas: si el desplazamiento máximo supera 0.5 o va en sentido contrario
        al último paso de sustitución (producto escalar < 0), se escala a 0.5 y, si hace
        falta, se invierte el sentido
fin (etiqueta 440):
    si hay sólido nuevo: agregar fase sólida; volver a inicio
    XVL = mejor resultado; imprimir GMIN y GNORM
```

La extrapolación es el GDEM de Crowe y Nishio: se busca la combinación de las últimas diferencias ΔW que se anula (coeficientes del polinomio característico con c₃ = 1) y se extrapola a v∞ = Σ cⱼ vⱼ₊₁/Σ cⱼ, eliminando las dos contribuciones dominantes del error (en el libro, cap. 10 §4, ecs. 28–33, se deduce la versión de un término).

Un comentario del código dice *"And this is where the Broyden Method used to be"*: antes del final había un Broyden, después reemplazado por el paso a `MURML` + `PHASN`.

## 5. Observaciones

1. `GLIM` = 1e-16 sobre `GNORM` (suma de cuadrados): equivale a una diferencia de potenciales químicos ponderada de ~1e-8. Con esa exigencia, `DSUB` casi siempre termina sin converger del todo y deja el ajuste final a `MURML` + `PHASN`, que es lo que propone el libro ("the subsequent switch to second order methods is required much more frequently than for two-phase mixtures").
2. `PITON` no verifica que Q disminuya (el libro reduce el paso a la mitad si Q aumenta); usa un recorte heurístico (5·máx |Δβ|) y el recorte a una β nula. Es robusto en la práctica porque Q es convexa, pero el porte puede seguir al libro.
3. `PITON` reactiva fases inactivas durante la iteración (en cuanto gⱼ < 0), no al final como el libro (paso v); lo hace de a una por vez.
4. En `PITON`, el lazo que desacopla una fase inactiva recorre `K = 1..NF` en lugar de `1..NR` (inocuo: la matriz tiene dimensión `NFM+2`).
5. En `NTOPI` (l. 2345–2346 y 2365–2366) se calcula nᵢⱼ con el `XVL` anterior y recién después se pone `XVL` = 0 si β = 0: el `X` que se pasa a `SRK` es el del estado previo. A revisar en el porte.
6. `DSUB` vuelve al inicio (y recalcula todo) cada vez que agrega un sólido o quita una fase.

## 6. Para el porte

- `PITON` → Rachford-Rice multifásico como rutina independiente, siguiendo el libro (§1–§2: Q, búsqueda lineal, reactivación al final, sólidos puros), validada contra `PITON` con los mismos K. Sirve también para el flash L-V (caso F = 2) y para el flash reactivo.
- `NTOPI` → evaluación de las fases con `lnphi_TP`: G, `GNORM`, ln K. La detección de sólidos queda junto al tratamiento de sólidos puros.
- `DSUB` → sustitución sucesiva con GDEM de orden 2, con la verificación de G (estructura del pseudocódigo de §4), sin `goto`. El GDEM también puede acelerar el flash L-V.
