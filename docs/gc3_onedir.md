# `ONEDIR` (GC3): búsqueda unidimensional a lo largo del autovector del menor autovalor

Fecha: 2026-11-26. Fuente: `~/Dropbox/Fortran/GC3/src/GC3-1.5.3.1.f90`, líneas 1068–1483.

## 1. Qué método es

Es el **primero de los dos métodos para fases casi críticas** de Michelsen (1982), *The isothermal flash problem. Part I. Stability*, Fluid Phase Equilibria 9: 1–19, sección "Selecting initial estimates", ecuaciones 32 a 37 y figura 6 ("Tangent plane distance along eigenvector for smallest eigenvalue"). El segundo método de esa sección usa el volumen como parámetro.

El encabezado original de la rutina en GC3 (l. 1059–1066) sí le da nombre: ***"O N E D I M E N S I O N A L E I G E N V E C T O R S E A R C H R O U T I N E"***, con el comentario *"This subroutine is a very powerful tool for locating close minima (i.e. critical behaviour), but the routine has not yet been extensively tested. Except for time consumption, it will however never do any harm. It can be decoupled in a simple manner"*. Es decir, **búsqueda unidimensional sobre el autovector**, de Michelsen.

En el artículo, Michelsen no le da nombre: lo presenta como "a one-dimensional search of g*(d)" a lo largo del autovector del menor autovalor del hessiano en la solución trivial, y lo describe como una extensión del criterio de definición positiva (estabilidad intrínseca). Por eso no aparece buscando "one-dimensional eigenvalue search". Para buscar en la literatura posterior sirven: *minimum eigenvalue*, *eigenvector of the smallest eigenvalue*, *near-critical stability analysis*, *tangent plane distance along eigenvector*. Un nombre descriptivo razonable: **búsqueda a lo largo del valle del menor autovalor** (*minimum-eigenvalue valley search*).

En el libro de Michelsen y Mollerup (2007, 2ª ed.) aparece solo como recomendación, sin el algoritmo: capítulo 11 (*The Multiphase Isothermal Flash*), sección 8 *Near-critical phases*, pp. 294–295. Ahí se dice que la estimación de fases casi críticas es donde más falla el procedimiento de prueba, porque el hessiano de tm es casi singular y la sustitución sucesiva avanza poco; que conviene calcular el menor autovalor y su autovector para cada fase de equilibrio, lo que es barato junto con el test de estabilidad intrínseca; y que, si el autovalor es cercano a cero, se haga una búsqueda suplementaria a lo largo de ese autovector. El detalle (trayectoria, sentido por la tercera derivada, corrección ortogonal) está solo en el artículo de 1982.

Las páginas que citan los comentarios del código son de esa edición del libro:

- **p. 236, ec. 22** (cap. 9, *Stability Analysis and Critical Points*): hessiano de tm respecto de αᵢ = 2√Wᵢ, Hᵢⱼ = δᵢⱼ + √(WᵢWⱼ) ∂ln φᵢ/∂Wⱼ + ½(gᵢ/αᵢ)δᵢⱼ. En la solución trivial (W = z, g = 0) es exactamente la **B** de `ONEDIR`. El comentario de la línea 1123 ("maybe it's equation 22 on page 236") es correcto.
- **p. 246, ecs. 51–53** (cap. 9, cálculo del punto crítico): la matriz escalada M′ᵢⱼ = √(zᵢzⱼ) Mᵢⱼ y el autovector de su menor autovalor, obtenido por iteración inversa con una sola factorización. Es la misma maquinaria, aplicada allí a la primera condición de criticidad (λ₁ = 0).
- **p. 260, ec. 33** (cap. 10, sustitución sucesiva acelerada, método del autovalor dominante): estimación de λ₁ como cociente de productos escalares de diferencias sucesivas. El comentario de la línea 1209 lo cita por analogía; lo que calcula `ONEDIR` es el cociente de la iteración inversa (apéndice A, sección 8, *Eigenvalues and Eigenvectors*, ec. 48, p. 376).

## 2. La idea

Notación de Michelsen (1982):

- Fase investigada de composición **z** (en GC3, cada fase fluida ya encontrada, `ZFRAC(:,KKK)`); dᵢ = ln zᵢ + ln φᵢ(z) (en el código `FR`, `F1`; en tu `Variables.odt`, frᵢ = ln(zᵢφᵢ)).
- Fase de prueba con "moles" Yᵢ y distancia al plano tangente modificada
  g\*(Y) = 1 + Σᵢ Yᵢ (ln Yᵢ + ln φᵢ(Y) − dᵢ − 1).
  La fase z es inestable si existe Y con g\* < 0.
- Variables αᵢ = 2√Yᵢ. En la solución trivial (Y = z) el hessiano de g\* respecto de α es
  **B = I + D^½ Φ D^½**, con D = diag(z) y Φᵢⱼ = n ∂ln φᵢ/∂nⱼ.

El criterio clásico de estabilidad intrínseca dice que, si B es definida positiva, la solución trivial es un mínimo local, y suele concluirse que "no hay información". Pero si el **menor autovalor λ_min de B es cercano a cero** (cerca del punto crítico o de la espinodal), g\* crece muy poco a lo largo del autovector **u** correspondiente, y los términos de orden superior pueden hacer que g\* se vuelva negativa cerca del origen:

  g\*(d) = ½ λ_min d² + (1/6) g\*'''(0) d³ + O(d⁴)          (ec. 35)

Ese mínimo negativo cercano a la solución trivial es justamente el que los métodos habituales (sustitución sucesiva o minimización desde estimaciones tipo Wilson o fases puras) tienden a perder: convergen a la solución trivial. `ONEDIR` lo busca explícitamente:

1. Calcula u y λ_min.
2. Elige el sentido de búsqueda según el **signo de la tercera derivada** (el término cúbico tiene que ser negativo).
3. Recorre el **valle** que nace en z en la dirección de u. Al alejarse, el valle se curva; en cada punto se corrige en dirección ortogonal a u para volver al fondo del valle (ecs. 36–37).
4. Si encuentra g\* < 0, la fase es inestable y el punto sirve como estimación inicial para la nueva fase.

## 3. El código, paso a paso

Para cada fase fluida existente `KKK` (las sólidas no se prueban):

### 3.1 Hessiano escalado (líneas 1092–1115)

- `Z = ZFRAC(:,KKK)`, `ZR = √Z`.
- `SRK(3, ...)` devuelve en `FX` las derivadas n ∂ln φᵢ/∂nⱼ. Se escala: `FX(i,j) = √zᵢ · FX(i,j) · √zⱼ`, o sea FX = D^½ Φ D^½ = **B − I**. (Si la diagonal es 0, se pone 1e-16.)

### 3.2 Estimación barata del autovalor: método de la potencia (líneas 1127–1183)

- Vector inicial: la columna de la diagonal de mayor módulo (**ver error 5.1**: en la práctica se usa la última columna).
- 3 iteraciones de la potencia sobre B − I; `RAT` = |My|²/(yᵀMy), una estimación del autovalor dominante de B − I. Se imprime `RAT + 1` como "Eigenvalue estim." de B.
- **Filtro**: si `RAT > −0.7`, es decir, si el autovalor estimado de B es > 0.3, la fase se considera lejos de la estabilidad límite y no se busca (salto a 410).

El método de la potencia converge al autovalor de **mayor módulo** de B − I. Cerca del crítico, el autovalor relevante de B − I se acerca a −1 y suele ser el dominante, porque para cúbicas solo uno o dos autovalores difieren apreciablemente de cero (Michelsen 1982, tabla 1). Es un filtro heurístico: si hubiera un autovalor positivo grande, taparía al negativo.

### 3.3 Autovalor y autovector exactos: iteración inversa (líneas 1185–1223)

- Se suma la identidad (`FX(i,i) + 1`): ahora `FX` = **B**, factorizada con `LU`.
- Iteración inversa (Wilkinson 1965, citada por Michelsen): v = B⁻¹y; como para un autovector v = y/λ, el cociente `SP2/SP1` = |v − y|²/((v − y)·y) = 1/λ − 1, de donde λ = 1/(`RAT` + 1). Hasta 10 iteraciones, tolerancia 1e-6 en λ.
- Al salir: `YD` = **u** (normalizado), `RAT` = **λ_min**, y **B queda factorizada** (se reutiliza para la corrección ortogonal, como dice el artículo: "B is then available in factorized form").

### 3.4 Trayectoria de búsqueda (líneas 1227–1306)

- Dirección en √Y: `YV(i) = u_i/(2√zᵢ)`, de modo que αᵢ(s) = 2√zᵢ + s·uᵢ (ec. 32), es decir √Yᵢ = √zᵢ (1 + s·`YV(i)`).
- Para componentes con s·`YV(i)` < 0 se usa √Yᵢ = √zᵢ / ((1 − sy)(1 + s²y²)) para **no generar fracciones negativas** (ec. 34).
- A partir del segundo punto se suma la **corrección cuadrática** `s²·CORR(i)` (curvatura del valle extrapolada del punto anterior). Si el resultado es ≤ 0 o la corrección domina, se reemplaza por sustitución directa, √Yᵢ = exp((dᵢ − ln φᵢ)/2).
- Parámetros del barrido: s desde `SNUL` = 0.02 hasta `SMAX` = 0.98; paso inicial `DS` = 0.03, multiplicado por 1.5 en cada avance.
- **Distancia a fases ya encontradas** (líneas 1308–1324): si el punto queda más cerca (en fracción molar al cuadrado, a la mitad) de otra fase existente que de z, se acorta `SMAX` para no converger a una fase ya conocida.

### 3.5 Evaluación en cada punto (líneas 1326–1352)

- `SRK(1, ...)` da `FP` = ln φ(Y).
- `FUN` = g\* = 1 + Σ Yᵢ(ln Yᵢ − (dᵢ − ln φᵢ) − 1). Si dᵢ − ln φᵢ < −14 (componente casi ausente), se toma √Yᵢ = exp((dᵢ − ln φᵢ)/2) por sustitución directa.
- Gradiente respecto de α: `GRD(i)` = √Yᵢ (ln Yᵢ + ln φᵢ − dᵢ) = **q**.
- `XPR` = q·u (gradiente proyectado sobre el autovector); `GY` = q·u/(s λ_min). En un valle exactamente cuadrático, `GY` = 1.

### 3.6 Elección del sentido: tercera derivada (líneas 1357–1369)

- `TN` = (`GY` − 1) λ/s ≈ ½ g\*'''(0) (de q·u = λs + ½ g\*''' s² + …).
- En el primer punto (`IG` = 0): si el término cúbico no es negativo en este sentido (`TN·s ≥ 0`), se invierte u (y `YV`) y se vuelve a empezar (como máximo una vez, `IST`). Es la regla de la ec. 35.

### 3.7 Corrección ortogonal hacia el fondo del valle (líneas 1373–1394; ecs. 36–37)

- Componente del gradiente ortogonal a u: `GDG` = q − (q·u) u.
- Paso de Newton en ese subespacio con la B ya factorizada: `BACK` resuelve B δ = `GDG`.
- Ganancia predicha por la expansión de 2º orden: el código calcula `GAIN` = ½ δ·(q + (q·u)u); como Bu = λu, δ·u = q_⊥ᵀB⁻¹u = 0, y queda `GAIN` = ½ q_⊥ᵀ B⁻¹ q_⊥ (la reducción de Newton en el subespacio ortogonal a u). Valor corregido `FUNM` = g\* − `GAIN`. (La variable `CRN` de la línea 1389 se calcula y no se usa.) Michelsen: "an actual calculation is not [needed] since g\* can be approximated using a second order expansion".
- `CORR` acumula −δ/(2s²): la corrección se aplica en el próximo punto como un término s²·`CORR` (la curvatura del valle crece como s²).
- **Solo se aceptan valores verificados**: si en el primer intento de un punto la g\* calculada y la corregida tienen distinto signo (`FUNM·FUN < 0`), se repite el punto una vez con la corrección incluida (`LOC`, salto a 195).
- Se guarda el mejor punto verificado: `FUNMIN`, `YBEST`.

### 3.8 Búsqueda del mínimo a lo largo del valle (líneas 1402–1460)

`GY` hace de derivada direccional normalizada:

- Mientras `GY` > 0 y decreciente: se avanza (`DS` × 1.5). Si `GY` empieza a crecer sin haberse hecho negativa, se abandona (no hay mínimo cercano).
- Cuando `GY` < 0 por primera vez (`INEG`): g\* ya decrece a lo largo del valle; se sigue avanzando hasta encontrar `GY` > 0 de nuevo, lo que encierra un punto estacionario (mínimo) entre `SNEG` y `SPOS`.
- Con el mínimo encerrado: **interpolación lineal inversa (secante) sobre `GY`**, `S = SNEG − GYNEG/RV`, como máximo 3 pasos (`NCN`).
- Fin del barrido: `S` = `SMAX` o se agotaron los pasos.

### 3.9 Resultado (líneas 1464–1478)

- Si `FUNMIN` < −1e-10: "Search conclusive", `RESV = FUNMIN`, `YBEST = ln Y` del mejor punto (estimación inicial de la nueva fase) y retorno inmediato (no se prueban las demás fases).
- Si no: se pasa a la siguiente fase; si ninguna da g\* < 0, `RESV = 0`.

## 4. Diagrama de flujo, sin `goto`

```
para cada fase fluida KKK:
    B - I = D^½ Φ D^½                                   (3.1)
    λ_est = potencia(B - I, 3 iteraciones) + 1          (3.2)
    si λ_est > 0.3: siguiente fase
    (λ_min, u) = iteración_inversa(B), B factorizada    (3.3)
    s = 0.02, ds = 0.03, CORR = 0, primer_punto = verdadero
    repetir:
        Y(s) = trayectoria(z, u, s) + s²·CORR            (3.4)
        g*, q = evaluar(Y)                               (3.5)
        si primer_punto y g*''' no negativa en este sentido:
            u = -u; reiniciar s                          (3.6)
        q⊥ = q - (q·u)u; δ = B⁻¹q⊥; g*_corr = g* - ½ q⊥·δ   (3.7)
        actualizar CORR; guardar el mejor g* verificado
        GY = q·u/(s λ_min)
        si GY > 0:
            si ya hubo GY < 0: mínimo encerrado -> secante sobre GY (≤ 3 pasos)
            si no y GY creció: abandonar
            si no: s = s + ds; ds = 1.5 ds
        si GY < 0: marcar; s = s + ds; ds = 1.5 ds
    hasta s = SMAX o 3 pasos de secante
    si g*_min < -1e-10: devolver ln Y_best (inestable)
```

## 5. Observaciones sobre el código

1. **Error de tipeo en la búsqueda de la mayor diagonal** (línea 1135): dice `XMAT=XMT` en lugar de `XMAX=XMT`. Con tipos implícitos `XMAT` es otra variable, `XMAX` queda en 0 y la condición `XMT < XMAX` nunca se cumple: `IMAX` termina siendo siempre `N` (la última columna). Solo afecta el vector inicial del método de la potencia (3 iteraciones de un filtro), así que el efecto es menor, pero puede hacer que el filtro de 3.2 subestime o sobrestime el autovalor en algunos casos.
2. **El filtro de 3.2 depende de que el autovalor relevante sea el dominante** de B − I. Con la iteración inversa ya disponible (3.3), podría aplicarse directamente: λ_min de B es lo que interesa. El costo es una factorización LU, despreciable frente a las evaluaciones de ln φ del barrido.
3. **Umbral de inestabilidad** −1e-10 (comentarios de versiones anteriores: −1e-5, −1e-7). Con el ruido de ln φ (~1e-12 con `lnphi_TP`) es razonable.
4. El paso `SNUL` = 0.02 puede saltear un mínimo muy cercano (lo dice el comentario original).
5. En la línea 1302 se usa `FP` del punto anterior para la sustitución directa de componentes muy chicos; es intencional (todavía no se evaluó el punto actual).

## 6. Para el porte

Es un algoritmo autocontenido, con entradas claras: z, dᵢ y las derivadas n ∂ln φ/∂n en z (todo lo da `lnphi_TP`), y ln φ en puntos de prueba. Salida: g\*_min y ln Y. Encaja como rutina independiente del módulo de estabilidad, agnóstica del modelo, llamada como último recurso cuando los métodos habituales dan la solución trivial, como en GC3. Para validarla: el ejemplo de la figura 6 de Michelsen (gas natural de 7 componentes con SRK, 199 K, 53.12 atm) cuando haya cúbicas en el núcleo; con la GCA, puntos cercanos al crítico de las mezclas de `test/tpf`.
