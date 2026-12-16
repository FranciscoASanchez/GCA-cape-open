# -*- coding: utf-8 -*-
"""Content of the document on the volume solver. Blocks:
  ('title'|'authors'|'affil'|'h1'|'h2'|'p'|'biblio'|'code', text)
  ('eq', starmath, label)       display equation, numbered
  ('ul', [items])               bullet list
  ('fig', name, label, caption) figure (SVG from build_diagrams), width in cm optional as 5th element
  ('table', label, caption, widths, rows)   rows[0] is the header
Inline markup: _{sub} ^{sup} `code` **bold** *italic* $starmath$; references {eq:x} {fig:x} {tab:x}."""

DOC = [
("title", "Solver de volumen de la GCA-EoS: formulación, algoritmo e implementación"),
("authors", "Francisco A. Sánchez"),
("affil", "Proyecto GCA-cape-open · módulo `volume_solver` (`src/volume_solver.f90`) · diciembre de 2026"),

("h1", "Introducción"),
("p", "Toda evaluación de propiedades con una ecuación de estado explícita en la presión empieza por resolver el "
      "volumen: dados T, P y la composición n, encontrar V tal que P(T, V, n) = P^{s}, donde P^{s} es la presión "
      "especificada. En una ecuación cúbica eso es un polinomio; en la GCA-EoS, como en las ecuaciones SAFT, P no es "
      "polinómica en V, puede tener más de una raíz y cada evaluación es cara: el término atractivo tiene una regla de "
      "mezcla no aleatoria que depende de la densidad y el asociativo requiere resolver las fracciones de sitios no "
      "asociados X_{s} en cada volumen."),
("p", "El módulo `volume_solver` resuelve ese problema en forma agnóstica del modelo: solo usa la energía de Helmholtz "
      "residual y sus derivadas en V a través del despachador `thermo_Ar`. Combina dos ideas:"),
("ul", ["la **clasificación de la isoterma** de Topliss, Dimitrelis y Prausnitz (1988): localizar la inflexión y, si hace "
        "falta, las espinodales de P(η), para decidir si la raíz pedida existe y resolverla en un intervalo donde P es "
        "monótona;",
        "un **camino rápido** con el método de Halley salvaguardado por un intervalo, que evita la clasificación cuando "
        "la raíz encontrada se puede *probar* con la curvatura de la isoterma."]),
("p", "Reemplaza a la rutina `ZMAX` de la GCA anterior, conservando su interfaz (argumentos `iTyp`, `iGues`, Z e `IC`), "
      "que es la que usan los programas de equilibrio (GC3, TPfractionFlash). Unidades del núcleo: T en K, P en bar, V en L, "
      "n en mol; R = 0.08314472 L bar/(mol K)."),

("h1", "Planteo"),
("h2", "Presión, variable de empaquetamiento y derivadas"),
("p", "Con A^{r}(T, V, n) la energía de Helmholtz residual y A^{r}_{V}, A^{r}_{VV}, A^{r}_{VVV} sus derivadas en V a T y n "
      "constantes (`ArV`, `ArV2`, `ArV3` en el código), la presión es"),
("eq", "P = {n R T} over V - A^r_V", "P"),
("p", "El solver trabaja en la variable"),
("eq", "%eta = b over V , \"   \" b = %pi over 6 sum from i n_i d_i^3 (T)", "eta"),
("p", "que en la GCA es la fracción de empaquetamiento de las esferas duras (b es el covolumen que devuelve "
      "`thermo_covolume`; cada modelo da el suyo). Con T y n fijos, η es proporcional a la densidad molar ρ = n/V, y "
      "η ∈ (0, 1): la presión diverge en η → 1. El factor de compresibilidad es"),
("eq", "Z = {P V} over {n R T} = {b P} over {%eta n R T}", "Z"),
("p", "Las derivadas de P respecto de η salen de una sola evaluación del modelo:"),
("eq", "{partial P} over {partial %eta} = {n R T + V^2 A^r_{VV}} over b", "dP"),
("eq", "{partial^2 P} over {partial %eta^2} = - {V^3} over {b^2} left( 2 A^r_{VV} + V A^r_{VVV} right)", "d2P"),
("p", "El término de gas ideal no aparece en {eq:d2P} porque es lineal en η. Por eso el modelo debe proveer A^{r}_{VVV}: "
      "la GCA la calcula siempre (es barata: dos momentos más en el lazo atractivo y una sustitución hacia atrás en la "
      "asociación) y la usan el método de Halley, la etiqueta de fase y la búsqueda de inflexión y espinodales."),

("h2", "Forma de las isotermas"),
("p", "Topliss et al. (1988) suponen que P(0) = 0, que ∂P/∂η → nRT/b > 0 en η → 0 y que ∂P/∂η tiene a lo sumo un mínimo "
      "en (0, 1). Con esos supuestos, P(η) a T y n fijos es de uno de tres tipos ({fig:isotermas}):"),
("ul", ["**tipo A**: con un máximo (espinodal del vapor, η_{max}) y un mínimo (espinodal del líquido, η_{min}), el lazo "
        "de van der Waals; hasta tres raíces, de las cuales la intermedia tiene ∂P/∂η < 0 y nunca se devuelve;",
        "**tipo B**: monótona creciente con una inflexión η_{inf} (∂P/∂η > 0 en su mínimo); raíz única;",
        "**tipo C**: monótona y convexa, sin inflexión; raíz única."]),
("fig", "isotermas", "isotermas", "Los tres tipos de isoterma P(η), ilustrados con la ecuación de van der Waals. En el tipo A "
        "se marcan la inflexión η_{inf}, las espinodales η_{max} y η_{min} y las raíces de una presión P^{s} dentro del lazo "
        "(V, vapor; L, líquido; la intermedia es mecánicamente inestable).", 16.0),
("p", "El tipo C se reconoce en el límite de baja densidad. Con el desarrollo del virial P = (nRT/V)(1 + nB_{2}/V + …), "
      "B_{2} el segundo coeficiente del virial (molar),"),
("eq", "lim from {%eta toward 0} left( {partial^2 P} over {partial %eta^2} right) = {2 n^2 R T B_2} over {b^2}", "C"),
("p", "de modo que la isoterma no tiene inflexión cuando B_{2} ≥ 0, es decir, por encima de la temperatura de Boyle de esa "
      "composición. Un gas rico en H_{2} (T_{Boyle} ≈ 110 K) es de tipo C a temperatura ambiente y es una fase vapor "
      "legítima."),
("p", "El supuesto de una sola inflexión no está garantizado para modelos con asociación: para PC-SAFT se informaron "
      "isotermas con más de tres raíces a baja temperatura (Privat et al., 2010). Para la GCA se verificó en todos los "
      "barridos de prueba, incluida el agua pura de 280 a 900 K (sección {sec:verif}), y la prueba lo sigue controlando."),

("h2", "Etiqueta de fase"),
("p", "La etiqueta que devuelve el solver es **mecánica y referencial**: −1 (vapor) si la raíz está del lado de baja "
      "densidad de la inflexión, +1 (líquido) si está del lado de alta densidad, y 0 (fluido) en una isoterma de tipo C. "
      "La etiqueta 2 (sólido puro) la usa GC3 y no la produce este solver. En una raíz, el criterio equivale al signo de "
      "{eq:d2P}: ∂^{2}P/∂η^{2} < 0 en la rama de vapor de un tipo A o B y > 0 en la de líquido."),
("p", "No sirve, en cambio, el signo de ∂^{2}P/∂V^{2}:"),
("eq", "{partial^2 P} over {partial V^2} = {%eta^3} over {b^2} left( 2 {partial P} over {partial %eta} + %eta "
       "{partial^2 P} over {partial %eta^2} right)", "d2PdV2"),
("p", "es positivo en ambas ramas estables, porque el primer término domina donde ∂P/∂η es grande (en el gas ideal, "
      "∂^{2}P/∂V^{2} = 2nRT/V^{3} > 0 con ∂^{2}P/∂η^{2} = 0)."),
("p", "Cerca del punto crítico de la mezcla, una fase vapor de equilibrio puede quedar del lado de alta densidad de la "
      "inflexión (Topliss et al., 1988, fig. 2) y salir etiquetada como líquido. Por eso los algoritmos de equilibrio usan "
      "la etiqueta para elegir estimaciones y raíces, pero deciden con la energía de Gibbs y la prueba de estabilidad."),

("h1", "Algoritmo"),
("h2", "Interfaz"),
("p", "La rutina pública es `Z_TP` ({tab:interfaz}). Conserva la semántica de `ZMAX`: el arreglo Z(2) lleva la "
      "estimación y el resultado (Z(1) vapor, Z(2) líquido) y, si la fase pedida no existe, se devuelve la otra con "
      "IC = −1."),
("table", "interfaz", "Argumentos de `Z_TP`(model, NC, T, P, n, iTyp, iGues, Z, label, IC [, var, nEval, work, V]).",
 [3.0, 13.0],
 [["Argumento", "Significado"],
  ["`iTyp`", "−1: vapor (resultado en Z(1)); +1: líquido (en Z(2)); 0: ambas raíces si existen, e IC indica la de menor G "
             "(−1 vapor, +1 líquido), como en `ZMAX`."],
  ["`iGues`", "0: sin estimación; > 0: Z(1) (vapor) o Z(2) (líquido) traen una estimación (solo con iTyp ≠ 0)."],
  ["`Z(2)`", "Entrada: estimación. Salida: Z del vapor y del líquido."],
  ["`label(2)`", "Etiqueta de Z(1) y Z(2): −1 vapor, +1 líquido, 0 fluido."],
  ["`IC`", "1: se encontró la fase pedida (o la raíz es única: tipos B y C); −1: la fase pedida no existe (tipo A) y se "
           "devuelve la otra. Con iTyp = 0: −1 si el vapor tiene menor G."],
  ["`var`", "Variable de los pasos de Halley (sección {sec:root}); por defecto η."],
  ["`nEval`", "Número de evaluaciones del modelo."],
  ["`work`", "Área de trabajo de quien llama (sección {sec:reuso}); sin ella, una local."],
  ["`V(2)`", "Volumen [L] exactamente como se evaluó (para reutilizar cálculos en esa V)."]]),
("p", "La rutina `isotherm_classify` (sección {sec:clasif}) es también pública: devuelve el tipo de isoterma, la "
      "inflexión y, si se piden, las espinodales con sus presiones, y sirve para inicializar otros cálculos."),

("h2", "Esquema general"),
("p", "`Z_TP` tiene tres pasos ({fig:Z_TP}): el camino rápido, la clasificación (solo si alguna raíz no quedó probada) "
      "y el camino robusto (solo en isotermas de tipo A). Lo que se calculó en un paso se reutiliza en los siguientes."),
("fig", "Z_TP", "Z_TP", "Esquema general de `Z_TP`.", 15.0),

("h2", "Camino rápido y raíces probadas"),
("p", "Para cada fase pedida se busca una raíz con `root_eta` (sección {sec:root}) en el intervalo (0, 1), que siempre "
      "encierra una raíz porque P(0) = 0 < P^{s} y P → ∞ en η → 1. El punto de partida es:"),
("ul", ["con estimación (iGues > 0 e iTyp ≠ 0), η = bP^{s}/(Z n RT) con la Z dada;",
        "sin estimación, el gas ideal η_{IG} = bP^{s}/(nRT) para el vapor y η = 0.5 para el líquido."]),
("p", "Una raíz que converge con ∂P/∂η > 0 se etiqueta con el signo de ∂^{2}P/∂η^{2}. Si es positivo, hace falta una "
      "evaluación más, en η_{0} = 10^{−6}, para distinguir un líquido de una isoterma de tipo C (ecuación {eq:C})."),
("p", "Con una sola inflexión, una raíz con ∂P/∂η > 0 y ∂^{2}P/∂η^{2} < 0 está en la rama creciente por debajo de la "
      "inflexión: es **la** raíz de vapor. Una con ∂^{2}P/∂η^{2} > 0 está por encima de la espinodal del líquido: es "
      "**la** raíz de líquido (o la única de un tipo C). Esas raíces quedan *probadas* y no hace falta clasificar la "
      "isoterma. Además, una raíz del otro tipo también sirve: si la búsqueda del vapor llegó a una raíz con "
      "∂^{2}P/∂η^{2} > 0, esa es la raíz de líquido. Si todas las fases pedidas quedaron probadas, `Z_TP` termina."),
("p", "Con una estimación cercana el camino rápido acepta en 2 a 5 evaluaciones, como `ZMAX`. Se cae al camino robusto "
      "cuando la raíz encontrada es del otro tipo y no se sabe si existe la pedida, o cuando la búsqueda no converge."),

("h2", "Clasificación de la isoterma", "clasif"),
("p", "La clasificación ({fig:clasificacion}) no depende de P^{s}: es una propiedad de la isoterma a T y n."),
("ul", ["Se evalúa en η_{0} = 10^{−6}: si ∂^{2}P/∂η^{2} ≥ 0, la isoterma es de tipo C (ecuación {eq:C}).",
        "Se busca una cota superior η_{hi} con ∂P/∂η > 0 y ∂^{2}P/∂η^{2} > 0 en la sucesión "
        "η_{hi} = 1 − 0.6·2^{−k}, k = 0, 1, … (0.4, 0.7, 0.85, …).",
        "La inflexión η_{inf} es el cero de ∂^{2}P/∂η^{2} en (η_{0}, η_{hi}). No hay derivada de esa función (haría falta "
        "A^{r}_{VVVV}), así que se usa la *regula falsi* modificada (Illinois; Dowell y Jarratt, 1971) en ln η, porque "
        "∂^{2}P/∂η^{2} varía varios órdenes entre η → 0 y el líquido; la primera evaluación es en η = 0.13, una fracción "
        "de empaquetamiento típica del punto crítico. Basta una tolerancia de 10^{−3}·η: ∂P/∂η es plana en su mínimo y el "
        "error en su signo es de segundo orden.",
        "Si ∂P/∂η > 0 en η_{inf}, la isoterma es de tipo B; si no, de tipo A.",
        "Las espinodales del tipo A se calculan solo si hacen falta: η_{max} es el cero de ∂P/∂η en (η_{0}, η_{inf}) y "
        "η_{min}, el de (η_{inf}, η_{hi}), con Newton usando ∂^{2}P/∂η^{2} como derivada,"]),
("eq", "%eta_{k+1} = %eta_k - {partial P / partial %eta} over {partial^2 P / partial %eta^2}", "spin"),
("p", "salvaguardado por bisección y con tolerancia 10^{−12}·η. Con ellas se guardan P_{max} = P(η_{max}) y "
      "P_{min} = P(η_{min})."),
("fig", "clasificacion", "clasificacion", "Clasificación de la isoterma (`isotherm_classify`).", 15.0),

("h2", "Camino robusto"),
("p", "Primero se asegura una cota superior para la raíz: desde η_{hi}, hi ← 1 − (1 − hi)/2 hasta que P(hi) > P^{s} con "
      "∂P/∂η > 0. En una isoterma de tipo B o C la raíz es única y se resuelve en (0, hi) desde min(η_{IG}, hi/2); se "
      "asigna a la fase pedida y, con iTyp = 0, a la que indica su etiqueta."),
("p", "En el tipo A, las espinodales se evitan cuando el valor de P en la inflexión alcanza para decidir "
      "({fig:robusto_vapor} y {fig:robusto_liquido}):"),
("ul", ["si P(η_{inf}) ≥ P^{s}, hay una sola raíz en (0, η_{inf}), la de vapor: P crece hasta P_{max} ≥ P(η_{inf}) y "
        "después baja hasta P(η_{inf}) sin cruzar P^{s};",
        "si P(η_{inf}) ≤ P^{s}, hay una sola raíz en (η_{inf}, hi), la de líquido, por el razonamiento simétrico;",
        "en los demás casos hacen falta las espinodales, y la raíz existe si y solo si P^{s} ≤ P_{max} (vapor) o "
        "P^{s} ≥ P_{min} (líquido). Ese es el criterio de existencia de Topliss et al.: compara P^{s} con la presión en "
        "el extremo, en lugar de inferirlo de una iteración que no converge."]),
("p", "Para el vapor, antes de calcular las espinodales se intenta la raíz directamente desde el gas ideal en "
      "(0, η_{inf}), con 12 iteraciones como máximo: si converge con ∂P/∂η > 0 por debajo de la inflexión, es la raíz de "
      "vapor (la única de la rama creciente). El intento se omite si ya se hizo en el camino rápido. Las raíces que el "
      "camino rápido ya probó no se recalculan."),
("fig", "robusto_vapor", "robusto_vapor", "Camino robusto (`roots_robust`): isotermas B y C, y raíz de vapor de una "
        "isoterma de tipo A.", 15.0),
("fig", "robusto_liquido", "robusto_liquido", "Camino robusto: raíz de líquido de una isoterma de tipo A.", 15.0),
("p", "Si la fase pedida no existe, se busca la otra y `Z_TP` la devuelve con IC = −1. Esto solo puede pasar en el tipo A; "
      "en los tipos B y C la raíz única se devuelve sin error, con su etiqueta."),

("h2", "Resolución de P(η) = Pˢ en un intervalo", "root"),
("p", "`root_eta` ({fig:root_eta}) resuelve g(η) = 0 en (lo, hi) con g(lo) < 0 < g(hi), donde g = P − P^{s}. Cada "
      "evaluación del modelo actualiza el intervalo según el signo de g, así que el intervalo siempre encierra una raíz. "
      "El paso se calcula en una variable u = φ(η) (por defecto u = η), con las derivadas transformadas"),
("eq", "g_u = {g_%eta} over {%varphi_%eta} , \"   \" g_{uu} = {g_{%eta%eta} - g_%eta {%varphi_{%eta%eta}} over "
       "{%varphi_%eta}} over {%varphi_%eta^2}", "cambio"),
("p", "y el método de Halley, de tercer orden,"),
("eq", "%DELTA u = - {2 g g_u} over {2 g_u^2 - g g_{uu}}", "halley"),
("p", "que se acepta si el denominador es positivo y |g g_{uu}/(2g_{u}^{2} − g g_{uu})| < 0.5; si no, se toma el paso de "
      "Newton Δu = −g/g_{u}. Si el nuevo η cae fuera de (lo, hi), o si ∂P/∂η ≤ 0 en el punto actual, se reemplaza por el "
      "punto medio del intervalo: geométrico si hi > 10·lo (el intervalo abarca más de un orden, típico del vapor) y "
      "aritmético si no. El criterio de convergencia es"),
("eq", "abs{P - P^s} <= 10^{-13} func max left( P^s , {n R T %eta} over b right) \"  o  \" abs{%DELTA %eta} <= 10^{-14} %eta",
       "conv"),
("p", "La escala nRTη/b = nRT/V del residuo es necesaria en un líquido a P muy baja: P = nRT/V − A^{r}_{V} no se puede "
      "resolver mejor que unas pocas unidades de redondeo de nRT/V. Se permiten 60 iteraciones (12 en el intento directo "
      "del vapor)."),
("p", "Se compararon cinco variables de paso ({tab:variables}) en los barridos de prueba. Como el intervalo se mantiene "
      "en η, cualquier transformación monótona lo preserva."),
("table", "variables", "Variables de paso de `root_eta` (argumento `var`).", [3.6, 4.4, 8.0],
 [["Constante", "u = φ(η)", "Resultado"],
  ["`VAR_ETA`", "η", "Por defecto."],
  ["`VAR_LNETA`", "ln η (= −ln V + cte.)", "Equivalente a η."],
  ["`VAR_LNETA_LNP`", "ln η, con g = ln(P/P^{s})", "Equivalente a η (lineal para el gas ideal)."],
  ["`VAR_LN1ME`", "−ln(1 − η)", "Peor, también en el líquido."],
  ["`VAR_INV1ME3`", "(1 − η)^{−3}", "Peor, también en el líquido."]]),
("fig", "root_eta", "root_eta", "Resolución de P(η) = P^{s} en un intervalo (`root_eta`): Halley salvaguardado.", 15.0),

("h2", "Resultado y comparación de G"),
("p", "Con la raíz η, Z sale de {eq:Z} y la etiqueta, de la posición respecto de la inflexión (o del camino rápido, si "
      "no se clasificó). Con iTyp = 0 y dos raíces, IC indica la de menor energía de Gibbs residual,"),
("eq", "{G^r} over {n R T} = {A^r} over {n R T} + Z - 1 - ln Z", "G"),
("p", "que usa el A^{r} de la última evaluación en cada raíz (sin evaluaciones extra si está disponible). En un tipo C con "
      "iTyp = 0, la raíz única se devuelve en ambas posiciones."),

("h1", "Reutilización de cálculos", "reuso"),
("p", "El costo del solver es el número de evaluaciones del modelo. Además de la lógica de los caminos rápido y robusto, "
      "se reutiliza todo lo que se puede, sin estado oculto: todo va en un **área de trabajo** (`thermo_work`, con "
      "`gca_work` y `assoc_work` adentro) que es una variable de quien llama, reiniciada por él con `thermo_work_reset`."),
("ul", ["**Continuación de las fracciones no asociadas.** Para el mismo T y n, el área guarda las últimas 6 evaluaciones; la siguiente arranca la "
        "iteración de X_{s} desde la más cercana en ln V, extrapolada con ∂X_{s}/∂V. Ahorra iteraciones de la rama general "
        "de la asociación (NST > 2).",
        "**Cantidades que no dependen de V** (n·ν, q̃, θ, s, λ_{1–3} en la GCA), guardadas para T y n iguales.",
        "**Etapa V.** `Z_TP` devuelve el V exacto de la última evaluación; `lnphi_TP` reutiliza todo lo que depende de V en "
        "ese punto al pedir las derivadas en n, en lugar de recalcularlo (la división de la GCA vieja entre `ZMAX` y "
        "`GCEOS`, sin estado global).",
        "**Entre llamadas.** Los algoritmos de equilibrio siguen la raíz de cada fase con el Z anterior como estimación "
        "(`lnphi_root`, camino rápido) y la verifican con una evaluación completa (iTyp = 0) solo al empezar y al "
        "converger. El volumen se puede extrapolar a una nueva (T, P, x) con V, los volúmenes molares parciales y "
        "∂V/∂T, ∂V/∂P (`volume_memory`, `Z_extrapolate`), que salen sin costo de las derivadas de ln φ:"]),
("eq", "left( {partial V} over {partial n_i} right)_{T,P} = - {left( partial P / partial n_i right)_{T,V}} over "
       "{left( partial P / partial V right)_{T,n}} , \"   \" left( {partial V} over {partial T} right)_{P,n} = - "
       "{left( partial P / partial T right)_{V,n}} over {left( partial P / partial V right)_{T,n}}", "Vn"),

("h1", "Verificación y rendimiento", "verif"),
("p", "**Barridos** (`test/vol_barrido.f90`, `make vol`): seis sistemas, incluida el agua pura, T de 250 a 900 K (1200 a "
      "4000 K para el tipo C) y P de 10^{−5} a 10^{3} bar. En cada punto se verifica el residuo (≤ 10^{−9} relativo a "
      "max(P, nRT/V)), ∂P/∂η > 0, que las raíces extremas coincidan con las de un barrido fino independiente, la coherencia "
      "entre los valores de iTyp y el camino rápido. Resultado: **0 fallas**. El supuesto de una sola inflexión se cumplió "
      "en todos los casos."),
("p", "**Comparación con ZMAX** (GCA vieja con el parche de las derivadas de X_{s}): el mismo Z en todos los puntos, "
      "salvo el vapor a 10^{−5} atm (≈ 2·10^{−7}, por la tolerancia absoluta en ρ de `ZMAX`). Las diferencias de IC son "
      "errores de diagnóstico de `ZMAX`: marca como fase incorrecta raíces únicas de isotermas B y C, y devuelve la raíz "
      "de líquido con IC = 1 cuando se pide vapor por encima de la espinodal del vapor (por ejemplo, 250 K y 215 atm), "
      "donde el solver nuevo informa IC = −1."),
("p", "**Rendimiento** ({tab:rendimiento}; `make rendimiento`, 4 sistemas, 8 temperaturas × 25 presiones). La "
      "evaluación de la GCA cuesta 0.16 µs sin asociación, 0.29–0.36 µs con NST ≤ 2 (X_{s} analítica) y 0.82 µs con "
      "NST = 4 usando el área de trabajo (1.69 µs sin ella). `ZMAX` hace evaluaciones algo más baratas (solo P y ∂P/∂ρ, "
      "sin A^{r}_{VVV}, en base molar) y necesita más cuando no tiene estimación. A^{r}_{VVV} cuesta 13–19 % por "
      "evaluación, y Halley ahorra 14–28 % de las evaluaciones frente a Newton."),
("table", "rendimiento", "Evaluaciones medias por llamada (`ZMAX` / nuevo) y cociente de tiempos `ZMAX`/nuevo (> 1: el "
          "nuevo es más rápido).", [5.2, 3.6, 3.6, 3.6],
 [["Caso", "NST = 2", "NST = 1 (1A)", "NST = 4"],
  ["iTyp = 0 sin estimación (GC3)", "30 / 21; 0.46–0.57", "50 / 21; 1.00", "31 / 20; 1.13"],
  ["Vapor sin estimación", "4 / 9; 0.25–0.29", "5 / 8; 0.37", "4 / 9; 0.38"],
  ["Líquido sin estimación", "30 / 12; 0.79–0.94", "50 / 13; 1.58", "31 / 12; 1.90"],
  ["Vapor con estimación", "3.0 / 2.6; 0.66–0.70", "3.1 / 2.8; 0.74", "3.0 / 2.6; 0.92"],
  ["Líquido con estimación", "3.0 / 5.0; 0.35–0.36", "3.0 / 5.0; 0.40", "3.0 / 5.0; 0.54"]]),
("p", "A nivel de fugacidades (`lnphi_TP` contra `GCEOS` de la GCA vieja, cada uno con su solver), el nuevo es igual de "
      "rápido o más sin estimación (cociente 0.87–1.09) y algo más lento con estimación (0.65–0.80). En el flash "
      "multifásico, el solver llegó a ser el 91 % del tiempo cuando toda evaluación pedía la raíz de menor G sin "
      "estimación (20 a 28 evaluaciones); siguiendo la raíz de cada fase, una evaluación cuesta 3.4–3.8 evaluaciones del "
      "modelo y el flash se hizo 2.3 veces más rápido."),

("h1", "Diferencias con ZMAX"),
("table", "zmax", "`ZMAX` (GCA 1.13.6.2) frente a `volume_solver`.", [3.4, 6.3, 6.3],
 [["Aspecto", "`ZMAX`", "`volume_solver`"],
  ["Variable", "ρ (molar)", "η = b/V ∈ (0, 1)"],
  ["Estimaciones", "virial (vapor), Rackett con x_{i} ≥ 0.01 (líquido)", "gas ideal (vapor), η = 0.5 (líquido), o la "
   "Z de quien llama"],
  ["Iteración", "Newton con pasos limitados a 5 % (líquido) o 20 % (vapor) de ρ", "Halley salvaguardado por un intervalo "
   "que encierra la raíz"],
  ["Búsqueda robusta", "marcha de 4 % en ρ hasta un cambio de signo, sin control del polo η = 1", "clasificación de "
   "Topliss: inflexión y espinodales en intervalos acotados"],
  ["Fase inexistente", "inferida: residuo grande, ∂P/∂ρ < 0 o la iteración líquida que va hacia el gas", "comparación de "
   "P^{s} con P en la inflexión o en la espinodal"],
  ["Convergencia", "|Δρ| < 10^{−16} mol/cm^{3} (absoluta), 20 iteraciones", "residuo relativo (ecuación {eq:conv}), 60 "
   "iteraciones"],
  ["Etiqueta", "solo IC", "−1, +1 o 0 por la inflexión, e IC"],
  ["Estado", "momentos, X_{s} y el hessiano de la asociación en `COMMON`", "área de trabajo de quien llama"],
  ["Derivadas", "P y ∂P/∂ρ", "también ∂^{2}P/∂η^{2} (A^{r}_{VVV})"]]),
("p", "Además, en un caso de vainillina pura a 313.2 K y 269.7 atm `ZMAX` devuelve un volumen sin converger (Z = 1.67755 "
      "en lugar de 1.68481): arranca el vapor desde el gas ideal, apenas por encima del covolumen, agota sus 20 "
      "iteraciones del lado del polo, y el control del líquido compara contra ese valor sin converger. El solver nuevo no "
      "tiene ese modo de falla."),

("h1", "Limitaciones y trabajo pendiente"),
("ul", ["El supuesto de una sola inflexión no está garantizado con asociación. No hay todavía un respaldo por barrido "
        "de P(η) para cuando se viole.",
        "La etiqueta es mecánica: cerca del punto crítico de la mezcla puede no coincidir con la fase termodinámica.",
        "Demostrar que una fase no existe sigue siendo caro (clasificación y espinodal).",
        "En el líquido con estimación, una de las ~5 evaluaciones es solo para distinguir un tipo C de un líquido.",
        "Con NST ≤ 2 la evaluación cuesta el doble que en `ZMAX` (arreglos automáticos al entrar, momentos extra y "
        "∂^{2}X_{s}/∂V^{2} para A^{r}_{VVV})."]),

("h1", "Referencias"),
("biblio", "Dowell, M., Jarratt, P. (1971). A modified regula falsi method for computing the root of an equation. "
           "*BIT* 11, 168–174."),
("biblio", "Gros, H. P., Bottini, S. B., Brignole, E. A. (1996). A group contribution equation of state for associating "
           "mixtures. *Fluid Phase Equilib.* 116, 537–544."),
("biblio", "Michelsen, M. L., Mollerup, J. M. (2007). *Thermodynamic Models: Fundamentals & Computational Aspects*, 2.ª ed. "
           "Tie-Line Publications, Holte."),
("biblio", "Privat, R., Gani, R., Jaubert, J.-N. (2010). Are safe results obtained when the PC-SAFT equation of state is "
           "applied to ordinary pure chemicals? *Fluid Phase Equilib.* 295, 76–92."),
("biblio", "Skjold-Jørgensen, S. (1984). Gas solubility calculations. II. Application of a new group-contribution "
           "equation of state. *Fluid Phase Equilib.* 16, 317–351."),
("biblio", "Topliss, R. J., Dimitrelis, D., Prausnitz, J. M. (1988). Computational aspects of a non-cubic equation of "
           "state for phase-equilibrium calculations. Effect of density-dependent mixing rules. *Comput. Chem. Eng.* 12, "
           "483–489."),
]
