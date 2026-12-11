# Optimización determinista

Un problema de optimización plantea una decisión: entre todas las alternativas admisibles, ¿cuál proporciona el mejor resultado? La respuesta exige distinguir tres cuestiones: cómo representar matemáticamente la decisión, cómo caracterizar una solución óptima y cómo calcularla. En optimización determinista, las funciones y los datos del problema están fijados. Desarrollaremos primero el lenguaje de la formulación, después los procedimientos numéricos para funciones sin restricciones y, finalmente, la geometría y los certificados de optimalidad de los problemas convexos. Los ejemplos y el código permiten recorrer el mismo camino desde una formulación matemática hasta una solución computable.

## Índice

[Glosario de definiciones](Optimizacion_Definiciones.md)

[Notación matemática básica](#notación-matemática-básica)

[1. Motivación](#1-motivación)

[2. Introducción](#2-introducción)

- [2.1. Formulación, dominio efectivo y factibilidad](#21-formulación-dominio-efectivo-y-factibilidad)
- [2.2. Subniveles y epígrafo](#22-subniveles-y-epígrafo)
- [2.3. Familias de problemas y modelización](#23-familias-de-problemas-y-modelización)
- [2.4. Valor óptimo, solución y optimalidad local](#24-valor-óptimo-solución-y-optimalidad-local)
- [2.5. Problemas equivalentes: reformulación epigráfica](#25-problemas-equivalentes-reformulación-epigráfica)
- [2.6. Programación lineal, no lineal y convexidad: introducción](#26-programación-lineal-no-lineal-y-convexidad-introducción)
  - [2.6.1. Herramientas de cálculo para estudiar la optimalidad](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad)
- [2.7. Mínimos cuadrados (least squares)](#27-mínimos-cuadrados-least-squares)
  - [2.7.1. Desarrollo algebraico de la función objetivo](#271-desarrollo-algebraico-de-la-función-objetivo)
  - [2.7.2. Gradiente, hessiana y convexidad](#272-gradiente-hessiana-y-convexidad)
  - [2.7.3. Ecuaciones normales y solución](#273-ecuaciones-normales-y-solución)
- [2.8. Mínimos cuadrados ponderados y regularización](#28-mínimos-cuadrados-ponderados-y-regularización)
- [2.9. Programación lineal: primera formulación](#29-programación-lineal-primera-formulación)

[3. Optimización sin restricciones: métodos iterativos](#3-optimización-sin-restricciones-métodos-iterativos)

- [3.1. Iteraciones y existencia de solución](#31-iteraciones-y-existencia-de-solución)
- [3.2. Orden de convergencia](#32-orden-de-convergencia)
- [3.3. Dirección de descenso y esquema general](#33-dirección-de-descenso-y-esquema-general)
- [3.4. Exact line search](#34-exact-line-search)
- [3.5. Backtracking line search y Armijo](#35-backtracking-line-search-y-armijo)
- [3.6. Métodos de región de confianza (trust region)](#36-métodos-de-región-de-confianza-trust-region)
- [3.7. Gradient descent y steepest descent](#37-gradient-descent-y-steepest-descent)
- [3.8. Paso Barzilai–Borwein (BB2)](#38-paso-barzilaiborwein-bb2)
- [3.9. Newton en una dimensión: búsqueda de raíces](#39-newton-en-una-dimensión-búsqueda-de-raíces)
- [3.10. Método de la secante](#310-método-de-la-secante)
- [3.11. Newton multidimensional: dos interpretaciones](#311-newton-multidimensional-dos-interpretaciones)
- [3.12. Damped Newton y salvaguardas](#312-damped-newton-y-salvaguardas)
- [3.13. Quasi-Newton: idea general](#313-quasi-newton-idea-general)
- [3.14. Broyden: actualización de la jacobiana](#314-broyden-actualización-de-la-jacobiana)
- [3.15. BFGS: aproximación de la hessiana](#315-bfgs-aproximación-de-la-hessiana)
- [3.16. Comparación de métodos](#316-comparación-de-métodos)

[4. Optimización sin restricciones: conexión entre MATLAB y teoría](#4-optimización-sin-restricciones-conexión-entre-matlab-y-teoría)

- [4.1. Clasificación de solvers](#41-clasificación-de-solvers)
- [4.2. Nelder–Mead](#42-neldermead)
- [4.3. Sintaxis básica y gradientes analíticos](#43-sintaxis-básica-y-gradientes-analíticos)
- [4.4. Función de Rosenbrock como problema de prueba](#44-función-de-rosenbrock-como-problema-de-prueba)
- [4.5. Criterios de parada y lectura de resultados](#45-criterios-de-parada-y-lectura-de-resultados)

[5. Prácticas de optimización sin restricciones](#5-prácticas-de-optimización-sin-restricciones)

- [5.1. Ejercicio 1: comparar tres solvers sobre una función escalar](#51-ejercicio-1-comparar-tres-solvers-sobre-una-función-escalar)
- [5.2. Ejercicio 2: encontrar y clasificar todos los puntos críticos](#52-ejercicio-2-encontrar-y-clasificar-todos-los-puntos-críticos)
- [5.3. Ejercicio 3: una función no convexa dependiente de parámetros](#53-ejercicio-3-una-función-no-convexa-dependiente-de-parámetros)

[6. Solución propuesta de los ejercicios 1 y 2](#6-solución-propuesta-de-los-ejercicios-1-y-2)

- [6.1. Implementación completa del ejercicio 1](#61-implementación-completa-del-ejercicio-1)
- [6.2. Implementación completa del ejercicio 2](#62-implementación-completa-del-ejercicio-2)

[7. Optimización convexa](#7-optimización-convexa)

- [7.1. Conjuntos y funciones convexas](#71-conjuntos-y-funciones-convexas)
- [7.2. Operaciones que preservan convexidad](#72-operaciones-que-preservan-convexidad)
  - [7.2.1. Intersección, cambios afines y subniveles](#721-intersección-cambios-afines-y-subniveles)
  - [7.2.2. Construcción de funciones convexas](#722-construcción-de-funciones-convexas)
  - [7.2.3. Indicadora extendida, función soporte y norma dual](#723-indicadora-extendida-función-soporte-y-norma-dual)
  - [7.2.4. Eliminación de variables mediante el ínfimo parcial](#724-eliminación-de-variables-mediante-el-ínfimo-parcial)
  - [7.2.5. Epígrafo y convexidad](#725-epígrafo-y-convexidad)
- [7.3. Restricciones activas, inactivas y redundantes](#73-restricciones-activas-inactivas-y-redundantes)
- [7.4. Problemas equivalentes: transformaciones, holguras y epígrafo](#74-problemas-equivalentes-transformaciones-holguras-y-epígrafo)
- [7.5. Problema convexo en forma estándar](#75-problema-convexo-en-forma-estándar)
- [7.6. Teorema: todo mínimo local es global](#76-teorema-todo-mínimo-local-es-global)
  - [7.6.1. Condición de primer orden en presencia de restricciones](#761-condición-de-primer-orden-en-presencia-de-restricciones)
- [7.7. Programación lineal (LP)](#77-programación-lineal-lp)
  - [7.7.1. Un ejemplo que seguiremos hasta resolverlo](#771-un-ejemplo-que-seguiremos-hasta-resolverlo)
  - [7.7.2. El ejemplo, paso a paso](#772-el-ejemplo-paso-a-paso)
  - [7.7.3. Resultado](#773-resultado)
  - [7.7.4. Forma matricial](#774-forma-matricial)
  - [7.7.5. Los otros dos casos](#775-los-otros-dos-casos)
  - [7.7.6. Conversión matricial en el caso general](#776-conversión-matricial-en-el-caso-general)
- [7.8. Geometría y teorema de los vértices](#78-geometría-y-teorema-de-los-vértices)
  - [7.8.1. Aplicación al pentágono: resolverlo por geometría](#781-aplicación-al-pentágono-resolverlo-por-geometría)
- [7.9. Vértices, bases y soluciones básicas factibles](#79-vértices-bases-y-soluciones-básicas-factibles)
  - [7.9.1. Cada borde de la región es una variable igual a 0](#791-cada-borde-de-la-región-es-una-variable-igual-a-0)
  - [7.9.2. Cómo identificar un vértice mediante dos variables nulas](#792-cómo-identificar-un-vértice-mediante-dos-variables-nulas)
  - [7.9.3. Las 10 elecciones posibles del ejemplo](#793-las-10-elecciones-posibles-del-ejemplo)
  - [7.9.4. Vértices vecinos](#794-vértices-vecinos)
  - [7.9.5. Por qué no se prueban todas](#795-por-qué-no-se-prueban-todas)
  - [7.9.6. Si la región no está acotada](#796-si-la-región-no-está-acotada)
- [7.10. Método simplex: ejemplo paso a paso, tableau y algoritmo general](#710-método-simplex-ejemplo-paso-a-paso-tableau-y-algoritmo-general)
  - [7.10.1. La idea: elegir el vecino y determinar hasta dónde avanzar](#7101-la-idea-elegir-el-vecino-y-determinar-hasta-dónde-avanzar)
  - [7.10.2. Punto de partida: el vértice A=(0,0)](#7102-punto-de-partida-el-vértice-a00)
  - [7.10.3. Primer paso: de A a B (continúa desde A)](#7103-primer-paso-de-a-a-b-continúa-desde-a)
  - [7.10.4. Segundo paso: de B a C (continúa desde B, con la expresión recién obtenida)](#7104-segundo-paso-de-b-a-c-continúa-desde-b-con-la-expresión-recién-obtenida)
  - [7.10.5. Cuándo parar (continúa desde C)](#7105-cuándo-parar-continúa-desde-c)
  - [7.10.6. ¿Y si desde A se va al otro vecino?](#7106-y-si-desde-a-se-va-al-otro-vecino)
  - [7.10.7. Resumen de los pasos en una maximización](#7107-resumen-de-los-pasos-en-una-maximización)
  - [7.10.8. El tableau: las mismas sustituciones mediante operaciones de fila](#7108-el-tableau-las-mismas-sustituciones-mediante-operaciones-de-fila)
  - [7.10.9. Las coordenadas también cambian al cambiar de base](#7109-las-coordenadas-también-cambian-al-cambiar-de-base)
  - [7.10.10. Formulación matricial general: de dónde salen los costes reducidos](#71010-formulación-matricial-general-de-dónde-salen-los-costes-reducidos)
- [7.11. Algoritmos II: MATLAB para problemas con restricciones](#711-algoritmos-ii-matlab-para-problemas-con-restricciones)
- [7.12. De los métodos de optimización a la dualidad: cómo certificar una solución](#712-de-los-métodos-de-optimización-a-la-dualidad-cómo-certificar-una-solución)
- [7.13. Dualidad lagrangiana mediante un ejemplo completo](#713-dualidad-lagrangiana-mediante-un-ejemplo-completo)
  - [7.13.1. El problema primal: un ejemplo de una variable](#7131-el-problema-primal-un-ejemplo-de-una-variable)
  - [7.13.2. Qué queremos conseguir: una cota que certifique el mínimo](#7132-qué-queremos-conseguir-una-cota-que-certifique-el-mínimo)
  - [7.13.3. Paso 1: escribir la restricción como una desigualdad de signo fijo](#7133-paso-1-escribir-la-restricción-como-una-desigualdad-de-signo-fijo)
  - [7.13.4. Paso 2: incorporar la restricción al objetivo](#7134-paso-2-incorporar-la-restricción-al-objetivo)
  - [7.13.5. Paso 3: comparar la lagrangiana con el objetivo primal](#7135-paso-3-comparar-la-lagrangiana-con-el-objetivo-primal)
  - [7.13.6. Paso 4: minimizar la lagrangiana para cada multiplicador](#7136-paso-4-minimizar-la-lagrangiana-para-cada-multiplicador)
  - [7.13.7. Paso 5: demostrar que el mínimo de la lagrangiana es una cota inferior](#7137-paso-5-demostrar-que-el-mínimo-de-la-lagrangiana-es-una-cota-inferior)
  - [7.13.8. Paso 6: buscar el mejor multiplicador](#7138-paso-6-buscar-el-mejor-multiplicador)
- [7.14. Del ejemplo a la formulación general](#714-del-ejemplo-a-la-formulación-general)
  - [7.14.1. Incorporar todas las restricciones: la lagrangiana](#7141-incorporar-todas-las-restricciones-la-lagrangiana)
  - [7.14.2. Eliminar la variable primal: la función dual](#7142-eliminar-la-variable-primal-la-función-dual)
- [7.15. Por qué el problema dual es convexo](#715-por-qué-el-problema-dual-es-convexo)
  - [7.15.1. Dos maneras de mirar la misma lagrangiana](#7151-dos-maneras-de-mirar-la-misma-lagrangiana)
  - [7.15.2. Demostración general de concavidad](#7152-demostración-general-de-concavidad)
- [7.16. Problema dual, brecha de dualidad y certificados de optimalidad](#716-problema-dual-brecha-de-dualidad-y-certificados-de-optimalidad)
  - [7.16.1. Qué condiciones aparecen cuando las dos cotas coinciden](#7161-qué-condiciones-aparecen-cuando-las-dos-cotas-coinciden)
  - [7.16.2. Dualidad fuerte: la condición de Slater y el interior relativo](#7162-dualidad-fuerte-la-condición-de-slater-y-el-interior-relativo)
  - [7.16.3. Caracterización max-min y punto de silla de la lagrangiana](#7163-caracterización-max-min-y-punto-de-silla-de-la-lagrangiana)
  - [7.16.4. Las cuatro condiciones de Karush-Kuhn-Tucker (KKT)](#7164-las-cuatro-condiciones-de-karush-kuhn-tucker-kkt)
  - [7.16.5. Ejemplo completo: resolver KKT con dos restricciones](#7165-ejemplo-completo-resolver-kkt-con-dos-restricciones)
- [7.17. Volver al simplex: el dual de un programa lineal, paso a paso](#717-volver-al-simplex-el-dual-de-un-programa-lineal-paso-a-paso)
  - [7.17.1. Recuperar el dual lineal a partir de la lagrangiana](#7171-recuperar-el-dual-lineal-a-partir-de-la-lagrangiana)
  - [7.17.2. Generalización a la forma estándar del simplex](#7172-generalización-a-la-forma-estándar-del-simplex)
- [7.18. De KKT a los algoritmos de optimización con restricciones](#718-de-kkt-a-los-algoritmos-de-optimización-con-restricciones)

[8. Problemas con restricciones: ejemplos](#8-problemas-con-restricciones-ejemplos)

- [8.1. Ejemplo resuelto: programación lineal en dos dimensiones](#81-ejemplo-resuelto-programación-lineal-en-dos-dimensiones)
- [8.2. Ejemplo resuelto: problema de transporte](#82-ejemplo-resuelto-problema-de-transporte)

[9. Anexo: laboratorio de Newton y síntesis](#9-anexo-laboratorio-de-newton-y-síntesis)

- [9.1. Entrega de Newton: requisitos y tareas](#91-entrega-de-newton-requisitos-y-tareas)
- [9.2. Mapa conceptual](#92-mapa-conceptual)
- [9.3. Relaciones fundamentales para repasar](#93-relaciones-fundamentales-para-repasar)
- [9.4. Ejercicios de repaso](#94-ejercicios-de-repaso)

[Bibliografía complementaria](#bibliografía-complementaria)

---

## Notación matemática básica

<a id="ref-d01"></a>

**Definición (producto escalar y normas).** Para $u,v\in\mathbb R^n$, $u^Tv=\sum_i u_iv_i$. Una **norma** $\|\cdot\|$ es una función no negativa, nula solo en el vector cero, absolutamente homogénea y subaditiva. Usaremos principalmente:

$$\|x\|_1=\sum_i|x_i|,\qquad \|x\|_2=\sqrt{x^Tx},\qquad \|x\|_\infty=\max_i|x_i|.$$

<a id="ref-d02"></a>

**Definición (bola y ortogonalidad).** $B_r(x)=\{z:\|z-x\|_2<r\}$ es la bola abierta de centro $x$ y radio $r>0$; dos vectores son ortogonales cuando $u^Tv=0$. La desigualdad de Cauchy–Schwarz afirma $|u^Tv|\le\|u\|_2\|v\|_2$.

<a id="ref-d03"></a>

**Definición (ínfimo y supremo).** El ínfimo de un conjunto de números es su mayor cota inferior y el supremo su menor cota superior. No tienen por qué pertenecer al conjunto. Usaremos $\inf\varnothing=+\infty$ y $\sup\varnothing=-\infty$.

**Convención.** Los vectores son columnas, $I_n$ es la matriz identidad de tamaño $n$, y las desigualdades entre vectores se entienden componente a componente.

---

## 1. Motivación

En ciencia e ingeniería, un modelo matemático suele relacionar unas variables desconocidas con observaciones o con un resultado que deseamos controlar. Ajustar los parámetros de una regresión, reconstruir una imagen médica o astrofísica a partir de medidas indirectas, distribuir recursos o diseñar un controlador son problemas distintos en apariencia. Sin embargo, todos pueden expresarse buscando el mejor valor de una función sobre un conjunto de decisiones admisibles. La misma estructura aparece en informática, economía, finanzas, estadística, minería de datos, aprendizaje automático e ingeniería.

El primer desafío es formular bien el problema: qué representa cada variable, qué criterio determina si una alternativa es mejor que otra y qué restricciones físicas o matemáticas deben respetarse. El segundo es reconocer qué propiedades del modelo permiten resolverlo con garantías. No todos los problemas no lineales son igualmente difíciles. En particular, la **[optimización convexa](#75-problema-convexo-en-forma-estándar)** incluye los [mínimos cuadrados](#27-mínimos-cuadrados-least-squares), la [programación lineal](#77-programación-lineal-lp) y muchas otras familias que admiten algoritmos eficientes y fiables. Identificar la convexidad o encontrar una [formulación convexa equivalente](#74-problemas-equivalentes-transformaciones-holguras-y-epígrafo) puede transformar un problema aparentemente difícil en uno manejable.

El cálculo diferencial y el álgebra lineal permiten estudiar la geometría local de una función. A partir de esa información construiremos [métodos de descenso](#33-dirección-de-descenso-y-esquema-general), [Newton](#311-newton-multidimensional-dos-interpretaciones), [quasi-Newton](#313-quasi-newton-idea-general) y [regiones de confianza](#36-métodos-de-región-de-confianza-trust-region). Una vez entendidos los algoritmos sin restricciones, introduciremos la estructura geométrica de los problemas convexos, la programación lineal y la [dualidad lagrangiana](#713-dualidad-lagrangiana-mediante-un-ejemplo-completo). La dualidad permite obtener cotas y certificados de optimalidad incluso cuando el problema original no es convexo. En un tratamiento más amplio, este marco conduce también a las desigualdades generalizadas, las condiciones de optimalidad convexas y no convexas, Newton y quasi-Newton con igualdades y métodos de punto interior con desigualdades.


[↑ Volver al índice](#índice)

---

## 2. Introducción

### 2.1. Formulación, dominio efectivo y factibilidad

Comenzaremos por el objeto que se quiere optimizar, antes de pensar en el algoritmo que lo resolverá. El espacio de decisión y el conjunto factible no son lo mismo: podemos definir un coste para una alternativa que después resulte inadmisible.

<a id="ref-d04"></a>

**Definición (problema de optimización).** Sean $M\subseteq\mathbb R^n$ y una función objetivo $f_0$ definida en $M$. Un problema de minimización consiste en elegir una **variable de decisión** $x\in M$ que minimice la **función objetivo** o de coste (*objective function*) $f_0$. El conjunto $M$ se denomina **conjunto factible** (*feasible set*):

$$\min_{x\in M} f_0(x).$$

La [función objetivo](Optimizacion_Definiciones.md#d04) puede tomar valores reales extendidos, de manera que conviene precisar primero qué significa que una función esté definida en un punto.

<a id="ref-d05"></a>

Si $f:X\to Y$, $X$ es el dominio de partida y $Y$ el codominio; $f(X)=\{f(x):x\in X\}\subseteq Y$ es la imagen.

<a id="ref-d06"></a>

La recta real extendida es $\overline{\mathbb R}=\mathbb R\cup\{-\infty,+\infty\}$. Para una función $f:X\to\overline{\mathbb R}$ se define

$$\operatorname{dom} f=\{x\in X:f(x)<+\infty\}.$$

Una función es **propia** (*proper*) si su dominio efectivo no es vacío y nunca vale $-\infty$. Si no cumple alguna de estas dos condiciones, se denomina impropia (*improper*).

**Tres ingredientes de un problema de optimización.** Primero, el espacio de las variables $x=(x_1,\ldots,x_n)^T\in\mathbb R^n$; segundo, $f_0:\mathbb R^n\to\overline{\mathbb R}$; tercero, opcional, las restricciones. Antes de normalizar sus términos derechos, el problema es

$$\begin{aligned}\min_x\quad&f_0(x)\\\text{s.a.}\quad&f_i(x)\le b_i,\ i=1,\ldots,m,\\&h_j(x)=e_j,\ j=1,\ldots,p.\end{aligned}$$

<a id="ref-d07"></a>

**[Forma estándar](#75-problema-convexo-en-forma-estándar).** Una formulación con $m$ restricciones de desigualdad y $p$ restricciones de igualdad es

$$
\boxed{\begin{aligned}
\min_x\quad &f_0(x)\\
\text{s.a.}\quad &f_i(x)\leq 0,\qquad i=1,\ldots,m,\\
&h_j(x)=0,\qquad j=1,\ldots,p.
\end{aligned}}
$$

Cada función $f_i$ representa una restricción de desigualdad y cada $h_j$ una restricción de igualdad. La abreviatura «s.a.» significa «sujeto a». Si $m=p=0$, el problema no tiene restricciones explícitas. Las restricciones $f_i(x)\leq b_i$ se llevan a la forma estándar restando $b_i$; una desigualdad de tipo $\geq$ se multiplica por $-1$. Maximizar $f$ equivale a minimizar $-f$.

<a id="ref-d08"></a>

**Definición (dominio común y conjunto factible).** Para el problema en forma estándar, se definen

$$D=\bigcap_{i=0}^m\operatorname{dom} f_i\ \cap\ \bigcap_{j=1}^p\operatorname{dom}h_j,$$

$$M=\{x\in D:f_i(x)\leq0\ \forall i,\ h_j(x)=0\ \forall j\}.$$

En la formulación con cotas no normalizadas, las $b_i$ son cotas y las $e_j$ valores de igualdad; las funciones de restricción pueden tomar [valores reales extendidos](Optimizacion_Definiciones.md#d06). Con $f=(f_1,\ldots,f_m)^T$, $B=(b_1,\ldots,b_m)^T$, $h=(h_1,\ldots,h_p)^T$ y $E=(e_1,\ldots,e_p)^T$, $M=\{x\in D:f(x)\le B,\ h(x)=E\}$. La desigualdad $f(x)\le B$ incluye la frontera; la desigualdad estricta $f(x)<B$ la excluye. Las funciones $f_i-b_i$ y $h_j-e_j$ dan la forma estándar. Una igualdad entre dos funciones $g_j(x)=\tilde g_j(x)$ se escribe $h_j=g_j-\tilde g_j=0$.

<a id="ref-d09"></a>

El problema es **factible** si $M\neq\varnothing$; en caso contrario es infactible. En general $M\subseteq D\subseteq\mathbb R^n$. El valor $+\infty$ permite representar puntos excluidos mediante la función objetivo. Por ejemplo, extender $-\log x$ con $+\infty$ para $x\le0$ permite definirla en $\mathbb R$ con dominio efectivo $(0,\infty)$. Es propia; la función idénticamente $+\infty$ no lo es.

<img src="figures/01_dominio.svg" alt="Figura 1. dominio" width="536">

*Figura 1. Dominio y [conjunto factible](Optimizacion_Definiciones.md#d08). Un punto puede pertenecer al dominio común y no satisfacer las restricciones.*

---

### 2.2. Subniveles y epígrafo

[Una vez definida la función](#21-formulación-dominio-efectivo-y-factibilidad), interesa describir geométricamente los puntos que consiguen un determinado coste. En vez de mirar solo la gráfica de $f$, podemos fijar una altura y estudiar qué decisiones quedan por debajo. Esta idea será útil tanto para estudiar la [convergencia de algoritmos](#31-iteraciones-y-existencia-de-solución) como para [reformular problemas](#25-problemas-equivalentes-reformulación-epigráfica).

<a id="ref-d10"></a>

El conjunto de subnivel (*sublevel set*) de altura $\alpha$ y el epígrafo (*epigraph*) son, respectivamente,

$$S_\alpha(f)=\{x:f(x)\leq\alpha\},\qquad \operatorname{epi}f=\{(x,t)\in X\times\mathbb R:f(x)\leq t\}.$$

El conjunto de nivel de altura $\alpha$ es $L_\alpha(f)=\{x:f(x)=\alpha\}$. En dos dimensiones, se habla de curvas de nivel.

El [subnivel](Optimizacion_Definiciones.md#d10) contiene los puntos cuyo coste no supera un umbral; el epígrafo contiene los puntos por encima de la gráfica, incluyendo la propia gráfica. Un subnivel puede estar formado por varios intervalos separados, como en la figura 2.

<img src="figures/02_subnivel.svg" alt="Figura 2. subnivel" width="550">

*Figura 2. Para $f(x)=(x^2-1)^2$, el subnivel de altura 0.6 es la unión de dos intervalos (verde).*

<img src="figures/03_epigrafo.svg" alt="Figura 3. epigrafo" width="550">

*Figura 3. Para la misma función, la región azul muestra los pares $(x,t)$ con $t\geq f(x)$. La parte superior de la figura está recortada; el epígrafo continúa hacia arriba.*

---

### 2.3. Familias de problemas y modelización

La [forma estándar](#21-formulación-dominio-efectivo-y-factibilidad) permite comparar problemas de naturaleza muy diferente. Dos distinciones son especialmente importantes: el tipo de valores que pueden adoptar las variables y la estructura algebraica de las funciones. Estas distinciones anticipan qué algoritmos serán apropiados.

<a id="ref-d11"></a>

En la **optimización discreta**, las elecciones pertenecen a un conjunto discreto (cada punto está aislado). El [conjunto factible](Optimizacion_Definiciones.md#d08) suele ser finito, aunque demasiado grande para enumerarlo. En la **optimización continua**, las variables pueden variar en regiones continuas y normalmente hay infinitos candidatos: [programación lineal](#29-programación-lineal-primera-formulación), programación no lineal, convexa, cuadrática y semidefinida.

<a id="ref-d12"></a>

Una aplicación es **lineal** si $f(\alpha x+\beta y)=\alpha f(x)+\beta f(y)$ para escalares arbitrarios $\alpha,\beta\in\mathbb R$. En dimensión finita tiene la forma $f(x)=Ax$. Es **afín** si tiene la forma $f(x)=Ax+b$; conserva las combinaciones cuyos coeficientes suman uno. Un problema de programación lineal tiene objetivo y restricciones afines: los términos constantes se pueden trasladar al miembro derecho de las restricciones o sumar al objetivo sin cambiar sus minimizadores. Si aparece alguna función no afín, la formulación es no lineal.

La decisión es $x$, las restricciones son las condiciones que limitan las alternativas y $-f_0(x)$ puede interpretarse como utilidad. En selección de carteras se eligen las cantidades invertidas; en dimensionamiento de dispositivos, sus dimensiones; en ajuste de datos, los parámetros del modelo; en reconstrucción de imágenes, una imagen que explique las mediciones según un modelo físico. En control y optimización en tiempo real importa no solo obtener una solución, sino hacerlo con requisitos predecibles de tiempo y memoria.

La dificultad depende de la forma de las funciones, del número de variables y restricciones, de la regularidad de las derivadas y de la estructura de las matrices (por ejemplo, cuántos elementos son nulos).

**Ejemplo de modelización.** Si $x$ e $y$ son dos cantidades de producción, el beneficio es $3x+2y$ y solo hay cuatro unidades de materia prima, además de límites individuales de tres unidades, escribimos $\min -3x-2y$ sujeto a $x+y-4\le0$, $x-3\le0$, $y-3\le0$, $-x\le0$, $-y\le0$. En el [bloque 7](#7-optimización-convexa) veremos cómo resolverlo mediante programación lineal. El modelo y el algoritmo son dos cuestiones distintas.

Para funciones suaves, incluso polinomios, la optimización general puede ser muy difícil. En cambio, hay algoritmos eficientes y fiables para LP, least squares y una familia más amplia de problemas convexos, incluso con cientos o miles de variables y restricciones. La distinción fundamental es convexidad frente a no convexidad (Rockafellar, 1993), más que linealidad frente a no linealidad.

---

### 2.4. Valor óptimo, solución y optimalidad local

Tener un [conjunto factible](Optimizacion_Definiciones.md#d08) no garantiza que exista una mejor decisión. Debemos separar el menor coste al que podemos acercarnos de los puntos que efectivamente lo alcanzan. Esta distinción también determina qué significa que un algoritmo haya resuelto el problema.

<a id="ref-d13"></a>

El **valor óptimo** es $p^*=\inf_{x\in M} f_0(x)$. El operador $\arg\min$ devuelve el conjunto de puntos donde se alcanza el [ínfimo](Optimizacion_Definiciones.md#d03), no su valor:

$$X_{\mathrm{opt}}=\operatorname*{argmin}_{x\in M} f_0(x)=\{x\in M:f_0(x)=p^*\}.$$

<a id="ref-d14"></a>

Un punto $x^*\in M$ es un mínimo global si $f_0(x^*)\leq f_0(x)$ para todo $x\in M$. Es un mínimo local si existe $\varepsilon>0$ tal que la desigualdad se cumple para todo $x\in M\cap B_\varepsilon(x^*)$. Es estricto si la desigualdad es estricta para todos los demás puntos del conjunto correspondiente. Los máximos se definen invirtiendo las desigualdades.

<a id="ref-d15"></a>

| Situación | Consecuencia |
|---|---|
| [Problema infactible](Optimizacion_Definiciones.md#d09) | $M=\varnothing$, $p^*=+\infty$ por convenio |
| No acotado inferiormente | $p^*=-\infty$ |
| Ínfimo finito no alcanzado | No hay minimizador |
| Óptimo alcanzado (solvable) | Existe $x^*\in M$ con $f_0(x^*)=p^*$ |

**Ejemplos.** $f(x)=e^x$ en $\mathbb R$ tiene ínfimo $0$ no alcanzado. $f(x)=x$ en $\mathbb R$ no está acotada inferiormente. Ser factible y tener un ínfimo finito no garantiza que exista un mínimo.

<img src="figures/04_minimos.svg" alt="Figura 4. minimos" width="550">

*Figura 4. Ejemplo con dos [mínimos locales](Optimizacion_Definiciones.md#d14): $f(x)=(x^2-1)^2+0.35x$. Un mínimo local no es necesariamente global.*

<img src="figures/05_existencia.svg" alt="Figura 5. existencia" width="900">

*Figura 5. Tres situaciones distintas: $x^2$ alcanza su mínimo; $e^x$ tiene ínfimo cero sin alcanzarlo; $x$ no está acotada inferiormente en $\mathbb R$.*

En particular, $p^*=-\infty$ si existe una sucesión factible $x_k$ con $f_0(x_k)\to-\infty$. Una definición equivalente de mínimo local utiliza $\min_z f_0(z)$ sujeto a todas las restricciones originales y $\|z-x\|_2\le R$ para algún $R>0$, siendo $x$ un óptimo de ese problema restringido. Si $X_{\rm opt}=\varnothing$, el [valor óptimo](Optimizacion_Definiciones.md#d13) no se alcanza.

---

### 2.5. Problemas equivalentes: reformulación epigráfica

A veces es más fácil resolver un problema después de cambiar su representación. Introducir una variable auxiliar puede simplificar el objetivo aun cuando incremente la dimensión. El [epígrafo](Optimizacion_Definiciones.md#d10), definido antes, proporciona precisamente una manera de convertir un objetivo no lineal en un objetivo lineal sujeto a una restricción adicional.

Dos problemas son equivalentes si se puede recuperar una solución de uno a partir de una solución del otro y viceversa. Para el [problema estándar](#21-formulación-dominio-efectivo-y-factibilidad), introducir $t\in\mathbb R$ da

$$\begin{aligned}\min_{x,t}\quad&t\\\text{s.a.}\quad&f_0(x)-t\le0,\\&f_i(x)\le0,\ i=1,\ldots,m,\\&h_j(x)=0,\ j=1,\ldots,p.\end{aligned}$$

La variable es $z=(x,t)\in\mathbb R^{n+1}$; hay $n+1$ variables, $m+1$ desigualdades y $p$ igualdades. La condición adicional es $z\in\operatorname{epi}f_0$. Si $\hat x$ es óptimo del original con valor $p^*=f_0(\hat x)$, entonces $(\hat x,p^*)$ es factible del nuevo y no puede existir un par factible con $t<p^*$, pues $f_0(x)\le t<p^*$. Recíprocamente, si $(\hat x,\hat t)$ es óptimo del nuevo, debe ser $\hat t=f_0(\hat x)$: si fuera mayor, se podría reducir $t$ sin cambiar $x$. Por ello $\hat x$ resuelve el original. Se mantiene el [valor óptimo](Optimizacion_Definiciones.md#d13) y se obtiene un objetivo lineal. La equivalencia no garantiza en general que dos problemas cualesquiera tengan el mismo valor óptimo; más adelante se verá el caso de la transformación del objetivo y las holguras.

---

### 2.6. Programación lineal, no lineal y convexidad: introducción

La linealidad permite utilizar herramientas algebraicas muy eficientes, pero no es la frontera real entre lo fácil y lo difícil. La propiedad que generaliza muchas de sus ventajas es la [convexidad](#71-conjuntos-y-funciones-convexas). Antes de estudiar sus consecuencias en profundidad, fijemos el significado de esta distinción y preparemos el cálculo necesario para examinar los óptimos.

Si todas las funciones del problema son lineales (o afines en la formulación general), se trata de un [LP](#29-programación-lineal-primera-formulación). Si no, de un problema no lineal. En un problema con [restricciones de desigualdad](Optimizacion_Definiciones.md#d07), la formulación es convexa cuando $f_i$ es convexa para $i=0,\ldots,m$:

$$f_i(\alpha x+\beta y)\le\alpha f_i(x)+\beta f_i(y),\qquad\alpha,\beta\ge0,\quad\alpha+\beta=1,$$

para $x,y$ en el dominio convexo. Si hay igualdades, la forma convexa estándar exige que sean afines. Toda [función afín](Optimizacion_Definiciones.md#d12) es convexa, no al revés. Por eso LP es un caso particular de optimización convexa, y existen problemas no lineales convexos. El desarrollo completo aparece en el [bloque 7](#7-optimización-convexa).

---

#### 2.6.1. Herramientas de cálculo para estudiar la optimalidad

La definición de [mínimo local](Optimizacion_Definiciones.md#d14) compara una función con todos los puntos cercanos. Si la función es diferenciable, es posible convertir esa comparación en condiciones sobre sus derivadas. Esto permite encontrar candidatos sin examinar todos los puntos del dominio.

<a id="ref-d16"></a>

**Definición (gradiente).** Para $f:\mathbb R^n\to\mathbb R$ diferenciable, el gradiente es el vector de derivadas parciales de primer orden:

$$\nabla f(x)=\left(\frac{\partial f}{\partial x_1},\ldots,\frac{\partial f}{\partial x_n}\right)^T.$$

<a id="ref-d17"></a>

**Definición (punto estacionario).** Es un punto donde $\nabla f(x)=0$.

**Teorema (condición necesaria de primer orden).** Si $f$ es diferenciable y $x^*$ es un mínimo local interior, entonces $\nabla f(x^*)=0$. En efecto, para cada dirección $v$, la función de una variable $t\mapsto f(x^*+tv)$ tiene derivada nula en $t=0$, es decir $\nabla f(x^*)^Tv=0$. Esto para todo $v$ obliga a que el [gradiente](Optimizacion_Definiciones.md#d16) sea cero.

<a id="ref-d18"></a>

**Definición (matriz hessiana).** Para $f\in C^2$ (derivadas parciales hasta orden dos continuas), la hessiana es la matriz simétrica

$$H_f(x)=\nabla^2f(x)=\left(\frac{\partial^2f}{\partial x_i\partial x_j}\right)_{ij}.$$

<a id="ref-d19"></a>

**Definición (matrices definidas positivas, negativas e indefinidas).** Una matriz simétrica $H$ es definida positiva ($H\succ0$) si $v^THv>0$ para todo $v\ne0$; semidefinida positiva ($H\succeq0$) si $v^THv\ge0$ para todo $v$. Las propiedades negativas se definen invirtiendo el signo. Es indefinida si la forma cuadrática toma valores positivos y negativos. Equivalentemente, para una matriz simétrica, estas propiedades se leen de los signos de sus autovalores. Una matriz es singular si no es invertible.

**Teorema (Taylor de segundo orden).** Para $f\in C^2$ en un entorno de $x$,

$$f(x+d)=f(x)+\nabla f(x)^Td+\tfrac12 d^TH_f(x)d+o(\|d\|_2^2),$$

donde $o(\|d\|_2^2)$ denota un resto cuyo cociente por $\|d\|_2^2$ tiende a cero al tender $d$ a cero. El término $d^TH_f(x)d$ es la **forma cuadrática** asociada a la [hessiana](Optimizacion_Definiciones.md#d18).

<a id="ref-d20"></a>

**Definición (punto de silla).** [Punto estacionario](Optimizacion_Definiciones.md#d17) con valores de la función tanto mayores como menores en cualquier entorno.

**Teorema (criterio de segundo orden).** Para una función $C^2$, en un punto estacionario interior:

| Hessiana | Clasificación |
|---|---|
| [Definida positiva](Optimizacion_Definiciones.md#d19) ($H\succ0$) | Mínimo local estricto |
| Definida negativa ($H\prec0$) | Máximo local estricto |
| Indefinida | [Punto de silla](Optimizacion_Definiciones.md#d20) |
| Semidefinida singular | Criterio no concluyente |

La clasificación se deduce de Taylor: una hessiana definida positiva hace que el término cuadrático sea positivo en toda dirección no nula y domine al resto para desplazamientos suficientemente pequeños. Si es indefinida, existen direcciones de aumento y disminución.

En dos dimensiones, $\Delta=f_{xx}f_{yy}-f_{xy}^2$. Si $\Delta<0$, hay silla; si $\Delta>0$ y $f_{xx}>0$, mínimo; si $\Delta>0$ y $f_{xx}<0$, máximo; si $\Delta=0$, el test no decide.

La condición suficiente de mínimo estricto tiene una contraparte necesaria, más débil:

**Teorema (condición necesaria de segundo orden).** Si $f\in C^2$ y $x^*$ es mínimo local interior, entonces $\nabla f(x^*)=0$ y $H_f(x^*)\succeq0$. La positividad estricta es suficiente para mínimo estricto, pero no necesaria. En $x=0$, $x^4$, $-x^4$ y $x^3$ tienen gradiente y hessiana nulos, con mínimo, máximo y punto de inflexión estacionario, respectivamente.

<img src="figures/48_hessiana_nula.svg" alt="Figura 6. hessiana_nula" width="550">

*Figura 6. La información de segundo orden es idéntica en el origen para tres funciones con comportamiento local diferente.*

<img src="figures/15_hessiana.svg" alt="Figura 7. hessiana" width="900">

*Figura 7. Superficies prototípicas $x^2+y^2$, $-x^2-y^2$ y $x^2-y^2$. En el origen, las hessianas son definida positiva, definida negativa e indefinida, respectivamente.*

Para distinguir un problema convexo de uno no convexo a partir de sus derivadas, necesitaremos además el siguiente resultado. A diferencia del criterio de mínimo local, que examina la hessiana en un solo punto, este criterio exige una propiedad en todo el dominio.

**Teorema (caracterizaciones diferenciales de la convexidad).** Sobre un dominio abierto y convexo, una función diferenciable es convexa si y solo si

$$f(y)\geq f(x)+\nabla f(x)^T(y-x),\qquad\forall x,y.$$

Si además $f\in C^2$, es equivalente a $\nabla^2 f(x)\succeq0$ en todo el dominio. La condición $\nabla^2 f(x)\succ0$ en todo el dominio es suficiente para convexidad estricta, pero no necesaria. Para una función convexa diferenciable en $\mathbb R^n$, $\nabla f(x^*)=0$ es necesaria y suficiente para que $x^*$ sea un [mínimo global](Optimizacion_Definiciones.md#d14). Con restricciones, un óptimo de frontera no tiene por qué tener gradiente nulo.

<img src="figures/11_tangente.svg" alt="Figura 8. tangente" width="550">

*Figura 8. Para $f(x)=x^2$, su tangente en $x=1$ queda por debajo de toda la gráfica. Ilustra la condición de primer orden de convexidad.*

Estas condiciones permiten resolver analíticamente algunas funciones; en particular, las cuadráticas. Veamos cómo se utilizan para el [ajuste de datos](#27-mínimos-cuadrados-least-squares).

---

### 2.7. Mínimos cuadrados (least squares)

Supongamos que un modelo predice las observaciones mediante una [aplicación lineal](Optimizacion_Definiciones.md#d12) $Ax$, pero las medidas $b$ no coinciden exactamente con esas predicciones. En vez de exigir un sistema posiblemente incompatible, elegimos el parámetro que minimiza la discrepancia. La [norma euclídea](Optimizacion_Definiciones.md#d01) al cuadrado convierte esa elección en un problema cuadrático que podemos resolver con las [condiciones de optimalidad anteriores](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad).

<a id="ref-d21"></a>

**Definición (problema de mínimos cuadrados).** Dados $A\in\mathbb R^{k\times n}$ y $b\in\mathbb R^k$, buscamos $x\in\mathbb R^n$ tal que $Ax$ se aproxime a $b$:

$$\boxed{\min_x\|Ax-b\|_2^2.}$$

La formulación usual considera $k\geq n$; el método también está definido para $k<n$. El vector $r=Ax-b$ es el **residuo**. Se aplica a ajuste de datos, estimación de parámetros y regresión.

---

#### 2.7.1. Desarrollo algebraico de la función objetivo

Queremos escribir $f(x)=\|Ax-b\|_2^2$ como un polinomio cuadrático en las componentes de $x$. Para cualquier vector $v\in\mathbb R^k$, el cuadrado de la [norma euclídea](Optimizacion_Definiciones.md#d01) es su producto escalar consigo mismo:

$$\|v\|_2^2=\sum_{i=1}^{k}v_i^2=v^Tv.$$

En particular, $Ax-b\in\mathbb R^k$. No estamos elevando al cuadrado una matriz, sino calculando la norma al cuadrado de ese vector. Por la regla $(AB)^T=B^TA^T$,

$$f(x)=(Ax-b)^T(Ax-b)=(x^TA^T-b^T)(Ax-b).$$

Distribuyendo el producto (sin alterar el orden de los factores) obtenemos

$$\begin{aligned}f(x)&=x^TA^TAx-x^TA^Tb-b^TAx+b^Tb.\end{aligned}$$

El término $b^TAx$ es un escalar, por lo que coincide con su transpuesto: $(b^TAx)^T=x^TA^Tb$. Los dos términos cruzados son iguales y podemos agruparlos:

$$\boxed{f(x)=x^TA^TAx-2b^TAx+b^Tb.}$$

---

#### 2.7.2. Gradiente, hessiana y convexidad

Para derivar la forma cuadrática recordemos por qué $\nabla_x(x^TQx)=(Q+Q^T)x$ para una matriz constante $Q$. Si escribimos el producto por componentes,

$$x^TQx=\sum_{i=1}^n\sum_{j=1}^n Q_{ij}x_ix_j,$$

la derivada respecto a $x_\ell$ recibe dos contribuciones, una de cada factor:

$$\frac{\partial}{\partial x_\ell}(x^TQx)=\sum_j Q_{\ell j}x_j+\sum_i Q_{i\ell}x_i=(Qx)_\ell+(Q^Tx)_\ell.$$

En nuestro caso $Q=A^TA$ es simétrica, ya que $(A^TA)^T=A^TA$. Además, $b^TAx=(A^Tb)^Tx$ es una función lineal en $x$ y $b^Tb$ es constante. Derivando término a término:

$$\begin{aligned}\nabla f(x)&=2A^TAx-2A^Tb+0\\&=2A^T(Ax-b).\end{aligned}$$

Como la derivada de la [aplicación afín](Optimizacion_Definiciones.md#d12) $2A^TAx-2A^Tb$ es la matriz constante $2A^TA$, la [hessiana](Optimizacion_Definiciones.md#d18) es

$$\boxed{\nabla^2 f(x)=2A^TA.}$$

Para todo $v\in\mathbb R^n$ se cumple

$$v^T\nabla^2f(x)v=2v^TA^TAv=2(Av)^T(Av)=2\|Av\|_2^2\ge0.$$

Por tanto $\nabla^2f(x)\succeq0$ y $f$ es convexa, cualquiera que sea el rango de $A$.

---

#### 2.7.3. Ecuaciones normales y solución

En una función convexa diferenciable sin restricciones, el [gradiente](Optimizacion_Definiciones.md#d16) nulo es condición necesaria y suficiente para el [mínimo global](Optimizacion_Definiciones.md#d14). Así,

<a id="ref-d22"></a>

$$\begin{aligned}\nabla f(x^*)&=0\\2A^T(Ax^*-b)&=0\\A^TAx^*&=A^Tb.\end{aligned}$$

Este sistema recibe el nombre de **ecuaciones normales**. También significa que el residuo $Ax^*-b$ es [ortogonal](Optimizacion_Definiciones.md#d02) a todas las columnas de $A$. Si $A$ tiene rango columna completo (sus columnas son linealmente independientes), $Av=0$ implica $v=0$. La [hessiana](Optimizacion_Definiciones.md#d18) es [definida positiva](Optimizacion_Definiciones.md#d19), $A^TA$ es invertible y el minimizador es único:

$$x^*=(A^TA)^{-1}A^Tb.$$

Si el rango es menor que $n$, el mínimo sigue existiendo: $Ax^*$ es la proyección ortogonal de $b$ sobre el espacio columna de $A$. Los minimizadores son $A^\dagger b+\ker A$, donde $A^\dagger$ es la pseudoinversa de Moore–Penrose; $A^\dagger b$ es el de menor [norma euclídea](Optimizacion_Definiciones.md#d01). Numéricamente no conviene formar la inversa; para [mínimos cuadrados](Optimizacion_Definiciones.md#d21) suelen preferirse la factorización QR ($A=QR$, con columnas ortonormales en $Q$ y $R$ triangular en el caso de rango columna completo) o la descomposición en valores singulares (SVD: $A=U\Sigma V^T$, con bases ortogonales y valores singulares no negativos).

<img src="figures/17_proyeccion.svg" alt="Figura 9. proyeccion" width="423">

*Figura 9. El vector $Ax^*$ es la proyección ortogonal de $b$ sobre el espacio columna de $A$. El residuo satisface $A^T(b-Ax^*)=0$.*

<img src="figures/18_ajuste.svg" alt="Figura 10. ajuste" width="550">

*Figura 10. Ejemplo de regresión lineal con datos sintéticos reproducibles. Los segmentos verticales son los residuos del ajuste por mínimos cuadrados.*

**Ejemplo resuelto de regresión lineal.** Ajustamos $b_i\approx a+ct_i$ a los puntos $(0,1),(1,2),(2,2)$. Entonces

$$A=\begin{pmatrix}1&0\\1&1\\1&2\end{pmatrix},\quad b=\begin{pmatrix}1\\2\\2\end{pmatrix},\quad A^TA=\begin{pmatrix}3&3\\3&5\end{pmatrix},\quad A^Tb=\begin{pmatrix}5\\6\end{pmatrix}.$$

Las ecuaciones $3a+3c=5$, $3a+5c=6$ dan $c=1/2$, $a=7/6$. Así, $Ax^*-b=(1/6,-1/3,1/6)^T$, ortogonal a ambas columnas de $A$, y $\|Ax^*-b\|^2=1/6$.

```matlab
A = [1 0; 1 1; 1 2]; b = [1;2;2];
x = A\b;                    % mínimos cuadrados sin formar A'*A
r = A*x-b;
fval = r'*r;                % 1/6
assert(norm(A'*r) < 1e-10);
```

La misma formulación aparece en el control óptimo y en el análisis de regresión.

---

### 2.8. Mínimos cuadrados ponderados y regularización

La [solución de mínimos cuadrados](#27-mínimos-cuadrados-least-squares) supone que todas las componentes del residuo son comparables y que basta con ajustarse a los datos. En aplicaciones reales, algunas medidas son más fiables que otras, y en los problemas inversos puede haber demasiadas soluciones compatibles. Estas dos dificultades conducen, respectivamente, a la ponderación y a la regularización.

<a id="ref-d23"></a>

**Definición (mínimos cuadrados ponderados).** Los mínimos cuadrados ponderados (*weighted least squares*) permiten dar distinto peso a las observaciones, por ejemplo ante errores con diferentes varianzas:

$$\min_x\sum_{i=1}^{k}w_i(a_i^Tx-b_i)^2=\min_x(Ax-b)^TW(Ax-b),\qquad w_i>0,$$

con $W=\operatorname{diag}(w_1,\ldots,w_k)$ y $a_i^T$ la fila $i$ de $A$.

<a id="ref-d24"></a>

**Definición (regularización cuadrática).** Regularizar consiste en añadir un término de penalización que favorece determinadas soluciones. En la regularización cuadrática se añade:

$$\boxed{\min_x\|Ax-b\|_2^2+\lambda\|x\|_2^2,\qquad \lambda>0.}$$

<a id="ref-d25"></a>

$\lambda$ controla el compromiso entre ajuste y magnitud de la solución. **Definición (problema inverso y sistema subdeterminado).** Un problema inverso busca recuperar las causas o parámetros a partir de sus efectos observados; por ejemplo, reconstruir la actividad eléctrica cardíaca a partir de medidas en la superficie corporal. Un sistema con menos ecuaciones que incógnitas ($k<n$) se denomina subdeterminado. Las restricciones o la información a priori ayudan a seleccionar una solución.

**Observación.** La regularización anterior conduce a $(A^TA+\lambda I)x^*=A^Tb$. Para $\lambda>0$, la matriz es [definida positiva](Optimizacion_Definiciones.md#d19), por lo que existe una única solución.

<img src="figures/19_ponderacion.svg" alt="Figura 11. ponderacion" width="550">

*Figura 11. Con los mismos datos, se añade una observación extrema y se le asigna peso 0.05; el ajuste ponderado reduce su influencia.*

<img src="figures/20_regularizacion.svg" alt="Figura 12. regularizacion" width="398">

*Figura 12. Para $A=(1,1)$ y $b=2$, los [mínimos cuadrados](Optimizacion_Definiciones.md#d21) admiten toda la recta $x_1+x_2=2$. La solución de [norma](Optimizacion_Definiciones.md#d01) mínima es $(1,1)$; con regularización $\lambda=1$ resulta $(2/3,2/3)$.*

**Cálculo de [mínimos cuadrados ponderados](Optimizacion_Definiciones.md#d23).** Derivando, $\nabla f(x)=2A^TW(Ax-b)$ y $H=2A^TWA$. Por tanto, $A^TWAx=A^TWb$. Si se usa el modelo estadístico de errores independientes con varianzas $\sigma_i^2$, pesos naturales son $w_i=1/\sigma_i^2$. En MATLAB se puede resolver el sistema de mínimos cuadrados transformado, sin formar $W$ densa:

```matlab
w = [1;1;0.1];
Aw = sqrt(w).*A; bw = sqrt(w).*b;
xw = Aw\bw;
lambda = 1;
xr = [A; sqrt(lambda)*eye(size(A,2))]\[b; zeros(size(A,2),1)];
```

**Cuentas del caso subdeterminado de la figura 12.** Con $A=(1,1)$, $b=2$, para $\lambda=0$ cualquier $x_1+x_2=2$ minimiza el residuo. Para $\lambda>0$,

$$\begin{pmatrix}1+\lambda&1\\1&1+\lambda\end{pmatrix}\begin{pmatrix}x_1\\x_2\end{pmatrix}=\begin{pmatrix}2\\2\end{pmatrix}\implies x_1=x_2=\frac{2}{2+\lambda}.$$

La diferencia entre las ecuaciones impone $x_1=x_2$. Así $\lambda\to0^+$ selecciona $(1,1)$, el punto de mínima norma sobre la recta, y $\lambda\to\infty$ lleva a $(0,0)$. Con $\lambda=1$ el residuo cuadrático vale $4/9$ y la penalización $8/9$, por lo que el objetivo regularizado vale $4/3$.

<img src="figures/49_trayectoria_ridge.svg" alt="Figura 13. trayectoria_ridge" width="384">

*Figura 13. La regularización desplaza la solución desde el punto de mínima norma de los mínimos cuadrados hacia el origen.*

En estadística, la regularización también aparece cuando existe una estimación a priori del vector desconocido. Si $k<n$, un ejemplo es el [problema inverso](Optimizacion_Definiciones.md#d25) de electrocardiología: hacen falta restricciones o información previa para identificar una solución, no simplemente para reducir el residuo.

---

### 2.9. Programación lineal: primera formulación

En el [ajuste de datos](#27-mínimos-cuadrados-least-squares), la [función objetivo](Optimizacion_Definiciones.md#d04) era cuadrática. Si tanto el coste como las restricciones son lineales, aparece una segunda familia fundamental: la [programación lineal](#77-programación-lineal-lp). La resolveremos más adelante explotando la [geometría de su conjunto factible](#78-geometría-y-teorema-de-los-vértices). Por ahora basta con reconocer que los [mínimos cuadrados](Optimizacion_Definiciones.md#d21) y LP tienen estructura especial, mientras que una función general requiere [métodos de búsqueda numérica](#3-optimización-sin-restricciones-métodos-iterativos).

Un problema de programación lineal es $\min_x c^Tx$ sujeto a $a_i^Tx\le b_i$ ($i=1,\ldots,m$), con $c,a_i\in\mathbb R^n$, $b_i\in\mathbb R$. Objetivo y restricciones son lineales; en la formulación general se admiten [funciones afines](Optimizacion_Definiciones.md#d12). Existen técnicas eficientes pero no una fórmula analítica general comparable a la de mínimos cuadrados. Dos familias de algoritmos para resolverlo son simplex y los métodos de punto interior.


[↑ Volver al índice](#índice)

---

## 3. Optimización sin restricciones: métodos iterativos

En [mínimos cuadrados](Optimizacion_Definiciones.md#d21), la condición $\nabla f(x)=0$ da lugar a un sistema lineal que podemos resolver directamente. Para una [función general](#26-programación-lineal-no-lineal-y-convexidad-introducción), en cambio, esa ecuación puede ser no lineal y no tener una solución explícita. Los métodos iterativos construyen aproximaciones sucesivas. En este capítulo estudiaremos el problema $\min_{x\in\mathbb R^n}f(x)$, donde $f:\mathbb R^n\to\mathbb R$, y también funciones cuyo [dominio](#21-formulación-dominio-efectivo-y-factibilidad) efectivo está restringido de forma implícita. El [gradiente](Optimizacion_Definiciones.md#d16) y la [hessiana](Optimizacion_Definiciones.md#d18) introducidos en la [sección 2.6](#26-programación-lineal-no-lineal-y-convexidad-introducción) serán las herramientas fundamentales; la idea es aprovechar la información local para decidir cómo desplazarse. No asumiremos convexidad a menos que se indique expresamente.

---

### 3.1. Iteraciones y existencia de solución

La primera pregunta al construir una sucesión de aproximaciones es si [existe una solución](#24-valor-óptimo-solución-y-optimalidad-local) y si los iterados pueden permanecer en una región adecuada. Los [conjuntos de subnivel](Optimizacion_Definiciones.md#d10) introducidos en el [capítulo 2](#2-introducción) son útiles para estudiar esta cuestión: si en cada iteración disminuye el valor de la [función objetivo](Optimizacion_Definiciones.md#d04) $f$, todos los iterados permanecen en el subnivel inicial $S_{f(x_0)}=\{x:f(x)\leq f(x_0)\}$.

<a id="ref-d26"></a>

Un **método iterativo** genera una sucesión $x_0,x_1,\ldots$ con el objetivo de aproximar una solución. Cada $x_k$ es un iterado y $x_0$ es el punto inicial. Un [criterio de parada](#45-criterios-de-parada-y-lectura-de-resultados) es una condición que determina cuándo finalizar las iteraciones.

**Notación de los métodos numéricos.** En lo sucesivo $g_k=\nabla f(x_k)$ y $H_k=\nabla^2 f(x_k)$. Si se omite el subíndice, $g=\nabla f(x)$ y $H=\nabla^2f(x)$.

La convergencia no está garantizada simplemente por ejecutar el algoritmo. Se necesita un punto inicial, una regla de actualización, [criterios de parada](Optimizacion_Definiciones.md#d26) y un presupuesto máximo de iteraciones.

<a id="ref-d27"></a>

Una sucesión de iterados es de descenso monótono si $f(x_{k+1})\le f(x_k)$ para todo $k$; es estricta si se cumple $<$. En ese caso todos los iterados pertenecen al subnivel $S_{f(x_0)}$. Si es cerrado y $x_k\to\hat x$, el límite pertenece a ese subnivel. Si $f:\mathbb R^n\to\mathbb R$ es continua, los subniveles son cerrados por ser preimágenes de cerrados.

<a id="ref-d28"></a>

En $\mathbb R^n$, un conjunto es compacto si y solo si es cerrado y acotado.

**Teorema ([existencia de mínimo](Optimizacion_Definiciones.md#d15) por [compacidad](Optimizacion_Definiciones.md#d28)).** Una función continua alcanza un mínimo en todo conjunto compacto no vacío (teorema de Weierstrass). Si el subnivel inicial es compacto, la continuidad garantiza la existencia de un minimizador en él y, por tanto, un [mínimo global](Optimizacion_Definiciones.md#d14) de $f$. Esto no garantiza por sí solo convergencia de todos los iterados a dicho mínimo.

<img src="figures/25_iterados.svg" alt="Figura 14. iterados" width="531">

*Figura 14. Ejemplo de sucesión de descenso sobre $f(x,y)=\tfrac12(x^2+4y^2)$ desde $(2.5,1.5)$, con actualización $x_{k+1}=x_k-0.36\nabla f(x_k)$ (método que se desarrolla en 3.7). Los iterados permanecen en el subnivel inicial.*

**Demostración de cerradura.** Si $x_k\in S_{f(x_0)}$ y $x_k\to\hat x$, por continuidad de $f$ en todo $\mathbb R^n$ tenemos $f(x_k)\to f(\hat x)$. Como $f(x_k)\le f(x_0)$ para cada $k$, pasando al límite $f(\hat x)\le f(x_0)$. Luego $\hat x\in S_{f(x_0)}$. Equivalentemente, $S_{f(x_0)}=f^{-1}(( -\infty,f(x_0)])$. La cerradura no asegura por sí sola existencia de mínimo.

---

### 3.2. Orden de convergencia

[Existencia de solución](#31-iteraciones-y-existencia-de-solución) y convergencia son cuestiones distintas; además, dos métodos que convergen al mismo punto pueden hacerlo a velocidades muy diferentes. Para medir ese comportamiento, comparamos el error de una iteración con el de la anterior cuando ya estamos cerca de la solución.

<a id="ref-d29"></a>

Si $x_k\to\hat x$, el error es $e_k=\|x_k-\hat x\|\to0$. Se dice que la convergencia tiene orden exacto $q\ge1$ si el siguiente límite existe y $0<C<\infty$ (para $q=1$, convergencia lineal si además $C<1$):

$$\lim_{k\to\infty}\frac{e_{k+1}}{e_k^q}=C.$$

| Tipo de convergencia | Comportamiento asintótico |
|---|---|
| Sublineal típica | $e_{k+1}/e_k\to1$ |
| Lineal | $e_{k+1}/e_k\to C\in(0,1)$ |
| Superlineal | $e_{k+1}/e_k\to0$ |
| Cuadrática | $e_{k+1}/e_k^2\to C\in(0,\infty)$ |
| Cúbica | $e_{k+1}/e_k^3\to C\in(0,\infty)$ |
| Cuártica | $e_{k+1}/e_k^4\to C\in(0,\infty)$ |

Con error inicial $10^{-1}$, una relación lineal exacta $e_{k+1}=0.1e_k$ produce $10^{-2},10^{-3},10^{-4},\ldots$; una cuadrática $e_{k+1}=e_k^2$ produce $10^{-2},10^{-4},10^{-8},\ldots$. Las tasas son locales/asintóticas, no estimaciones universales del tiempo de ejecución.

<img src="figures/26_convergencia.svg" alt="Figura 15. convergencia" width="550">

*Figura 15. Comparación teórica de sucesiones de error con $e_0=0.1$, no de tiempos de ejecución. La escala vertical es logarítmica.*

**Observación.** Las tasas de convergencia describen cómo disminuye el error de una sucesión que converge. No son, por sí mismas, una demostración de que el algoritmo converja a un mínimo.

---

### 3.3. Dirección de descenso y esquema general

Buscamos ahora una regla concreta para generar [iterados](Optimizacion_Definiciones.md#d26). Desde el punto actual $x_k$ debemos decidir en qué dirección desplazarnos y cuánto avanzar en ella para disminuir el valor de la [función objetivo](Optimizacion_Definiciones.md#d04) $f$. Estas dos decisiones pueden estudiarse por separado.

<a id="ref-d30"></a>

En cada iteración elegimos un vector de búsqueda no nulo $d_k$ (que determina la dirección y el sentido del desplazamiento) y un tamaño de paso $t_k>0$ (que escala ese vector). El esquema general es

$$\boxed{x_{k+1}=x_k+t_kd_k,\qquad t_k>0.}$$

El desplazamiento efectivo es $t_kd_k$ y su longitud euclídea es $t_k\|d_k\|_2$. Solo cuando $d_k$ es unitario coincide esa longitud con $t_k$.

<a id="ref-d31"></a>

En sentido amplio, una **dirección de descenso** es un vector $d\neq0$ para el que existe algún $t>0$ tal que $f(x+td)<f(x)$. Si $f$ es diferenciable, la **[derivada direccional](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad)** es $D_df(x)=\lim_{t\to0^+}[f(x+td)-f(x)]/t=\nabla f(x)^Td$. Una condición suficiente de descenso local de primer orden es

$$\boxed{\nabla f(x)^Td<0.}$$

En efecto, por Taylor de primer orden, $f(x+td)=f(x)+t\nabla f(x)^Td+o(t)$. Si el término lineal es negativo, hay descenso para todo $t>0$ suficientemente pequeño. La condición es suficiente, no necesaria para la definición amplia: en $f(x)=-x^2$, $x=0$, hay descenso aunque el [gradiente](Optimizacion_Definiciones.md#d16) sea cero.

El gradiente $\nabla f(x)$ apunta en la dirección de máximo crecimiento local de $f$ por unidad de distancia euclídea. Si $\nabla f(x)\neq0$, una elección natural es tomar su opuesto, $d=-\nabla f(x)$, porque

$$\nabla f(x)^T(-\nabla f(x))=-\|\nabla f(x)\|_2^2<0.$$

Este [producto escalar](Optimizacion_Definiciones.md#d01) negativo garantiza el descenso para pasos positivos suficientemente pequeños. No obstante, también podemos elegir otras direcciones que satisfagan la misma desigualdad. No encontrar una dirección mediante un algoritmo particular no demuestra optimalidad global.

<img src="figures/27_direcciones.svg" alt="Figura 16. direcciones" width="440">

*Figura 16. [Curvas de nivel](Optimizacion_Definiciones.md#d10) de $f(x,y)=\tfrac12(x^2+2y^2)$. El gradiente apunta hacia valores crecientes de $f$. Tanto el gradiente negativo como la dirección oblicua representada por la flecha violeta forman un ángulo obtuso con el gradiente y, por tanto, son [direcciones de descenso](Optimizacion_Definiciones.md#d31) de primer orden.*

**Ejemplo.** Para la función de la figura,

$$f(x,y)=\frac12(x^2+2y^2),\qquad \nabla f(x,y)=\begin{pmatrix}x\\2y\end{pmatrix}.$$

Tomemos, para hacer las cuentas, el punto $x_k=(1,1)^T$. En él, $f(x_k)=3/2$ y el gradiente es $g_k=(1,2)^T$. Consideremos tres posibles direcciones:

| Dirección $d$ | Producto escalar $g_k^Td$ | Interpretación |
|---|---:|---|
| $(1,2)^T$ (gradiente) | $5$ | Ascenso local |
| $(-1,-2)^T$ (gradiente negativo) | $-5$ | Descenso local |
| $(1,-1)^T$ (otra dirección) | $-1$ | Descenso local |

La tercera dirección también produce descenso, aunque una de sus componentes sea positiva. Lo comprobamos, por ejemplo, tomando $t=0.1$:

$$x_k+td=\begin{pmatrix}1\\1\end{pmatrix}+0.1\begin{pmatrix}1\\-1\end{pmatrix}=\begin{pmatrix}1.1\\0.9\end{pmatrix},$$

$$f(1.1,0.9)=1.415<1.5=f(1,1).$$

La finalidad de la figura es mostrar que **el gradiente negativo es una posible dirección de descenso, pero no la única**. Para un gradiente no nulo, cualquier dirección que forme con él un ángulo superior a $90^\circ$ satisface $\nabla f(x)^Td<0$ y garantiza que $f$ disminuya si el paso positivo es suficientemente pequeño. La condición no exige que $d$ sea exactamente $-\nabla f(x)$. En el [apartado 3.7](#37-gradient-descent-y-steepest-descent) estudiaremos el método que elige precisamente esa dirección.

**Algoritmo general.** Elegir $x_0$; determinar $d_k$; elegir $t_k>0$ de modo que $f(x_k+t_kd_k)<f(x_k)$; actualizar $x_{k+1}=x_k+t_kd_k$; repetir hasta satisfacer un [criterio de parada](Optimizacion_Definiciones.md#d26). Con la definición amplia de descenso, no existe ninguna dirección de descenso si y solo si $x$ es [minimizador global](Optimizacion_Definiciones.md#d14): si hubiera $y$ con $f(y)<f(x)$, elegir $d=y-x$ y $t=1$. Esto no implica que un algoritmo de búsqueda local sea capaz de encontrar esa dirección.

---

### 3.4. Exact line search

Supongamos que estamos en el [iterado](Optimizacion_Definiciones.md#d26) $x_k$ y ya hemos elegido una [dirección de descenso](Optimizacion_Definiciones.md#d31) $d_k$. Nos falta decidir cuánto avanzar en esa dirección, es decir, determinar el [tamaño de paso](Optimizacion_Definiciones.md#d30) $t_k$ en la actualización

$$x_{k+1}=x_k+t_kd_k.$$

Al variar $t\geq0$, los puntos $x_k+td_k$ recorren una semirrecta que comienza en $x_k$ y sigue la dirección y el sentido de $d_k$. Queremos encontrar, entre todos esos puntos, aquel en el que la [función objetivo](Optimizacion_Definiciones.md#d04) $f$ toma su menor valor. Para ello definimos una función de una sola variable:

$$\phi_k(t)=f(x_k+td_k),\qquad t\geq0.$$

Aunque $f$ dependa de $n$ variables, en esta búsqueda $x_k$ y $d_k$ están fijados. La única variable que podemos modificar es $t$.

<a id="ref-d32"></a>

En la **búsqueda lineal exacta** (*exact line search*), elegimos un tamaño de paso que minimice esta función escalar:

$$t_k\in\operatorname*{argmin}_{t\geq0} \phi_k(t)=\operatorname*{argmin}_{t\geq0} f(x_k+td_k).$$

La notación $\arg\min$, introducida en el [apartado 2.4](#24-valor-óptimo-solución-y-optimalidad-local), representa el **conjunto de valores de $t$ que minimizan la función**. Por tanto, elegir $t_k$ en el conjunto de minimizadores equivale a exigir que el valor de la función objetivo en $x_k+t_kd_k$ sea menor o igual que el obtenido con cualquier otro tamaño de paso no negativo:

$$
\boxed{
t_k\in\operatorname*{arg\,min}_{t\geq 0} f(x_k+td_k)
\iff
f(x_k+t_kd_k)\leq f(x_k+td_k),
\quad \forall t\geq 0
}
$$

donde se presupone que $t_k\geq 0$.V

La diferencia entre $\min$ y $\arg\min$ es que $\min$ proporciona el menor valor de la función, mientras que $\arg\min$ proporciona los argumentos en los que se alcanza ese valor. Si el minimizador es único, el conjunto $\arg\min$ contiene un único elemento; si hay varios, podemos elegir cualquiera de ellos.

**Ejemplo.** Continuemos con la función y el punto del apartado anterior: $f(x,y)=\tfrac12(x^2+2y^2)$, $x_k=(1,1)^T$ y $d_k=(1,-1)^T$. Entonces

$$\phi_k(t)=f(1+t,1-t)=\frac12\big[(1+t)^2+2(1-t)^2\big]=\frac32-t+\frac32t^2.$$

Buscamos el mínimo de esta función para $t\geq0$. Como $\phi_k'(t)=-1+3t$ y $\phi_k''(t)=3>0$, el minimizador es $t=1/3$. Así,

$$\operatorname*{argmin}_{t\geq0}\phi_k(t)=\left\{\frac13\right\},\qquad t_k=\frac13.$$

El nuevo iterado es

$$x_{k+1}=\begin{pmatrix}1\\1\end{pmatrix}+\frac13\begin{pmatrix}1\\-1\end{pmatrix}=\begin{pmatrix}4/3\\2/3\end{pmatrix}.$$

El valor de la función disminuye de $3/2$ a $4/3$. Este es el mejor paso **en la dirección elegida**, no necesariamente el que nos lleva directamente al [mínimo global](Optimizacion_Definiciones.md#d14) de $f$. En general, encontrar exactamente ese paso en cada iteración puede ser computacionalmente costoso.

<img src="figures/28_exact_line_search.svg" alt="Figura 17. exact line search" width="550">

*Figura 17. Otro ejemplo, ahora directamente en una variable: para $\phi(t)=(t-0.7)^2+1$ con $t\geq0$, el conjunto de minimizadores es $\arg\min\phi=\{0.7\}$, el paso elegido es $t_k=0.7$ y el valor mínimo es $1$.*

Si el dominio de $f$ no es todo el espacio, solo se consideran los valores de $t\geq0$ para los que $x_k+td_k\in\operatorname{dom} f$. La búsqueda exacta resulta especialmente útil cuando el subproblema escalar tiene un mínimo alcanzado y puede resolverse con poco esfuerzo computacional.

---

### 3.5. Backtracking line search y Armijo

La [búsqueda exacta](#34-exact-line-search) puede obligarnos a resolver un subproblema costoso en cada iteración. A menudo no necesitamos el mejor paso posible, sino uno que produzca una disminución suficientemente grande. La condición de Armijo utiliza la pendiente inicial para decidir qué reducción justifica aceptar un paso.

<a id="ref-d33"></a>

**Definición (condición de Armijo).** En lugar del paso óptimo, se exige una disminución suficiente de la función:

$$\boxed{f(x_k+t_kd_k)\leq f(x_k)+\alpha t_k g_k^Td_k},\qquad 0<\alpha<1.$$

**Intuición de la [condición de Armijo](Optimizacion_Definiciones.md#d33).** Por Taylor de primer orden,

$$f(x_k+t_kd_k)\approx f(x_k)+t_kg_k^Td_k.$$

Como $g_k^Td_k<0$, la cantidad $-t_kg_k^Td_k$ representa la disminución predicha por la aproximación lineal.

Dado que esta aproximación no tiene en cuenta la curvatura de la función, exigimos únicamente una fracción $\alpha\in(0,1)$ de dicha disminución. Reordenando la condición de Armijo:

$$\underbrace{f(x_k)-f(x_k+t_kd_k)}_{\text{disminución real}}\geq\alpha\underbrace{(-t_kg_k^Td_k)}_{\text{disminución predicha}}.$$

Así, Armijo no acepta cualquier disminución, sino una **disminución suficientemente grande respecto a la predicción de Taylor**. Cuanto mayor sea $\alpha$, más exigente será la condición.
<a id="ref-d34"></a>

**Algoritmo (backtracking line search).** Se comienza con $t=1$ y se reduce multiplicativamente mediante $t\leftarrow\beta t$, con $0<\beta<1$, hasta satisfacer Armijo.

```text
INPUT: x, α ∈ (0,1), β ∈ (0,1)

g ← ∇f(x)
Elegir d tal que gᵀd < 0

t ← 1

WHILE f(x + t·d) > f(x) + α·t·gᵀd DO
    t ← β·t
END WHILE

x ← x + t·d

RETURN x
```

$\alpha$ regula la disminución exigida respecto a la predicción lineal y $\beta$ el factor de reducción. En los ejemplos usaremos $\alpha=0.25$, $\beta=0.5$.

*Justificación de terminación.* Para $g^Td<0$, la expansión de [Taylor](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad) implica que la desigualdad se cumple para $t$ suficientemente pequeño, pues $1-\alpha>0$. Como $\beta^j\to0$, el procedimiento termina en un número finito de reducciones en aritmética exacta. La condición no garantiza por sí sola que toda la sucesión converja a un óptimo. En código se añade un límite de intentos y se rechazan valores no finitos o fuera del dominio.

<img src="figures/29_armijo.svg" alt="Figura 18. armijo" width="550">

*Figura 18. Para $\phi(t)=(1-2t)^2$, $\alpha=0.25$ y $\beta=0.5$, la recta de Armijo es $1-t$. Se rechaza $t=1$ y se acepta $t=0.5$.*

**Geometría y cuentas de Armijo.** Para $\phi(t)=f(x+td)$, $\phi'(0)=g^Td<0$. La recta $\ell_\alpha(t)=\phi(0)+\alpha t\phi'(0)$ es menos inclinada que la tangente para $0<\alpha<1$. En concreto, $\phi(t)-\ell_\alpha(t)=(1-\alpha)t\phi'(0)+o(t)<0$ para $t>0$ pequeño. Con $\alpha=1$ esta garantía desaparece; por ejemplo, $\phi(t)=1-4t+4t^2$ siempre está por encima de su tangente inicial para $t>0$.

Para esa función, $\phi(0)=1$ y $\phi'(0)=-4$. Armijo equivale a $4t^2-4(1-\alpha)t\le0$, es decir, $0<t\le1-\alpha$. Si $\alpha=0.25$, $\beta=0.5$, se rechaza $t=1$ (valor 1 frente a cota 0) y se acepta $t=0.5$ (valor 0 frente a cota 0.5). Con $\beta$ muy pequeño se pueden saltar pasos intermedios que hubieran sido buenos; con $\beta$ próximo a 1 pueden ser necesarias muchas evaluaciones. Con $\alpha$ pequeño la disminución exigida es menor.

<img src="figures/52_armijo_alpha.svg" alt="Figura 19. armijo_alpha" width="550">

*Figura 19. Las rectas de descenso suficiente dependen de $\alpha$; para $\alpha$ mayor, la desigualdad es más exigente.*

Para este algoritmo se supone $f\in C^1(\mathbb R^n)$, $g_k^Td_k<0$ y $\alpha,\beta\in(0,1)$ fijos durante las iteraciones externas. La derivada direccional no exige que $d_k$ tenga [norma](Optimizacion_Definiciones.md#d01) uno.

---

### 3.6. Métodos de región de confianza (trust region)

La [búsqueda lineal](#34-exact-line-search) primero fija una dirección y después regula cuánto avanzar. Hay otra estrategia: construir un modelo sencillo de la función en torno al punto actual y decidir conjuntamente dirección y longitud, limitando la zona en que confiamos en ese modelo. Si el modelo predice mal la disminución real, reducimos la zona; si predice bien, podemos ampliarla.

<a id="ref-d35"></a>

**Definición (método de región de confianza, trust region).** RED QUE CLASE DE DEFINICION MIERDA ES ESTA? NO ENTIENOD QUÉ ESTAS DEINIFINIENDO. En vez de elegir primero una dirección y luego su longitud, construimos un modelo local $m_k$ (una función sencilla que aproxima $f$ en torno a $x_k$) y buscamos un paso dentro de una región de radio $\delta_k>0$: RED POR QUE RECUEDRAS AL MINIMO DE m_k?

$$\boxed{\min_{\|d\|\leq\delta_k}m_k(d)},\qquad m_k(d)=f(x_k)+g_k^Td+\tfrac12 d^TB_kd.$$

$B_k$ puede ser la [hessiana](Optimizacion_Definiciones.md#d18) exacta o una aproximación. RED AQUI HA ACABADO LA DEFINICION? Tras obtener un candidato $d_k$, se compara la reducción real con la predicha:

$$\rho_k=\frac{f(x_k)-f(x_k+d_k)}{m_k(0)-m_k(d_k)}$$

si la reducción predicha es positiva. Un cociente próximo a $1$ indica buen acuerdo; cercano a cero, escasa mejora real; negativo, empeoramiento; superior a $1$, mejora mayor de la predicha. Se acepta el candidato si el cociente supera el umbral elegido. Si el acuerdo es malo, se reduce el radio; si es bueno y el paso está cerca de la frontera, se aumenta; en otro caso suele mantenerse. Las actualizaciones del radio pueden expresarse como $\delta_{k+1}=\gamma_{dec}\delta_k$ o $\min(\gamma_{inc}\delta_k,\delta_{max})$, con $0<\gamma_{dec}<1<\gamma_{inc}$.

**Ejemplo: $f(x)=x^4$, $x_0=1$, $\delta_0=1$.**

$$m_0(d)=1+4d+6d^2,\qquad d_0=-\tfrac13,\qquad x_{cand}=\tfrac23.$$

La reducción predicha es $1-m_0(-1/3)=2/3$. La real es $1-(2/3)^4=65/81$. Por tanto $\rho_0=65/54\approx1.204$: se acepta el paso. Como el paso está estrictamente dentro de la región, el radio puede mantenerse.

```text
LINE SEARCH                         TRUST REGION
Dirección d                         Modelo m y radio δ
    ↓                                   ↓
Buscar paso t                       Resolver subproblema acotado
    ↓                                   ↓
Actualizar x                        Comparar reducción real/predicha
                                        ↓
                                    Aceptar/rechazar y adaptar δ
```

<img src="figures/30_trust_modelo.svg" alt="Figura 20. trust modelo" width="550">

*Figura 20. Ejemplo: comparación de $f(1+d)=(1+d)^4$ con $m_0(d)=1+4d+6d^2$ dentro del intervalo de confianza. En $d=-1/3$, la reducción real supera a la predicha.*

<img src="figures/31_trust_region.svg" alt="Figura 21. trust region" width="440">

*Figura 21. En dos dimensiones, el disco delimita los pasos admisibles. La flecha muestra un candidato sobre la frontera en dirección opuesta al [gradiente](Optimizacion_Definiciones.md#d16), no necesariamente el minimizador exacto del subproblema.*

**Desarrollo: efecto del radio y cálculo adicional.** En el ejemplo $f(x)=x^4$, si $\delta_0=0.15$ en lugar de 1, el mínimo cuadrático sin restricciones $d=-1/3$ está fuera de la región. El mínimo del modelo en $[-0.15,0.15]$ es $d=-0.15$. La reducción predicha es $1-(1-0.6+0.135)=0.465$; la real es $1-0.85^4=0.47799375$. Así $\rho\approx1.028$, y dado que el paso está en la frontera, puede aumentarse el radio. No se debe aumentar el radio automáticamente cuando el paso está en el interior. Un modelo lineal es otra posibilidad: si $m(d)=f(x)+g^Td$ y $g\ne0$, el óptimo sobre la bola euclídea es $d=-\delta g/\|g\|$.

<img src="figures/53_trust_radio.svg" alt="Figura 22. trust_radio" width="760">

*Figura 22. Comparación de los radios 0.15 y 1: el menor obliga a recortar el paso óptimo del modelo.*

**MATLAB: [trust region](Optimizacion_Definiciones.md#d35) escalar didáctico.** Este fragmento resuelve exactamente el subproblema de $x^4$, que es escalar y convexo; no es un solucionador trust-region general.

```matlab
x = 1; delta = 0.15; dmax = 2;
for k = 1:50
    g = 4*x^3; H = 12*x^2;
    if abs(g) < 1e-8, break; end
    d = max(-delta,min(delta,-g/H));
    pred = -(g*d + 0.5*H*d^2);
    if pred <= 0, error('Prediccion no positiva'); end
    rho = (x^4-(x+d)^4)/pred;
    if rho < 0.25
        delta = 0.25*delta;
    elseif rho > 0.75 && abs(d) >= 0.99*delta
        delta = min(2*delta,dmax);
    end
    if rho > 0.1, x = x+d; end
end
```

Los umbrales de aceptación y cambio de radio son parámetros del algoritmo; los valores del código son una elección didáctica.

El modelo puede ser lineal o cuadrático: debe aproximar bien a $f$ cerca de $x_k$ y ser sencillo de optimizar. Si se rechaza el paso, explícitamente $x_{k+1}=x_k$; el radio se adapta aunque el punto no cambie.

---

### 3.7. Gradient descent y steepest descent

Ya tenemos [estrategias para elegir la longitud del paso](#34-exact-line-search). Falta responder qué dirección conviene tomar. La alternativa más económica utiliza únicamente la primera derivada: el [gradiente](Optimizacion_Definiciones.md#d16) proporciona el máximo crecimiento de primer orden para la [norma euclídea](Optimizacion_Definiciones.md#d01), por lo que su opuesto es una elección natural para minimizar.

<a id="ref-d36"></a>

**Definición (descenso del gradiente, gradient descent).** El método utiliza la dirección $d_k=-g_k$. Siempre que $g_k\neq0$,

$$g_k^Td_k=-\|g_k\|_2^2<0.$$

El método es

$$\boxed{x_{k+1}=x_k-t_k\nabla f(x_k).}$$

¿Por qué se denomina descenso más pronunciado? Por [Cauchy–Schwarz](Optimizacion_Definiciones.md#d02), para todo vector unitario $v$,

$$g_k^Tv\geq-\|g_k\|_2,$$

con igualdad cuando $v=-g_k/\|g_k\|_2$. Es, por tanto, la dirección de máxima disminución instantánea respecto a la norma euclídea.

El paso puede ser constante o variable. Un paso constante demasiado grande puede sobrepasar un mínimo y causar oscilaciones o divergencia; uno demasiado pequeño puede ralentizar el método. La búsqueda lineal adapta el paso a la geometría local.

**Desarrollo: ejemplo cuadrático.** Si $f(x)=\tfrac12 ax^2$, $a>0$, entonces $x_{k+1}=(1-ta)x_k$. Converge a cero desde cualquier punto inicial si $0<t<2/a$. Este ejemplo muestra por qué la curvatura condiciona la elección del paso.

<img src="figures/32_paso_gradiente.svg" alt="Figura 23. paso gradiente" width="900">

*Figura 23. Para $f(x)=x^2/2$, el [iterado](Optimizacion_Definiciones.md#d26) es $x_{k+1}=(1-t)x_k$. Se comparan un paso pequeño, uno convergente rápido y otro divergente.*

<img src="figures/33_zigzag.svg" alt="Figura 24. zigzag" width="629">

*Figura 24. Sobre $f(x,y)=\tfrac12(x^2+12y^2)$, el descenso euclídeo con búsqueda exacta alterna direcciones por la diferente curvatura de los ejes.*

**Desarrollo: cuadrática multidimensional y búsqueda exacta.** Para $f(x)=\tfrac12x^TQx-b^Tx$, $Q\succ0$, tenemos $g=Qx-b$ y $\phi(t)=f(x-tg)=f(x)-t\|g\|^2+t^2g^TQg/2$. Derivando respecto a $t$:

$$t^*=\frac{g^Tg}{g^TQg}.$$

Con $Q=\operatorname{diag}(1,12)$, $b=0$ y $x_0=(2,1)$, $g_0=(2,12)$; $t_0=148/1732\approx0.0854503$. El siguiente punto es $(1.8291,-0.0254)$, y $g_1^Tg_0=0$ salvo redondeo. La búsqueda exacta interior impone $\phi'(t_k)=0$, por lo que dos gradientes consecutivos son ortogonales. La ortogonalidad no elimina necesariamente el zigzag; el método todavía puede zigzaguear en valles alargados.

<img src="figures/54_gradientes_ortogonales.svg" alt="Figura 25. gradientes_ortogonales" width="440">

*Figura 25. La dirección siguiente de gradiente es perpendicular a la anterior en la cuadrática con búsqueda exacta.*

Con paso constante, el error satisface $e_{k+1}=(I-tQ)e_k$. En la base de autovectores de $Q$, cada componente se multiplica por $1-t\lambda_i(Q)$. Se obtiene convergencia para $0<t<2/\lambda_{\max}(Q)$; si $Q$ tiene autovalores muy distintos, el paso seguro para los grandes puede ser demasiado pequeño para las direcciones planas.

---

### 3.8. Paso Barzilai–Borwein (BB2)

El principal inconveniente del [descenso por gradiente](#37-gradient-descent-y-steepest-descent) es que una sola longitud de paso debe funcionar en direcciones con curvaturas posiblemente muy distintas. Barzilai–Borwein intenta estimar una escala de curvatura a partir del desplazamiento anterior y del cambio observado en el [gradiente](Optimizacion_Definiciones.md#d16), sin construir ni invertir la [hessiana](Optimizacion_Definiciones.md#d18).

Se utilizan las diferencias de [iterados](Optimizacion_Definiciones.md#d26) y gradientes:

$$s_{k-1}=x_k-x_{k-1},\qquad y_{k-1}=g_k-g_{k-1}.$$

<a id="ref-d37"></a>

**Definición (paso Barzilai–Borwein BB2).** La variante BB2 elige

$$\boxed{t_k^{BB2}=\frac{s_{k-1}^Ty_{k-1}}{y_{k-1}^Ty_{k-1}}.}$$

Requiere $y_{k-1}\neq0$ y $s_{k-1}^Ty_{k-1}>0$ para obtener un paso positivo. Pueden imponerse cotas y recurrir a un paso alternativo si falla la condición. La dirección sigue siendo $-g_k$, pero el paso incorpora información de curvatura de las iteraciones previas. No garantiza [descenso monótono](Optimizacion_Definiciones.md#d27).

<img src="figures/34_bb2.svg" alt="Figura 26. bb2" width="879">

*Figura 26. Trayectorias calculadas sobre la misma cuadrática y desde el mismo punto con búsqueda exacta y [BB2](Optimizacion_Definiciones.md#d37). Es un ejemplo, no una garantía de que BB2 siempre sea superior.*

**Desarrollo: de dónde sale BB2.** Aproximamos la inversa de la hessiana por una matriz escalar $tI$. Se desea que la aproximación $tI$ transforme el cambio de gradiente $y$ en el desplazamiento $s$, es decir $ty\approx s$. Ajustamos esa relación por [mínimos cuadrados](Optimizacion_Definiciones.md#d21):

$$\min_t\|ty-s\|^2 \Longrightarrow 2t\,y^Ty-2y^Ts=0 \Longrightarrow t=\frac{s^Ty}{y^Ty}.$$

No necesita calcular $H$. Con $Q=\operatorname{diag}(1,12)$, $s=(-0.2,-0.6)^T$, $y=Qs=(-0.2,-7.2)^T$, resulta $t=4.36/51.88\approx0.08404$. El paso se parece a $1/12$, porque la variación del gradiente está dominada por la segunda componente. En un problema no convexo el numerador puede ser negativo. El script [matlab/02_descenso.m](matlab/02_descenso.m) compara paso constante, búsqueda exacta, [Armijo](Optimizacion_Definiciones.md#d33) y BB2.

---

### 3.9. Newton en una dimensión: búsqueda de raíces

En un [mínimo interior](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad) de una función diferenciable de una variable debe cumplirse $f'(x)=0$. En lugar de intentar disminuir el coste directamente, podemos buscar una raíz de esa derivada. Newton se entiende primero como un algoritmo de raíces; después veremos por qué la misma fórmula surge al minimizar un [modelo cuadrático](#311-newton-multidimensional-dos-interpretaciones) del objetivo.

<a id="ref-d38"></a>

**Algoritmo (Newton escalar para raíces).** Para resolver $F(x)=0$, Newton usa la aproximación lineal $F(x_k)+F'(x_k)(x-x_k)$ y obtiene

$$\boxed{x_{k+1}=x_k-\frac{F(x_k)}{F'(x_k)}.}$$

Para minimizar $f$, tomamos $F=f'$, con lo que

$$x_{k+1}=x_k-\frac{f'(x_k)}{f''(x_k)}.$$

Si la raíz es simple ($F'(x^*)\neq0$), $F$ tiene derivadas continuas hasta segundo orden cerca de la raíz y $x_0$ está suficientemente próximo, Newton converge al menos cuadráticamente. Si además $f''(x^*)>0$, la raíz del [gradiente](Optimizacion_Definiciones.md#d16) es un [mínimo local](Optimizacion_Definiciones.md#d14) estricto. Una raíz de $F$ no es necesariamente un mínimo.

Un paso puede fallar por denominador cercano a cero, valores no finitos o inicialización inadecuada. Rechazar [iterados](Optimizacion_Definiciones.md#d26) fuera de un intervalo es una salvaguarda limitada. Un Newton realmente protegido por intervalo mantiene un cambio de signo y puede usar bisección cuando el paso de Newton no es aceptable.

<img src="figures/35_newton_raiz.svg" alt="Figura 27. newton raiz" width="550">

*Figura 27. Newton aproxima $F$ mediante la tangente en el iterado y toma como nuevo punto la raíz de la recta. Ejemplo: $F(x)=x^2-2$.*

**Ejemplo resuelto: [Newton escalar](Optimizacion_Definiciones.md#d38) con dos puntos iniciales.** Para $f(x)=(x-1)^2+0.1(x-1)^4$ escribimos $u=x-1$. Se tiene $F=2u+0.4u^3$ y $F'=2+1.2u^2>0$, de manera que el mínimo global es único: $x^*=1$. La iteración en $u$ se simplifica:

$$u_{k+1}=u_k-\frac{2u_k+0.4u_k^3}{2+1.2u_k^2}=\frac{0.8u_k^3}{2+1.2u_k^2}.$$

Desde $u_0=0.5$, $u_1=0.1/2.3=0.04347826$ y $u_2\approx3.28386\cdot10^{-5}$. Desde $u_0=3$, $u_1=21.6/12.8=1.6875$. Obsérvese que, para esta función particular, $u_{k+1}/u_k^3\to0.4$: la convergencia local es cúbica, aunque el teorema general de Newton garantiza al menos orden cuadrático con hipótesis adecuadas.

| Inicio | Pasos hasta $|F|<10^{-8}$ | Solución aproximada | Residuo |
|---|---:|---|---:|
| 1.5 | 3 | 1.000000000000014 | $2.84\cdot10^{-14}$ |
| 4 | 5 | 1.000000000058033 | $1.16\cdot10^{-10}$ |

Resultados de la iteración explícita calculados con Python en doble precisión, no de una ejecución MATLAB. El criterio de paso pequeño es distinto del criterio de residuo: se debe informar del motivo de parada.

<img src="figures/55_newton_modelo.svg" alt="Figura 28. newton_modelo" width="550">

*Figura 28. El mínimo de la parábola de Taylor aproxima el mínimo de la función; no se minimiza la función original exactamente en cada paso.*

<img src="figures/56_newton_escalar_entrega.svg" alt="Figura 29. newton_escalar_entrega" width="760">

*Figura 29. Las dos inicializaciones del ejemplo escalar llegan al mismo mínimo, pero requieren distinto número de actualizaciones.*

**Cota local de convergencia.** Para iterados suficientemente próximos a la raíz simple $\hat x$, existe $C>0$ con $|x_{k+1}-\hat x|\le C|x_k-\hat x|^2$. Como no conocemos $\hat x$, se usa $|x_{k+1}-x_k|<\mathrm{tol}_1$ o $|F(x_k)|<\mathrm{tol}_2$ como criterio práctico; el residuo se puede comprobar antes de calcular el paso, y la diferencia después. Ninguno certifica por sí solo cercanía a un mínimo.

---

### 3.10. Método de la secante

[Newton](#39-newton-en-una-dimensión-búsqueda-de-raíces) necesita evaluar una derivada en cada iteración. Si solo podemos calcular los valores de la función de la que buscamos una raíz, una alternativa es estimar su pendiente usando dos [iterados](Optimizacion_Definiciones.md#d26) consecutivos. La recta secante sustituye entonces a la tangente de Newton.

<a id="ref-d39"></a>

**Definición (método de la secante).** Si no se dispone de $F'$, se aproxima mediante

$$F'(x_k)\approx\frac{F(x_k)-F(x_{k-1})}{x_k-x_{k-1}}.$$

Al sustituir en Newton se obtiene

$$\boxed{x_{k+1}=x_k-F(x_k)\frac{x_k-x_{k-1}}{F(x_k)-F(x_{k-1})}.}$$

Requiere dos puntos iniciales y diferencias no nulas. Aplicado a $F=f'$, evita calcular explícitamente $f''$. Esta idea motiva las ecuaciones secantes de [quasi-Newton](#313-quasi-newton-idea-general) en dimensión superior.

<img src="figures/36_secante.svg" alt="Figura 30. secante" width="550">

*Figura 30. La recta que une dos evaluaciones consecutivas sustituye a la tangente; su intersección con el eje horizontal define el siguiente iterado.*

**Ejemplo de la [secante](Optimizacion_Definiciones.md#d39).** Para $F(x)=x^2-2$, $x_0=1$, $x_1=2$, tenemos $F(x_0)=-1$, $F(x_1)=2$ y

$$x_2=2-2\frac{2-1}{2-(-1)}=\frac43,\qquad x_3=\frac43-\frac{-2/9}{-2/9-2}\left(\frac43-2\right)=1.4.$$

Con una raíz simple y regularidad apropiada, la secante tiene orden superlineal aproximadamente $(1+\sqrt5)/2$ en condiciones no degeneradas; Newton normalmente necesita menos iteraciones, pero la secante evita evaluar la derivada. La aproximación de derivada de una iteración a otra es distinta de una diferencia finita con incremento elegido externamente.

Al reunir ambos términos sobre un denominador común se obtiene la forma equivalente $x_{k+1}=\frac{x_{k-1}F(x_k)-x_kF(x_{k-1})}{F(x_k)-F(x_{k-1})}$, para $k\ge1$.

---

### 3.11. Newton multidimensional: dos interpretaciones

La [búsqueda de una raíz](#39-newton-en-una-dimensión-búsqueda-de-raíces) de $f'$ se convierte, en varias dimensiones, en la resolución de un sistema de ecuaciones $\nabla f(x)=0$. La pendiente escalar pasa a ser una matriz. Al mismo tiempo, el [modelo cuadrático de Taylor](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad) incorpora la curvatura y el acoplamiento entre las variables; ambas interpretaciones conducen al mismo sistema lineal para calcular el paso.

**Algoritmo (Newton multidimensional).** Se puede deducir de dos maneras equivalentes.

**A. Minimizar el modelo cuadrático.** Para $f\in C^2$,

$$f(x_k+d)\approx m_k(d)=f(x_k)+g_k^Td+\tfrac12d^TH_kd.$$

La condición de estacionariedad del modelo es

$$\nabla_d m_k(d)=g_k+H_kd=0.$$

Si $H_k$ es [definida positiva](Optimizacion_Definiciones.md#d19), este punto es su único mínimo. Si es invertible pero indefinida, es solo un [punto estacionario](Optimizacion_Definiciones.md#d17) del modelo.

<a id="ref-d40"></a>

**Definición (matriz jacobiana).** Para una aplicación diferenciable $F:\mathbb R^n\to\mathbb R^m$, $J_F(x)_{ij}=\partial F_i(x)/\partial x_j$.

<a id="ref-d41"></a>

**B. Resolver la ecuación del [gradiente](Optimizacion_Definiciones.md#d16).** Aplicar Newton al sistema $F(x)=\nabla f(x)=0$ da $J_F(x)=H_f(x)$ y conduce a la misma ecuación.

$$\boxed{H_kd_k=-g_k,\qquad x_{k+1}=x_k+d_k.}$$

Formalmente $d_k=-H_k^{-1}g_k$ si la matriz es invertible. En código se resuelve el sistema, evitando calcular la inversa explícita:

```matlab
d = -H\g;
x = x + d;
```

Una [hessiana](Optimizacion_Definiciones.md#d18) singular puede dar ninguna o múltiples soluciones del sistema. Con $H_k\succ0$ y $g_k\neq0$, tenemos

$$g_k^Td_k=-g_k^TH_k^{-1}g_k<0.$$

Por tanto [Newton](Optimizacion_Definiciones.md#d41) proporciona una [dirección de descenso](Optimizacion_Definiciones.md#d31). Con hessiana indefinida esa propiedad no está garantizada.

**Convergencia.** Bajo hipótesis locales adecuadas (hessiana no singular en la solución y suficientemente regular, por ejemplo, con variación acotada por una constante multiplicada por la distancia entre puntos (regularidad Lipschitz, definida en 3.12)), el Newton de paso completo converge al menos cuadráticamente si parte suficientemente cerca. No se garantiza convergencia global ni que una raíz encontrada sea un mínimo.

**Notación de complejidad.** $O(n^q)$ representa una cota superior asintótica proporcional a $n^q$, donde $n$ es la dimensión del problema. Una matriz densa es una matriz sin una estructura de ceros que pueda explotarse de forma significativa.

Una hessiana densa necesita almacenamiento $O(n^2)$ y un sistema denso genérico cuesta típicamente $O(n^3)$ para resolverse por factorización. La información de curvatura puede reducir las iteraciones, pero incrementa el coste por iteración.

<img src="figures/37_newton_2d.svg" alt="Figura 31. newton 2d" width="550">

*Figura 31. En la cuadrática estrictamente convexa de la figura, Newton completo llega al óptimo en un paso; el gradiente requiere varias iteraciones.*

**Proposición (modelo de Newton con hessiana semidefinida o indefinida).** Si $f$ es convexa $C^2$ sobre dominio abierto y admite un óptimo, el modelo cuadrático es convexo en cada iteración. Si $H_k\succeq0$ y el sistema $H_kd=-g_k$ es consistente, cualquier solución minimiza ese modelo, aunque no necesariamente sea única. Si no es consistente, existe una componente del gradiente en el núcleo de $H_k$ y el modelo es [no acotado inferiormente](Optimizacion_Definiciones.md#d15). Si $H_k$ tiene un autovalor negativo, tomar $d=t v$ en esa dirección hace que el término cuadrático tienda a $-\infty$; resolver la ecuación estacionaria no minimiza el modelo. Esto explica el uso de [trust region](Optimizacion_Definiciones.md#d35) o regularización cúbica en problemas no convexos.

**Ejemplo polinómico: cálculo de la dirección de Newton.** Para

$$f(x,y)=y^4+x^3+3x^2+4y^2-4xy-5y+8,$$

$$g=\begin{pmatrix}3x^2+6x-4y\\4y^3+8y-4x-5\end{pmatrix},\quad H=\begin{pmatrix}6x+6&-4\\-4&12y^2+8\end{pmatrix}.$$

En $(0,0)$, $g=(0,-5)^T$, $H=\left(\begin{smallmatrix}6&-4\\-4&8\end{smallmatrix}\right)$. El sistema $6d_x-4d_y=0$, $-4d_x+8d_y=5$ da $d=(5/8,15/16)^T$. La dirección es de descenso ($g^Td=-75/16$). Esto no garantiza el [mínimo global](Optimizacion_Definiciones.md#d14): la función contiene $x^3$ y no está acotada inferiormente.

**Ejemplo resuelto: Newton en dos dimensiones desde dos inicios.** Sea $u=x-1,v=y+1$ y $f=u^2+2v^2+0.1u^4+0.1v^4$. Entonces

$$g=\begin{pmatrix}2u+0.4u^3\\4v+0.4v^3\end{pmatrix},\quad H=\begin{pmatrix}2+1.2u^2&0\\0&4+1.2v^2\end{pmatrix}\succ0.$$

Las dos componentes se actualizan independientemente: $u_{k+1}=0.8u_k^3/(2+1.2u_k^2)$, $v_{k+1}=0.8v_k^3/(4+1.2v_k^2)$. Para $(1.5,-0.5)$, el primer paso da $(1.04347826,-0.97674419)$; desde $(4,2)$ da $(2.6875,0.45945946)$. Con el criterio $\|g\|_2<10^{-8}$ y máximo 50 pasos:

| Inicio | Pasos | Solución (redondeada) | [Norma](Optimizacion_Definiciones.md#d01) final de gradiente |
|---|---:|---|---:|
| $(1.5,-0.5)$ | 3 | $(1,-1)$ | $2.84\cdot10^{-14}$ |
| $(4,2)$ | 5 | $(1,-1)$ | $1.16\cdot10^{-10}$ |

El mínimo exacto vale cero; los valores calculados son de orden $10^{-28}$ y $10^{-21}$. La hessiana definida positiva en todo el espacio demuestra convexidad estricta. La figura muestra trayectorias calculadas mediante estas fórmulas.

<img src="figures/57_newton_vectorial_entrega.svg" alt="Figura 32. newton_vectorial_entrega" width="550">

*Figura 32. Las dos trayectorias convergen al mismo mínimo global único.*

**Hipótesis de Newton para optimización convexa.** Para el problema convexo considerado se supone $f$ convexa, dos veces continuamente diferenciable y que existe un punto óptimo $\hat x$. Bajo la definición habitual de $C^2$, cada punto del dominio tiene un entorno abierto en él. La invertibilidad de la hessiana es una condición adicional para usar la fórmula de Newton con inversa; convexidad por sí sola no la garantiza.

---

### 3.12. Damped Newton y salvaguardas

El [paso de Newton completo](#311-newton-multidimensional-dos-interpretaciones) es muy eficaz cuando el modelo cuadrático describe bien la función. Lejos de la solución puede ser demasiado largo, y una [hessiana indefinida](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad) puede producir incluso una dirección que no descienda. Combinaremos la curvatura de [Newton](Optimizacion_Definiciones.md#d41) con las estrategias de búsqueda de paso estudiadas antes.

<a id="ref-d42"></a>

**Definición (Newton amortiguado, damped Newton).** Newton amortiguado usa

$$\boxed{x_{k+1}=x_k+t_kd_k,\qquad H_kd_k=-g_k.}$$

[Armijo](Optimizacion_Definiciones.md#d33) permite reducir el paso cuando el completo no produce suficiente descenso. En la variante protegida, si la dirección de Newton es no finita, el sistema no se puede resolver fiablemente o $g_k^Td_k\geq0$, se sustituye por $-g_k$. El [gradiente](Optimizacion_Definiciones.md#d16) debe comprobarse antes de ese test, pues en un [punto estacionario](Optimizacion_Definiciones.md#d17) no se necesita buscar [dirección de descenso](Optimizacion_Definiciones.md#d31).

```text
Mientras no se alcance la tolerancia de gradiente ni el máximo de iteraciones:
    Resolver H*d = -g
    Si el sistema falla o d no es finita o gᵀd >= 0:
        d = -g
    Buscar t mediante Armijo (con máximo de intentos)
    Si la búsqueda falla, terminar informando del motivo
    x = x + t*d
```

<a id="ref-d43"></a>

**Definición (hessiana Lipschitz).** La [hessiana](Optimizacion_Definiciones.md#d18) es Lipschitz en un conjunto si existe $L_2\ge0$ tal que $\|H(x)-H(y)\|_2\le L_2\|x-y\|_2$ para todos los puntos del conjunto; la [norma](Optimizacion_Definiciones.md#d01) matricial es la inducida por la euclídea, $\|A\|_2=\sup_{\|v\|_2=1}\|Av\|_2$.

**Proposición (regularización cúbica).** Si la hessiana es Lipschitz con constante $L_2$ a lo largo del segmento entre $x$ y $x+d$, el error del modelo de Taylor de segundo orden puede acotarse:

$$f(x+d)\leq f(x)+\nabla f(x)^Td+\tfrac12d^T\nabla^2f(x)d+\tfrac{L_2}{6}\|d\|_2^3.$$

El término cúbico permite construir un modelo superior que penaliza pasos grandes incluso cuando la hessiana no es [definida positiva](Optimizacion_Definiciones.md#d19). Es una alternativa a [trust region](Optimizacion_Definiciones.md#d35) para funciones no convexas: se minimiza el modelo con el término cúbico, en vez de imponer una cota explícita al tamaño del paso.

**Ejemplo resuelto.** Para $f(x)=e^x-x$, $f'(x)=e^x-1$ y $f''(x)=e^x$, el minimizador único es $0$. Desde $x_0=-3$, el paso de Newton es $d=e^3-1\approx19.09$, de modo que un paso completo salta muy lejos del mínimo. Una búsqueda Armijo reduce ese paso antes de aceptarlo. El ejemplo muestra que una dirección de descenso no garantiza que cualquier longitud de paso produzca descenso.

<img src="figures/38_damped_newton.svg" alt="Figura 33. damped newton" width="760">

*Figura 33. Ejemplo: desde $x_0=-3$, el Newton completo para $e^x-x$ se aleja mucho del mínimo. Armijo acepta un paso reducido $t=0.125$ (calculado en Python).*

<img src="figures/39_regularizacion_cubica.svg" alt="Figura 34. regularizacion cubica" width="550">

*Figura 34. Ejemplo de modelo cuadrático con curvatura negativa, $-d^2/2$. Añadir $|d|^3/3$ produce un modelo acotado inferiormente y penaliza pasos grandes.*

**Desarrollo del [backtracking](Optimizacion_Definiciones.md#d34) para $f(x)=e^x-x$.** Con $x_0=-3$, $f(x_0)=3.049787$, $g=-0.950213$, $H=0.049787$ y $d=19.085537$. El producto $gd\approx-18.1353$. Con $\alpha=0.25$, la cota de Armijo es $3.049787-4.5338t$. Los pasos candidatos son $1,1/2,1/4,1/8$; los tres primeros se rechazan (el coste de la exponencial crece demasiado) y el último se acepta, dando $x_1=-0.6143079$.

| $k$ | $x_k$ | $t_k$ | $f(x_k)-1$ |
|---:|---:|---:|---:|
| 0 | -3.000000 | 0.125 | 2.049787 |
| 1 | -0.614308 | 1 | 0.155323 |
| 2 | 0.234069 | 1 | 0.029663 |
| 3 | 0.025376 | 1 | $3.2472\cdot10^{-4}$ |
| 4 | 0.00031927 | 1 | $5.0972\cdot10^{-8}$ |
| 5 | $5.0961\cdot10^{-8}$ | 1 | $\approx1.3\cdot10^{-15}$ |

La iteración final tiene residuo menor que $10^{-8}$. Cerca del óptimo el modelo es preciso y Armijo admite pasos completos; Newton recupera su comportamiento local rápido. En la escala logarítmica se omiten errores exactamente cero y los últimos valores pueden estar dominados por redondeo.

<img src="figures/58_damped_entrega.svg" alt="Figura 35. damped_entrega" width="760">

*Figura 35. El primer paso se amortigua; las iteraciones posteriores aceptan paso completo. Datos calculados mediante el algoritmo explícito en Python.*

**Código MATLAB para Newton.** [matlab/03_newton_entrega.m](matlab/03_newton_entrega.m) contiene cuatro experimentos ([Newton escalar](Optimizacion_Definiciones.md#d38), vectorial, amortiguado y protegido) y las funciones [Newton.m](matlab/Newton.m), [CALCfun.m](matlab/CALCfun.m) y [my_newton.m](matlab/my_newton.m). Son implementaciones didácticas pendientes de ejecución en MATLAB. El código registra los residuos y pasos, estados y recuentos de evaluaciones, utiliza el operador `\` y rechaza valores no finitos. El ejemplo de [Newton protegido](Optimizacion_Definiciones.md#d42) se compara con `fminsearch` (un método que solo usa evaluaciones de la función) sobre la función de prueba que se introduce en 4.4, desde $(-1,0)$.

**Desarrollo: por qué el término cúbico tiene factor $1/6$.** En el segmento $x+td$, Taylor integral da $f(x+d)=f(x)+g^Td+\int_0^1(1-t)d^TH(x+td)d\,dt$. Restando el término $\tfrac12d^TH(x)d$, el valor absoluto del resto es a lo sumo $L_2\|d\|^3\int_0^1t(1-t)dt=L_2\|d\|^3/6$ cuando $H$ es Lipschitz en el segmento.

---

### 3.13. Quasi-Newton: idea general

[Amortiguar Newton](#312-damped-newton-y-salvaguardas) mejora su robustez, pero no elimina el coste de calcular y utilizar una nueva matriz de derivadas en cada iteración. Los métodos quasi-Newton reutilizan la información obtenida al desplazarse. La idea de la [secante escalar](#310-método-de-la-secante) se convierte ahora en una condición que debe satisfacer una matriz aproximada.

<a id="ref-d44"></a>

**Definición (método quasi-Newton).** En lugar de recalcular una matriz de derivadas en cada iteración se construye una aproximación y se actualiza con diferencias observadas. Para optimización, $B_k\approx H_k$ y

$$B_kd_k=-g_k,\qquad x_{k+1}=x_k+t_kd_k.$$

<a id="ref-d45"></a>

**Definición (ecuación secante multidimensional).** Dados $s_k=x_{k+1}-x_k$ e $y_k=g_{k+1}-g_k$, la condición $B_{k+1}s_k=y_k$ exige que la nueva aproximación de la [hessiana](Optimizacion_Definiciones.md#d18) reproduzca el cambio de [gradiente](Optimizacion_Definiciones.md#d16) observado. Para una aproximación de la [jacobiana](Optimizacion_Definiciones.md#d40) de un sistema $F(x)=0$, se usa la diferencia $F(x_{k+1})-F(x_k)$ en lugar de $y_k$. La actualización debe conservar, en lo posible, las propiedades deseadas de la matriz y no modificarla más de lo necesario.

**Motivación computacional.** Para un sistema $F(x)=0$, [Newton](Optimizacion_Definiciones.md#d41) evalúa $J_F(x_k)$ y resuelve $J_F(x_k)d=-F(x_k)$ en cada paso. Una alternativa es aproximar cada columna mediante diferencias finitas $[F(x_k+h e_i)-F(x_k)]/h$, donde $e_i$ es el vector canónico con un uno en la componente $i$ y ceros en las demás, y $h\ne0$ es un incremento pequeño. Eso evita derivadas analíticas, pero sigue requiriendo evaluar columnas y resolver el sistema. Si los [iterados](Optimizacion_Definiciones.md#d26) convergen y la jacobiana es continua, las matrices sucesivas se parecen: actualizar la aproximación e incluso su inversa permite reutilizar información y reducir coste. No se debe confundir un método [quasi-Newton](Optimizacion_Definiciones.md#d44) con un Newton que simplemente calcula derivadas por diferencias finitas cada vez.

---

### 3.14. Broyden: actualización de la jacobiana

Empecemos por el caso general de un sistema no lineal. Queremos corregir la [jacobiana aproximada](#313-quasi-newton-idea-general) de manera que explique exactamente el cambio de $F$ observado entre dos [iterados](Optimizacion_Definiciones.md#d26), sin modificarla más de lo necesario. Una corrección de rango uno permite hacerlo.

Para resolver $F:\mathbb R^n\to\mathbb R^n$, $F(x)=0$, se aproxima su [jacobiana](Optimizacion_Definiciones.md#d40) $J_F$ mediante $B_k$. Sean

$$s_k=x_{k+1}-x_k,\qquad q_k=F(x_{k+1})-F(x_k).$$

Se impone $B_{k+1}s_k=q_k$.

<a id="ref-d46"></a>

**Definición (actualización de Broyden).** Una actualización de rango uno añade una matriz $uv^T$ (su rango es como máximo uno). La actualización de Broyden es

$$\boxed{B_{k+1}=B_k+\frac{(q_k-B_ks_k)s_k^T}{s_k^Ts_k}.}$$

Multiplicando por $s_k$ se comprueba directamente que satisface la [ecuación secante](Optimizacion_Definiciones.md#d45). No exige calcular una nueva jacobiana exacta; tampoco conserva necesariamente la simetría.

**Teorema (Sherman–Morrison).** Si $B$ es invertible, $P=B^{-1}$ y $1+v^TPu\ne0$, entonces

$$(B+uv^T)^{-1}=P-\frac{Puv^TP}{1+v^TPu}.$$

Si $P_k=B_k^{-1}$, este teorema proporciona la actualización inversa de [Broyden](Optimizacion_Definiciones.md#d46)

$$P_{k+1}=P_k+\frac{(s_k-P_kq_k)s_k^TP_k}{s_k^TP_kq_k},$$

si el denominador no es cero. Así se evita invertir explícitamente la nueva aproximación.

**Ejemplo resuelto de Broyden.** Para $F(x,y)=(x^2+y-3,x+y^2-3)^T$, con $x_0=(1,1)^T$, $B_0=2I$, se obtiene $x_1=(1.5,1.5)^T$, $s_0=(0.5,0.5)^T$, $q_0=(1.75,1.75)^T$, y

$$B_1=\begin{pmatrix}2.75&0.75\\0.75&2.75\end{pmatrix},\qquad P_1=\begin{pmatrix}11/28&-3/28\\-3/28&11/28\end{pmatrix}.$$

<img src="figures/40_broyden.svg" alt="Figura 36. broyden" width="760">

*Figura 36. Curvas de las dos ecuaciones del ejemplo de Broyden y primer paso. A la derecha se ve la diferencia real entre las evaluaciones y el nuevo modelo [secante](Optimizacion_Definiciones.md#d39) corregido.*

**Desarrollo del ejemplo de Broyden.** $F(1,1)=(-1,-1)^T$; $x_1=x_0-\tfrac12F(x_0)=(1.5,1.5)^T$. Evaluando, $F(1.5,1.5)=(0.75,0.75)^T$. La diferencia es $q=(1.75,1.75)^T$; no debe confundirse con $F(x_1)$. Como $B_0s=(1,1)^T$ y $s^Ts=0.5$,

$$\frac{(q-B_0s)s^T}{s^Ts}=\begin{pmatrix}0.75&0.75\\0.75&0.75\end{pmatrix}.$$

El determinante de $B_1$ es $2.75^2-0.75^2=7$ y su inversa es la matriz anterior. En Sherman–Morrison, $s^TP_0q=0.875$, y el producto de rango uno reproduce exactamente esa inversa. El siguiente iterado es $x_2=x_1-P_1F(x_1)=(9/7,9/7)^T$. Sobre la diagonal la raíz positiva exacta es $(-1+\sqrt{13})/2\approx1.3027756$; la inicialización simétrica conserva esa diagonal.

**Desarrollo: derivación.** Impongamos $B_{k+1}=B_k+uv^T$, con $v=s$. Entonces $(B_{k+1}-B_k)s=u(s^Ts)=q-B_ks$, que da $u=(q-B_ks)/(s^Ts)$. Para la inversa usamos $(B+uv^T)^{-1}=P-Puv^TP/(1+v^TPu)$. Sustituyendo y simplificando se obtiene la fórmula inversa del apartado anterior.

```matlab
F = @(x) [x(1)^2+x(2)-3; x(1)+x(2)^2-3];
x0 = [1;1]; B0 = 2*eye(2); P0 = eye(2)/2;
x1 = x0-P0*F(x0); s = x1-x0; q = F(x1)-F(x0);
B1 = B0+(q-B0*s)*s'/(s'*s);
P1 = P0+(s-P0*q)*(s'*P0)/(s'*P0*q);
assert(norm(B1*s-q)<1e-12 && norm(B1*P1-eye(2))<1e-12);
```

La ecuación secante permite detectar un error de cálculo frecuente. Si se confunde $F(x_1)=(0.75,0.75)^T$ con $q_0=F(x_1)-F(x_0)$, se obtienen las matrices incorrectas $B_1=\left(\begin{smallmatrix}1.75&-0.25\\-0.25&1.75\end{smallmatrix}\right)$ y $P_1=\left(\begin{smallmatrix}7/12&1/12\\1/12&7/12\end{smallmatrix}\right)$. No satisfacen la ecuación secante con la diferencia real $q_0=(1.75,1.75)^T$. La aproximación inicial inversa sí es $P_0=B_0^{-1}=I/2$.

---

### 3.15. BFGS: aproximación de la hessiana

Para minimizar una función podemos aplicar la [idea anterior](#314-broyden-actualización-de-la-jacobiana) a $F=\nabla f$, pero aquí tenemos información adicional: la [jacobiana](Optimizacion_Definiciones.md#d40) es una [hessiana](Optimizacion_Definiciones.md#d18) y, por tanto, es simétrica. Si queremos garantizar [direcciones de descenso](Optimizacion_Definiciones.md#d31), también interesa que la aproximación sea [definida positiva](Optimizacion_Definiciones.md#d19). BFGS incorpora estas propiedades mediante una actualización diferente de la de [Broyden](Optimizacion_Definiciones.md#d46). Hay además una relación con [BB2](Optimizacion_Definiciones.md#d37): allí se aproximaba la inversa de la hessiana mediante una sola escala $tI$ ajustando $ty\approx s$; ahora se usa una matriz completa $P$ que intenta satisfacer $Py=s$, de modo que puede representar distintas escalas y acoplamientos entre las coordenadas.

<a id="ref-d47"></a>

**Definición (método BFGS).** El método Broyden–Fletcher–Goldfarb–Shanno se especializa en optimización. Se busca una aproximación simétrica y, en condiciones adecuadas, definida positiva. Definimos

$$s_k=x_{k+1}-x_k=t_kd_k,\qquad y_k=g_{k+1}-g_k$$

La [ecuación secante](Optimizacion_Definiciones.md#d45) es

$$\boxed{B_{k+1}s_k=y_k.}$$

La actualización de la hessiana aproximada es

$$\boxed{B_{k+1}=B_k+\frac{y_ky_k^T}{y_k^Ts_k}-\frac{B_ks_ks_k^TB_k}{s_k^TB_ks_k}.}$$

La actualización es de rango dos. Si $B_k\succ0$ y se cumple la **condición de curvatura** $y_k^Ts_k>0$, la nueva matriz sigue siendo definida positiva. Esta condición es necesaria para que una matriz definida positiva satisfaga la ecuación secante, ya que $y_k^Ts_k=s_k^TB_{k+1}s_k>0$.

Para actualizar directamente la inversa aproximada $P_k=B_k^{-1}$, definimos $r_k=1/(y_k^Ts_k)$ y usamos

$$\boxed{P_{k+1}=(I-r_ks_ky_k^T)P_k(I-r_ky_ks_k^T)+r_ks_ks_k^T.}$$

El método calcula $d_k=-P_kg_k$, realiza una búsqueda lineal, calcula el nuevo [gradiente](Optimizacion_Definiciones.md#d16) y actualiza $P_k$. [Armijo](Optimizacion_Definiciones.md#d33) por sí sola no garantiza la [condición de curvatura](Optimizacion_Definiciones.md#d47) en problemas generales; se debe comprobar o emplear una estrategia que la asegure.

<a id="ref-d48"></a>

**Definición (norma de Frobenius).** Para una matriz $A$, $\|A\|_F=\sqrt{\sum_{ij}|a_{ij}|^2}$.

**Interpretación variacional.** Se puede buscar una matriz cercana a $B_k$, simétrica y que satisfaga la [secante](Optimizacion_Definiciones.md#d39). Un problema de mínima modificación en [norma de Frobenius](Optimizacion_Definiciones.md#d48) ponderada es

$$\min_{\widehat B}\|W^{-1}(\widehat B-B_k)W^{-T}\|_F\quad\text{s.a. }\widehat B=\widehat B^T,\ \widehat Bs_k=y_k,$$

<a id="ref-d49"></a>

con $W$ invertible y $WW^Ts_k=y_k$. La elección de la métrica determina la fórmula de actualización; no todas las soluciones de un problema de mínima modificación corresponden a BFGS. En particular, esta formulación ponderada para la matriz directa conduce a otra actualización, **DFP (Davidon–Fletcher–Powell)**:

$$B_+= (I-\rho ys^T)B(I-\rho sy^T)+\rho yy^T,\qquad \rho=1/(y^Ts).$$

Esta matriz es simétrica, satisface $B_+s=y$ y conserva la positividad si $B\succ0$ y $y^Ts>0$. Se distingue de la actualización BFGS de la hessiana.

<a id="ref-d50"></a>

Bajo hipótesis adecuadas, BFGS puede alcanzar [convergencia superlineal](Optimizacion_Definiciones.md#d29). **Definición (L-BFGS, limited-memory BFGS).** Esta variante conserva un número limitado $\ell$ de pares recientes $(s_i,y_i)$ en vez de una matriz densa, con almacenamiento $O(\ell n)$, útil en gran dimensión.

<img src="figures/41_bfgs.svg" alt="Figura 37. bfgs" width="760">

*Figura 37. Para una cuadrática con $H=\left(\begin{smallmatrix}4&1\\1&2\end{smallmatrix}\right)$, la actualización BFGS desde $B_0=I$ incorpora la curvatura observada en la dirección verde; no recupera necesariamente toda la hessiana en un paso.*

**Comprobaciones de BFGS.** Si $B=B^T\succ0$, $y^Ts>0$, $s\ne0$, la actualización es simétrica. Multiplicando por $s$:

$$B_+s=Bs+y\frac{y^Ts}{y^Ts}-Bs\frac{s^TBs}{s^TBs}=y.$$

Para $v\ne0$, $v^TB_+v=v^TBv-(v^TBs)^2/(s^TBs)+(v^Ty)^2/(y^Ts)$. Los dos primeros términos juntos son no negativos por [Cauchy–Schwarz](Optimizacion_Definiciones.md#d02) con el [producto escalar](Optimizacion_Definiciones.md#d01) inducido por $B$. Si son cero, $v$ es múltiplo de $s$, por lo que $v^Ty\ne0$ y el último término es positivo. Se demuestra así que $B_+\succ0$. También prueba un resultado de existencia: dados $s,y$ con $y^Ts>0$, basta aplicar la actualización a $B=I$.

**Ejemplo numérico.** Con $B_0=I$, $s=(1,1)^T$, hessiana real $Q=\left(\begin{smallmatrix}4&1\\1&2\end{smallmatrix}\right)$, resulta $y=Qs=(5,3)^T$, $y^Ts=8$ y $s^Ts=2$.

$$B_1=I+\frac18\begin{pmatrix}25&15\\15&9\end{pmatrix}-\frac12\begin{pmatrix}1&1\\1&1\end{pmatrix}=\frac18\begin{pmatrix}29&11\\11&13\end{pmatrix}.$$

Se verifica $B_1s=(5,3)^T$. $\det B_1=4$, $B_{11}>0$, luego es definida positiva. No coincide con $Q$; una única ecuación secante no fija toda la matriz.

<img src="figures/59_bfgs_secante.svg" alt="Figura 38. bfgs_secante" width="760">

*Figura 38. Tras actualizar $B_0$, la forma cuadrática cambia y la matriz reproduce la curvatura observada en la dirección $s$.*

<a id="ref-d51"></a>

**Definición (condiciones de Wolfe).** Para una [dirección de descenso](Optimizacion_Definiciones.md#d31) $d$, un paso $t>0$ satisface las condiciones de Wolfe si cumple Armijo con $0<c_1<1$ y $\nabla f(x+td)^Td\ge c_2\nabla f(x)^Td$, donde $c_1<c_2<1$. La segunda es la condición de curvatura. Si $s=td$ e $y=\nabla f(x+td)-\nabla f(x)$, entonces $y^Ts\ge t(c_2-1)\nabla f(x)^Td>0$. Así se garantiza la condición de curvatura de BFGS. Con Armijo sola debe comprobarse y omitir o modificar la actualización si falla.

**Nota sobre mínima modificación.** BFGS admite una interpretación variacional análoga para la inversa con una métrica apropiada; no se debe identificar la formulación ponderada anterior de la matriz directa con BFGS directa.

```matlab
s = [1;1]; y = [5;3]; B = eye(2); P = B;
rho = 1/(y'*s);
Bnew = B+y*y'/(y'*s)-(B*s)*(B*s)'/(s'*B*s);
V = eye(2)-rho*s*y';
Pnew = V*P*V'+rho*s*s';
assert(norm(Bnew*s-y)<1e-12);
assert(norm(Bnew*Pnew-eye(2))<1e-12);
```

[matlab/04_quasinewton.m](matlab/04_quasinewton.m) desarrolla Broyden y BFGS, con búsqueda de Armijo y comprobación de curvatura. En una implementación BFGS densa, las operaciones de rango dos pueden realizarse en $O(n^2)$; [L-BFGS](Optimizacion_Definiciones.md#d50) evita almacenar matrices densas.

**Notaciones alternativas y ecuación secante.** También se puede escribir $x^{(k)}$ para el [iterado](Optimizacion_Definiciones.md#d26), $y^{(k)}=f(x^{(k)})$ para el coste, $g^{(k)}=\nabla f(x^{(k)})$, $h^{(k)}$ para la hessiana o su aproximación, $ih^{(k)}$ para su inversa y $z^{(k)}=g^{(k+1)}-g^{(k)}$. En la notación principal, esa diferencia es $y_k$, la aproximación de la hessiana es $B_k$ y su inversa es $P_k$. La dirección $c_k=-ih^{(k)}g^{(k)}$ y el paso $s_k=\alpha_kc_k$ equivalen a $d_k=-P_kg_k$ y $s_k=t_kd_k$. El modelo cuadrático con gradiente inicial $g_k$ reproduce el gradiente en el punto siguiente si $g_k+B_{k+1}s_k=g_{k+1}$: esa es exactamente la ecuación secante. El signo menos en la [dirección de búsqueda](Optimizacion_Definiciones.md#d30) es fundamental para el descenso si la matriz inversa es definida positiva. La fórmula inversa de BFGS es una actualización de rango dos; no debe confundirse con la actualización de la matriz directa de [DFP](Optimizacion_Definiciones.md#d49).

---

### 3.16. Comparación de métodos

Las familias estudiadas responden a un mismo problema con distintos compromisos entre coste por iteración, calidad de la dirección y robustez. La siguiente comparación separa el mecanismo de actualización de la información diferencial que cada método necesita.

| Método | Dirección / estrategia | Derivadas | Observación |
|---|---|---|---|
| [Gradient descent](Optimizacion_Definiciones.md#d36) | $-g_k$ | Primeras | Paso sensible a la curvatura |
| [BB2](Optimizacion_Definiciones.md#d37) | $-g_k$, paso adaptativo | Primeras | No necesariamente monótono |
| [Newton](Optimizacion_Definiciones.md#d41) | Resolver $H_kd=-g_k$ | Primeras y segundas | [Convergencia cuadrática](Optimizacion_Definiciones.md#d29) local bajo hipótesis |
| [Damped Newton](Optimizacion_Definiciones.md#d42) | Newton con búsqueda de paso | Primeras y segundas | Más robusto lejos del mínimo |
| [Broyden](Optimizacion_Definiciones.md#d46) | [Jacobiana](Optimizacion_Definiciones.md#d40) aproximada | Evaluaciones de $F$ | Para sistemas de ecuaciones |
| [BFGS](Optimizacion_Definiciones.md#d47) | [Hessiana](Optimizacion_Definiciones.md#d18) o inversa aproximada | [Gradientes](Optimizacion_Definiciones.md#d16) | Evita la hessiana exacta |
| [Trust region](Optimizacion_Definiciones.md#d35) | Minimizar un modelo acotado | Según el modelo | Control de validez del modelo |


[↑ Volver al índice](#índice)

---

## 4. Optimización sin restricciones: conexión entre MATLAB y teoría

Hasta aquí hemos construido [direcciones y reglas de paso](#33-dirección-de-descenso-y-esquema-general) a partir de modelos matemáticos. Pasamos ahora de esos esquemas a implementaciones que gestionan tolerancias, derivadas, búsquedas internas y [diagnósticos de terminación](#45-criterios-de-parada-y-lectura-de-resultados). El propósito no es aprender comandos aislados, sino entender qué algoritmo se está utilizando y cómo interpretar su resultado.

---

### 4.1. Clasificación de solvers

Los algoritmos anteriores son construcciones matemáticas; un solver es su implementación práctica. Elegir uno exige reconocer si el problema es escalar o multidimensional, si hay restricciones y qué derivadas podemos evaluar. MATLAB ofrece alternativas para cada caso.

<a id="ref-d52"></a>

Un **solver** es una implementación de un algoritmo numérico para resolver una clase de problemas. Los métodos de orden cero utilizan solo valores de la función; los de primer orden utilizan también el [gradiente](Optimizacion_Definiciones.md#d16) y los de segundo orden incorporan derivadas segundas. Un método [quasi-Newton](Optimizacion_Definiciones.md#d44) aproxima la información de segundo orden sin evaluarla directamente.

<a id="ref-d53"></a>

**Definición (sección áurea e interpolación parabólica).** La sección áurea reduce un intervalo usando comparaciones de valores interiores; la interpolación parabólica ajusta una parábola a puntos evaluados para estimar su vértice.

<a id="ref-d54"></a>

**Definición ([Nelder–Mead](#42-neldermead)).** [Método de orden cero](Optimizacion_Definiciones.md#d52) que modifica un conjunto de $n+1$ puntos para buscar un [mínimo local](Optimizacion_Definiciones.md#d14); se desarrolla en 4.2.

| Solver | Tipo de problema | Método | Toolbox |
|---|---|---|---|
| `fminbnd` | Escalar en intervalo acotado | [Sección áurea](Optimizacion_Definiciones.md#d53) e interpolación parabólica | MATLAB base |
| `fminsearch` | Sin restricciones | [Nelder–Mead](Optimizacion_Definiciones.md#d54) (orden cero) | MATLAB base |
| `fminunc` | Sin restricciones | Quasi-Newton o [trust region](Optimizacion_Definiciones.md#d35) | Optimization Toolbox |
| `linprog` | Programación lineal | Solver especializado de LP | Optimization Toolbox |
| `fmincon` | No lineal con restricciones | Solver de optimización restringida | Optimization Toolbox |

`fminbnd` busca un mínimo local dentro del intervalo, no garantiza el óptimo global si hay varios mínimos. Si interesa el mínimo en un intervalo cerrado, conviene comparar también los extremos. `fminsearch` solo utiliza evaluaciones de la función y puede depender del punto inicial. `fminunc` aproxima gradientes numéricamente si no se suministran, o utiliza los facilitados por el usuario; quasi-Newton utiliza [BFGS](Optimizacion_Definiciones.md#d47) en la configuración BFGS y una búsqueda lineal con interpolación cúbica. No debe identificarse automáticamente esa búsqueda con el algoritmo de [Armijo](Optimizacion_Definiciones.md#d33) del [apartado 3.5](#35-backtracking-line-search-y-armijo).

**Métodos escalares sin derivadas.** `fminbnd` combina sección áurea (reducción del intervalo a partir de comparaciones) e interpolación parabólica (estimar un vértice de parábola mediante valores evaluados). Si la función es continua pero multimodal, puede devolver un mínimo local, no necesariamente el global. Si el mínimo está en una frontera puede aproximarse lentamente a ella; para un intervalo cerrado conviene evaluar también los extremos. No confundir la búsqueda acotada escalar con la minimización sin restricciones.

**Desarrollo: sección áurea.** Con $r=(\sqrt5-1)/2\approx0.618$, los puntos interiores $c=b-r(b-a)$ y $d=a+r(b-a)$ permiten, bajo unimodalidad (la función decrece hasta su mínimo y luego crece), descartar un tramo: si $f(c)<f(d)$, conservar $[a,d]$; si $f(c)>f(d)$, conservar $[c,b]$. Una evaluación interior se reutiliza en el siguiente intervalo. La interpolación parabólica puede ser más rápida cerca del mínimo, pero no siempre produce un candidato fiable.

**Limitaciones y comparación.** Los métodos que solo evalúan la función pueden resultar poco fiables con objetivos discontinuos o ruidosos. Los de gradiente suelen ser más eficientes si la primera derivada es continua; los de orden superior son apropiados cuando calcular curvatura es viable. `fminbnd` requiere una función escalar continua y extremos escalares finitos; `fminsearch` y `fminunc` reciben un punto inicial, que puede ser escalar, vector o matriz real, y una función que devuelve un escalar real. Los tres intentan obtener un mínimo local.

| Concepto teórico | MATLAB | Requisito/opción |
|---|---|---|
| Sección áurea e interpolación parabólica | `fminbnd(fun,x1,x2)` | Intervalo fijo |
| Nelder–Mead | `fminsearch(fun,x0)` | Sin derivadas suministradas |
| BFGS | `fminunc(fun,x0)` | `Algorithm=quasi-newton`, por defecto; gradiente estimable |
| Trust region | `fminunc(fun,x0,options)` | `Algorithm=trust-region`, `SpecifyObjectiveGradient=true` |
| [L-BFGS](Optimizacion_Definiciones.md#d50) | `fminunc` | `HessianApproximation`, si la versión lo admite |

Se puede definir el objetivo en un archivo `.m` externo, una función local o un handle anónimo, según el caso.

---

### 4.2. Nelder–Mead

Hasta ahora casi todos los métodos aprovechaban el [gradiente](Optimizacion_Definiciones.md#d16) o alguna aproximación de derivadas. Si solo disponemos de una función que devuelve un número al evaluar un punto, podemos explorar el espacio mediante comparaciones entre varios candidatos. [Nelder–Mead](Optimizacion_Definiciones.md#d54) es una manera geométrica de realizar esa búsqueda.

<a id="ref-d55"></a>

**Definición (simplex geométrico).** Es la envolvente convexa de $n+1$ puntos afínmente independientes en dimensión $n$ (segmento, triángulo, tetraedro...). La envolvente convexa de un conjunto de puntos es el conjunto de todas sus combinaciones convexas; la independencia afín de $v_0,\ldots,v_n$ significa que $v_1-v_0,\ldots,v_n-v_0$ son linealmente independientes. El centroide de $r$ puntos es su media aritmética $c=\frac1r\sum_{i=1}^r x_i$.

**Algoritmo (Nelder–Mead).** Mantiene un [simplex geométrico](Optimizacion_Definiciones.md#d55) y compara sus vértices. Ordena los vértices por coste y modifica el peor mediante reflexión respecto al centroide de los restantes, expansión si la reflexión funciona especialmente bien, contracción cuando es insuficiente o reducción de todo el simplex hacia el mejor vértice.

No es el método simplex de [programación lineal](#710-método-simplex-ejemplo-paso-a-paso-tableau-y-algoritmo-general): aquí el simplex se desplaza y deforma explorando una función no lineal; en LP se pivota entre bases de un [conjunto factible](Optimizacion_Definiciones.md#d08) fijo.

<img src="figures/44_nelder_mead.svg" alt="Figura 39. nelder mead" width="900">

*Figura 39. Operaciones geométricas de Nelder–Mead en dos dimensiones. El triángulo gris es el inicial y el azul el candidato; las operaciones son alternativas, no cuatro pasos obligatorios de una iteración.*

**Cuentas de Nelder–Mead.** En dimensión dos, ordenamos tres puntos por sus costes y calculamos el centroide $c$ de los dos mejores (excluyendo el peor $w$). Con coeficientes típicos, la reflexión es $r=c+(c-w)$; la expansión $e=c+2(r-c)$; la contracción exterior $c+0.5(r-c)$ o interior $c+0.5(w-c)$; reducción $x_i\gets x_{best}+0.5(x_i-x_{best})$. Se decide qué operación usar comparando costes, no ejecutando las cuatro en secuencia.

Por ejemplo, para $f=x^2+y^2$, los puntos $(0,1),(1,0),(2,2)$ tienen valores $1,1,8$. Centroide $c=(0.5,0.5)$, reflexión $r=(-1,-1)$ con coste 2; no supera a los dos mejores, pero mejora al peor. La contracción exterior $(-0.25,-0.25)$ tiene coste 0.125 y resulta aceptable. El método usa únicamente valores de $f$, no requiere suavidad diferenciable pero la continuidad local favorece su comportamiento. Puede estancarse o converger a un punto no estacionario incluso en ciertos problemas suaves; la dimensionalidad y la escala influyen. Si hay variables complejas se descomponen en partes real e imaginaria, pues estos [solvers](Optimizacion_Definiciones.md#d52) usan variables y objetivos reales.

---

### 4.3. Sintaxis básica y gradientes analíticos

La interfaz de MATLAB refleja las diferencias anteriores. Una búsqueda acotada necesita los extremos del intervalo; una búsqueda sin restricciones necesita un punto inicial. Cuando conocemos el [gradiente](Optimizacion_Definiciones.md#d16), conviene comunicarlo explícitamente al [solver](Optimizacion_Definiciones.md#d52) para evitar estimaciones numéricas innecesarias.

```matlab
[x, fval, exitflag, output] = fminbnd(fun, a, b);
[x, fval, exitflag, output] = fminsearch(fun, x0);
opts = optimoptions('fminunc', 'Algorithm', 'quasi-newton');
[x, fval, exitflag, output] = fminunc(fun, x0, opts);
```

Suministrar un gradiente analítico evita las evaluaciones extra necesarias para aproximarlo por diferencias finitas. Ejemplo:

```matlab
opts = optimoptions('fminunc', ...
    'Algorithm', 'trust-region', ...
    'SpecifyObjectiveGradient', true);
[x, fval, exitflag, output] = fminunc(@myfun, [0;0], opts);

function [f,g] = myfun(x)
    f = (x(1)-1)^2 + 2*(x(2)-1)^2;
    g = [2*(x(1)-1); 4*(x(2)-1)];
end
```

La función devuelve tanto el valor objetivo como el gradiente. El modo [trust-region](Optimizacion_Definiciones.md#d35) de `fminunc` requiere el gradiente suministrado. [L-BFGS](Optimizacion_Definiciones.md#d50) se puede configurar en versiones compatibles mediante las opciones de aproximación de [hessiana](Optimizacion_Definiciones.md#d18); consultar `optimoptions('fminunc')` en la versión instalada.

**Opciones de `fminunc`.** [BFGS](Optimizacion_Definiciones.md#d47) es la configuración por defecto del modo [quasi-Newton](Optimizacion_Definiciones.md#d44), con búsqueda lineal basada en aproximación cúbica (ajustar un polinomio de grado tres para estimar un paso); el algoritmo trust-region es un método híbrido de región de confianza bidimensional con gradientes conjugados. Este detalle depende de la implementación/versión; no equivale al pequeño trust-region escalar del [apartado 3.6](#36-métodos-de-región-de-confianza-trust-region). Ejecutar `optimoptions('fminunc')` para ver opciones. Si no se proporciona el gradiente, BFGS lo estima mediante diferencias finitas, aumentando `funcCount`; `SpecifyObjectiveGradient=true` informa de que `fun` devuelve `[f,g]`. BFGS requiere memoria $O(n^2)$; L-BFGS requiere memoria lineal para número fijo de pares; trust region requiere suministrar el gradiente.

---

### 4.4. Función de Rosenbrock como problema de prueba

Una función cuadrática permite verificar fórmulas, pero apenas pone a prueba la robustez de [Newton](Optimizacion_Definiciones.md#d41) o [BFGS](Optimizacion_Definiciones.md#d47). La función de Rosenbrock combina curvatura elevada transversal al valle con una dirección longitudinal mucho más plana, y ese valle cambia de orientación. Constituye por ello un ejemplo útil para observar la diferencia entre las estrategias.

<a id="ref-d56"></a>

La **función de Rosenbrock** es una función de prueba (*benchmark*) para comparar el comportamiento de algoritmos de optimización:

$$f(x,y)=100(y-x^2)^2+(1-x)^2.$$

Tiene [mínimo global](Optimizacion_Definiciones.md#d14) único en $(1,1)$ con coste cero, porque ambos sumandos son no negativos y solo se anulan simultáneamente allí. No es globalmente convexa. Su valle curvo y estrecho hace que sea útil para comparar métodos.

Como ejemplo de la diferencia entre iteraciones y evaluaciones, consideremos ejecuciones de [trust region](Optimizacion_Definiciones.md#d35) (31 iteraciones, 32 evaluaciones), BFGS (25–46 iteraciones, unas 106 evaluaciones) y un algoritmo genético (84 iteraciones, 1096 evaluaciones). Un algoritmo genético es una heurística poblacional que combina y modifica candidatos a partir de su calidad; no equivale a [Nelder–Mead](Optimizacion_Definiciones.md#d54). Estos recuentos no se han reproducido y no establecen una comparación universal: dependen de los puntos iniciales, tolerancias y configuración.

<img src="figures/45_rosenbrock.svg" alt="Figura 40. rosenbrock" width="411">

*Figura 40. [Curvas de nivel](Optimizacion_Definiciones.md#d10) de [Rosenbrock](Optimizacion_Definiciones.md#d56). El valle curvo dificulta la búsqueda del mínimo global $(1,1)$ a partir del punto inicial elegido.*

**Derivadas de Rosenbrock.** Sea $r=y-x^2$. Se obtiene

$$g=\begin{pmatrix}-400xr+2(x-1)\\200r\end{pmatrix},\qquad H=\begin{pmatrix}1200x^2-400y+2&-400x\\-400x&200\end{pmatrix}.$$

$\det H=400+80000(x^2-y)$ es negativo, por ejemplo, en $(0,1)$; por tanto $f$ no es convexa en todo $\mathbb R^2$. En el mínimo $(1,1)$, la [hessiana](Optimizacion_Definiciones.md#d18) $\left(\begin{smallmatrix}802&-400\\-400&200\end{smallmatrix}\right)$ es [definida positiva](Optimizacion_Definiciones.md#d19) con autovalores muy diferentes (aproximadamente 1001.60 y 0.399), lo que explica el valle estrecho. Para explorar la función podemos representarla en $[-2.5,2.5]^2$ y comparar BFGS desde $(-1,2.5)$ con [Newton protegido](Optimizacion_Definiciones.md#d42) desde $(-1,0)$. Los métodos `fminunc`/`fminsearch` no quedan restringidos al dominio gráfico salvo que se impongan cotas con otro [solver](Optimizacion_Definiciones.md#d52).

<img src="figures/64_rosenbrock_trayectoria.svg" alt="Figura 41. rosenbrock_trayectoria" width="550">

*Figura 41. Trayectoria de Newton protegido con [Armijo](Optimizacion_Definiciones.md#d33) desde $(-1,0)$; generada con Python para ilustrar el método protegido, no con el código MATLAB.*

<img src="figures/65_rosenbrock_superficie.svg" alt="Figura 42. rosenbrock_superficie" width="378">

*Figura 42. Superficie con altura logarítmica para distinguir el valle de las paredes de gran coste.*

**Comparación reproducible en MATLAB (a ejecutar).**

```matlab
x0 = [-1;2.5];
optQ = optimoptions('fminunc','Algorithm','quasi-newton',...
    'SpecifyObjectiveGradient',true,'Display','off');
optT = optimoptions('fminunc','Algorithm','trust-region',...
    'SpecifyObjectiveGradient',true,'Display','off');
[xQ,fQ,flagQ,oQ] = fminunc(@rosen,x0,optQ);
[xT,fT,flagT,oT] = fminunc(@rosen,x0,optT);
[xN,fN,flagN,oN] = fminsearch(@rosen,x0);
function [f,g] = rosen(z)
    x=z(1); y=z(2); r=y-x^2;
    f=100*r^2+(1-x)^2;
    g=[-400*x*r+2*(x-1); 200*r];
end
```

El script [matlab/05_solvers.m](matlab/05_solvers.m) compara opciones, incluyendo BFGS con/sin [gradiente](Optimizacion_Definiciones.md#d16), trust region y Nelder–Mead, y ejecuta las tres prácticas. Los recuentos de un experimento pueden variar al modificar el inicio, las tolerancias o las opciones.

**Trayectoria de BFGS.** La superficie y los puntos del recorrido muestran el desplazamiento por el valle de Rosenbrock desde $(-1,2.5)$ hacia el óptimo. Es un experimento distinto del de Newton protegido desde $(-1,0)$.

<img src="figures/rosenbrock_bfgs.png" alt="Figura 43. Trayectoria de BFGS sobre la superficie de Rosenbrock" width="295">

*Figura 43. Recorrido de BFGS desde $(-1,2.5)$ por el valle de Rosenbrock.*

**Ejemplo de resultados experimentales.**

| Entorno/método | Iteraciones | Evaluaciones de función |
|---|---:|---:|
| Nexus, BFGS desde $(-1,2.5)$ | 46 | 106 |
| Nexus, algoritmo genético (24 miembros por iteración) | 84 | 1096 |
| MATLAB, `fminunc` trust-region con gradiente | 31 | 32 |
| BFGS/[quasi-Newton](Optimizacion_Definiciones.md#d44), rango de ejecuciones de comparación | 25–46 | aprox. 106 |

El número de miembros de la población y el número de evaluaciones son magnitudes distintas: no se puede deducir el segundo multiplicando el primero por el número de iteraciones sin conocer la implementación. La tabla no contiene mediciones de `fminsearch`. Como ejercicio, comparar quasi-Newton, trust-region con gradiente y un método sin derivadas con el mismo punto inicial.

---

### 4.5. Criterios de parada y lectura de resultados

Después de ejecutar un [solver](Optimizacion_Definiciones.md#d52) queda una pregunta independiente del algoritmo: ¿por qué se detuvo y qué evidencia tenemos de que el resultado es correcto? Conviene distinguir las medidas de precisión matemática de los límites computacionales y de los mensajes de terminación.

Los [criterios dependen del método](#41-clasificación-de-solvers). En una implementación propia se utilizan, por ejemplo,

$$\|g_k\|_2<\varepsilon_g,\qquad \|x_{k+1}-x_k\|_2<\varepsilon_x,\qquad |f(x_{k+1})-f(x_k)|<\varepsilon_f.$$

También se fija un máximo de iteraciones. El [tamaño de paso](Optimizacion_Definiciones.md#d30) o cambio de coste pequeños pueden indicar estancamiento, no necesariamente [convergencia](#32-orden-de-convergencia). Una [norma](Optimizacion_Definiciones.md#d01) de [gradiente](Optimizacion_Definiciones.md#d16) pequeña indica [estacionariedad aproximada](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad), no necesariamente mínimo. Para `fminbnd` o [Nelder–Mead](Optimizacion_Definiciones.md#d54) no se necesita un gradiente para ejecutar el algoritmo.

| Campo | Qué indica |
|---|---|
| `x`, `fval` | Punto calculado y su coste |
| `exitflag` | Estado de terminación del solver |
| `output.iterations` | Número de iteraciones |
| `output.funcCount` | Evaluaciones del objetivo |
| `output.message` | Motivo de parada |
| `output.algorithm` | Método utilizado, si está disponible |

Las opciones modernas incluyen `OptimalityTolerance` y `StepTolerance`; `TolFun` y `TolX` aparecen en interfaces anteriores y no son necesariamente equivalentes entre métodos. No todos los solvers proporcionan los mismos campos ni usan los mismos [criterios de parada](Optimizacion_Definiciones.md#d26).

Para comparar métodos: usar la misma función, punto de partida y tolerancias comparables; registrar si se han suministrado derivadas y la versión de MATLAB; distinguir entre iteraciones y evaluaciones; comprobar el punto final, el coste y el motivo de parada. Un solver que realiza menos iteraciones no es necesariamente más rápido.


[↑ Volver al índice](#índice)

---

## 5. Prácticas de optimización sin restricciones

Aplicaremos los métodos a tres funciones con dificultades crecientes: una función escalar cuyo óptimo se puede verificar analíticamente, una función con varios tipos de [puntos estacionarios](Optimizacion_Definiciones.md#d17) y una función no convexa con diferentes [mínimos locales](Optimizacion_Definiciones.md#d14). En cada caso separaremos el argumento matemático de las evidencias numéricas.

**Instrucciones generales de las prácticas.** Trabajar en MATLAB y utilizar Optimization Toolbox y Symbolic Math Toolbox donde se indique. Se puede entregar un Live Script exportado a PDF. En cada ejercicio: definición del problema, método, código, resultados, interpretación; mostrar primero las fórmulas, etiquetar gráficas y discutir los resultados. Recoger `[x,fval,exitflag,output]` cuando esté disponible, comparar con mismos puntos iniciales y tolerancias cuando sea viable, registrar [criterios de parada](Optimizacion_Definiciones.md#d26) y distinguir iteraciones de evaluaciones. No asumir que todos los [solvers](Optimizacion_Definiciones.md#d52) tienen idénticos campos de salida.

---

### 5.1. Ejercicio 1: comparar tres solvers sobre una función escalar

En una variable podemos representar toda la función, examinar el signo de su derivada y contrastar el resultado numérico con un argumento analítico. Eso permite [comparar los solvers](#41-clasificación-de-solvers) sin confundir la coincidencia entre sus resultados con una demostración de [optimalidad global](#24-valor-óptimo-solución-y-optimalidad-local).

**Práctica 1: función escalar.** $f(x)=10-5e^{-(x-0.5)^2}+x^2$; $f'(x)=10(x-0.5)e^{-(x-0.5)^2}+2x$. El mínimo en el intervalo $[-2,2]$ es aproximadamente $x=0.41617693$, $f=5.20821164$ (referencia numérica calculada con SciPy). Además, para $x<0$ la derivada es negativa, para $x>0.5$ positiva y en $[0,0.5]$ la segunda derivada es positiva: $f''=2+10e^{-(x-0.5)^2}[1-2(x-0.5)^2]>0$. Por tanto existe una única raíz y es el [mínimo global](Optimizacion_Definiciones.md#d14), no solo un mínimo obtenido por un [solver](Optimizacion_Definiciones.md#d52). Los métodos pueden requerir distintos recuentos y terminar por razones distintas.

<img src="figures/62_practica_1.svg" alt="Figura 44. practica_1" width="550">

*Figura 44. Objetivo del ejemplo de comparación de solvers, mostrando el punto inicial y el mínimo.*

```matlab
f = @(x) 10-5*exp(-(x-0.5).^2)+x.^2;
[xB,fB,flagB,oB] = fminbnd(f,-2,2);
[xS,fS,flagS,oS] = fminsearch(f,-2);
opts = optimoptions('fminunc','Algorithm','quasi-newton');
[xQ,fQ,flagQ,oQ] = fminunc(f,-2,opts);
xx = linspace(-2,2,500); plot(xx,f(xx)); hold on
plot([xB,xS,xQ],[fB,fS,fQ],'o'); grid on
```

---

### 5.2. Ejercicio 2: encontrar y clasificar todos los puntos críticos

En el ejercicio anterior buscábamos un mínimo. Ahora queremos encontrar también máximos y [puntos de silla](Optimizacion_Definiciones.md#d20). Resolver el sistema de estacionariedad y examinar su [hessiana](Optimizacion_Definiciones.md#d18) permite una clasificación completa que una única minimización numérica no proporcionaría.

**Práctica 2: clasificación.** El objetivo es encontrar todos los [puntos estacionarios](Optimizacion_Definiciones.md#d17), no ejecutar un [solver](Optimizacion_Definiciones.md#d52) local desde un único punto. Usaremos la condición de primer orden y después la hessiana para clasificarlos. En Symbolic Math Toolbox se puede obtener mediante `syms x y real`, `g=gradient(f,[x,y])`, `H=hessian(f,[x,y])`, `S=solve(g==0,[x,y],'Real',true)`. Evaluar $H$ en las soluciones con `subs`, aplicar el criterio del determinante y representar la superficie con `surf` y [curvas de nivel](Optimizacion_Definiciones.md#d10) con `contour`. Las figuras no sustituyen a la clasificación matemática.

**Ejemplo resuelto.** Para $f(x,y)=x^3+y^3+3x^2-3y^2-8$,

$$\nabla f=(3x^2+6x,\ 3y^2-6y)^T,\qquad H=\begin{pmatrix}6x+6&0\\0&6y-6\end{pmatrix}.$$

La ecuación de estacionariedad se descompone en $3x(x+2)=0$ y $3y(y-2)=0$. Así, $x\in\{0,-2\}$ e $y\in\{0,2\}$, de modo que hay exactamente cuatro puntos críticos. Como $H$ es diagonal, sus elementos diagonales son sus autovalores. Podemos clasificarlos directamente por sus signos, o mediante el determinante y el signo de $f_{xx}$.

| Punto crítico | $f(x,y)$ | $f_{xx}$ | $f_{yy}$ | $\det H$ | Clasificación |
|---|---:|---:|---:|---:|---|
| $(0,0)$ | -8 | 6 | -6 | -36 | Silla |
| $(0,2)$ | -12 | 6 | 6 | 36 | [Mínimo local](Optimizacion_Definiciones.md#d14) estricto |
| $(-2,0)$ | -4 | -6 | -6 | 36 | Máximo local estricto |
| $(-2,2)$ | -8 | -6 | 6 | -36 | Silla |

<img src="figures/16_puntos_criticos.svg" alt="Figura 45. puntos criticos" width="417">

*Figura 45. Curvas de nivel del ejemplo de clasificación; las clasificaciones están determinadas por la hessiana, no solo por la apariencia gráfica.*

La gráfica ayuda a interpretar los signos de la hessiana: en el mínimo local las curvas rodean una depresión, mientras que en los puntos de silla la función aumenta en unas direcciones y disminuye en otras. Pero la clasificación es local. Por ejemplo, aunque $(0,2)$ sea un mínimo local estricto, si fijamos $y$ y hacemos $x\to-\infty$, el término $x^3$ domina a $3x^2$ y el coste tiende a $-\infty$. Por tanto la función no tiene [mínimo global](Optimizacion_Definiciones.md#d14).

---

### 5.3. Ejercicio 3: una función no convexa dependiente de parámetros

Los dos ejercicios anteriores ilustran cómo verificar un resultado cuando podemos estudiar todos los [puntos estacionarios](Optimizacion_Definiciones.md#d17). A continuación veremos una función que crece sin límite cuando nos alejamos del origen, pero que no es convexa y posee varios [mínimos locales](Optimizacion_Definiciones.md#d14). En ella la [inicialización](#44-función-de-rosenbrock-como-problema-de-prueba) determina qué región del dominio explora el algoritmo.

**Práctica 3: función parametrizada.** $f(x,y)=(x-a)^2+(y-b)^2+P\cos x\sin y$. Para $a=b=P=10$,

$$g=\begin{pmatrix}2(x-10)-10\sin x\sin y\\2(y-10)+10\cos x\cos y\end{pmatrix},\quad H=\begin{pmatrix}2-10\cos x\sin y&-10\sin x\cos y\\-10\sin x\cos y&2-10\cos x\sin y\end{pmatrix}.$$

En $(0,\pi/2)$, $H=-8I$, así que la función no es convexa. Desde $(20,50)$, [BFGS](Optimizacion_Definiciones.md#d47) de SciPy con [gradiente](Optimizacion_Definiciones.md#d16) analítico ha obtenido aproximadamente $(9.52639195,8.21995195)$, $f=-5.89672738$. La [hessiana](Optimizacion_Definiciones.md#d18) en ese punto es [definida positiva](Optimizacion_Definiciones.md#d19) (autovalores aproximadamente 10.927 y 11.653), lo que justifica que sea mínimo local; no se declara global. Para mostrar el efecto de la inicialización, se ha repetido BFGS de SciPy con gradiente analítico y tolerancia de gradiente $10^{-9}$:

| Inicio | Punto obtenido | $f$ | Autovalores de $H$ (aprox.) |
|---|---|---:|---|
| $(20,50)$ | $(9.526392,8.219952)$ | -5.896727 | 10.927, 11.653 |
| $(12,12)$ | $(12.120558,10.814118)$ | -3.714918 | 10.096, 11.653 |
| $(8,11)$ | $(6.954438,10.791906)$ | 2.233977 | 8.411, 10.927 |
| $(10,14)$ | $(9.548605,13.386072)$ | 4.415787 | 8.411, 10.096 |

Los cuatro puntos tienen gradiente numéricamente próximo a cero y hessiana definida positiva. Son mínimos locales distintos; los valores de las iteraciones no son resultados de MATLAB. El script permite comprobar qué sucede con `fminunc` desde los mismos inicios.

<a id="ref-d57"></a>

**Definición (coercividad).** Una función es coerciva si $f(x)\to+\infty$ cuando $\|x\|_2\to\infty$. Esta función es coerciva porque el término oscilatorio es acotado y el término cuadrático tiende a infinito; por tanto existe al menos un mínimo global. Coercividad no implica convexidad.

<img src="figures/63_practica_3.svg" alt="Figura 46. practica_3" width="407">

*Figura 46. [Curvas de nivel](Optimizacion_Definiciones.md#d10) de la función parametrizada, con cuatro mínimos locales encontrados desde distintas inicializaciones.*

```matlab
% Definicion parametrizada: a, b y P no estan fijados dentro de la funcion.
a=10; b=10; P=10;
fun = @(XY) (XY(1)-a)^2+(XY(2)-b)^2+P*cos(XY(1))*sin(XY(2));
opts = optimoptions('fminunc','Algorithm','quasi-newton','Display','iter');
starts = [20 12 8 10;50 12 11 14];
sol = zeros(2,size(starts,2)); vals=zeros(1,size(starts,2));
for j=1:size(starts,2)
    [z,fval,flag,out] = fminunc(fun,starts(:,j),opts);
    sol(:,j)=z; vals(j)=fval;
    disp([z(:)' fval flag out.iterations out.funcCount]);
end
[X,Y]=meshgrid(linspace(5,15,160),linspace(5,15,160));
Z=(X-a).^2+(Y-b).^2+P*cos(X).*sin(Y);
figure; surf(X,Y,Z,'EdgeColor','none'); hold on;
plot3(sol(1,:),sol(2,:),vals,'ro','MarkerFaceColor','r');
xlabel('x'); ylabel('y'); zlabel('f(x,y)'); grid on;
figure; contour(X,Y,Z,30); hold on;
plot(sol(1,:),sol(2,:),'ro','MarkerFaceColor','r');
xlabel('x'); ylabel('y'); axis equal; grid on;
```

Los scripts incluidos permiten repetir los experimentos y verificar los resultados por cuenta propia.


[↑ Volver al índice](#índice)

---

## 6. Solución propuesta de los ejercicios 1 y 2

Reunimos ahora las dos primeras prácticas en implementaciones completas. La [primera compara algoritmos de minimización](#51-ejercicio-1-comparar-tres-solvers-sobre-una-función-escalar); la [segunda encuentra y clasifica todos los estacionarios](#52-ejercicio-2-encontrar-y-clasificar-todos-los-puntos-críticos) por cálculo simbólico. El contraste muestra por qué resolver una minimización y estudiar [todos los puntos críticos](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad) son tareas diferentes. Para ejecutar el conjunto completo se necesitan Optimization Toolbox y Symbolic Math Toolbox; `fminbnd` y `fminsearch` pertenecen a MATLAB base. Los scripts se pueden ejecutar por secciones y publicar en HTML con `publish` o convertir a Live Script (`.mlx`) y exportar a PDF. La estructura de trabajo es problema → método → código → resultados → interpretación.

**Ejercicio 1:** función vectorizada con `.^`, inicio `-2`, intervalo `[-2,2]`, malla de 600 puntos extendida a `[-3,3]` en la solución. Opciones `optimset('Display','off','TolX',1e-8,'TolFun',1e-10)` y `optimoptions('fminunc','Algorithm','quasi-newton','Display','off','StepTolerance',1e-8,'OptimalityTolerance',1e-8)`. Se ejecutan los tres [solvers](Optimizacion_Definiciones.md#d52), se construye una tabla con solución, objetivo, iteraciones, evaluaciones y `exitflag`; se imprimen `algorithm` y `message` cuando existen y se marcan los tres resultados en el gráfico. No se suministra [gradiente](Optimizacion_Definiciones.md#d16) analítico a `fminunc`.

**Ejercicio 2:** se calcula `gradF`, `H`, `S=solve(gradF==0,[x,y],'Real',true)`, `fxx=H(1,1)` y `detH=det(H)`. Se evalúan mediante `subs` en cada [punto crítico](Optimizacion_Definiciones.md#d17) y se clasifica por el test del determinante. Se usa una malla de 150×150 puntos en $[-3,2]\times[-2,3]$, `surf`, `plot3`, `contour`, `text`, `axis equal` y `colorbar` para visualizar. **Etiquetado de los puntos:** reservar `pointLabels` antes del bucle de clasificación y añadir `pointLabels{k}=classification;` dentro del bucle, evitando reinicializarlo después. Los resultados analíticos están en el [bloque 5](#5-prácticas-de-optimización-sin-restricciones).

Para continuar con el ejercicio 3, emplear `a=b=P=10`, `start=[20,50]` y `optimset('Display','iter')` (véase [§5.3](#53-ejercicio-3-una-función-no-convexa-dependiente-de-parámetros) para el desarrollo).

---

### 6.1. Implementación completa del ejercicio 1

El código siguiente compara las soluciones con las mismas condiciones iniciales cuando corresponde, registra los recuentos computacionales y muestra la razón de terminación. No se suministran derivadas a `fminunc`; el [solver](Optimizacion_Definiciones.md#d52) estima el [gradiente](Optimizacion_Definiciones.md#d16).

```matlab
clear; clc; close all;
f = @(x) 10 - 5*exp(-(x-0.5).^2) + x.^2;
x0 = -2; interval = [-2,2];
xgrid = linspace(-3,3,600);
optsB = optimset('Display','off','TolX',1e-8,'TolFun',1e-10);
optsQ = optimoptions('fminunc','Algorithm','quasi-newton', ...
    'Display','off','StepTolerance',1e-8,'OptimalityTolerance',1e-8);
[xB,fB,flagB,outB] = fminbnd(f,interval(1),interval(2),optsB);
[xS,fS,flagS,outS] = fminsearch(f,x0,optsB);
[xQ,fQ,flagQ,outQ] = fminunc(f,x0,optsQ);
methods = {'fminbnd';'fminsearch';'fminunc quasi-Newton'};
solution = [xB;xS;xQ]; objective = [fB;fS;fQ];
iterations = [outB.iterations;outS.iterations;outQ.iterations];
functionEvaluations = [outB.funcCount;outS.funcCount;outQ.funcCount];
exitflag = [flagB;flagS;flagQ];
disp(table(methods,solution,objective,iterations,functionEvaluations,exitflag));
outputs = {outB,outS,outQ};
for k=1:numel(outputs)
    o=outputs{k};
    fprintf('%s: exitflag %d\n',methods{k},exitflag(k));
    if isfield(o,'algorithm'), disp(o.algorithm); end
    if isfield(o,'message'), disp(o.message); end
end
figure; plot(xgrid,f(xgrid),'k-'); hold on;
plot(xB,fB,'ro',xS,fS,'bs',xQ,fQ,'g^');
legend('Objetivo','fminbnd','fminsearch','fminunc');
xlabel('x'); ylabel('f(x)'); grid on;
```

Los tres resultados deben contrastarse con el mínimo de referencia de la [sección 5.1](#51-ejercicio-1-comparar-tres-solvers-sobre-una-función-escalar), obtenido al resolver numéricamente la ecuación de estacionariedad. Si coinciden, eso no implica que los tres algoritmos hayan realizado el mismo trabajo.

---

### 6.2. Implementación completa del ejercicio 2

Aquí el procedimiento cambia: usamos cálculo simbólico para hallar todas las soluciones del sistema de estacionariedad y después aplicamos el criterio de segundo orden. La representación gráfica es una comprobación visual, no el criterio de clasificación.

```matlab
clear; clc; close all;
syms x y real
F = x^3+y^3+3*x^2-3*y^2-8;
gradF = gradient(F,[x,y]); H = hessian(F,[x,y]);
S = solve(gradF == 0,[x,y],'Real',true);
criticalPoints = double([S.x(:),S.y(:)]);
fxx=H(1,1); detH=det(H);
pointLabels=cell(size(criticalPoints,1),1);
fun=matlabFunction(F,'Vars',{x,y});
fAtPoint=fun(criticalPoints(:,1),criticalPoints(:,2));
for k=1:size(criticalPoints,1)
    xy=criticalPoints(k,:);
    D=double(subs(detH,[x,y],xy));
    a=double(subs(fxx,[x,y],xy));
    if D<0
        label='Silla';
    elseif D>0 && a>0
        label='Minimo local';
    elseif D>0 && a<0
        label='Maximo local';
    else
        label='No concluyente';
    end
    pointLabels{k}=label;
    fprintf('(%g,%g): fxx=%g, det(H)=%g: %s\n',xy(1),xy(2),a,D,label);
end
[X,Y]=meshgrid(linspace(-3,2,150),linspace(-2,3,150));
Z=fun(X,Y);
figure; surf(X,Y,Z,'EdgeColor','none'); hold on;
plot3(criticalPoints(:,1),criticalPoints(:,2),fAtPoint,'ro','MarkerFaceColor','r');
for k=1:size(criticalPoints,1)
    text(criticalPoints(k,1),criticalPoints(k,2),fAtPoint(k)+1,pointLabels{k});
end
xlabel('x'); ylabel('y'); zlabel('f(x,y)'); colorbar; grid on; view(40,25);
figure; contour(X,Y,Z,25); hold on;
plot(criticalPoints(:,1),criticalPoints(:,2),'ro','MarkerFaceColor','r');
for k=1:size(criticalPoints,1)
    text(criticalPoints(k,1)+0.1,criticalPoints(k,2)+0.1,pointLabels{k});
end
xlabel('x'); ylabel('y'); axis equal; colorbar; grid on;
```

La clasificación esperada es la tabla de la [sección 5.2](#52-ejercicio-2-encontrar-y-clasificar-todos-los-puntos-críticos). La función tiene un [mínimo local](Optimizacion_Definiciones.md#d14) estricto, pero no un mínimo global, puesto que no está acotada inferiormente.


[↑ Volver al índice](#índice)

---

## 7. Optimización convexa

Los experimentos con [Rosenbrock](Optimizacion_Definiciones.md#d56) y con la [función trigonométrica](#53-ejercicio-3-una-función-no-convexa-dependiente-de-parámetros) muestran que, en problemas generales, una buena [dirección de búsqueda](Optimizacion_Definiciones.md#d30) y una terminación satisfactoria no aseguran encontrar un [mínimo global](Optimizacion_Definiciones.md#d14). Ahora cambia la pregunta: en vez de mejorar el algoritmo, ¿qué propiedades de la formulación nos garantizan que un [mínimo local](Optimizacion_Definiciones.md#d14) resuelve todo el problema? Para responderla estudiaremos la convexidad de los conjuntos y de las funciones, y después sus consecuencias para los problemas con restricciones.

**Clasificación de problemas según sus restricciones:** sin restricciones, solo igualdades, igualdades y desigualdades, o solo desigualdades. Los conceptos de [dominio, factibilidad](#21-formulación-dominio-efectivo-y-factibilidad) y [valor óptimo](Optimizacion_Definiciones.md#d13) se definieron en el [bloque 2](#2-introducción).

---

### 7.1. Conjuntos y funciones convexas

La convexidad se refiere a segmentos, primero dentro de un conjunto y después entre valores de una función. Necesitamos ambas nociones: una función puede ser convexa, pero las restricciones pueden impedir que el segmento entre dos [puntos factibles](Optimizacion_Definiciones.md#d09) sea factible.

<a id="ref-d58"></a>

**Definición (conjunto convexo).** Una combinación convexa de dos puntos es $\theta x+(1-\theta)y$, con $\theta\in[0,1]$. Un conjunto $C\subseteq\mathbb R^n$ es convexo si

$$\forall x,y\in C,\quad\forall\theta\in[0,1],\quad \theta x+(1-\theta)y\in C.$$

Esto significa que el segmento entre dos puntos del conjunto queda contenido en él. Más generalmente, una combinación convexa finita es $\sum_{i=1}^N\alpha_i v_i$ con $\alpha_i\ge0$, $\sum_i\alpha_i=1$.

<a id="ref-d59"></a>

**Definición (función convexa).** Una función $f$ con dominio convexo es convexa si, para cualesquiera $x,y$ de su dominio y $\theta\in[0,1]$,

$$\boxed{f(\theta x+(1-\theta)y)\leq\theta f(x)+(1-\theta)f(y).}$$

<a id="ref-d60"></a>

**Definición (convexidad estricta y concavidad).** Si la desigualdad es estricta para $x\neq y$ y $0<\theta<1$, la función es estrictamente convexa. Una función $f$ es cóncava si $-f$ es convexa, o equivalentemente si satisface la desigualdad inversa. Una función escalar afín satisface la igualdad y es a la vez convexa y cóncava.

<img src="figures/09_conjuntos_convexos.svg" alt="Figura 47. conjuntos convexos" width="760">

*Figura 47. El segmento entre dos puntos queda dentro del disco; en el conjunto en L, parte del segmento queda fuera.*

<img src="figures/10_funciones_convexas.svg" alt="Figura 48. funciones convexas" width="760">

*Figura 48. Comparación de la gráfica de $x^2$ y de $-x^2$ con la cuerda entre dos puntos.*

---

### 7.2. Operaciones que preservan convexidad

Comprobar directamente la [desigualdad de convexidad](#71-conjuntos-y-funciones-convexas) para cada expresión de un modelo sería poco práctico. Podemos construir problemas convexos a partir de piezas sencillas y operaciones que conserven esa propiedad. La construcción empieza con conjuntos, continúa con funciones y termina con dos representaciones que vinculan ambos objetos: la función indicadora y el [epígrafo](Optimizacion_Definiciones.md#d10).

---

#### 7.2.1. Intersección, cambios afines y subniveles

Si $C_i$ son [conjuntos convexos](Optimizacion_Definiciones.md#d58), su intersección $C=\bigcap_i C_i$ es convexa, incluso cuando hay infinitos conjuntos. En efecto, dos puntos de $C$ pertenecen a cada $C_i$, por lo que su segmento está contenido en cada uno y, por tanto, también en $C$.

La imagen y la preimagen mediante una [transformación afín](Optimizacion_Definiciones.md#d12) también preservan [convexidad](Optimizacion_Definiciones.md#d59). Sea $T:\mathbb R^n\to\mathbb R^m$, $T(x)=Ax+b$, con $A\in\mathbb R^{m\times n}$, $b\in\mathbb R^m$. La identidad que lo explica es

$$T(\theta x+(1-\theta)y)=\theta T(x)+(1-\theta)T(y).$$

<a id="ref-d61"></a>

La imagen de $C\subseteq\mathbb R^n$ es $T(C)=\{T(x):x\in C\}$; la preimagen de $D\subseteq\mathbb R^m$ es $T^{-1}(D)=\{x\in\mathbb R^n:T(x)\in D\}$. Para la imagen, elegimos dos puntos $T(x),T(y)$ con $x,y\in C$ y observamos que su combinación convexa es la imagen de $\theta x+(1-\theta)y\in C$. Para la preimagen, si $T(x),T(y)\in D$, la identidad garantiza que la imagen de su punto intermedio sigue perteneciendo a $D$. No se necesita que $T$ sea invertible.

<a id="ref-d62"></a>

Estas dos propiedades ya permiten construir regiones de restricciones lineales. Para $a\ne0$, la igualdad $a^Tx=b$ define un **hiperplano** y la desigualdad $a^Tx\le b$ un **semiespacio cerrado**. Ambos son convexos por ser [preimágenes](Optimizacion_Definiciones.md#d61) de conjuntos convexos de la recta real mediante una aplicación lineal.

Para tratar restricciones no lineales necesitamos otra propiedad fundamental: los [subniveles](Optimizacion_Definiciones.md#d10) de toda función convexa son convexos. Sean $x,y\in S_\alpha(f)$ y $0\le\theta\le1$. Por pertenecer al subnivel, $f(x)\le\alpha$ y $f(y)\le\alpha$. Por convexidad de $f$ y porque los coeficientes son no negativos,

$$\underbrace{f(\theta x+(1-\theta)y)}_{\text{valor en el punto intermedio}}\le\theta f(x)+(1-\theta)f(y)\le\theta\alpha+(1-\theta)\alpha=\alpha.$$

La primera desigualdad procede de la convexidad de la función; la segunda, de la pertenencia de ambos extremos al subnivel. Así, la combinación también pertenece a $S_\alpha(f)$. Por ejemplo, para $f(x)=x^2$, $\alpha=4$, $x=-2$, $y=2$ y $\theta=1/2$, el punto intermedio es $0$ y $f(0)=0\le4$. No afirmamos que todo punto del dominio esté por debajo de $\alpha$, sino que todo segmento entre dos puntos del subnivel permanece en él. Esta propiedad permitirá convertir cada desigualdad convexa $f_i(x)\le0$ en un [conjunto factible](Optimizacion_Definiciones.md#d08) convexo.

---

#### 7.2.2. Construcción de funciones convexas

Una suma de [funciones convexas](Optimizacion_Definiciones.md#d59) con coeficientes no negativos es convexa. También se conserva la convexidad al componer una función convexa $f$ con una [transformación afín](Optimizacion_Definiciones.md#d12) $T$:

$$f(T(\theta x+(1-\theta)y))=f(\theta T(x)+(1-\theta)T(y))\le\theta f(T(x))+(1-\theta)f(T(y)).$$

Si $\phi$ es convexa y no decreciente, $\phi\circ f$ es convexa: primero utilizamos la monotonía de $\phi$ para conservar el sentido de la desigualdad de convexidad de $f$, y después la convexidad de $\phi$. En particular, el cuadrado de una función convexa no negativa es convexo, pues $t\mapsto t^2$ es convexo y creciente sobre $[0,\infty)$.

Toda [norma](Optimizacion_Definiciones.md#d01) es una función convexa. Por homogeneidad y desigualdad triangular,

$$\|\theta x+(1-\theta)y\|\le\theta\|x\|+(1-\theta)\|y\|.$$

Por la propiedad de los [subniveles](Optimizacion_Definiciones.md#d10), su [bola unidad](Optimizacion_Definiciones.md#d02) $B=\{x\in\mathbb R^n:\|x\|\le1\}$ es un [conjunto convexo](Optimizacion_Definiciones.md#d58). Esto explica por qué las restricciones que limitan la norma de una variable y los objetivos de [mínimos cuadrados](Optimizacion_Definiciones.md#d21) son compatibles con la optimización convexa.

<img src="figures/12_bolas_norma.svg" alt="Figura 49. bolas norma" width="900">

*Figura 49. Bolas unitarias de las normas 1, 2 e infinito en $\mathbb R^2$: todas son conjuntos convexos.*

---

#### 7.2.3. Indicadora extendida, función soporte y norma dual

Hasta ahora hemos pasado de funciones a conjuntos mediante [subniveles](Optimizacion_Definiciones.md#d10). También podemos proceder a la inversa: dado un conjunto $C$, representamos la pertenencia a él por una función con [valores reales extendidos](Optimizacion_Definiciones.md#d06),

<a id="ref-d63"></a>

$$I_C(x)=\begin{cases}0&x\in C,\\+\infty&x\notin C.\end{cases}$$

Se llama **función indicadora extendida**, y también se escribe $1_C$. No debe confundirse con la indicadora usual que toma valores 0 y 1. La formulación $\min_x(f(x)+I_C(x))$ equivale a minimizar $f$ sobre $C$ cuando $f$ es propia y real en los [puntos factibles](Optimizacion_Definiciones.md#d09). Si $C$ es convexo, la indicadora es convexa: cualquier combinación de dos puntos de $C$ permanece en $C$. Recíprocamente, si $I_C$ es convexa, de $I_C(x)=I_C(y)=0$ resulta $I_C(\theta x+(1-\theta)y)\le0$, de modo que la combinación pertenece a $C$. Así, $I_C$ es convexa si y solo si $C$ es convexo.

<a id="ref-d64"></a>

Otra forma de representar un conjunto mediante una función consiste en medir hasta dónde se extiende en cada dirección. La **función soporte** de $C\subseteq\mathbb R^n$ es

$$S_C(y)=\sup_{x\in C}y^Tx=\sup_{x\in\mathbb R^n}\{y^Tx-I_C(x)\}.$$

Dentro de $C$ el término a maximizar es $y^Tx$. Fuera, es $-\infty$ y no influye en el [supremo](Optimizacion_Definiciones.md#d03). Para un conjunto no vacío, la [función soporte](Optimizacion_Definiciones.md#d64) es convexa por ser el supremo puntual de funciones lineales de $y$: el supremo de $\theta x^Ty_1+(1-\theta)x^Ty_2$ es menor o igual que la suma de los dos supremos ponderados.

<a id="ref-d65"></a>

Cuando el conjunto $C$ es la [bola unidad](Optimizacion_Definiciones.md#d02) $B$ de una [norma](Optimizacion_Definiciones.md#d01), su función soporte recibe un nombre especial: **norma dual**. La identidad completa es

$$\boxed{\|y\|_* = \sup_{\|x\|\le1}y^Tx=\sup_{x\in\mathbb R^n}\{y^Tx-1_B(x)\}=S_B(y).}$$

La [norma dual](Optimizacion_Definiciones.md#d65) de cualquier norma es convexa, por el argumento anterior. En el caso de la norma euclídea, $\|y\|_{2,*}=\|y\|_2$ por Cauchy–Schwarz, con igualdad en $x=y/\|y\|_2$ cuando $y\ne0$. La norma dual de $\|\cdot\|_1$ es $\|\cdot\|_\infty$: podemos concentrar todo el peso permitido en una coordenada de mayor valor absoluto. La dualidad de normas y la [dualidad lagrangiana](#713-dualidad-lagrangiana-mediante-un-ejemplo-completo) que aparecerá más adelante no son la misma definición, aunque ambas utilizan extremos de funciones para construir nuevas representaciones.

---

#### 7.2.4. Eliminación de variables mediante el ínfimo parcial

<a id="ref-d66"></a>

Otra operación útil es reducir la dimensión de un problema. Sea $f:\mathbb R^n\times\mathbb R^p\to(-\infty,+\infty]$ conjuntamente convexa (es decir, convexa respecto al vector concatenado $(x,y)$). Definimos el [ínfimo](Optimizacion_Definiciones.md#d03) parcial respecto de $y$:

$$g(x)=\inf_{y\in\mathbb R^p}f(x,y).$$

Si $g(x)>-\infty$ para todo $x$, entonces $g$ es convexa. Para demostrarlo, supongamos que $g(x_1),g(x_2)$ son finitos y elijamos $u,v$ tales que $f(x_1,u)\le g(x_1)+\epsilon$ y $f(x_2,v)\le g(x_2)+\epsilon$. No necesitamos que se alcancen los ínfimos: basta con poder aproximarlos. Para $0<\theta<1$,

$$\begin{aligned}g(\theta x_1+(1-\theta)x_2)&\le f(\theta x_1+(1-\theta)x_2,\theta u+(1-\theta)v)\\&\le\theta f(x_1,u)+(1-\theta)f(x_2,v)\\&\le\theta g(x_1)+(1-\theta)g(x_2)+\epsilon.\end{aligned}$$

Haciendo $\epsilon\to0$ obtenemos la desigualdad de [convexidad](Optimizacion_Definiciones.md#d59). Si algún extremo tiene valor $+\infty$, la desigualdad es trivial para pesos positivos. Esta propiedad es útil cuando algunas variables se pueden optimizar de forma interna: la función restante sigue siendo convexa si la función original era [conjuntamente convexa](Optimizacion_Definiciones.md#d66). No es equivalente a afirmar que el ínfimo de cualquier familia de funciones convexas sea convexo; la convexidad conjunta es esencial.

---

#### 7.2.5. Epígrafo y convexidad

La caracterización que mejor une funciones y conjuntos es la siguiente: una función es convexa si y solo si su [epígrafo](Optimizacion_Definiciones.md#d10) es un [conjunto convexo](Optimizacion_Definiciones.md#d58) (con la definición usual de [función convexa](Optimizacion_Definiciones.md#d59) extendida). Si $(x,t)$ e $(y,u)$ pertenecen al epígrafo, $f(x)\le t$ y $f(y)\le u$. Por convexidad de $f$,

$$f(\theta x+(1-\theta)y)\le\theta f(x)+(1-\theta)f(y)\le\theta t+(1-\theta)u,$$

así que el segmento entre ambos puntos también pertenece al epígrafo. Recíprocamente, tomamos los puntos $(x,f(x))$ e $(y,f(y))$ con valores finitos; si el epígrafo es convexo, la combinación de esos puntos pertenece a él y da exactamente la desigualdad de convexidad de $f$.

<img src="figures/47_convexidad_epigrafo.svg" alt="Figura 50. convexidad_epigrafo" width="760">

*Figura 50. La cuerda roja entre puntos del epígrafo de $x^2$ permanece dentro; para $(x^2-1)^2$ sale del epígrafo.*

Ahora se entiende por qué la [reformulación](#25-problemas-equivalentes-reformulación-epigráfica) epigráfica de la introducción es especialmente útil en optimización convexa: traslada la no linealidad del objetivo a una restricción geométrica, sin perder la convexidad. Junto con las intersecciones y las [transformaciones afines](Optimizacion_Definiciones.md#d12), estas herramientas permiten construir las formulaciones de las secciones siguientes.

---

### 7.3. Restricciones activas, inactivas y redundantes

En la [optimización sin restricciones](#3-optimización-sin-restricciones-métodos-iterativos), cualquier desplazamiento suficientemente pequeño está permitido. Con restricciones, un punto puede estar en la [frontera](#21-formulación-dominio-efectivo-y-factibilidad) de una o varias de ellas. Saber cuáles limitan el movimiento en el punto actual es decisivo para entender los óptimos de frontera y la geometría de la [programación lineal](#77-programación-lineal-lp).

<a id="ref-d67"></a>

**Definición (restricciones activas, inactivas y redundantes).** En un [punto factible](Optimizacion_Definiciones.md#d09) $x$, la restricción $f_i(x)\leq0$ es **activa** si $f_i(x)=0$, e **inactiva** si $f_i(x)<0$. Las igualdades están activas en todos los puntos factibles. Una restricción es **redundante** si su eliminación no modifica $M$; no es lo mismo que ser inactiva en un punto concreto.

**Importante:** activa/inactiva es una propiedad de una restricción **en un punto factible concreto**. Por ejemplo, $x\le3$ es activa en $x=3$ e inactiva en $x=1$. Redundante, en cambio, es una propiedad global de la formulación: depende de las demás restricciones, no del punto elegido. Una [restricción redundante](Optimizacion_Definiciones.md#d67) puede estar activa en algún punto. Más adelante, al estudiar las [condiciones KKT](#7164-las-cuatro-condiciones-de-karush-kuhn-tucker-kkt), veremos cómo la actividad de cada desigualdad determina qué multiplicadores pueden ser distintos de cero.

<img src="figures/06_restricciones.svg" alt="Figura 51. restricciones" width="423">

*Figura 51. En $(3,1)$, las restricciones $x\leq3$ y $x+y\leq4$ son activas; $y\leq3$ es inactiva. Añadir $x\leq4$ no modifica el [conjunto factible](Optimizacion_Definiciones.md#d08).*

---

### 7.4. Problemas equivalentes: transformaciones, holguras y epígrafo

Una misma [región factible](Optimizacion_Definiciones.md#d08) admite muchas representaciones. Podemos transformar el objetivo preservando sus minimizadores, añadir variables auxiliares que midan el margen de las desigualdades o utilizar una variable para representar la altura del coste. Las [reformulaciones](#25-problemas-equivalentes-reformulación-epigráfica) no son meros cambios de notación: pueden facilitar la elección del algoritmo o el reconocimiento de la [convexidad](Optimizacion_Definiciones.md#d59).

<a id="ref-d68"></a>

**Definición (problemas equivalentes).** Dos problemas son equivalentes cuando las soluciones de uno se pueden recuperar a partir de las del otro y viceversa. No tienen necesariamente el mismo [valor óptimo](Optimizacion_Definiciones.md#d13).

**Transformación del objetivo.** Una transformación estrictamente creciente conserva los minimizadores. Ejemplo: minimizar $\|Ax-b\|_2$ equivale a minimizar $\|Ax-b\|_2^2$.

Si $\phi$ es estrictamente creciente, $f(x)\le f(y)$ si y solo si $\phi(f(x))\le\phi(f(y))$. Se conserva el orden de los costes, no necesariamente sus magnitudes. Por ejemplo, $f(x)=(x-2)^2+3$ y $f(x)^2$ tienen ambos minimizador $x^*=2$, pero sus valores mínimos son $3$ y $9$. En [mínimos cuadrados](Optimizacion_Definiciones.md#d21), la transformación es $\phi(t)=t^2$ en $[0,\infty)$; el conjunto de minimizadores coincide, y el valor óptimo al cuadrado es el cuadrado del original (para valor finito).

<a id="ref-d69"></a>

**Definición (variable de holgura, slack variable).**

$$f_i(x)\leq0\iff \exists s_i\geq0:\ f_i(x)+s_i=0.$$

Para una desigualdad $f_i(x)\le b_i$, la variable de holgura es la variable auxiliar no negativa $s_i=b_i-f_i(x)$: mide cuánto falta para alcanzar el límite. Su valor depende del punto $x$: dado un $x$ factible, su valor queda determinado de forma única. En el problema ampliado $(x,s)$ se trata como otra [variable de decisión](Optimizacion_Definiciones.md#d04), ligada a $x$ por la igualdad. Si $s_i=0$ la restricción original es activa; si $s_i>0$, inactiva. Por ejemplo, en $x+y\le4$, $s=4-x-y$: vale 2 en $(1,1)$ y 0 en $(3,1)$.

La finalidad es obtener una **formulación equivalente**: cada $x$ factible del problema original se corresponde con exactamente un $(x,s)$ factible del nuevo, y proyectar $(x,s)$ sobre $x$ recupera el original. El objetivo no cambia. En forma estándar ($b_i=0$):

$$\begin{aligned}\min_{x,s}\quad&f_0(x)\\\text{s.a.}\quad&f_i(x)+s_i=0,\quad s_i\ge0,\quad i=1,\ldots,m,\\&h_j(x)=0,\quad j=1,\ldots,p.\end{aligned}$$

Si $f_i$ no es afín, la igualdad resultante tampoco lo es; por ello esta transformación no siempre preserva la forma convexa.

**Proposición (reformulación mediante el [epígrafo](Optimizacion_Definiciones.md#d10)).**

$$\min_{x\in M}f_0(x)\quad\longleftrightarrow\quad\begin{aligned}\min_{x,t}\ &t\\\text{s.a.}\ &f_0(x)\leq t,\quad x\in M.\end{aligned}$$

La equivalencia quedó demostrada en la [sección 2.5](#25-problemas-equivalentes-reformulación-epigráfica): en el óptimo, $t^*=f_0(x^*)$. Lo que interesa ahora es que, además de producir un objetivo lineal, esta reformulación conserva la convexidad cuando $f_0$ es convexa, pues exige que $(x,t)$ pertenezca a un epígrafo convexo. A diferencia de la introducción de [holguras](#77-programación-lineal-lp), no transforma desigualdades convexas no afines en igualdades no afines.

<img src="figures/07_holgura.svg" alt="Figura 52. holgura" width="389">

*Figura 52. En $(1,1)$ la holgura de $x+y\leq4$ es $s=2$. La flecha vertical ilustra ese margen manteniendo $x$ fijo; no es una distancia perpendicular.*

<img src="figures/08_reformulacion.svg" alt="Figura 53. reformulacion" width="550">

*Figura 53. La reformulación epigráfica minimiza la altura $t$ entre los puntos de la región sombreada.*

**Comparación de las reformulaciones.**

| Formulación | Variables | Desigualdades | Igualdades | Ejemplo breve |
|---|---:|---:|---:|---|
| Original | $n$ | $m$ | $p$ | $\min x^2$, $x\ge1$ |
| Epígrafo | $n+1$ | $m+1$ | $p$ | $\min t$, $x^2\le t$, $x\ge1$ |
| Holguras | $n+m$ | $m$ (no negatividad) | $p+m$ | $\min x^2$, $1-x+s=0$, $s\ge0$ |

En los tres ejemplos el minimizador original es $x=1$; en el epígrafo $t=1$ y con holgura $s=0$.

---

### 7.5. Problema convexo en forma estándar

Podemos reunir ahora las piezas anteriores. La [convexidad](Optimizacion_Definiciones.md#d59) de las desigualdades garantiza que sus [subniveles son convexos](#721-intersección-cambios-afines-y-subniveles); las [igualdades afines](Optimizacion_Definiciones.md#d12) definen [hiperplanos](Optimizacion_Definiciones.md#d62); la intersección de todas esas regiones conserva la convexidad. Junto con un [objetivo convexo](#71-conjuntos-y-funciones-convexas), obtenemos la estructura que interesa estudiar.

<a id="ref-d70"></a>

**Definición (problema de optimización convexa).** Consiste en minimizar una función convexa sobre un [conjunto factible](Optimizacion_Definiciones.md#d08) convexo. Una [formulación estándar](Optimizacion_Definiciones.md#d07) que garantiza estas propiedades es

$$\boxed{\begin{aligned}\min_x\quad &f_0(x)\\\text{s.a.}\quad &f_i(x)\leq0,\quad i=1,\ldots,m,\\&Ax=b.\end{aligned}}$$

Las funciones $f_0,f_1,\ldots,f_m$ deben ser convexas y las igualdades afines. El conjunto factible es convexo por ser la intersección del dominio común, los [subniveles](Optimizacion_Definiciones.md#d10) $S_0(f_i)$ y el conjunto afín $\{x:Ax=b\}$.

La forma estándar es suficiente para reconocer un [problema convexo](Optimizacion_Definiciones.md#d70). La reformulación epigráfica del [apartado 7.4](#74-problemas-equivalentes-transformaciones-holguras-y-epígrafo) conserva convexidad porque el epígrafo de una función convexa es convexo; en cambio, introducir holguras en desigualdades no afines puede producir igualdades no afines. La [programación lineal](#77-programación-lineal-lp) es una familia particular de problemas convexos. Muchos problemas no lineales también son convexos. Una igualdad no afín podría describir excepcionalmente un [conjunto convexo](Optimizacion_Definiciones.md#d58), pero no cumple el requisito sintáctico de esa forma estándar.

<img src="figures/13_interseccion.svg" alt="Figura 54. interseccion" width="440">

*Figura 54. Ejemplo: intersección del disco $x^2+y^2\leq1$ y el semiespacio $x\geq0$. La región verde satisface ambas restricciones.*

**[Reformulaciones equivalentes](Optimizacion_Definiciones.md#d68) que preservan convexidad.**

- Eliminar igualdades afines: si $Ax=b$ es consistente, fijar una solución particular $x_p$ y una matriz $N$ cuyas columnas forman una base del núcleo $\ker A=\{v:Av=0\}$. Todo $x$ que satisface la igualdad se escribe como $x=x_p+Nz$. Sustituir en el objetivo y desigualdades conserva convexidad porque es composición con una aplicación afín.
- Introducir una igualdad afín: por ejemplo, sustituir $f(Ax+b)$ por $f(z)$ con $z=Ax+b$. La convexidad se conserva.
- Optimizar sobre algunas variables: $g(x)=\inf_y f(x,y)$, incluyendo las restricciones en la [función indicadora](Optimizacion_Definiciones.md#d63) del conjunto factible. Si la función resultante es [conjuntamente convexa](Optimizacion_Definiciones.md#d66) y $g$ no vale $-\infty$, $g$ es convexa; recuperar una solución en $y$ requiere que el [ínfimo](Optimizacion_Definiciones.md#d03) se alcance.
- Transformar funciones de las restricciones: $f_i\le0$ equivale a $\phi(f_i)\le\phi(0)$ para $\phi$ estrictamente creciente; para conservar convexidad se puede elegir $\phi$ convexa y no decreciente. La equivalencia por sí sola no asegura convexidad.

**Ejemplo de eliminación.** Minimizar $x^2+y^2$ con $x+y=2$, $x,y\ge0$. Sustituimos $y=2-x$ y obtenemos $\min_{0\le x\le2} 2x^2-4x+4$. Completando el cuadrado, $2x^2-4x+4=2(x-1)^2+2$. El cuadrado es no negativo y se anula en $x=1$, por lo que $x^*=1$ y $y^*=1$; el valor es $2$. En la figura se observa la tangencia de la curva de nivel mínima con la recta factible.

<img src="figures/46_eliminar_igualdad.svg" alt="Figura 55. eliminar_igualdad" width="390">

*Figura 55. La igualdad reduce el problema a una variable: el círculo de nivel mínimo toca el segmento en $(1,1)$.*

**Comprobación de convexidad.** $\operatorname{dom} f_0$ es convexo, los subniveles cero de cada $f_i$ son convexos y $\{x:Ax=b\}$ es convexo; intersectarlos conserva convexidad. Para $A\in\mathbb R^{p\times n}$, su fila $j$ es $a_j^T$, y $h_j(x)=a_j^Tx-b_j$; cuando $a_j\ne0$, esa igualdad define un hiperplano. Las holguras preservan convexidad si las desigualdades son afines; la reformulación epigráfica siempre la preserva para un problema convexo, además de producir un objetivo lineal.

---

### 7.6. Teorema: todo mínimo local es global

Ya vimos que un [algoritmo local](#53-ejercicio-3-una-función-no-convexa-dependiente-de-parámetros) puede terminar en [mínimos diferentes](#24-valor-óptimo-solución-y-optimalidad-local) según la inicialización. La [convexidad](Optimizacion_Definiciones.md#d59) elimina esa dificultad fundamental: si existiese un punto mejor, el [segmento factible](#71-conjuntos-y-funciones-convexas) hacia él ofrecería puntos arbitrariamente próximos que también serían mejores. Formalizaremos esta idea.

**Teorema.** Sean $M$ convexo no vacío y $f:M\to\mathbb R$ convexa. Todo [mínimo local](Optimizacion_Definiciones.md#d14) de $f$ en $M$ es global.

*Demostración.* Supongamos que $x^*$ es mínimo local, pero existe $\bar x\in M$ con $f(\bar x)<f(x^*)$. Sea $x_t=(1-t)x^*+t\bar x$, con $0<t<1$. Por convexidad de $M$, $x_t\in M$, y por convexidad de $f$,

$$f(x_t)\leq (1-t)f(x^*)+tf(\bar x)<f(x^*).$$

Sin embargo, $\|x_t-x^*\|=t\|\bar x-x^*\|\to0$ cuando $t\to0^+$. Más explícitamente, si $\varepsilon>0$ es el radio del entorno de optimalidad local, escoger $0<t<\min\{1,\varepsilon/\|\bar x-x^*\|\}$ garantiza $\|x_t-x^*\|<\varepsilon$. Esto contradice que $x^*$ sea un mínimo local. $\square$

**Observación.** Si $f$ es [estrictamente convexa](Optimizacion_Definiciones.md#d60), no puede haber dos minimizadores distintos: el punto medio tendría un valor estrictamente inferior al mínimo. Esto garantiza unicidad **si existe** solución, no su existencia.

<img src="figures/14_prueba_convexa.svg" alt="Figura 56. prueba convexa" width="550">

*Figura 56. Esquema de la demostración por contradicción: si un [punto factible](Optimizacion_Definiciones.md#d09) tiene menor coste, los puntos del segmento suficientemente cercanos al supuesto mínimo local también lo tienen.*

---

#### 7.6.1. Condición de primer orden en presencia de restricciones

En un mínimo sin restricciones se puede perturbar el punto en cualquier dirección, por lo que su [gradiente](Optimizacion_Definiciones.md#d16) debe anularse. En un [conjunto factible](Optimizacion_Definiciones.md#d08) convexo esto ya no es cierto: únicamente se exige que no exista disminución de primer orden hacia otro [punto factible](Optimizacion_Definiciones.md#d09).

**Teorema (condición de optimalidad con conjunto factible convexo).** Si $f$ es convexa diferenciable y $C$ es convexo, un punto factible $x^*$ es óptimo si y solo si $\nabla f(x^*)^T(y-x^*)\ge0$ para todo $y\in C$ (suponiendo diferenciabilidad en un entorno de $C$). Necesidad: derivar a lo largo del segmento factible desde $x^*$ hacia $y$ en $t=0^+$. Suficiencia: aplicar $f(y)\ge f(x^*)+\nabla f(x^*)^T(y-x^*)$. Ejemplo: minimizar $x^2$ en $[1,\infty)$ da $x^*=1$ aunque $f'(1)=2$.

---

### 7.7. Programación lineal (LP)

La programación lineal es la especialización en la que las funciones del problema son afines. En ella, además de la [garantía local-global](#76-teorema-todo-mínimo-local-es-global), disponemos de una estructura geométrica adicional: la [región factible](Optimizacion_Definiciones.md#d08) es un [poliedro](#78-geometría-y-teorema-de-los-vértices) y los niveles del objetivo son [hiperplanos](Optimizacion_Definiciones.md#d62) paralelos.

<a id="ref-d71"></a>

**Definición (programación lineal, LP).** La [función objetivo](Optimizacion_Definiciones.md#d04) y las restricciones son afines:

$$\begin{aligned}\min_x\quad &c^Tx+d\\\text{s.a.}\quad &Gx\leq g,\\&Ax=b.\end{aligned}$$

La constante $d$ puede eliminarse sin cambiar los minimizadores. Dos formas frecuentes son la forma de desigualdades ($Gx\leq g$) y la **[forma estándar](#21-formulación-dominio-efectivo-y-factibilidad) del [simplex](#710-método-simplex-ejemplo-paso-a-paso-tableau-y-algoritmo-general)**:

$$\boxed{\min_x c^Tx\quad\text{s.a. } Ax=b,\ x\geq0.}$$

La [forma estándar del simplex](Optimizacion_Definiciones.md#d71) es distinta de la forma estándar general del [bloque 2](#2-introducción). Su ventaja es que permite trabajar con sistemas de ecuaciones lineales y una única clase de desigualdad: la no negatividad de las variables. Veamos cómo se obtiene antes de escribir la conversión para el caso general.

---

#### 7.7.1. Un ejemplo que seguiremos hasta resolverlo

Supongamos que una empresa fabrica dos productos, en cantidades $x$ e $y$, con beneficios unitarios 3 y 2. Las disponibilidades imponen tres límites. El objetivo es determinar cuánto fabricar:

$$\begin{aligned}\max_{x,y}\quad &Z=3x+2y\\\text{s.a.}\quad &x+y\le 4,\\&x\le 3,\\&y\le 3,\\&x,y\ge0.\end{aligned}$$

Las restricciones definen cinco semiplanos, cuya intersección es un pentágono. Etiquetaremos sus vértices $A=(0,0)$, $B=(3,0)$, $C=(3,1)$, $D=(1,3)$ y $E=(0,3)$. Conservaremos estas letras, las mismas variables y las mismas ecuaciones durante todo el desarrollo. Primero convertiremos las restricciones en igualdades; después veremos cómo localizar algebraicamente los vértices y, finalmente, cómo pasar de uno a otro sin enumerarlos todos.

<img src="figures/21_poliedro.svg" alt="Figura 57. poliedro" width="355">

*Figura 57. [Región factible](Optimizacion_Definiciones.md#d08) de nuestro ejemplo de producción. Las desigualdades definen [semiespacios](Optimizacion_Definiciones.md#d62) y su intersección forma la región verde.*

---

#### 7.7.2. El ejemplo, paso a paso

**Paso 1: de máximo a mínimo.** Maximizar $3x+2y$ es lo mismo que minimizar $-3x-2y$. Los minimizadores del segundo problema son los maximizadores del primero; el [valor óptimo](Optimizacion_Definiciones.md#d13) cambia de signo. Más adelante obtendremos $(3,1)$ y los valores $11$ y $-11$, respectivamente.

**Paso 2: de desigualdad a igualdad.** Tomemos $x+y\le 4$ y definamos

$$s_1=4-(x+y),$$

es decir, lo que le falta a $x+y$ para llegar a $4$. Decir $x+y\le 4$ es exactamente lo mismo que decir $s_1\ge 0$. Por lo tanto, la restricción se puede escribir como

$$x+y+s_1=4,\qquad s_1\ge 0.$$

A $s_1$ se la llama **[variable de holgura](Optimizacion_Definiciones.md#d69)**. Con las otras dos restricciones se hace lo mismo:

$$s_2=3-x,\qquad s_3=3-y.$$

La holgura mide cuánto margen deja un punto en cada restricción:

- En $(1,1)$ queda $s_1=s_2=s_3=2$, así que el punto no toca ningún borde.
- En $C=(3,1)$ queda $s_1=0$, $s_2=0$, $s_3=2$, así que el punto está sobre las rectas $x+y=4$ y $x=3$.

En general, $s_i=0$ quiere decir que la restricción $i$ está **activa**: el punto está sobre su recta en este ejemplo.

---

#### 7.7.3. Resultado

$$\min\ -3x-2y\quad\text{s.a.}\quad
\begin{aligned}
x+y+s_1&=4\\
x+s_2&=3\\
y+s_3&=3
\end{aligned}
\qquad x,\,y,\,s_1,\,s_2,\,s_3\ge 0.$$

Cada [punto factible](Optimizacion_Definiciones.md#d09) $(x,y)$ del problema original da exactamente un punto $(x,y,s_1,s_2,s_3)$ del nuevo, y viceversa. Es el mismo problema con tres variables más.

---

#### 7.7.4. Forma matricial

Lo que se busca es escribir el problema anterior de forma compacta como

$$\min\ c^T\mathbf{x}\quad\text{s.a.}\quad A\mathbf{x}=b,\qquad \mathbf{x}\ge 0,$$

donde $\mathbf{x}$ es el vector con todas las incógnitas en un orden fijo:

$$\mathbf{x}=(x,\ y,\ s_1,\ s_2,\ s_3)^T\in\mathbb{R}^5.$$

**La matriz $A$ y el vector $b$.** Hay que escribir cada ecuación con las cinco variables y en ese orden. Donde una variable no aparece, se pone con coeficiente $0$:

$$\begin{aligned}
1\cdot x+1\cdot y+1\cdot s_1+0\cdot s_2+0\cdot s_3&=4\\
1\cdot x+0\cdot y+0\cdot s_1+1\cdot s_2+0\cdot s_3&=3\\
0\cdot x+1\cdot y+0\cdot s_1+0\cdot s_2+1\cdot s_3&=3
\end{aligned}$$

$A$ es la tabla de esos coeficientes, y $b$ es la columna de lados derechos:

$$A=\begin{pmatrix}1&1&1&0&0\\1&0&0&1&0\\0&1&0&0&1\end{pmatrix},\qquad b=\begin{pmatrix}4\\3\\3\end{pmatrix}.$$

$A$ tiene una fila por ecuación ($m=3$) y una columna por variable ($n=5$). Para comprobar que está bien, se multiplica:

$$A\mathbf{x}=\begin{pmatrix}x+y+s_1\\x+s_2\\y+s_3\end{pmatrix},$$

así que pedir $A\mathbf{x}=b$ es exactamente pedir las tres ecuaciones.

**El vector $c$.** Se hace lo mismo con la [función objetivo](Optimizacion_Definiciones.md#d04):

$$-3x-2y=-3\cdot x-2\cdot y+0\cdot s_1+0\cdot s_2+0\cdot s_3,\qquad c=\begin{pmatrix}-3\\-2\\0\\0\\0\end{pmatrix},\qquad c^T\mathbf{x}=-3x-2y.$$

Las holguras tienen coeficiente $0$ porque no aparecen en el objetivo. Solo sirven para transformar las desigualdades en igualdades.

**La condición de signo.** $\mathbf{x}\ge 0$ se entiende componente a componente, así que significa $x,y,s_1,s_2,s_3\ge 0$.

Con esa $A$, esa $b$ y esa $c$, la expresión $\min\ c^T\mathbf{x}$ s.a. $A\mathbf{x}=b$, $\mathbf{x}\ge 0$ es el mismo problema de antes, escrito en notación matricial.

---

#### 7.7.5. Los otros dos casos

En este ejemplo no aparecen, pero en general sí:

- **Restricción $\ge$.** Ahí se usa lo que sobra en lugar de lo que falta. Con $x+y\ge 2$ se define $e=(x+y)-2\ge 0$ (*variable de exceso*), y la restricción queda $x+y-e=2$.
- **Variable que puede ser negativa.** Se escribe $x=x^+-x^-$ con $x^+,x^-\ge 0$. Funciona porque todo número real es la diferencia de dos números no negativos, por ejemplo $-5=0-5$ y $3=3-0$.

---

#### 7.7.6. Conversión matricial en el caso general

Para $G\in\mathbb R^{m\times n}$ y $A\in\mathbb R^{p\times n}$, la variable nueva $z=(x^+,x^-,s)^T$ cumple

$$\begin{aligned}\min_{z\ge0}\quad &(c^T,-c^T,0)z+d\\\text{s.a.}\quad &\begin{pmatrix}G&-G&I_m\\A&-A&0\end{pmatrix}z=\begin{pmatrix}g\\b\end{pmatrix}.\end{aligned}$$

Aquí se ha supuesto que todas las componentes originales de $x$ son libres; si alguna ya es no negativa, no hace falta descomponerla. Tiene $2n+m$ componentes no negativas cuando todas son libres. Se recupera $x=x^+-x^-$. El caso de desigualdades puras se escribe $\min c^Tx$ sujeto a $Ax\le b$. Por ejemplo, $\min(2x+5)$ y $\min 2x$ con $x\ge1$ tienen ambos $x^*=1$, pero valores 7 y 2.

La formulación con desigualdades es $\min_x c^Tx$ sujeto a $a_i^Tx\le b_i$, con $c,a_i\in\mathbb R^n$ y $b_i\in\mathbb R$. A diferencia de [least squares](Optimizacion_Definiciones.md#d21), [LP](Optimizacion_Definiciones.md#d71) no tiene en general una fórmula analítica simple; existen algoritmos muy eficientes, entre ellos simplex y métodos de punto interior.

---

### 7.8. Geometría y teorema de los vértices

En un [poliedro acotado](#77-programación-lineal-lp), cualquier punto puede expresarse como [combinación convexa](Optimizacion_Definiciones.md#d58) de sus vértices. Como el objetivo lineal conserva esas combinaciones, basta conocer los valores en los vértices para acotar todos los demás. Este hecho explica por qué podemos buscar [soluciones óptimas](Optimizacion_Definiciones.md#d13) entre vértices sin perder generalidad.

<a id="ref-d72"></a>

**Definición (poliedro y politopo).** Un poliedro es la intersección de un número finito de [semiespacios](Optimizacion_Definiciones.md#d62) cerrados y, eventualmente, hiperplanos. Un poliedro acotado no vacío es un politopo.

<a id="ref-d73"></a>

**Definición (vértice o punto extremo).** Un punto $v$ de un conjunto convexo es extremo si no puede escribirse como combinación convexa estricta de dos puntos distintos del conjunto. Una cara es la intersección del [poliedro](Optimizacion_Definiciones.md#d72) con un hiperplano de soporte (uno que lo toca y deja el poliedro en uno de sus semiespacios); una arista es una cara de dimensión uno.

**Teorema (representación por [vértices](Optimizacion_Definiciones.md#d73)).** Todo punto de un politopo se escribe como combinación convexa de sus vértices $v_i$:

$$x=\sum_{i=1}^N\alpha_i v_i,\qquad \alpha_i\geq0,\quad \sum_i\alpha_i=1.$$

**Teorema.** Sobre un poliedro no vacío y acotado, una función lineal alcanza su mínimo (y máximo) en al menos un vértice.

*Demostración.* Por linealidad, $c^Tx=\sum_i\alpha_i c^Tv_i$. Una media ponderada nunca es inferior al menor de los valores ni superior al mayor. En detalle, si $f_{\min}=\min_i f(v_i)$ y $f_{\max}=\max_i f(v_i)$, para cada vértice $f_{\min}\le f(v_i)\le f_{\max}$. Multiplicar por $\alpha_i\ge0$ y sumar da $f_{\min}\sum_i\alpha_i\le\sum_i\alpha_i f(v_i)\le f_{\max}\sum_i\alpha_i$, de modo que $f_{\min}\le f(x)\le f_{\max}$. Por tanto,

$$\min_i c^Tv_i\leq c^Tx\leq\max_i c^Tv_i.$$

Como los vértices son factibles, ambas cotas se alcanzan. $\square$

El óptimo puede ser una cara o arista completa. La demostración anterior presupone que el poliedro es acotado y no vacío; para poliedros no acotados utilizaremos más adelante el teorema fundamental de la [programación lineal](Optimizacion_Definiciones.md#d71) en forma estándar.

<img src="figures/22_vertices.svg" alt="Figura 58. vertices" width="435">

*Figura 58. Un punto interior es combinación convexa de los vértices. Su valor objetivo lineal es una media ponderada de los costes de estos.*

---

#### 7.8.1. Aplicación al pentágono: resolverlo por geometría

Como ya sabemos que algún [vértice](Optimizacion_Definiciones.md#d73) alcanza el máximo, en este problema pequeño podemos evaluar los cinco:

| Vértice | Coordenadas $(x,y)$ | $Z=3x+2y$ |
|---|---|---:|
| $A$ | $(0,0)$ | 0 |
| $B$ | $(3,0)$ | 9 |
| $C$ | $(3,1)$ | 11 |
| $D$ | $(1,3)$ | 9 |
| $E$ | $(0,3)$ | 6 |

El máximo es 11 en $C$. Otra manera de verlo es dibujar las [rectas de nivel](Optimizacion_Definiciones.md#d10):

$$3x+2y=k\quad\Longleftrightarrow\quad y=-\frac32 x+\frac{k}{2}.$$

Todas son paralelas. Aumentar $k$ desplaza la recta en la dirección del [gradiente](Optimizacion_Definiciones.md#d16) $\nabla Z=(3,2)^T$, perpendicular a las rectas. La última recta que todavía toca la [región factible](Optimizacion_Definiciones.md#d08) es $3x+2y=11$. En ese punto están activas $x=3$ y $x+y=4$. Si cambiamos el objetivo por $x+y$, las rectas de nivel pasan a ser paralelas a la arista $CD$: toda esa arista es óptima, no solo sus extremos.

<img src="figures/23_caras_optimas.svg" alt="Comparación de un óptimo único y una arista óptima" width="760">

*Figura 59. Izquierda: máximo de $3x+2y$ en un único vértice. Derecha: máximo de $x+y$ en toda la arista $CD$.*

En dos dimensiones hemos podido dibujar el [pentágono](#771-un-ejemplo-que-seguiremos-hasta-resolverlo) y enumerar sus vértices. En un problema con cientos de variables esto deja de ser viable. Necesitamos una representación algebraica de los vértices y una forma de encontrar un vecino mejor sin calcular todos los demás. Esa es la razón de introducir las bases.

---

### 7.9. Vértices, bases y soluciones básicas factibles

Recuperemos las [restricciones del ejemplo en forma estándar](#774-forma-matricial):

$$x+y+s_1=4,\qquad x+s_2=3,\qquad y+s_3=3,\qquad x,y,s_1,s_2,s_3\ge0.$$

Tenemos cinco incógnitas y tres ecuaciones independientes. Quedan dos grados de libertad, correspondientes a las coordenadas del pentágono. Las [holguras](#74-problemas-equivalentes-transformaciones-holguras-y-epígrafo) $s_1=4-x-y$, $s_2=3-x$ y $s_3=3-y$ no añaden libertad: quedan determinadas por $(x,y)$. Vamos a ver cómo esta representación permite convertir una operación geométrica (intersectar rectas) en una operación algebraica (resolver un sistema cuadrado).

---

#### 7.9.1. Cada borde de la región es una variable igual a 0

La [región factible](Optimizacion_Definiciones.md#d08) del plano está limitada por cinco rectas, y sobre cada una se anula la variable indicada (en los [vértices](Optimizacion_Definiciones.md#d73) pueden anularse otras a la vez):

| Recta del borde | Variable que vale 0 sobre ella |
|---|---|
| $x=0$ (eje vertical) | $x$ |
| $y=0$ (eje horizontal) | $y$ |
| $x+y=4$ | $s_1$ |
| $x=3$ | $s_2$ |
| $y=3$ | $s_3$ |

Esa es la ventaja de la forma estándar: todos los bordes son del mismo tipo, "alguna variable vale 0".

<img src="figures/simplex/fig01_bordes.png" alt="Región factible con cada recta del borde etiquetada por la variable que se anula" width="373">

*Figura S1. El pentágono sombreado es la región factible. Cada una de las cinco rectas lleva el nombre de la variable que vale 0 sobre ella: $x=0$, $y=0$, $s_1=0$ (recta $x+y=4$), $s_2=0$ (recta $x=3$) y $s_3=0$ (recta $y=3$). Los puntos llenos son los cinco vértices $A,\dots,E$. Los círculos vacíos son los cruces de dos rectas que caen fuera de la región: $(0,4)$, $(4,0)$ y $(3,3)$.*

---

#### 7.9.2. Cómo identificar un vértice mediante dos variables nulas

En este pentágono cada [vértice](Optimizacion_Definiciones.md#d73) está donde se cruzan exactamente dos rectas del borde. En el plano dos rectas no paralelas determinan un punto. Así que el procedimiento para obtener un vértice es:

1. Elegir 2 de las 5 variables y exigirles que valgan $0$. Eso es exigir que el punto esté sobre las dos rectas del borde donde esas variables se anulan.
2. Calcular las otras 3 con las 3 ecuaciones.

Las dos variables a las que se les exige valer $0$ se llaman **no básicas**. Las otras tres se llaman **básicas** si sus columnas forman una matriz invertible: son las incógnitas que quedan por calcular.

**Ejemplo.** Con $s_1=s_2=0$ queda

$$x+y=4,\qquad x=3,\qquad y+s_3=3\quad\Longrightarrow\quad x=3,\ y=1,\ s_3=2.$$

Las cinco variables son $\ge 0$, así que el punto es factible: es el vértice $C=(3,1)$.

**El mismo procedimiento, escrito con matrices** (sigue siendo el cálculo de un vértice). Con las variables en el orden $\mathbf{x}=(x,y,s_1,s_2,s_3)^T$, las restricciones son $A\mathbf{x}=b$, con

$$A=\begin{pmatrix}1&1&1&0&0\\1&0&0&1&0\\0&1&0&0&1\end{pmatrix},\qquad b=\begin{pmatrix}4\\3\\3\end{pmatrix}.$$

Al exigir que las no básicas valgan $0$, en $A\mathbf{x}$ solo quedan las columnas de las básicas. Esas columnas forman una matriz cuadrada $B$, y el sistema se reduce a $B\,\mathbf{x}_B=b$.

Para el vértice $C$, las básicas son $x$, $y$, $s_3$, que son las columnas 1, 2 y 5 de $A$:

$$B=\begin{pmatrix}1&1&0\\1&0&0\\0&1&1\end{pmatrix},\qquad
B\begin{pmatrix}x\\y\\s_3\end{pmatrix}=\begin{pmatrix}4\\3\\3\end{pmatrix}
\quad\Longrightarrow\quad
\begin{pmatrix}x\\y\\s_3\end{pmatrix}=\begin{pmatrix}3\\1\\2\end{pmatrix}.$$

<a id="ref-d74"></a>

**Definiciones y teorema.** Sea $A$ una matriz $m\times n$ de rango $m$.

- **Solución básica.** Se eligen $m$ columnas de $A$ que formen una matriz $B$ invertible, se anulan las otras $n-m$ variables y se toma $\mathbf{x}_B=B^{-1}b$.
- **Solución básica factible (SBF).** Es una solución básica que además cumple $\mathbf{x}_B\ge 0$.
- **Teorema.** Las SBF, consideradas como puntos (no como listas de índices de la base), son exactamente los vértices de la región $\{\mathbf{x}:\ A\mathbf{x}=b,\ \mathbf{x}\ge 0\}$.

Las variables no básicas se fijan en cero; las básicas se calculan y también pueden resultar nulas. Una SBF es **degenerada** si alguna de sus variables básicas vale cero. En tal caso varias bases pueden representar el mismo vértice, por lo que la regla de vecindad que veremos es especialmente sencilla en el caso no degenerado.

$B$ tiene que ser invertible porque, si no lo es, el sistema no tiene solución o tiene infinitas. Geométricamente, eso pasa cuando las dos rectas elegidas son paralelas.

¿Por qué la independencia de las columnas permite caracterizar los vértices? Consideremos $Az=b$, $z\ge0$, con rango fila $m$. Si $z$ es una [SBF](Optimizacion_Definiciones.md#d74) con base $B$, y $z=\theta u+(1-\theta)v$ con $u,v$ factibles y $0<\theta<1$, entonces $z_N=0$ y la no negatividad obligan a $u_N=v_N=0$. Las ecuaciones se reducen a $Bu_B=Bv_B=b$. Como $B$ es invertible, $u_B=v_B=z_B$. Por tanto $u=v=z$ y $z$ es extremo.

En sentido contrario, si las columnas asociadas a las componentes estrictamente positivas de un [punto factible](Optimizacion_Definiciones.md#d09) $z$ fueran dependientes, existiría un vector $d\ne0$ apoyado en esas componentes con $Ad=0$. Para $\varepsilon>0$ suficientemente pequeño, $z+\varepsilon d$ y $z-\varepsilon d$ seguirían siendo no negativos y cumplirían las igualdades. Su punto medio sería $z$, de modo que no sería extremo. Luego en un vértice esas columnas son independientes; pueden completarse hasta una base de $m$ columnas gracias al rango de $A$. Las restantes variables son cero. Así se obtiene una SBF. $\square$

---

#### 7.9.3. Las 10 elecciones posibles del ejemplo

Hay $\binom{5}{2}=10$ maneras de elegir qué dos variables se anulan:

| Se anulan | Las otras tres valen | Punto $(x,y)$ | Resultado |
|---|---|---|---|
| $x,\ y$ | $s_1=4,\ s_2=3,\ s_3=3$ | $(0,0)$ | [vértice](Optimizacion_Definiciones.md#d73) $A$ |
| $y,\ s_2$ | $x=3,\ s_1=1,\ s_3=3$ | $(3,0)$ | vértice $B$ |
| $s_1,\ s_2$ | $x=3,\ y=1,\ s_3=2$ | $(3,1)$ | vértice $C$ |
| $s_1,\ s_3$ | $x=1,\ y=3,\ s_2=2$ | $(1,3)$ | vértice $D$ |
| $x,\ s_3$ | $y=3,\ s_1=1,\ s_2=3$ | $(0,3)$ | vértice $E$ |
| $x,\ s_1$ | $y=4,\ s_2=3,\ s_3=-1$ | $(0,4)$ | no factible |
| $y,\ s_1$ | $x=4,\ s_2=-1,\ s_3=3$ | $(4,0)$ | no factible |
| $s_2,\ s_3$ | $x=3,\ y=3,\ s_1=-2$ | $(3,3)$ | no factible |
| $x,\ s_2$ | la 2.ª ecuación queda $0=3$ | — | sin solución |
| $y,\ s_3$ | la 3.ª ecuación queda $0=3$ | — | sin solución |

<img src="figures/simplex/fig02_diez_soluciones_basicas.png" alt="Las diez elecciones de dos variables nulas, una por panel" width="760">

*Figura S2. Un panel por cada fila de la tabla. En cada panel se resaltan las dos rectas donde se anulan las variables elegidas, y se marca su cruce: punto lleno si es un vértice, círculo vacío si cae fuera de la región (con la variable que sale negativa). En los dos últimos paneles las rectas son paralelas y no hay cruce.*

Cómo leer la tabla y la figura:

- **Las 5 elecciones factibles** dan exactamente los 5 vértices.
- **Las 3 no factibles** son cruces de dos rectas del borde que caen fuera de la región. Que una holgura salga negativa significa que se viola una restricción. Por ejemplo, en $(3,3)$ sale $s_1=-2$, es decir $x+y=6>4$.
- **Las 2 sin solución** son pares de rectas paralelas: $x=0$ con $x=3$, e $y=0$ con $y=3$. En esos casos $B$ es singular.

---

#### 7.9.4. Vértices vecinos

Dos [vértices](Optimizacion_Definiciones.md#d73) son **vecinos** (o adyacentes) cuando están unidos por un lado de la región. En este ejemplo, que no es degenerado, dos vértices son vecinos cuando sus conjuntos de [variables no básicas](Optimizacion_Definiciones.md#d74) difieren en una sola variable. Comparten todas las rectas del borde menos una, y el lado que las une va por las rectas compartidas (en el plano, una sola).

El vértice $C=(3,1)$ tiene $s_1=s_2=0$, porque está sobre las rectas $x+y=4$ y $x=3$. Comparado con otros vértices:

- **$B=(3,0)$ es vecino de $C$.** $B$ tiene $y=s_2=0$, así que comparten $s_2=0$. Los dos están sobre la recta $x=3$, y el lado $BC$ va por esa recta.
- **$D=(1,3)$ es vecino de $C$.** $D$ tiene $s_1=s_3=0$, así que comparten $s_1=0$. Los dos están sobre $x+y=4$, y el lado $CD$ va por esa recta.
- **$A=(0,0)$ no es vecino de $C$.** $A$ tiene $x=y=0$ y no comparte ninguna variable nula con $C$. El segmento $AC$ cruza la región por dentro en lugar de ir por un lado.

<img src="figures/simplex/fig03_vecinos_de_C.png" alt="Vecinos del vértice C" width="377">

*Figura S3. Desde $C$ (punto grande) salen los dos lados de la región que llegan a sus vecinos: $CB$ por la recta $x=3$ (comparten $s_2=0$) y $CD$ por la recta $x+y=4$ (comparten $s_1=0$). El segmento discontinuo $AC$ atraviesa el interior: $A$ no es vecino de $C$.*

Moverse de un vértice a un vecino significa, por lo tanto:

1. dejar de exigir que una de las variables no básicas valga $0$, para salir de una recta;
2. avanzar por la recta que se sigue compartiendo;
3. parar cuando otra variable llega a $0$, porque ahí se toca la siguiente recta del borde.

---

#### 7.9.5. Por qué no se prueban todas

Elegir las $n-m$ no básicas es lo mismo que elegir las $m$ básicas, así que hay $\binom{n}{m}$ candidatas. En el ejemplo son $\binom{5}{3}=10$. Con $n=100$ variables y $m=50$ ecuaciones, $\binom{100}{50}\approx 10^{29}$.

El simplex no enumera todas las bases de antemano. Arranca en una [SBF](Optimizacion_Definiciones.md#d74) y busca pivotes de mejora; si el paso es positivo se desplaza a un [vértice](Optimizacion_Definiciones.md#d73) vecino. En problemas degenerados puede cambiar de base sin moverse de vértice.

---

#### 7.9.6. Si la región no está acotada

El **teorema fundamental de la [programación lineal](Optimizacion_Definiciones.md#d71)** dice que, en forma estándar:

- si el problema tiene algún [punto factible](Optimizacion_Definiciones.md#d09), tiene alguna [SBF](Optimizacion_Definiciones.md#d74);
- si tiene óptimo, alguna SBF es óptima.

Esto vale aunque la región no esté acotada. Si es factible pero no tiene óptimo finito, el objetivo mejora sin límite a lo largo de alguna dirección factible. Una región [no acotada](#24-valor-óptimo-solución-y-optimalidad-local) no implica por sí sola un objetivo no acotado. Para un [poliedro](Optimizacion_Definiciones.md#d72) general que contiene rectas puede no haber [vértices](Optimizacion_Definiciones.md#d73); el teorema anterior se refiere al problema en forma estándar.

---

### 7.10. Método simplex: ejemplo paso a paso, tableau y algoritmo general

#### 7.10.1. La idea: elegir el vecino y determinar hasta dónde avanzar

- En [nuestro pentágono](#771-un-ejemplo-que-seguiremos-hasta-resolverlo) un [vértice](Optimizacion_Definiciones.md#d73) se obtiene exigiendo que dos variables valgan $0$ (las no básicas). Las otras tres (las básicas) se calculan con las ecuaciones.
- Dos [vértices](Optimizacion_Definiciones.md#d73) de este pentágono son vecinos si sus conjuntos de [variables no básicas](Optimizacion_Definiciones.md#d74) difieren en una sola variable.
- En este ejemplo no degenerado, el simplex va de vértice en vértice, pasando a un vecino que mejora el objetivo.

Faltan dos cosas: cómo elegir el vecino y cuándo parar. Se trabaja directamente con el máximo, para que el beneficio $Z$ aumente:

$$\max\ Z=3x+2y\quad\text{s.a.}\quad x+y+s_1=4,\quad x+s_2=3,\quad y+s_3=3,\qquad x,y,s_1,s_2,s_3\ge 0.$$

---

#### 7.10.2. Punto de partida: el vértice A=(0,0)

En $A$ las no básicas son $x$ e $y$, porque $A$ está sobre las rectas $x=0$ e $y=0$. La clave del método es escribir las [variables básicas](Optimizacion_Definiciones.md#d74) **y también $Z$** en función de las no básicas:

$$s_1=4-x-y,\qquad s_2=3-x,\qquad s_3=3-y,\qquad Z=3x+2y.$$

Con $x=y=0$ queda $s_1=4$, $s_2=3$, $s_3=3$ y $Z=0$.

---

#### 7.10.3. Primer paso: de A a B (continúa desde A)

**a) Qué variable deja de valer 0.** Moverse a un vecino significa que una de las no básicas, $x$ o $y$, empieza a crecer desde $0$. La expresión $Z=3x+2y$ dice qué conviene: cada unidad de $x$ suma 3 y cada unidad de $y$ suma 2. Las dos mejoran, y se elige $x$ porque tiene el coeficiente mayor. Decimos que $x$ **entra** en la base.

Geométricamente, mantener $y=0$ y hacer crecer $x$ es avanzar desde $A$ por el eje $y=0$.

<img src="figures/simplex/fig04_paso1_opciones_en_A.png" alt="Opciones en el vértice A" width="372">

*Figura S4. En $A$ se resaltan las rectas de las no básicas ($x=0$, $y=0$). Las dos flechas verdes son los dos vecinos posibles: avanzar por $y=0$ haciendo crecer $x$ ($+3$ por unidad) o avanzar por $x=0$ haciendo crecer $y$ ($+2$ por unidad). Las dos mejoran $Z$.*

**b) Hasta dónde se puede avanzar.** Sea $x=t\ge 0$ con $y=0$. Las básicas tienen que seguir siendo $\ge 0$:

$$s_1=4-t\ge 0\ \Rightarrow\ t\le 4,\qquad s_2=3-t\ge 0\ \Rightarrow\ t\le 3,\qquad s_3=3\ \ \text{(no limita)}.$$

El máximo es $t=\min\{4,3\}=3$. Esto es el **test del cociente**. Con $t=3$ la variable $s_2$ llega a $0$, así que $s_2$ **sale** de la base y pasa a ser no básica.

Geométricamente, por el eje $y=0$ la primera recta que se encuentra es $x=3$ (donde $s_2=0$). La recta $x+y=4$ aparecería recién en $x=4$, fuera de la región.

<img src="figures/simplex/fig05_paso1_de_A_a_B.png" alt="Movimiento de A a B y valores de las básicas en función de t" width="760">

*Figura S5. Izquierda: desde $A$ se avanza por $y=0$ con $x=t$. En $t=3$ se toca la recta $x=3$ ($s_2=0$) y se llega a $B$. En $t=4$ se tocaría $x+y=4$ ($s_1=0$), pero ese punto ya está fuera. Derecha: las básicas en función de $t$. $s_1=4-t$ y $s_2=3-t$ bajan juntas, y $s_3=3$ no cambia. La zona sombreada, $0\le t\le 3$, es donde todas son $\ge 0$. $s_2$ es la primera en llegar a $0$, así que $t^*=3$ y sale $s_2$.*

En este paso conviene fijarse en lo siguiente:

- Mientras $t$ va de $0$ a $3$, las dos [holguras](#74-problemas-equivalentes-transformaciones-holguras-y-epígrafo) bajan juntas: $s_1=4-t$ y $s_2=3-t$.
- En $t=3$, $s_2$ llega a $0$ y el punto toca la recta $x=3$.
- Si se sigue avanzando, $s_2$ se vuelve negativa y el punto sale de la región.
- $s_1$ recién llegaría a $0$ en $t=4$, que ya está fuera.

Por eso el test del cociente toma el mínimo de los límites: la primera holgura que llega a $0$ corresponde a la primera recta del borde que se encuentra.

Llegamos a $B=(3,0)$ con $Z=9$.

**c) Reescribir todo en función de las nuevas no básicas, $y$ y $s_2$.** De $s_2=3-x$ se despeja $x=3-s_2$, y se sustituye en lo demás:

$$x=3-s_2,\qquad s_1=4-(3-s_2)-y=1-y+s_2,\qquad s_3=3-y,$$

$$Z=3(3-s_2)+2y=9+2y-3s_2.$$

---

#### 7.10.4. Segundo paso: de B a C (continúa desde B, con la expresión recién obtenida)

**a) Qué variable entra.** En $B$ se tiene $Z=9+2y-3s_2$:

- hacer crecer $y$ suma 2 por unidad, así que mejora;
- hacer crecer $s_2$ resta 3 por unidad, así que empeora (sería volver hacia $A$).

Entra $y$. Geométricamente, se avanza desde $B$ por la recta $x=3$, porque $s_2$ sigue valiendo $0$.

<img src="figures/simplex/fig06_paso2_opciones_en_B.png" alt="Opciones en el vértice B" width="372">

*Figura S6. En $B$ las no básicas son $y$ y $s_2$ (rectas $y=0$ y $x=3$ resaltadas). La flecha coral vuelve hacia $A$ haciendo crecer $s_2$ y empeora $Z$ ($-3$ por unidad). La flecha verde sube por $x=3$ haciendo crecer $y$ y mejora $Z$ ($+2$ por unidad).*

**b) Hasta dónde.** Sea $y=t$ con $s_2=0$:

$$x=3\ \ \text{(no limita)},\qquad s_1=1-t\ge 0\ \Rightarrow\ t\le 1,\qquad s_3=3-t\ge 0\ \Rightarrow\ t\le 3.$$

Queda $t=\min\{1,3\}=1$, así que sale $s_1$. Llegamos a $C=(3,1)$.

<img src="figures/simplex/fig07_paso2_de_B_a_C.png" alt="Movimiento de B a C y valores de las básicas en función de t" width="760">

*Figura S7. Izquierda: desde $B$ se sube por $x=3$ con $y=t$. En $t=1$ se toca $x+y=4$ ($s_1=0$) y se llega a $C$. En $t=3$ se tocaría $y=3$ ($s_3=0$), ya fuera de la región. Derecha: $x=3$ no cambia, $s_1=1-t$ llega a $0$ en $t=1$ y $s_3=3-t$ en $t=3$. Por lo tanto $t^*=1$ y sale $s_1$.*

**c) Reescribir en función de $s_1$ y $s_2$.** De $s_1=1-y+s_2$ se despeja $y=1-s_1+s_2$:

$$x=3-s_2,\qquad y=1-s_1+s_2,\qquad s_3=3-y=2+s_1-s_2,$$

$$Z=9+2(1-s_1+s_2)-3s_2=11-2s_1-s_2.$$

---

#### 7.10.5. Cuándo parar (continúa desde C)

Ahora $Z=11-2s_1-s_2$. Los dos coeficientes son negativos, así que hacer crecer cualquiera de las no básicas empeora $Z$. Ningún vecino mejora, y el algoritmo para: el óptimo es $C=(3,1)$ con $Z^*=11$.

<img src="figures/simplex/fig08_optimo_en_C.png" alt="El vértice C es óptimo" width="372">

*Figura S8. En $C$ las dos flechas son corales: bajar por $x=3$ hacia $B$ (crece $s_1$, $-2$ por unidad) o ir por $x+y=4$ hacia $D$ (crece $s_2$, $-1$ por unidad). La recta punteada es la [recta de nivel](Optimizacion_Definiciones.md#d10) $3x+2y=11$: toca la región solo en $C$.*

Además, esto demuestra que el óptimo es global y no solo local. La igualdad $Z=11-2s_1-s_2$ no es una aproximación cerca de $C$: es $3x+2y$ reescrito usando las ecuaciones, y vale en toda la región. Como todo [punto factible](Optimizacion_Definiciones.md#d09) cumple $s_1,s_2\ge 0$, todo punto factible cumple $Z\le 11$.

---

#### 7.10.6. ¿Y si desde A se va al otro vecino?

También se puede. En $A$ los dos vecinos mejoran $Z$, y el símplex solo exige que entre una variable con coeficiente positivo. Elegir la de coeficiente mayor (la **regla de Dantzig**) es una convención, no una obligación.

Si en $A$ entra $y$ en lugar de $x$, se hacen los mismos tres pasos a), b) y c) en cada [vértice](Optimizacion_Definiciones.md#d73):

| Vértice | No básicas | $Z$ en función de las no básicas | Entra | Test del cociente | Sale |
|---|---|---|---|---|---|
| $A=(0,0)$ | $x,\ y$ | $Z=3x+2y$ | $y$ | $s_1=4-t$: $t\le 4$; $\ s_3=3-t$: $t\le 3$ | $s_3$ ($t=3$) |
| $E=(0,3)$ | $x,\ s_3$ | $Z=6+3x-2s_3$ | $x$ | $s_1=1-t$: $t\le 1$; $\ s_2=3-t$: $t\le 3$ | $s_1$ ($t=1$) |
| $D=(1,3)$ | $s_1,\ s_3$ | $Z=9-3s_1+s_3$ | $s_3$ | $y=3-t$: $t\le 3$; $\ s_2=2-t$: $t\le 2$ | $s_2$ ($t=2$) |
| $C=(3,1)$ | $s_1,\ s_2$ | $Z=11-2s_1-s_2$ | — | — | óptimo |

El recorrido es $A\to E\to D\to C$, con $Z=0,\,6,\,9,\,11$: un paso más que por $B$, pero se llega al mismo óptimo. La regla del coeficiente mayor no garantiza el camino más corto; además, los coeficientes miden mejora por unidad de la variable elegida, no necesariamente por unidad de distancia euclídea.

<img src="figures/simplex/fig09_las_dos_rutas.png" alt="Las dos rutas posibles desde A" width="760">

*Figura S9. Izquierda: entrando $x$ primero, $A\to B\to C$ con $Z=0,9,11$ (2 pasos). Derecha: entrando $y$ primero, $A\to E\to D\to C$ con $Z=0,6,9,11$ (3 pasos). Las dos rutas van por los lados de la región y terminan en $C$.*

---

#### 7.10.7. Resumen de los pasos en una maximización

1. Escribir las básicas y $Z$ en función de las no básicas.
2. Si todos los coeficientes de las no básicas en $Z$ son $\le 0$, el [vértice](Optimizacion_Definiciones.md#d73) actual es óptimo y se para.
3. Si no, entra una no básica con coeficiente positivo (por ejemplo, la de coeficiente mayor).
4. Se la hace crecer hasta que la primera básica llega a $0$, y esa básica sale. Si ninguna básica decrece al hacerla crecer y el coste reducido es estrictamente positivo, nada la frena y el objetivo es no acotado superiormente. Si el primer paso permitido es cero, el pivote puede ser degenerado.
5. Reescribir todo en función de las nuevas no básicas y volver al paso 2.

---

#### 7.10.8. El tableau: las mismas sustituciones mediante operaciones de fila

El tableau hace exactamente esto, pero con todas las variables del lado izquierdo de cada ecuación. Por ejemplo, $s_1=4-x-y$ se escribe $x+y+s_1=4$, y $Z=3x+2y$ se escribe $Z-3x-2y=0$. Cada fila del tableau es una ecuación, y cada pivote es la sustitución del paso c).

En $A$ (RHS significa *right-hand side*, o lado derecho):

$$\begin{array}{c|rrrrr|r}
\text{Base} & x & y & s_1 & s_2 & s_3 & \text{RHS}\\ \hline
s_1 & 1 & 1 & 1 & 0 & 0 & 4\\
s_2 & 1 & 0 & 0 & 1 & 0 & 3\\
s_3 & 0 & 1 & 0 & 0 & 1 & 3\\ \hline
Z & -3 & -2 & 0 & 0 & 0 & 0
\end{array}$$

En $B$ (entra $x$, sale $s_2$; operaciones $R_1\leftarrow R_1-R_2$, $R_Z\leftarrow R_Z+3R_2$):

$$\begin{array}{c|rrrrr|r}
\text{Base} & x & y & s_1 & s_2 & s_3 & \text{RHS}\\ \hline
s_1 & 0 & 1 & 1 & -1 & 0 & 1\\
x & 1 & 0 & 0 & 1 & 0 & 3\\
s_3 & 0 & 1 & 0 & 0 & 1 & 3\\ \hline
Z & 0 & -2 & 0 & 3 & 0 & 9
\end{array}$$

En $C$ (entra $y$, sale $s_1$; operaciones $R_3\leftarrow R_3-R_1$, $R_Z\leftarrow R_Z+2R_1$):

$$\begin{array}{c|rrrrr|r}
\text{Base} & x & y & s_1 & s_2 & s_3 & \text{RHS}\\ \hline
y & 0 & 1 & 1 & -1 & 0 & 1\\
x & 1 & 0 & 0 & 1 & 0 & 3\\
s_3 & 0 & 0 & -1 & 1 & 1 & 2\\ \hline
Z & 0 & 0 & 2 & 1 & 0 & 11
\end{array}$$

Cada fila se lee como una ecuación. Para pivotar, se divide la fila saliente por el elemento pivote (aquí siempre es 1) y se anula la columna entrante en las demás filas, incluida la del objetivo. De esta manera las columnas básicas vuelven a formar una identidad y el lado derecho indica los valores de las básicas cuando las no básicas son cero. Por ejemplo, la última fila dice $Z+2s_1+s_2=11$, que es $Z=11-2s_1-s_2$.

Como en el tableau $Z$ está del lado izquierdo, los signos de la fila $Z$ quedan invertidos. Por eso en esta convención la regla es "entra la variable con coeficiente negativo en la fila $Z$" y "se para cuando no queda ninguno negativo". Es la misma regla que al escribir $Z$ despejada: entra una variable con coeficiente positivo y se para cuando no queda ninguno positivo.

---

#### 7.10.9. Las coordenadas también cambian al cambiar de base

En $A$, las no básicas son $(x,y)$: las podemos tomar como coordenadas del plano. Después del primer pivote, en $B$ son $(s_2,y)$. Como $s_2=3-x$, la transformación es

$$(x,y)\longmapsto (s_2,y)=(3-x,y).$$

No cambia ninguna decisión factible; solo se expresa en otras coordenadas. Las fronteras se transforman en $0\le s_2\le3$, $0\le y\le3$ y $y\le 1+s_2$. El [vértice](Optimizacion_Definiciones.md#d73) anterior $A$ tiene coordenadas $(s_2,y)=(3,0)$, el actual $B=(0,0)$ y el siguiente $C=(0,1)$.

<img src="figures/simplex/fig10_cambio_coordenadas.svg" alt="El mismo pentágono en las coordenadas de las dos primeras bases" width="760">

*Figura S10. Izquierda: coordenadas originales $(x,y)$. Derecha: coordenadas $(s_2,y)$ de la base que corresponde a $B$. Los vértices conservan sus letras y sus valores objetivo; ahora $B$ ocupa el origen.*

<img src="figures/24_simplex.svg" alt="Trayectoria de los dos pivotes" width="359">

*Figura 60. Recorrido $A\to B\to C$ en las coordenadas originales: dos pivotes con $Z=0,9,11$.*

---

#### 7.10.10. Formulación matricial general: de dónde salen los costes reducidos

Ya hemos visto el significado de las operaciones concretas. Ahora podemos escribirlas para cualquier problema en forma estándar, sin depender de un dibujo. Tomemos la convención de **minimización** $\min c^Tz$ sujeto a $Az=b$, $z\ge0$, con rango fila $m$. Si $B$ contiene las columnas básicas y $N$ las no básicas, entonces

$$Bz_B+Nz_N=b.$$

Multiplicamos por $B^{-1}$ y despejamos:

$$z_B=B^{-1}b-B^{-1}Nz_N.$$

Es exactamente el tipo de ecuación que obtuvimos al despejar las holguras en $A$, y después $x$, $s_1$ y $s_3$ en $B$. Sustituimos esta expresión en el objetivo:

$$\begin{aligned}c^Tz&=c_B^Tz_B+c_N^Tz_N\\&=c_B^TB^{-1}b-c_B^TB^{-1}Nz_N+c_N^Tz_N\\&=c_B^TB^{-1}b+\left(c_N^T-c_B^TB^{-1}N\right)z_N.\end{aligned}$$

<a id="ref-d75"></a>

Los coeficientes de las [variables no básicas](Optimizacion_Definiciones.md#d74) forman el vector de **costes reducidos**:

$$\boxed{\bar c_N=c_N-N^TB^{-T}c_B.}$$

El término constante es el coste de la solución básica actual, pues allí $z_N=0$. Cada coste reducido mide el cambio en el objetivo por unidad que aumenta la variable no básica correspondiente, mientras se mantienen en cero las demás y se ajustan las básicas para cumplir las ecuaciones.

**Criterio de optimalidad.** Si $\bar c_N\ge0$, entonces para cualquier [punto factible](Optimizacion_Definiciones.md#d09) $z$, $\bar c_N^Tz_N\ge0$. Por tanto ningún punto factible mejora el valor de la base actual: la solución es globalmente óptima. En maximización la condición se invierte, $\bar c_N\le0$. En el ejemplo, la expresión $Z=11-2s_1-s_2$ es precisamente ese certificado en $C$.

**Variable entrante y test de cocientes.** En minimización elegimos una variable no básica $z_j$ con $\bar c_j<0$. Si $a_j$ es su columna de $A$, aumentarla de cero a $t$ manteniendo las restantes no básicas en cero da

$$z_B(t)=B^{-1}b-tB^{-1}a_j.$$

Llamemos $u=B^{-1}b$ y $d=B^{-1}a_j$. Para conservar la factibilidad, cada componente debe satisfacer $u_i-td_i\ge0$. Si $d_i>0$, esto impone $t\le u_i/d_i$; si $d_i\le0$, no impone una cota superior. Por eso el máximo paso factible es

$$\boxed{t^*=\min_{i:d_i>0}\frac{u_i}{d_i}=\min_{i:(B^{-1}a_j)_i>0}\frac{(z_B)_i}{(B^{-1}a_j)_i}.}$$

La variable básica correspondiente al mínimo sale de la base; $z_j$ entra. El intercambio se llama **pivote**. En el primer paso del ejemplo, $B=I_3$, $u=(4,3,3)^T$ y $d=(1,1,0)^T$. De ahí vienen exactamente los cocientes $4/1$ y $3/1$: $s_2$ es la primera variable que se anula.

Si no hay ningún $d_i>0$, el rayo es factible para todo $t\ge0$ y, al ser $\bar c_j<0$, el objetivo disminuye sin límite. Si $t^*=0$, el pivote es degenerado: cambia la base pero no el punto ni el coste. Un empate en el test también puede producir una solución degenerada; en ese caso se necesitan reglas de elección adecuadas (por ejemplo, la regla de Bland) para evitar ciclos. El [criterio de parada](Optimizacion_Definiciones.md#d26) mediante [costes reducidos](Optimizacion_Definiciones.md#d75) sigue siendo suficiente en una base factible.

El método requiere una base factible inicial. En nuestro ejemplo, las tres columnas de holgura forman una identidad y $b\ge0$, por lo que empezar en $A$ es inmediato. En otros problemas se puede necesitar una fase I con variables artificiales para encontrar una base factible o certificar que no existe ninguna. El método suele visitar solo un subconjunto de las bases, aunque no hay garantía de que siempre sean pocas. Los métodos de punto interior siguen una estrategia distinta: no necesitan recorrer [aristas](Optimizacion_Definiciones.md#d73) del [poliedro](Optimizacion_Definiciones.md#d72).

La solución de un problema lineal, por tanto, se apoya en una combinación de geometría, álgebra lineal y certificados de optimalidad. Podemos implementar esos procedimientos o llamar a un [solver](Optimizacion_Definiciones.md#d52) que los realice. Veamos cómo formular los problemas para MATLAB.

---

### 7.11. Algoritmos II: MATLAB para problemas con restricciones

La elección entre un [solver](Optimizacion_Definiciones.md#d52) de [programación lineal](Optimizacion_Definiciones.md#d71) y uno de [optimización no lineal](#26-programación-lineal-no-lineal-y-convexidad-introducción) depende de la formulación, no de la dimensión. MATLAB permite declarar por separado las desigualdades lineales, las igualdades, las cotas y las [restricciones no lineales](#75-problema-convexo-en-forma-estándar).

Para LP:

```matlab
x = linprog(c, G, g, A, b, lb, ub);
```

Resuelve $\min c^Tx$ sujeto a $Gx\leq g$, $Ax=b$ y $lb\leq x\leq ub$. Si se maximiza, cambiar el signo de $c$. No se impone no negatividad por defecto: indicar `lb = zeros(n,1)` si corresponde.

Para problemas no lineales con restricciones:

```matlab
x = fmincon(fun, x0, G, g, A, b, lb, ub, nonlcon);
```

`nonlcon` devuelve `[c, ceq]`, con $c(x)\leq0$ y $ceq(x)=0$. Esta sintaxis no presupone que el problema sea convexo ni que la solución sea global.

**Ejemplo de `fmincon`.** Minimizar $x^2+y^2$ sujeto a $x+y\ge2$, con $x,y\ge0$. La solución exacta es $(1,1)$; se usa desigualdad lineal $[-1,-1]x\le-2$.

```matlab
[x,fval] = fmincon(@(z) sum(z.^2),[2;2],[-1 -1],-2,...
    [],[],zeros(2,1),[],[]);
% Ejemplo con restricciones no lineales: disco x^2+y^2 <= 1
[x,fval] = fmincon(@(z) -z(1)-z(2),[0;0],[],[],[],[],[],[],@disk);
function [c,ceq] = disk(z)
    c = sum(z.^2)-1; ceq = [];
end
```

El segundo problema tiene solución $(1/\sqrt2,1/\sqrt2)$. `fmincon` intenta encontrar un [mínimo local](Optimizacion_Definiciones.md#d14); su éxito global debe justificarse por [convexidad](Optimizacion_Definiciones.md#d59) u otro argumento. La sintaxis corta `linprog(c,G,g)` y `fmincon(fun,x0,G,g)` representa problemas con desigualdades lineales únicamente.

`linprog` puede utilizar algoritmos distintos según versión y opciones (por ejemplo, simplex o interior-point); `fmincon` puede utilizar, entre otros, programación cuadrática secuencial (SQP). Ambas funciones requieren Optimization Toolbox.

---

### 7.12. De los métodos de optimización a la dualidad: cómo certificar una solución

Hasta ahora hemos estudiado métodos que construyen candidatos a solución. En el [simplex](#710-método-simplex-ejemplo-paso-a-paso-tableau-y-algoritmo-general), por ejemplo, llegamos al [vértice](Optimizacion_Definiciones.md#d73) $C=(3,1)$ y obtuvimos $Z=11$. Pero hay una pregunta diferente de cómo encontrar ese punto: **¿cómo demostrar que ningún otro [punto factible](Optimizacion_Definiciones.md#d09) puede mejorarlo?**

Recordemos que, a partir de las [restricciones](#73-restricciones-activas-inactivas-y-redundantes) $x+y\leq4$ y $x\leq3$, podemos construir la desigualdad

$$3x+2y=2(x+y)+x\leq2\cdot4+3=11.$$

Como $C$ es factible y alcanza 11, el certificado es exacto. No necesitamos enumerar todos los vértices. La idea de combinar restricciones mediante pesos permite construir cotas también para problemas no lineales y, en particular, para problemas de minimización. En este último caso buscaremos cotas inferiores en vez de superiores.

Para entender de dónde salen los multiplicadores, comenzaremos con una parábola y una sola restricción. Mantendremos el mismo ejemplo durante toda la construcción de la lagrangiana, la función dual y el problema dual. Después generalizaremos las expresiones y volveremos al problema lineal, donde podremos interpretar los pesos que produce el simplex.

---

### 7.13. Dualidad lagrangiana mediante un ejemplo completo

#### 7.13.1. El problema primal: un ejemplo de una variable

$$\min\ x^2\quad\text{s.a.}\quad x\ge 1.$$

La solución se ve a simple vista: $x^2$ crece al alejarse de 0 y no se puede bajar de $x=1$, así que $x^*=1$ y el [valor óptimo](Optimizacion_Definiciones.md#d13) es $p^*=1$. Utilizaremos este ejemplo de principio a fin: conocemos la respuesta y queremos construir un procedimiento que permita certificarla sin depender de que el problema sea fácil de dibujar.

<img src="figures/fig10_dual_problema.png" alt="El problema min x² con x ≥ 1" width="520">

*Figura 61. La parábola $f_0(x)=x^2$, con la [región factible](Optimizacion_Definiciones.md#d08) $x\ge 1$ sombreada. El óptimo es el punto $(1,1)$. El mínimo de $x^2$ sin restricción estaría en $x=0$, que no es factible.*

---

#### 7.13.2. Qué queremos conseguir: una cota que certifique el mínimo

En un problema de minimizar, cualquier [punto factible](Optimizacion_Definiciones.md#d09) da una **cota superior** del mínimo: si $x=2$ es factible y $f_0(2)=4$, el mínimo es como mucho 4. Lo difícil es tener una **cota inferior**, un número que garantice que el mínimo no puede ser menor.

Si una cota inferior coincide con el valor de algún punto factible, ese punto es óptimo, demostrado. La dualidad lagrangiana es una receta para fabricar cotas inferiores sin tener que lidiar con las restricciones.

---

#### 7.13.3. Paso 1: escribir la restricción como una desigualdad de signo fijo

$$x\ge 1\iff 1-x\le 0.$$

Se llama $f_1(x)=1-x$. Su signo dice dónde está el punto:

- si $x$ es factible ($x\ge 1$), $f_1(x)\le 0$;
- si $x$ no es factible ($x<1$), $f_1(x)>0$, y su valor mide cuánto se viola la restricción.

---

#### 7.13.4. Paso 2: incorporar la restricción al objetivo

En lugar de *prohibir* los $x<1$, se suma al objetivo la restricción multiplicada por un número $\lambda\ge 0$:

$$L(x,\lambda)=x^2+\lambda\,(1-x).$$

Para $\lambda>0$, el término $\lambda(1-x)$ funciona como un precio (si $\lambda=0$, vale cero en todo el dominio):

- para $x<1$ (fuera) es positivo, así que se paga una **multa** proporcional a la violación;
- para $x>1$ (dentro) es negativo, así que se recibe un **premio**;
- para $x=1$ (en el borde) vale 0.

$\lambda$ es el precio por unidad, y se llama **multiplicador de Lagrange**.

<img src="figures/fig11_dual_multa_premio.png" alt="El término λ(1 − x): multa fuera, premio dentro" width="521">

*Figura 62. El término $\lambda(1-x)$ para $\lambda=1$ y $\lambda=2$. A la izquierda de $x=1$ (zona no factible) es positivo: una multa. A la derecha (zona factible) es negativo: un premio. En $x=1$ vale 0 para cualquier $\lambda$.*

---

#### 7.13.5. Paso 3: comparar la lagrangiana con el objetivo primal

Si $x$ es factible, entonces $1-x\le 0$, y como $\lambda\ge 0$, el producto cumple $\lambda(1-x)\le 0$. Por lo tanto

$$L(x,\lambda)\le f_0(x)\qquad\text{para todo } x \text{ factible}.$$

Ejemplo: con $\lambda=1$ y $x=2$ se tiene $f_0=4$ y $L=4+1\cdot(1-2)=3\le 4$.

En el borde la igualdad es exacta: $L(1,\lambda)=1+\lambda\cdot 0=1$ para cualquier $\lambda$. **Todas las funciones $x\mapsto L(x,\lambda)$ pasan por el punto $(1,1)$**, que es justamente $(x^*,p^*)$.

<img src="figures/fig12_dual_todas_pasan_por_1_1.png" alt="Todas las parábolas L pasan por (1,1)" width="422">

*Figura 63. Las parábolas $L(x,\lambda)$ para $\lambda=0,1,2,3,4$ (de más clara a más oscura). Todas pasan por el punto $(1,1)$, marcado con un círculo. El punto más bajo de cada parábola está marcado: en naranja si cae fuera de la región ($\lambda=0,1$) y en verde si cae dentro ($\lambda=3,4$). Para $\lambda=2$ el punto más bajo es justo $(1,1)$.*

---

#### 7.13.6. Paso 4: minimizar la lagrangiana para cada multiplicador

Para cada $\lambda$ se busca el valor más bajo de $L$ en **todos** los $x$, sin pedir $x\ge 1$. Ese valor se llama $g(\lambda)$.

**Dónde está el mínimo.** Con $\lambda$ fijo, $L=x^2+\lambda(1-x)$ es una parábola en $x$ que abre hacia arriba (el término $x^2$ tiene coeficiente positivo). Su mínimo está donde la [derivada](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad) vale 0:

$$\frac{\partial L}{\partial x}=2x-\lambda=0\quad\Longrightarrow\quad x=\frac{\lambda}{2}.$$

**Cuánto vale ese mínimo.** Al reemplazar $x$ por $\frac{\lambda}{2}$ en $L$ se obtiene una función que depende solo de $\lambda$: esa función es $g$.

$$g(\lambda)=L\!\left(\tfrac{\lambda}{2},\lambda\right)=\left(\frac{\lambda}{2}\right)^2+\lambda\left(1-\frac{\lambda}{2}\right).$$

Término por término:

- $\left(\frac{\lambda}{2}\right)^2=\frac{\lambda^2}{4}$;
- $\lambda\left(1-\frac{\lambda}{2}\right)=\lambda-\frac{\lambda^2}{2}$.

Sumando:

$$g(\lambda)=\frac{\lambda^2}{4}+\lambda-\frac{\lambda^2}{2}=\lambda-\frac{\lambda^2}{4}.$$

**Por qué justo $\frac{\lambda}{2}$ y no otro $x$.** Si se reemplazara otro $x$, también saldría una función de $\lambda$, pero no sería el mínimo. Por ejemplo, con $x=0$ queda $L(0,\lambda)=\lambda$. Con $\lambda=1$ se ve la diferencia: en $x=0$, $L=1$; en $x=\frac12$, $L=0{,}75$, que es el valor más bajo. Así que $g(1)=0{,}75$, y la fórmula da lo mismo: $g(1)=1-\frac14=0{,}75$.

---

#### 7.13.7. Paso 5: demostrar que el mínimo de la lagrangiana es una cota inferior

**Cota inferior de quién.** De $p^*$, el [valor óptimo](Optimizacion_Definiciones.md#d13) del problema original, el que tiene la restricción:

$$p^*=\min\{\,x^2\ :\ x\ge 1\,\}=1.$$

Lo que se afirma es que, para cualquier $\lambda\ge 0$, se cumple $g(\lambda)\le p^*$. En palabras: ningún [punto factible](Optimizacion_Definiciones.md#d09) puede dar un valor de $x^2$ menor que $g(\lambda)$. Por ejemplo, $g(1)=0{,}75$ garantiza que el mínimo del problema con restricción no puede bajar de $0{,}75$.

**La demostración.**

$$g(\lambda)\ \le\ L(1,\lambda)\ =\ 1\ =\ p^*.$$

- La desigualdad vale porque $g(\lambda)$ es el valor más bajo de $L$, y $x=1$ es uno de los puntos donde se evalúa $L$.
- La primera igualdad viene del paso 3: todas las $L$ pasan por $(1,1)$.

Dicho con el dibujo: el punto más bajo de una curva no puede estar más arriba que un punto por el que la curva pasa. Por eso $g(\lambda)\le p^*$ para **cualquier** $\lambda\ge 0$, y se obtuvo sin resolver el problema con restricción.

En este ejemplo ya se sabe que $p^*=1$, así que la cota no es necesaria para encontrar el minimizador, pero permite entender cómo se construye un certificado. Lo valioso aparece en problemas donde no se conoce $p^*$: ahí $g(\lambda)$ da un piso garantizado para el mínimo, y se calcula minimizando $L$ sin ninguna restricción.

<img src="figures/fig13_dual_cuatro_valores_de_lambda.png" alt="Cuatro valores de λ" width="900">

*Figura 64. Un panel por cada $\lambda=0,1,2,4$. En cada uno: la parábola $L$, la línea punteada $p^*=1$, el círculo en $(1,1)$ por donde pasan todas, y el punto más bajo de $L$ con un trazo vertical hasta $p^*$, que es lo que le falta a la cota. $\lambda=0$: mínimo en $x=0$ (fuera), $g=0$. $\lambda=1$: mínimo en $x=0{,}5$ (fuera), $g=0{,}75$. $\lambda=2$: mínimo justo en $x^*=1$, $g=1$. $\lambda=4$: mínimo en $x=2$ (dentro), $g=0$.*

---

#### 7.13.8. Paso 6: buscar el mejor multiplicador

Cada $\lambda$ da una cota, y la mejor es la más alta:

| $\lambda$ | Punto más bajo de $L$ | ¿Factible? | Cota $g(\lambda)$ |
|---|---|---|---|
| 0 | $x=0$ | no: sin multa, conviene salirse | 0 |
| 1 | $x=0{,}5$ | no: la multa es pequeña | 0,75 |
| 2 | $x=1$ | sí: justo en el óptimo | **1** |
| 4 | $x=2$ | sí: el premio por estar dentro es grande | 0 |

Con un $\lambda$ pequeño, al mínimo de $L$ le conviene salirse de la región, y la cota queda baja. Con $\lambda$ grande, el premio por estar dentro lo empuja demasiado adentro, y la cota también queda baja. El mejor valor está en el medio.

Buscar ese mejor valor es maximizar $g(\lambda)=\lambda-\frac{\lambda^2}{4}$. Derivando respecto a $\lambda$, obtenemos

$$g'(\lambda)=1-\frac{\lambda}{2},\qquad g''(\lambda)=-\frac12<0.$$

La primera derivada se anula en $\lambda=2$. Como la segunda derivada es negativa, el punto es el [máximo global](Optimizacion_Definiciones.md#d14) y $g(2)=1$. Este problema se llama **problema dual**, y su [valor óptimo](Optimizacion_Definiciones.md#d13) $d^*$. Aquí $d^*=1=p^*$: la mejor cota es exacta.

Con $\lambda=2$ el lagrangiano queda

$$L(x,2)=x^2+2(1-x)=(x-1)^2+1,$$

cuyo mínimo, sin ninguna restricción, está en $x=1$. Con el precio justo, el problema sin restricción tiene la misma solución que el problema con restricción: en este ejemplo, el multiplicador óptimo permite recuperar la solución primal mediante una minimización sin restricciones. No se trata de una propiedad automática para cualquier problema..

<img src="figures/fig14_dual_funcion_dual.png" alt="La función dual" width="550">

*Figura 65. La función dual $g(\lambda)=\lambda-\frac{\lambda^2}{4}$. Siempre queda por debajo de la línea $p^*=1$ y la toca solo en $\lambda=2$, que es la mejor cota: $d^*=g(2)=1=p^*$. Están marcados los valores $g(0)=0$, $g(1)=0{,}75$ y $g(4)=0$.*

---

### 7.14. Del ejemplo a la formulación general

En el [ejemplo anterior](#713-dualidad-lagrangiana-mediante-un-ejemplo-completo) hemos realizado dos operaciones distintas: primero hemos fijado $\lambda$ y minimizado respecto de $x$; después hemos buscado el multiplicador que hace máxima esa cota. Vamos a reproducir exactamente esa construcción con varias restricciones, sin suponer [convexidad](Optimizacion_Definiciones.md#d59).

<a id="ref-d76"></a>

**Definición (problema primal).** Llamamos primal al [problema original](#21-formulación-dominio-efectivo-y-factibilidad):

$$\begin{aligned}
\min_{x\in\mathbb R^n}\quad &f_0(x)\\
\text{s.a.}\quad &f_i(x)\leq0,\quad i=1,\ldots,m,\\
&h_j(x)=0,\quad j=1,\ldots,p.
\end{aligned}$$

Su [dominio común](Optimizacion_Definiciones.md#d08) y su conjunto factible son, respectivamente,

$$D=\bigcap_{i=0}^m\operatorname{dom} f_i\ \cap\ \bigcap_{j=1}^p\operatorname{dom} h_j,$$

$$M=\{x\in D:f_i(x)\leq0,\ h_j(x)=0\ \forall i,j\},\qquad p^*=\inf_{x\in M} f_0(x).$$

Aquí suponemos $D\ne\varnothing$ y que las funciones son reales en él. Es importante distinguir $D$ de $M$. Si aparece $\log x$, el dominio exige $x>0$ para poder evaluar la función. En cambio, una desigualdad explícita como $x\geq1$ restringe el conjunto factible, pero no el dominio de $x^2$. En nuestro ejemplo, $D=\mathbb R$ y $M=[1,\infty)$.

---

#### 7.14.1. Incorporar todas las restricciones: la lagrangiana

<a id="ref-d77"></a>

Para cada desigualdad introducimos un peso $\lambda_i$ y para cada igualdad un peso $\nu_j$. Sumamos todas sus contribuciones al objetivo original:

$$\boxed{L(x,\lambda,\nu)=f_0(x)+\sum_{i=1}^{m}\lambda_i f_i(x)+\sum_{j=1}^{p}\nu_j h_j(x).}$$

La función $L:D\times\mathbb R^m\times\mathbb R^p\to\mathbb R$ se denomina **función lagrangiana**. Su dominio es $D\times\mathbb R^m\times\mathbb R^p$; todavía no hemos impuesto el signo de los multiplicadores. Los vectores $\lambda$ y $\nu$ se llaman variables duales o vectores de multiplicadores de Lagrange.

Si escribimos $f(x)=(f_1(x),\ldots,f_m(x))^T$ y $h(x)=(h_1(x),\ldots,h_p(x))^T$, la misma expresión es

$$L(x,\lambda,\nu)=f_0(x)+\lambda^Tf(x)+\nu^Th(x).$$

¿Por qué exigimos $\lambda_i\geq0$ al construir cotas? Para un [punto factible](Optimizacion_Definiciones.md#d09), $f_i(x)\leq0$, de modo que $\lambda_i f_i(x)\leq0$. Si el peso fuese negativo, el producto podría ser positivo y se perdería la garantía de una cota inferior. Para las igualdades no hay ese problema: $h_j(x)=0$ en todos los puntos factibles, así que $\nu_j h_j(x)=0$ independientemente del signo de $\nu_j$.

Sumando las contribuciones,

$$\lambda^Tf(x)\leq0,\qquad \nu^Th(x)=0,$$

$$\boxed{L(x,\lambda,\nu)\leq f_0(x)\qquad\forall (x,\lambda,\nu)\in M\times\mathbb R_+^m\times\mathbb R^p.}$$

Esta desigualdad es la generalización de lo que vimos al dibujar $x^2+\lambda(1-x)$: en la zona factible, la [lagrangiana](Optimizacion_Definiciones.md#d77) nunca supera al objetivo.

---

#### 7.14.2. Eliminar la variable primal: la función dual

Para pasar de una función de $x$ a un número que acote el óptimo, fijamos los multiplicadores y buscamos el valor más bajo de la [lagrangiana](Optimizacion_Definiciones.md#d77) en todo $D$.

<a id="ref-d78"></a>

**Definición (función dual de Lagrange).**

$$\boxed{g(\lambda,\nu)=\inf_{x\in D}L(x,\lambda,\nu)=\inf_{x\in D}\left(f_0(x)+\sum_{i=1}^{m}\lambda_i f_i(x)+\sum_{j=1}^{p}\nu_j h_j(x)\right).}$$

Su [codominio](Optimizacion_Definiciones.md#d05) es $\mathbb R\cup\{-\infty\}$ y se define para $(\lambda,\nu)\in\mathbb R^m\times\mathbb R^p$. El requisito $\lambda\geq0$ se necesita para obtener cotas, no para escribir la función.

¿Por qué un [ínfimo](Optimizacion_Definiciones.md#d03) y no un mínimo? Puede ocurrir que el valor inferior no se alcance, o que la lagrangiana no esté acotada inferiormente. Por ejemplo, si $D=\mathbb R$ y $L(x)=ax+b$ con $a\ne0$, uno de los dos sentidos del eje permite hacer $L(x)$ arbitrariamente negativa. En ese caso $g=-\infty$: la cota es válida pero trivial. Si el ínfimo es finito pero no se alcanza, la definición sigue teniendo sentido.

**Teorema (cota inferior lagrangiana).** Para cualquier $\lambda\geq0$ y cualquier $\nu$, se cumple $g(\lambda,\nu)\leq p^*$.

*Demostración.* Sea $x\in M$. Como $M\subseteq D$, el ínfimo de $L$ sobre $D$ es menor o igual que su valor en ese punto. Combinándolo con la desigualdad anterior:

$$\underbrace{g(\lambda,\nu)}_{\text{ínfimo sobre }D}\leq\underbrace{L(x,\lambda,\nu)}_{\text{evaluada en }x\in M}\leq f_0(x).$$

Esta cadena es válida para **cada** punto de $M$. Así, $g(\lambda,\nu)$ es una cota inferior de todos los costes factibles. También es menor o igual que su ínfimo:

$$\boxed{g(\lambda,\nu)\leq\inf_{x\in M} f_0(x)=p^*.}$$

No hemos supuesto que exista un minimizador ni que el [primal](Optimizacion_Definiciones.md#d76) sea convexo. $\square$

---

### 7.15. Por qué el problema dual es convexo

Hasta aquí hemos obtenido cotas, pero falta entender qué propiedades tiene la función que queremos maximizar. [En el ejemplo](#713-dualidad-lagrangiana-mediante-un-ejemplo-completo), $g(\lambda)=\lambda-\lambda^2/4$ es una parábola [cóncava](Optimizacion_Definiciones.md#d60). No es una casualidad: la [concavidad](Optimizacion_Definiciones.md#d60) de $g$ no depende de la [convexidad](Optimizacion_Definiciones.md#d59) del [primal](Optimizacion_Definiciones.md#d76).

---

#### 7.15.1. Dos maneras de mirar la misma lagrangiana

- Si fijamos $\lambda$ en $L(x,\lambda)=x^2+\lambda(1-x)$, obtenemos una parábola en $x$. Su mínimo determina la altura $g(\lambda)$.
- Si fijamos $x$ y dejamos variar $\lambda$, obtenemos una recta en $\lambda$. Por ejemplo, $L(0,\lambda)=\lambda$, $L(1,\lambda)=1$ y $L(2,\lambda)=4-\lambda$.

Para cada $\lambda$, elegir el menor valor de todas esas rectas equivale a calcular la [función dual](Optimizacion_Definiciones.md#d78). La recta horizontal $L(1,\lambda)=1$ recuerda visualmente por qué nunca podemos superar $p^*=1$. Las rectas correspondientes a otros valores de $x$ hacen descender la envolvente allí donde la cota no es exacta.

<img src="figures/61_dual_envolvente.svg" alt="Envolvente inferior de las rectas lagrangianas" width="550">

*Figura 66. La función dual es la envolvente inferior de una familia de [funciones afines](Optimizacion_Definiciones.md#d12) de los multiplicadores. Las rectas dibujadas son una selección de esa familia; la envolvente exacta utiliza todos los $x\in D$.*

---

#### 7.15.2. Demostración general de concavidad

Agrupemos los multiplicadores en $z=(\lambda,\nu)$. Para cada $x$ fijo, la [lagrangiana](Optimizacion_Definiciones.md#d77) es afín en $z$; por tanto, si $\theta\in(0,1)$,

$$L(x,\theta z_1+(1-\theta)z_2)=\theta L(x,z_1)+(1-\theta)L(x,z_2).$$

Además, $L(x,z_i)\geq g(z_i)$ para todo $x\in D$, pues $g(z_i)$ es el [ínfimo](Optimizacion_Definiciones.md#d03) de $L(\cdot,z_i)$. Multiplicando por los coeficientes no negativos y sumando,

$$\theta L(x,z_1)+(1-\theta)L(x,z_2)\geq\theta g(z_1)+(1-\theta)g(z_2).$$

La parte derecha no depende de $x$. Podemos tomar el ínfimo sobre $x\in D$ y conservar la desigualdad:

$$\begin{aligned}
g(\theta z_1+(1-\theta)z_2)&=\inf_{x\in D}[\theta L(x,z_1)+(1-\theta)L(x,z_2)]\\
&\geq\theta g(z_1)+(1-\theta)g(z_2).
\end{aligned}$$

Esta es precisamente la definición de [concavidad](Optimizacion_Definiciones.md#d60) (para $\theta=0,1$ se obtiene la igualdad). Por ello $g$ siempre es cóncava, aun cuando el [problema primal](Optimizacion_Definiciones.md#d76) no sea convexo. $\square$

---

### 7.16. Problema dual, brecha de dualidad y certificados de optimalidad

Volvamos a la pregunta inicial. Si cada multiplicador nos proporciona una [cota inferior](#7142-eliminar-la-variable-primal-la-función-dual), queremos la más alta de todas. [En el ejemplo](#713-dualidad-lagrangiana-mediante-un-ejemplo-completo), $\lambda=2$ hacía que la cota alcanzase 1; ahora definimos esa búsqueda en general.

<a id="ref-d79"></a>

**Definición (problema dual de Lagrange).**

$$\boxed{d^*=\sup_{\lambda\geq0,\ \nu\in\mathbb R^p}g(\lambda,\nu).}$$

Un punto es **dual factible** si $\lambda\geq0$ y $g(\lambda,\nu)>-\infty$. La segunda condición equivale a pertenecer a

$$\operatorname{dom}(-g)=\{(\lambda,\nu):g(\lambda,\nu)>-\infty\}.$$

Este dominio es convexo por la [concavidad](Optimizacion_Definiciones.md#d60) de $g$. Su intersección con el [conjunto convexo](Optimizacion_Definiciones.md#d58) $\mathbb R_+^m\times\mathbb R^p$ de multiplicadores admisibles también es convexa. Así, el [problema dual](Optimizacion_Definiciones.md#d79) maximiza una función cóncava sobre un conjunto convexo, incluso si el [primal](Optimizacion_Definiciones.md#d76) es no convexo. Que el dual sea convexo no implica que calcular $g$ sea fácil: cada evaluación exige resolver o caracterizar un [ínfimo](Optimizacion_Definiciones.md#d03) respecto de $x$.

<a id="ref-d80"></a>

Como todas las cotas duales son menores o iguales que $p^*$, su [supremo](Optimizacion_Definiciones.md#d03) también lo es:

$$\boxed{d^*\leq p^*.}$$

Este resultado se llama **dualidad débil** y siempre se cumple. Si $d^*=p^*$, hablamos de **dualidad fuerte**. Para garantizar la igualdad hacen falta condiciones adicionales: la [convexidad](Optimizacion_Definiciones.md#d59) sola no basta en general. Tampoco se debe confundir igualdad de [valores óptimos](Optimizacion_Definiciones.md#d13) con existencia de multiplicadores óptimos que alcancen el supremo.

Si ambos valores son finitos, $p^*-d^*\geq0$ es la brecha de dualidad óptima. En la práctica, no necesitamos conocer ninguno de ellos para acotar la calidad de un candidato. Para cualquier $x\in M$ y cualquier punto dual factible,

$$\boxed{g(\lambda,\nu)\leq d^*\leq p^*\leq f_0(x).}$$

<img src="figures/67_brecha_dual.svg" alt="Orden de la cota dual, los dos valores óptimos y el coste primal" width="650">

*Figura K0. La distancia $p^*-d^*$ es la brecha óptima; la distancia $f_0(x)-g(\lambda,\nu)$ es la brecha de un par factible. La segunda incluye también el error respecto de cada óptimo y puede calcularse sin conocer $p^*$ ni $d^*$. El orden es esquemático: algunos o todos los puntos pueden coincidir.*

Por ejemplo, si obtenemos $g(\lambda,\nu)=0.99$ y un [punto factible](Optimizacion_Definiciones.md#d09) de coste $1.02$, sabemos que $p^*\in[0.99,1.02]$. El coste del candidato se aparta como máximo $0.03$ del óptimo:

$$0\leq f_0(x)-p^*\leq f_0(x)-g(\lambda,\nu).$$

Si la diferencia es cero, los dos puntos son óptimos para sus respectivos problemas. Esa es la utilidad del certificado: no depende de haber probado todos los candidatos posibles.

| Objeto | Formulación general | En el ejemplo $\min x^2$, $x\geq1$ |
|---|---|---|
| Problema primal | Minimizar $f_0$ sobre $M$ | $x^*=1$, $p^*=1$ |
| [Lagrangiana](Optimizacion_Definiciones.md#d77) | $L=f_0+\lambda^Tf+\nu^Th$ | $L=x^2+\lambda(1-x)$ |
| Multiplicadores | $\lambda\geq0$, $\nu$ libre para construir cotas | Solo $\lambda\geq0$ |
| [Función dual](Optimizacion_Definiciones.md#d78) | $g=\inf_{x\in D}L$ | $g(\lambda)=\lambda-\lambda^2/4$ |
| [Dualidad débil](Optimizacion_Definiciones.md#d80) | $g\leq d^*\leq p^*$ | $g(\lambda)\leq1$ |
| Problema dual | $d^*=\sup_{\lambda\geq0,\nu}g$ | $\lambda^*=2$, $d^*=1$ |
| Dualidad fuerte | $d^*=p^*$ | $d^*=p^*=1$ |

---

#### 7.16.1. Qué condiciones aparecen cuando las dos cotas coinciden

Supongamos que tenemos un [óptimo primal](Optimizacion_Definiciones.md#d76) $x^*$ y un óptimo dual $(\lambda^*,\nu^*)$ que alcanzan el mismo valor finito. Entonces la cadena

$$g(\lambda^*,\nu^*)\leq L(x^*,\lambda^*,\nu^*)\leq f_0(x^*)$$

ha de ser una cadena de igualdades. La primera implica que $x^*$ minimiza la [lagrangiana](Optimizacion_Definiciones.md#d77) sobre $D$. La segunda implica

$$\sum_i\lambda_i^*f_i(x^*)=0,$$

pues $h_j(x^*)=0$. Como cada sumando es no positivo, ninguno puede ser estrictamente negativo. Por tanto,

$$\boxed{\lambda_i^* f_i(x^*)=0\quad\forall i.}$$

Esta propiedad se llama **holgura complementaria**: si una [restricción es inactiva](#73-restricciones-activas-inactivas-y-redundantes) ($f_i(x^*)<0$), su multiplicador debe valer cero; si su multiplicador es positivo, la restricción debe ser activa. Una [restricción activa](Optimizacion_Definiciones.md#d67) también puede tener multiplicador cero.

Si además $L$ es diferenciable en $x$ y $x^*$ es interior a $D$, la minimización de $L$ exige $\nabla_x L(x^*,\lambda^*,\nu^*)=0$. Junto con las factibilidades primal y dual y la holgura complementaria, esta [estacionariedad](#261-herramientas-de-cálculo-para-estudiar-la-optimalidad) forma las condiciones de Karush–Kuhn–Tucker (KKT). No son una garantía general de optimalidad global en problemas no convexos; en un [problema convexo](Optimizacion_Definiciones.md#d70) diferenciable son suficientes, y su necesidad requiere las hipótesis apropiadas de regularidad.

En el ejemplo de la parábola, podemos comprobarlas directamente: $1-x^*=0$, $\lambda^*=2\geq0$, $2x^*-\lambda^*=0$ y $\lambda^*(1-x^*)=0$.

---

#### 7.16.2. Dualidad fuerte: la condición de Slater y el interior relativo

*Fuente de la ampliación de los apartados 7.16.2–7.16.5 y 7.18: clase del 09/12/2026, `13_ConvexOpt_09122026.pdf`, diapositivas 3–16. Se añaden explicaciones y ejemplos breves para conectar los resultados con la teoría anterior.*

La [dualidad débil](Optimizacion_Definiciones.md#d80) nos permite construir cotas, pero no promete que la mejor de ellas alcance el valor [primal](Optimizacion_Definiciones.md#d76). ¿Cuándo podemos garantizar que la distancia entre ambos valores desaparece? La condición de Slater proporciona una respuesta para [problemas convexos](Optimizacion_Definiciones.md#d70).

Antes de enunciarla, conviene precisar qué significa estar en el interior de un conjunto. El **interior ordinario** de $D\subseteq\mathbb R^n$ contiene los puntos alrededor de los cuales cabe una [bola abierta](Optimizacion_Definiciones.md#d02) completa de $\mathbb R^n$ dentro de $D$. Si $D$ está contenido en una recta o en un plano de dimensión menor que $n$, este interior puede ser vacío aunque el conjunto tenga puntos alejados de sus extremos.

<a id="ref-d81"></a>

**Definición (interior relativo).** Denotamos por $\operatorname{aff}D$ la envolvente afín de $D$, es decir, el menor subespacio afín que contiene a $D$. El interior relativo es

$$\operatorname{relint}D=\{x\in D:\exists\varepsilon>0,\ B_\varepsilon(x)\cap\operatorname{aff}D\subseteq D\}.$$

Por ejemplo, el segmento $D=\{(t,0):0\leq t\leq 1\}$ tiene interior ordinario vacío en $\mathbb R^2$, pero $\operatorname{relint}D=\{(t,0):0<t<1\}$. La bola solo necesita caber dentro de la recta que contiene el segmento, al restringirla a esa recta. Si $D$ tiene dimensión completa, su [interior relativo](Optimizacion_Definiciones.md#d81) coincide con su interior ordinario.

<a id="ref-d82"></a>

**Teorema (condición de Slater).** Consideremos un [problema convexo en forma estándar](Optimizacion_Definiciones.md#d70), con objetivo y desigualdades convexas e [igualdades afines](Optimizacion_Definiciones.md#d12) $Ax=b$. Si existe un punto $\bar x\in\operatorname{relint}D$ tal que

$$\boxed{f_i(\bar x)<0\quad (i=1,\ldots,m),\qquad A\bar x=b,}$$

entonces hay dualidad fuerte: $d^*=p^*$. Si además $p^*$ es finito, el [supremo](Optimizacion_Definiciones.md#d03) dual se alcanza en algún par de multiplicadores $(\lambda^*,\nu^*)$.

La idea es que existe un punto **estrictamente factible respecto de todas las desigualdades**: cumple las igualdades exactamente y todavía dispone de margen en cada desigualdad. No se exige que ese punto sea óptimo. En nuestro ejemplo $\min x^2$ con $x\geq1$, el punto $\bar x=2$ satisface $1-\bar x=-1<0$ y pertenece a $D=\mathbb R$. Por eso [Slater](Optimizacion_Definiciones.md#d82) garantiza la dualidad fuerte que antes verificamos calculando $g$ explícitamente. En cambio, el óptimo $x^*=1$ está en la frontera: no hay contradicción, porque Slater solo exige la existencia de **algún** punto estrictamente factible.

Es importante separar tres afirmaciones: igualdad de [valores óptimos](Optimizacion_Definiciones.md#d13), existencia de un óptimo dual y existencia de un óptimo primal. El teorema garantiza las dos primeras bajo las hipótesis indicadas, pero no afirma por sí solo que el ínfimo primal se alcance. Además, Slater es una condición **suficiente, no necesaria**: si no encontramos un punto estrictamente factible, no podemos concluir que exista una brecha positiva. Puede seguir habiendo dualidad fuerte.

---

#### 7.16.3. Caracterización max-min y punto de silla de la lagrangiana

Hasta ahora hemos construido el dual minimizando primero en $x$ y maximizando después en los multiplicadores. ¿Qué ocurre si invertimos esas dos operaciones? Esta pregunta conecta el [problema primal](Optimizacion_Definiciones.md#d76) y el dual de una forma especialmente directa.

Para simplificar, como en la clase, consideremos solo desigualdades $f_i(x)\leq0$, de modo que $L(x,\lambda)=f_0(x)+\lambda^Tf(x)$. Fijamos ahora un punto $x\in D$ y dejamos variar $\lambda\geq0$.

- Si $x$ es factible, todos los productos $\lambda_i f_i(x)$ son no positivos. El mayor valor posible se obtiene, por ejemplo, con $\lambda=0$: vale $f_0(x)$.
- Si $x$ no es factible, existe algún índice $i$ con $f_i(x)>0$. Podemos hacer crecer $\lambda_i$ indefinidamente, manteniendo los demás multiplicadores en cero. Entonces $L(x,\lambda)$ crece hasta $+\infty$.

Por tanto,

$$\sup_{\lambda\geq0}L(x,\lambda)=\begin{cases}f_0(x),&x\in M,\\+\infty,&x\in D\setminus M.\end{cases}$$

Maximizar en los multiplicadores para un $x$ fijo tiene el efecto de recuperar las restricciones originales: una decisión no factible adquiere coste infinito. Si a continuación minimizamos respecto de $x$ sobre todo $D$, únicamente compiten las decisiones factibles. Así recuperamos el problema primal. Si, por el contrario, primero minimizamos respecto de $x$, obtenemos la [función dual](Optimizacion_Definiciones.md#d78) y buscamos su mayor valor. Las dos expresiones son

$$\boxed{\underbrace{\sup_{\lambda\geq0}\inf_{x\in D}L(x,\lambda)}_{d^*}\ \leq\ \underbrace{\inf_{x\in D}\sup_{\lambda\geq0}L(x,\lambda)}_{p^*}.}$$

No se puede intercambiar libremente el orden de las operaciones. Para cada $x$ y cada $\lambda$, el [ínfimo](Optimizacion_Definiciones.md#d03) en la primera expresión es menor o igual que $L(x,\lambda)$, y este es menor o igual que el supremo en la segunda expresión. Tomando el supremo del extremo izquierdo y luego el ínfimo del derecho se obtiene la desigualdad anterior. Es otra manera de expresar la [dualidad débil](Optimizacion_Definiciones.md#d80); si hay dualidad fuerte, ambos órdenes dan el mismo valor.

<a id="ref-d83"></a>

**Punto de silla primal-dual.** Supongamos que los óptimos primal y dual se alcanzan y hay dualidad fuerte. Entonces, para todo $x\in D$ y todo $\lambda\geq0$,

$$\boxed{L(x^*,\lambda)\leq L(x^*,\lambda^*)\leq L(x,\lambda^*).}$$

La primera desigualdad se debe a que $x^*$ es factible y $L(x^*,\lambda^*)=f_0(x^*)$. La segunda se debe a que $x^*$ minimiza $L(\cdot,\lambda^*)$, como demostramos en el [apartado 7.16.1](#7161-qué-condiciones-aparecen-cuando-las-dos-cotas-coinciden).

El sentido de las desigualdades es fundamental: **minimizamos en las variables primales, pero maximizamos en las duales**. No estamos buscando un mínimo conjunto de $L(x,\lambda)$. En la parábola con $x\geq1$, para $\lambda^*=2$ tenemos $L(x,2)=(x-1)^2+1\geq1$, mientras que al fijar $x^*=1$ se obtiene $L(1,\lambda)=1$ para cualquier $\lambda\geq0$. Por tanto $(1,2)$ cumple las desigualdades de silla, aunque la dirección dual sea plana en ese punto.

Esta distinción será útil cuando utilicemos [Newton](Optimizacion_Definiciones.md#d41) con multiplicadores: resolver las ecuaciones de estacionariedad de una [lagrangiana](Optimizacion_Definiciones.md#d77) no equivale a minimizarla respecto de todas sus variables, a diferencia del problema de [Newton sin restricciones](#311-newton-multidimensional-dos-interpretaciones).

---

#### 7.16.4. Las cuatro condiciones de Karush-Kuhn-Tucker (KKT)

La [caracterización mediante la lagrangiana](#7161-qué-condiciones-aparecen-cuando-las-dos-cotas-coinciden) proporciona dos condiciones que no estaban explícitas en el problema original: la estacionariedad y la holgura complementaria. Al añadir las restricciones del [primal](Optimizacion_Definiciones.md#d76) y el signo de los multiplicadores, obtenemos un sistema que permite buscar candidatos a óptimo sin conocer de antemano ni $p^*$ ni $d^*$.

<a id="ref-d84"></a>

Usaremos la misma convención de signos de todo este capítulo: minimizamos $f_0$, las desigualdades son $f_i\leq0$ y sumamos $\lambda_i f_i$ a $L$. Para funciones diferenciables y un punto $x^*$ interior al [dominio común](Optimizacion_Definiciones.md#d08) $D$, las condiciones se escriben:

| Condición | Expresión | Interpretación |
|---|---|---|
| [Factibilidad primal](Optimizacion_Definiciones.md#d09) | $f_i(x^*)\leq0,\ h_j(x^*)=0$ | La decisión satisface el problema original. |
| [Factibilidad dual](Optimizacion_Definiciones.md#d79) (signo) | $\lambda_i^*\geq0$, $\nu_j^*\in\mathbb R$ | Los multiplicadores de desigualdad no pueden ser negativos; los de igualdad son libres. |
| Holgura complementaria | $\lambda_i^* f_i(x^*)=0$ | Las restricciones que tienen margen no contribuyen a la estacionariedad. |
| Estacionariedad | $\nabla_x L(x^*,\lambda^*,\nu^*)=0$ | El objetivo y las restricciones ponderadas equilibran sus [gradientes](Optimizacion_Definiciones.md#d16). |

Expandiendo la última ecuación, obtenemos

$$\boxed{\nabla f_0(x^*)+\sum_{i=1}^m\lambda_i^*\nabla f_i(x^*)+\sum_{j=1}^p\nu_j^*\nabla h_j(x^*)=0.}$$

En ausencia de restricciones, desaparecen las dos sumas y recuperamos la condición habitual $\nabla f_0(x^*)=0$. En presencia de restricciones, en cambio, el gradiente de $f_0$ no tiene por qué anularse. Puede estar compensado por los gradientes de las restricciones: es la versión algebraica de lo que vimos en la [condición de primer orden con conjunto factible convexo](#761-condición-de-primer-orden-en-presencia-de-restricciones). Que $x^*$ sea interior a $D$ **no** significa que sea interior a $M$: puede estar sobre la frontera de una desigualdad explícita. Si hay una frontera del propio dominio en el óptimo, la fórmula de estacionariedad tal como está escrita puede requerir una condición más general; aquí seguimos la hipótesis de las diapositivas.

**Cómo interpretar la [holgura complementaria](Optimizacion_Definiciones.md#d84).** Si introducimos la holgura $s_i=-f_i(x^*)\geq0$, la condición es $\lambda_i^*s_i=0$. Hay dos posibilidades: o sobra margen ($s_i>0$), en cuyo caso $\lambda_i^*=0$, o la restricción se cumple con igualdad ($s_i=0$), en cuyo caso el producto es cero para cualquier $\lambda_i^*\geq0$. Por tanto, si $\lambda_i^*>0$, la restricción es necesariamente activa; la implicación inversa es falsa. Como ejemplo ilustrativo adicional, en $\min x^2$ sujeto a $x\geq0$, el óptimo $x^*=0$ tiene activa la restricción $-x\leq0$, pero la estacionariedad $2x-\lambda=0$ exige $\lambda^*=0$.

**¿Cuándo podemos concluir que un punto KKT es un óptimo?** No hay una única respuesta para todos los problemas.

| Tipo de problema diferenciable | Papel de KKT |
|---|---|
| Convexo, con [Slater](Optimizacion_Definiciones.md#d82) | Necesarias y suficientes (para óptimos interiores a $D$). Todo óptimo admite multiplicadores adecuados y cualquier punto KKT es globalmente óptimo. |
| Convexo, sin Slater | Suficientes, pero pueden no ser necesarias. |
| No convexo | Necesarias en [mínimos locales](Optimizacion_Definiciones.md#d14) bajo condiciones de regularidad adecuadas; en general no son suficientes, ni siquiera para garantizar un mínimo local. |

La necesidad en el primer caso se deduce encadenando Slater ([dualidad fuerte](Optimizacion_Definiciones.md#d80) y existencia de multiplicadores si el valor es finito) con la deducción del [apartado 7.16.1](#7161-qué-condiciones-aparecen-cuando-las-dos-cotas-coinciden). Para comprender la suficiencia, en cambio, no hace falta Slater: si el primal es convexo y $\lambda^*\geq0$, entonces $L(\cdot,\lambda^*,\nu^*)$ es convexa, pues suma [funciones convexas](Optimizacion_Definiciones.md#d59) con pesos no negativos y [funciones afines](Optimizacion_Definiciones.md#d12) de las igualdades. La estacionariedad implica que $x^*$ es un mínimo global de esa función. Por tanto,

$$g(\lambda^*,\nu^*)=L(x^*,\lambda^*,\nu^*)=f_0(x^*),$$

con la última igualdad debida a factibilidad primal y holgura complementaria. Las cotas coinciden y ya hemos demostrado que $x^*$ es óptimo global y que los multiplicadores también son óptimos para el dual. En un primal no convexo, la [lagrangiana](Optimizacion_Definiciones.md#d77) respecto de $x$ puede no ser convexa, por lo que la estacionariedad no garantiza ese mínimo global. Esta es precisamente la parte del razonamiento que deja de funcionar.

---

#### 7.16.5. Ejemplo completo: resolver KKT con dos restricciones

Retomemos la [parábola de 7.13](#713-dualidad-lagrangiana-mediante-un-ejemplo-completo), pero añadamos la cota superior que aparece en las diapositivas del 9 de diciembre:

$$\min_{x\in\mathbb R}x^2\quad\text{s.a.}\quad 1\leq x\leq2.$$

El dominio $D=\mathbb R$ no cambia, pero ahora el [conjunto factible](Optimizacion_Definiciones.md#d08) es $M=[1,2]$. Es un [problema convexo](Optimizacion_Definiciones.md#d70) porque $x^2$ es convexa y las dos desigualdades son afines. Además, $\bar x=1.5$ cumple las dos estrictamente, de modo que [Slater](Optimizacion_Definiciones.md#d82) se satisface.

Escribimos las dos restricciones con la convención $\leq0$:

$$f_1(x)=1-x\leq0,\qquad f_2(x)=x-2\leq0.$$

Construimos la [lagrangiana](Optimizacion_Definiciones.md#d77) con un multiplicador por desigualdad:

$$L(x,\lambda_1,\lambda_2)=x^2+\lambda_1(1-x)+\lambda_2(x-2).$$

Las cuatro [condiciones KKT](Optimizacion_Definiciones.md#d84) son

$$\begin{aligned}
1-x&\leq0,\quad x-2\leq0,\\
\lambda_1&\geq0,\quad\lambda_2\geq0,\\
\lambda_1(1-x)&=0,\quad\lambda_2(x-2)=0,\\
2x-\lambda_1+\lambda_2&=0.
\end{aligned}$$

Tenemos tres incógnitas ($x,\lambda_1,\lambda_2$) y un sistema de ecuaciones y desigualdades. La clave para resolverlo a mano es que la holgura complementaria nos permite eliminar multiplicadores al identificar qué restricciones están inactivas. No necesitamos conocer de antemano cuáles son las activas: analizamos los casos posibles.

<img src="figures/66_kkt_intervalo.svg" alt="Parábola y tres casos de actividad en el intervalo factible" width="550">

*Figura K1. El segmento factible $[1,2]$ tiene dos extremos y un interior. En cada caso cambia qué multiplicador puede ser distinto de cero; solo en el extremo izquierdo todas las condiciones KKT son compatibles.*

**Caso 1: $x=1$.** La restricción inferior está activa y la superior es inactiva, pues $x-2=-1$. La holgura complementaria obliga a $\lambda_2=0$. Sustituyendo en la estacionariedad, $2-\lambda_1=0$, por lo que $\lambda_1=2$. Ambos multiplicadores cumplen el signo requerido: este caso es válido.

**Caso 2: $1<x<2$.** Ambas restricciones son inactivas, por lo que $\lambda_1=\lambda_2=0$. La estacionariedad se reduce a $2x=0$, es decir, $x=0$. Pero no pertenece al intervalo factible: descartamos el caso.

**Caso 3: $x=2$.** La restricción inferior es inactiva, por lo que $\lambda_1=0$. La estacionariedad exige $4+\lambda_2=0$, o $\lambda_2=-4$. Este valor viola la [factibilidad dual](Optimizacion_Definiciones.md#d79), así que también descartamos el caso. Aunque $x=2$ sea factible y una restricción esté activa, no puede ser el mínimo.

El único punto que satisface las cuatro condiciones es

$$\boxed{x^*=1,\qquad \lambda_1^*=2,\qquad\lambda_2^*=0.}$$

Por [convexidad](Optimizacion_Definiciones.md#d59), sabemos que es el [mínimo global](Optimizacion_Definiciones.md#d14). La cota superior añadida está inactiva en el óptimo y no modifica la solución ni el multiplicador inferior del problema original. Verifiquemos además el resultado recuperando la [función dual](Optimizacion_Definiciones.md#d78), como en 7.13. Para multiplicadores fijos,

$$L(x,\lambda_1,\lambda_2)=x^2-(\lambda_1-\lambda_2)x+\lambda_1-2\lambda_2.$$

Minimizar esta parábola en todo $D=\mathbb R$ exige $2x-\lambda_1+\lambda_2=0$. Como su segunda derivada es $2>0$, el mínimo se alcanza en $x(\lambda)=(\lambda_1-\lambda_2)/2$. Sustituyendo,

$$\boxed{g(\lambda_1,\lambda_2)=\lambda_1-2\lambda_2-\frac{(\lambda_1-\lambda_2)^2}{4}.}$$

En los multiplicadores hallados, $g(2,0)=2-4/4=1$. Y el punto [primal](Optimizacion_Definiciones.md#d76) factible tiene coste $f_0(1)=1$. La cadena de cotas queda

$$1=g(2,0)\leq d^*\leq p^*\leq f_0(1)=1.$$

Por tanto $d^*=p^*=1$, la brecha óptima es cero y contamos con un certificado de optimalidad explícito. Hemos llegado al mismo resultado por dos caminos conectados: resolver KKT y verificar que la mejor cota dual coincide con el coste primal.

---

### 7.17. Volver al simplex: el dual de un programa lineal, paso a paso

El [ejemplo lineal de las secciones anteriores](#771-un-ejemplo-que-seguiremos-hasta-resolverlo) es

$$\max\ Z=3x+2y\quad\text{s.a.}\quad x+y\le 4,\quad x\le 3,\quad y\le 3,\quad x,y\ge 0,$$

con óptimo $C=(3,1)$ y $Z^*=11$. Ahora podemos reinterpretar el [certificado que obtuvimos antes](#712-de-los-métodos-de-optimización-a-la-dualidad-cómo-certificar-una-solución): se puede demostrar que 11 es el máximo sin recorrer [vértices](Optimizacion_Definiciones.md#d73), combinando restricciones con pesos $\ge 0$. Esos pesos hacen el mismo papel que el multiplicador $\lambda$ del [ejemplo de una variable](#713-dualidad-lagrangiana-mediante-un-ejemplo-completo).

Aquí el problema es de maximizar, así que lo que se busca es una **cota superior** de $Z$. Es la misma idea con el signo cambiado: maximizar $Z$ es minimizar $-Z$, y una cota superior de $Z$ es una cota inferior de $-Z$.

**Qué se busca.** Una desigualdad $3x+2y\le(\text{un número})$ que valga en todos los [puntos factibles](Optimizacion_Definiciones.md#d09). Lo único que se sabe de esos puntos son las restricciones, y ninguna tiene $3x+2y$ a la izquierda. Pero se puede armar $3x+2y$ con sus lados izquierdos:

$$3x+2y=2\,(x+y)+1\cdot x.$$

**Por qué se suman las restricciones.** Si $a\le b$ y $c\le d$, entonces $a+c\le b+d$: sumar desigualdades del mismo sentido da otra desigualdad válida. Los lados izquierdos se suman para reconstruir $3x+2y$, y los derechos dan el número:

$$\underbrace{2(x+y)}_{\le\,8}+\underbrace{x}_{\le\,3}\ \le\ 11.$$

Toda la región cumple $Z\le 11$, y $C$ alcanza ese valor, así que $C$ es óptimo.

**Por qué se multiplica.** Multiplicar los dos lados de una desigualdad por un número $\ge 0$ la mantiene: de $x+y\le 4$ sale $2(x+y)\le 8$. Multiplicar por un número negativo la daría vuelta, por eso los pesos tienen que ser $\ge 0$. Multiplicar sirve para elegir cuánto se usa de cada restricción, de modo que al sumar los coeficientes salgan justo 3 y 2. Multiplicar por 1 es usar la restricción tal cual, y por 0 es no usarla.

**Por qué justo 2 y 1.** Con pesos $\lambda_1,\lambda_2,\lambda_3\ge 0$ para las tres restricciones, la suma de lados izquierdos es

$$\lambda_1(x+y)+\lambda_2x+\lambda_3y=(\lambda_1+\lambda_2)\,x+(\lambda_1+\lambda_3)\,y.$$

Para que sea $3x+2y$ hace falta $\lambda_1+\lambda_2=3$ y $\lambda_1+\lambda_3=2$. Son dos ecuaciones con tres incógnitas. Despejando $\lambda_2=3-\lambda_1$ y $\lambda_3=2-\lambda_1$, la no negatividad exige $0\leq\lambda_1\leq2$. Cada valor de ese intervalo da una cota $4\lambda_1+3\lambda_2+3\lambda_3=15-2\lambda_1$:

| Pesos $(\lambda_1,\lambda_2,\lambda_3)$ | Cota |
|---|---|
| $(2,1,0)$ | $Z\le 11$ |
| $(1,2,1)$ | $Z\le 13$ |
| $(0,3,2)$ | $Z\le 15$ |

Todas son válidas, e interesa la más chica. Para encontrarla sin probar, se mira cada restricción en el candidato a óptimo $C=(3,1)$:

- $x+y=4$: se cumple con igualdad, sin margen;
- $x=3$: se cumple con igualdad, sin margen;
- $y=1<3$: sobra un margen de 2.

Si a $y\le 3$ se le da peso $\lambda_3>0$, ese margen entra en la suma y la cota queda $2\lambda_3$ por encima de 11 (con $\lambda_3=1$ la cota es 13; con $\lambda_3=2$, 15). Por lo tanto conviene $\lambda_3=0$, y entonces $\lambda_1=2$ y $\lambda_2=1$.

El cálculo ilustra la [holgura complementaria](Optimizacion_Definiciones.md#d84) deducida antes: cuando la cota es exacta, una restricción con margen positivo tiene peso cero. Una [restricción activa](Optimizacion_Definiciones.md#d67) puede tener peso positivo o cero. Aquí las holguras son $s_1=4-x-y$, $s_2=3-x$, $s_3=3-y$ y la condición se escribe $\lambda_i s_i=0$.

**El [problema dual](Optimizacion_Definiciones.md#d79) del ejemplo lineal.** Con pesos más generales basta con que el coeficiente de $x$ sea al menos 3 y el de $y$ al menos 2, porque $x,y\ge 0$:

$$3x+2y\ \le\ (\lambda_1+\lambda_2)\,x+(\lambda_1+\lambda_3)\,y\ \le\ 4\lambda_1+3\lambda_2+3\lambda_3.$$

Buscar la mejor cota es entonces otro [problema de optimización](Optimizacion_Definiciones.md#d04), el problema dual:

$$\min\ 4\lambda_1+3\lambda_2+3\lambda_3\quad\text{s.a.}\quad \lambda_1+\lambda_2\ge 3,\quad \lambda_1+\lambda_3\ge 2,\quad \lambda_1,\lambda_2,\lambda_3\ge 0.$$

Su mínimo vale 11 y se alcanza con $(2,1,0)$: la mejor cota coincide con el máximo, así que hay [dualidad fuerte](Optimizacion_Definiciones.md#d80). Si no se conoce el óptimo de antemano, encontrar los mejores pesos es resolver este problema.

<img src="figures/fig15_dual_cotas_ejemplo_lineal.png" alt="Cotas del ejemplo lineal para distintos pesos" width="330">

*Figura 67. La [región factible](Optimizacion_Definiciones.md#d08) del ejemplo lineal y las rectas $3x+2y=\text{cota}$ que dan tres combinaciones de pesos: $(0,3,2)$ da $Z\le 15$, $(3,0,0)$ da $Z\le 12$ y $(2,1,0)$ da $Z\le 11$. Toda la región queda debajo de cada recta. La de $(2,1,0)$ toca la región justo en $C=(3,1)$: es la mejor cota.*

**Lo que ya decía el símplex.** El símplex aplicado a este problema termina con

$$Z=11-2s_1-s_2,\qquad s_1=4-x-y,\quad s_2=3-x,$$

donde $s_1$ y $s_2$ son las holguras de $x+y\le 4$ y de $x\le 3$. Sustituyendo las holguras queda la identidad

$$3x+2y=11-2(4-x-y)-1\cdot(3-x),$$

que es exactamente la combinación con pesos 2, 1 y 0. Los pesos óptimos son los **opuestos** de los coeficientes de las holguras en esta expresión final de maximización: $\lambda_1=2$, $\lambda_2=1$, $\lambda_3=0$. El simplex proporciona así una solución [primal](Optimizacion_Definiciones.md#d76) y un certificado dual. En MATLAB, al minimizar $-Z$ mediante `linprog`, los multiplicadores de las tres desigualdades se devuelven en `lambda.ineqlin`.

<a id="ref-d85"></a>

**Precios sombra.** Los pesos óptimos miden la variación marginal del [valor óptimo](Optimizacion_Definiciones.md#d13) al aumentar el término independiente de una restricción. Mientras la misma base siga siendo óptima, el cambio del valor es el multiplicador por el cambio del término independiente. En este ejemplo podemos comprobarlo aumentando una unidad cada vez:

- si $x+y\le 4$ pasa a $x+y\le 5$, el máximo sube 2 y llega a 13, en $(3,2)$;
- si $x\le 3$ pasa a $x\le 4$, el máximo sube 1 y llega a 12, en $(4,0)$;
- aflojar $y\le 3$ no cambia el valor óptimo, porque el punto anterior continúa siendo factible y las otras dos restricciones siguen dando la cota 11.


Estos efectos no tienen por qué mantenerse para modificaciones arbitrariamente grandes: puede cambiar la base óptima y, con ella, el [precio sombra](Optimizacion_Definiciones.md#d85). Por ejemplo, relajar $x\leq3$ hasta $x\leq5$ no aumenta $Z$ en dos unidades, pues $x+y\leq4$ y $y\geq0$ impiden superar $x=4$.

---

#### 7.17.1. Recuperar el dual lineal a partir de la lagrangiana

Hemos construido las desigualdades duales combinando restricciones. Veamos por qué aparecen exactamente las mismas condiciones al usar la definición general de $g$. Escribimos la maximización como minimización de $-3x-2y$. Conservamos $x,y\geq0$ como dominio de minimización (equivalentemente, podemos incorporarlo mediante la indicadora del ortante) y añadimos las otras tres restricciones a la [lagrangiana](Optimizacion_Definiciones.md#d77):

$$\begin{aligned}
L(x,y,\lambda)&=-3x-2y+\lambda_1(x+y-4)+\lambda_2(x-3)+\lambda_3(y-3)\\
&=(\lambda_1+\lambda_2-3)x+(\lambda_1+\lambda_3-2)y\\
&\quad-4\lambda_1-3\lambda_2-3\lambda_3.
\end{aligned}$$

Para obtener $g(\lambda)$ fijamos $\lambda$ y minimizamos en $x,y\geq0$. Si el coeficiente de $x$ fuese negativo, podríamos enviar $x$ a $+\infty$ con $y=0$ y obtener $-\infty$. Lo mismo vale para el coeficiente de $y$. Si los dos coeficientes son no negativos, el [ínfimo](Optimizacion_Definiciones.md#d03) se alcanza en $(0,0)$ (no necesariamente de forma única) y vale el término constante. Por tanto,

$$g(\lambda)=\begin{cases}-4\lambda_1-3\lambda_2-3\lambda_3,&\lambda_1+\lambda_2\geq3,\ \lambda_1+\lambda_3\geq2,\\-\infty,&\text{en otro caso}.\end{cases}$$

Maximizar esta función con $\lambda\geq0$ equivale a minimizar $4\lambda_1+3\lambda_2+3\lambda_3$ con las mismas desigualdades: es exactamente el dual que encontramos por combinación de restricciones. Su valor en la convención de minimización del [primal](Optimizacion_Definiciones.md#d76) es $d^*=-11$; al volver a maximizar $Z$, el certificado se lee $Z\leq11$.

---

#### 7.17.2. Generalización a la forma estándar del simplex

Para el [primal](Optimizacion_Definiciones.md#d76) $\min c^Tx$ sujeto a $Ax=b$ y $x\geq0$, con $A\in\mathbb R^{m\times n}$, conservamos la no negatividad como dominio y dualizamos la igualdad. Elegimos el signo $b-Ax=0$ para que la expresión dual tenga su forma habitual. Si $y\in\mathbb R^m$ es el multiplicador libre de la igualdad,

$$L(x,y)=c^Tx+y^T(b-Ax)=b^Ty+(c-A^Ty)^Tx.$$

El [ínfimo](Optimizacion_Definiciones.md#d03) de $L$ sobre $x\geq0$ se obtiene con el mismo razonamiento por componentes: si alguna componente de $c-A^Ty$ es negativa, la correspondiente variable $x_j$ puede crecer sin límite y $g(y)=-\infty$. Si todas son no negativas, $x=0$ alcanza el mínimo $b^Ty$. Resulta

$$g(y)=\begin{cases}b^Ty,&A^Ty\leq c,\\-\infty,&\text{en otro caso}.\end{cases}$$

El dual es, por tanto,

$$\boxed{\begin{aligned}\max_{y\in\mathbb R^m}\quad &b^Ty\\\text{s.a.}\quad&A^Ty\leq c.\end{aligned}}$$

Esta deducción no presupone [dualidad fuerte](Optimizacion_Definiciones.md#d80). La cota puede verificarse directamente para todo $x$ primal factible y $y$ [dual factible](Optimizacion_Definiciones.md#d79):

$$b^Ty=(Ax)^Ty=x^TA^Ty\leq x^Tc=c^Tx,$$

porque $x\geq0$ y $A^Ty\leq c$. Si los valores coinciden, ambos son óptimos.

Esta formulación conecta con los [costes reducidos](Optimizacion_Definiciones.md#d75) del [apartado 7.10](#710-método-simplex-ejemplo-paso-a-paso-tableau-y-algoritmo-general). Para una base invertible $B$, el multiplicador asociado a la base satisface $B^Ty=c_B$. De ahí $y=B^{-T}c_B$, y los costes reducidos de las [variables no básicas](Optimizacion_Definiciones.md#d74) son $c_N-N^Ty$. Cuando son no negativos (en minimización), $A^Ty\leq c$ y el multiplicador es dual factible. En las variables básicas hay igualdad por construcción. Como la solución básica primal tiene $x_N=0$ y $Bx_B=b$,

$$c^Tx=c_B^Tx_B=y^TBx_B=y^Tb=b^Ty.$$

Así se entiende algebraicamente por qué el [criterio de parada](Optimizacion_Definiciones.md#d26) del simplex certifica optimalidad: produce dos soluciones factibles con el mismo valor. La dualidad no es un algoritmo desconectado del simplex, sino una manera de explicar su certificado y de extender la idea de las cotas a problemas más generales.


---

### 7.18. De KKT a los algoritmos de optimización con restricciones

El recorrido desde el [problema primal](Optimizacion_Definiciones.md#d76) hasta las [condiciones KKT](Optimizacion_Definiciones.md#d84) responde a tres preguntas distintas. Primero, qué debemos minimizar y qué decisiones son factibles. Segundo, cómo obtener una cota que permita certificar el [valor óptimo](Optimizacion_Definiciones.md#d13). Tercero, qué ecuaciones y desigualdades deben cumplir las variables primales y los multiplicadores en una solución.

En el [ejemplo escalar](#7165-ejemplo-completo-resolver-kkt-con-dos-restricciones) hemos podido resolver KKT a mano distinguiendo tres situaciones. Pero en un problema con muchas desigualdades, determinar cuáles están activas por enumeración puede requerir examinar un número muy grande de combinaciones. Necesitamos algoritmos que resuelvan numéricamente el sistema de optimalidad, en lugar de estudiar cada combinación por separado.

```text
Formulación primal (qué queremos optimizar)
                 ↓
Dualidad lagrangiana (cómo acotar el óptimo)
                 ↓
Condiciones KKT (cómo caracterizarlo)
                 ↓
Métodos de punto interior (cómo calcularlo)
                 ↓
CVX / MATLAB (cómo modelarlo y resolverlo)
```

La holgura complementaria $\lambda_i s_i=0$ será el punto de partida para introducir los métodos de punto interior: en la siguiente clase se estudiará cómo perturbar esa condición para construir un procedimiento numérico. Por ahora no hemos desarrollado todavía ese algoritmo ni la sintaxis de CVX; los dos quedan como continuación de esta clase del 9 de diciembre.

[↑ Volver al índice](#índice)

---

## 8. Problemas con restricciones: ejemplos

La teoría anterior permite pasar de una descripción verbal a un modelo, escoger un [solver](Optimizacion_Definiciones.md#d52) y, cuando es posible, certificar su resultado. Los dos problemas siguientes utilizan esa secuencia. El primero admite una [solución geométrica](#78-geometría-y-teorema-de-los-vértices); el segundo necesita una [representación matricial](#774-forma-matricial) y un [certificado algebraico](#716-problema-dual-brecha-de-dualidad-y-certificados-de-optimalidad).

---

### 8.1. Ejemplo resuelto: programación lineal en dos dimensiones

Resolveremos un problema bidimensional mediante tres herramientas que ya conocemos: [intersección de semiespacios](#721-intersección-cambios-afines-y-subniveles), [evaluación en vértices](#78-geometría-y-teorema-de-los-vértices) y [combinación de restricciones](#717-volver-al-simplex-el-dual-de-un-programa-lineal-paso-a-paso) para certificar el óptimo. Después lo formularemos para `linprog`.

$$\max 5x_1+4x_2\quad\text{s.a.}\quad x_1+x_2\le5,\quad 10x_1+6x_2\le45,\quad x_1,x_2\ge0.$$

Las dos fronteras oblicuas se cortan en $x_2=5-x_1$, $10x_1+6(5-x_1)=45$, de donde $x_1=15/4$, $x_2=5/4$. Los demás [vértices](Optimizacion_Definiciones.md#d73) están en los ejes.

| Vértice | Objetivo |
|---|---:|
| $(0,0)$ | 0 |
| $(9/2,0)$ | 22.5 |
| $(15/4,5/4)$ | 23.75 |
| $(0,5)$ | 20 |

Certificado independiente: $5x_1+4x_2=2.5(x_1+x_2)+0.25(10x_1+6x_2)\le12.5+11.25=23.75$; la intersección alcanza la cota.

**MATLAB.** `linprog(c,G,g,A,b,lb,ub)` resuelve $\min c^Tx$ sujeto a $Gx\le g$, $Ax=b$, y cotas inferiores y superiores `lb`, `ub`. Los argumentos vacíos omiten las restricciones correspondientes. Para maximizar se cambia el signo de $c$.

```matlab
c = [-5;-4]; G = [1 1;10 6]; g = [5;45];
[x,fval,flag,out] = linprog(c,G,g,[],[],zeros(2,1),[]);
Zmax = -fval;   % esperado: 23.75
```

<img src="figures/50_lp_ejercicio.svg" alt="Figura 68. lp_ejercicio" width="332">

*Figura 68. La [recta de nivel](Optimizacion_Definiciones.md#d10) de valor 23.75 soporta el polígono en la intersección de las dos restricciones oblicuas.*

---

### 8.2. Ejemplo resuelto: problema de transporte

En dimensiones mayores no podemos dibujar toda la [región factible](Optimizacion_Definiciones.md#d08). El problema de transporte permite aplicar las mismas [ideas algebraicas](#77-programación-lineal-lp) a una decisión matricial: cada componente representa un flujo y las restricciones acoplan filas y columnas. La [dualidad](Optimizacion_Definiciones.md#d80) proporciona también un [certificado](#717-volver-al-simplex-el-dual-de-un-programa-lineal-paso-a-paso) del coste óptimo.

Se desea abastecer cinco destinos desde tres depósitos al menor coste. Los costes unitarios $C$, las capacidades de los depósitos $a$ y las demandas de los destinos $b$ son:

$$C=\begin{pmatrix}3&5&4&7&8\\8&7&9&1&2\\3&1&2&6&5\end{pmatrix},\quad a=(600,50,100)^T,\quad b=(30,50,40,30,40)^T.$$

Sea $X_{ij}$ la cantidad que se envía desde $D_i$ a $B_j$. El modelo es

$$\begin{aligned}\min_X\quad &\sum_{i=1}^3\sum_{j=1}^5 C_{ij}X_{ij}\\\text{s.a.}\quad &\sum_jX_{ij}\le a_i,\ i=1,2,3,\\&\sum_iX_{ij}=b_j,\ j=1,\dots,5,\\&X_{ij}\ge0.\end{aligned}$$

No se obliga a utilizar toda la oferta (750 unidades) cuando solo se requieren 190. Una [solución óptima](Optimizacion_Definiciones.md#d13) es

$$X^*=\begin{pmatrix}30&0&10&0&0\\0&0&0&30&20\\0&50&30&0&20\end{pmatrix}.$$

Satisface las capacidades (40,50,100) y demandas (30,50,40,30,40). Coste: $90+40+30+40+50+60+100=410$. Puede certificarse sin depender del [solver](Optimizacion_Definiciones.md#d52): tomemos $u=(0,-5,-2)$ y $v=(3,3,4,6,7)$, con $u_i\le0$ y $u_i+v_j\le C_{ij}$. Para todo $X$ factible,

$$\sum_{ij} C_{ij}X_{ij}\ge\sum_i u_i\sum_jX_{ij}+\sum_jv_jb_j\ge u^Ta+v^Tb=410.$$

La solución anterior alcanza la cota. La asignación no tiene por qué ser única.

```matlab
C = [3 5 4 7 8;8 7 9 1 2;3 1 2 6 5];
a = [600;50;100]; b = [30;50;40;30;40];
% MATLAB vectoriza por columnas: z = X(:).
G = kron(ones(1,5),eye(3));
E = kron(eye(5),ones(1,3));
[z,cost,flag,out] = linprog(C(:),G,a,E,b,zeros(15,1),[]);
X = reshape(z,3,5);
```

<img src="figures/51_transporte.svg" alt="Figura 69. transporte" width="760">

*Figura 69. Las [aristas](Optimizacion_Definiciones.md#d73) muestran una asignación óptima de coste 410; el grosor representa unidades transportadas.*

Los ejemplos están disponibles como script en [matlab/01_modelos.m](matlab/01_modelos.m). Los certificados algebraicos de ambos ejemplos demuestran la optimalidad independientemente de cualquier solver. La asignación de transporte también se verificó con SciPy/HiGHS; ejecutar `linprog` permite contrastar los resultados en MATLAB.


[↑ Volver al índice](#índice)

---

## 9. Anexo: laboratorio de Newton y síntesis

### 9.1. Entrega de Newton: requisitos y tareas

El laboratorio reúne las ideas de [Newton escalar](Optimizacion_Definiciones.md#d38), [Newton multidimensional](Optimizacion_Definiciones.md#d41) y [búsqueda de paso](#35-backtracking-line-search-y-armijo). El objetivo es que una implementación no solo devuelva un punto, sino que controle fallos numéricos, conserve el [historial](#31-iteraciones-y-existencia-de-solución) y permita examinar qué evidencia tenemos de convergencia.

El desarrollo matemático y los ejemplos numéricos de los métodos de Newton se encuentran en el [bloque 3](#3-optimización-sin-restricciones-métodos-iterativos).

**Formato de entrega y evaluación del laboratorio.** Código MATLAB y un informe breve de máximo 4 páginas (sin código), con resultados, gráficas, discusión de convergencia, una ventaja y una limitación de Newton. Las dos tareas básicas y la calidad de código/informe aportan hasta 8/10. Un reto avanzado opcional aporta hasta 2 puntos adicionales; hacer ambos no aporta más crédito. Se admite crédito parcial; el informe del reto tiene máximo 2 páginas sin código. No se exige implementar [secante](Optimizacion_Definiciones.md#d39) ni [Newton protegido](Optimizacion_Definiciones.md#d42) por intervalo para las tareas básicas.

**Interfaz obligatoria para Newton escalar.** Entradas `x0`, `MAXit`, `tol1`, `tol2`. Salidas `sol` (punto calculado), `h` (diferencia absoluta entre los dos últimos puntos), `Fsol` (residuo con signo), `NTiter` (número de iteraciones), `v` (historial incluyendo $x_0$). `CALCfun` evalúa $F$ y $F'$. Comprobar el residuo antes de calcular el paso y la tolerancia de paso después. Si el paso falla, la derivada es demasiado pequeña o se encuentran valores no finitos, indicar el estado real; una parada antes de alcanzar tolerancia residual no debe declararse convergencia sin justificación.

**Tarea 1.** $f(x)=(x-1)^2+0.1(x-1)^4$, $F=2(x-1)+0.4(x-1)^3$, $F'=2+1.2(x-1)^2$. Inicios 1.5 y 4; máximo 50, tolerancias $10^{-8}$. Reportar raíz, iteraciones y residuo absoluto; graficar $|x_{k+1}-x_k|$ frente a $k$ para ambas ejecuciones en los mismos ejes, y comparar.

**Tarea 2.** $f(x,y)=(x-1)^2+2(y+1)^2+0.1(x-1)^4+0.1(y+1)^4$. Newton completo, resolver $H_kd_k=-g_k$ con `\` y no `inv`. Inicios $(1.5,-0.5)^T$ y $(4,2)^T$, máximo 50; parar si $\|g_k\|_2<10^{-8}$ o $\|x_{k+1}-x_k\|_2<10^{-8}$. Reportar punto final, objetivo y número de iteraciones. Graficar [norma](Optimizacion_Definiciones.md#d01) de [gradiente](Optimizacion_Definiciones.md#d16) frente a iteración con eje vertical logarítmico y comparar. La superficie es opcional.

**Reto 1.** Comparar pasos amortiguados con completos para $e^x-x$, desde $x_0=-3$, $\alpha=0.25$, $\beta=0.5$, máximo 50. Comenzar cada búsqueda con $t=1$, aplicar [Armijo](Optimizacion_Definiciones.md#d33) y parar si $|f'|<10^{-8}$ o se alcanza el límite. Registrar paso aceptado y error $|f(x_k)-1|$ ($x^*=0$, $f^*=1$). Gráficas de $t_k$ y de error en escala logarítmica (omitir ceros exactos). En 5–8 frases discutir cuándo amortiguar, aceptación eventual de paso completo y cambio de convergencia cerca del mínimo. No se pide demostración formal ni decremento de Newton.

**Reto 2.** `my_newton.m` para [Rosenbrock](Optimizacion_Definiciones.md#d56). Antes de buscar dirección comprobar tolerancia de gradiente. Intentar `d=-H\g`; si falla, no es finita o $g^Td\ge0$, usar $d=-g$. Armijo desde 1 con $\alpha=0.25$, $\beta=0.5$, máximo 30 intentos; parar con norma de gradiente $<10^{-6}$ o 1000 iteraciones. Si falla la búsqueda, devolver estado explicativo. Desde $(-1,0)^T$, comparar con `fminsearch` (MATLAB base) usando mismo inicio. Mínimo exacto $(1,1)^T$, valor 0. No se requiere factorización ni regularización de [hessiana](Optimizacion_Definiciones.md#d18). Completar la tabla con resultados realmente ejecutados y discutir el efecto de la salvaguarda y una diferencia entre métodos.

| [Solver](Optimizacion_Definiciones.md#d52) | Iter. | $f(x_{final})$ | $\|g(x_{final})\|_2$ | Evaluaciones de función | Estado | Mensaje |
|---|---:|---:|---:|---:|---|---|
| `my_newton` | — | — | — | — | — | — |
| `fminsearch` | — | — | — | — | — | — |

Las tablas numéricas del [capítulo 3](#3-optimización-sin-restricciones-métodos-iterativos) contienen valores de referencia obtenidos a partir de las fórmulas. La tabla anterior debe completarse con las salidas de una ejecución real de los dos solvers en MATLAB.

---

### 9.2. Mapa conceptual

El siguiente mapa reúne las relaciones que hemos construido entre formulación, información diferencial, geometría y certificados.

```text
OPTIMIZACIÓN DETERMINISTA
│
├── Formulación: objetivo + variables + restricciones
│   └── Dominio, factibilidad, óptimo, reformulaciones
│
├── Convexidad: geometría + garantías de optimalidad
│   ├── Conjuntos y funciones convexas
│   └── Mínimo local = global (si el problema es convexo)
│
├── Familias de problemas
│   ├── Least squares → ajuste, regularización
│   └── Linear programming → poliedros, vértices, simplex
│
├── Optimización sin restricciones
│   ├── Dirección: gradiente / Newton / quasi-Newton
│   ├── Paso: constante / exact line search / Armijo / BB2
│   ├── Trust region: modelo y radio de confianza
│   └── Sin derivadas: Nelder–Mead
│
└── Dualidad: cotas inferiores y certificados
    ├── Lagrangiano → función dual → problema dual
    ├── Dualidad débil y fuerte → Slater
    ├── Max-min → punto de silla primal-dual
    └── KKT → factibilidad, estacionariedad y holgura complementaria
```

---

### 9.3. Relaciones fundamentales para repasar

Estas son las identidades que reaparecen a lo largo del desarrollo. Sus hipótesis se encuentran en los apartados donde se deducen; no deben aplicarse como reglas independientes de esas condiciones.

| Concepto | Fórmula o propiedad |
|---|---|
| [Convexidad](Optimizacion_Definiciones.md#d59) | $f(\theta x+(1-\theta)y)\leq\theta f(x)+(1-\theta)f(y)$ |
| [Estacionariedad sin restricciones](Optimizacion_Definiciones.md#d17) | $\nabla f(x^*)=0$ |
| [Dirección de descenso](Optimizacion_Definiciones.md#d31) | $g_k^Td_k<0$ |
| [Iteración de descenso](Optimizacion_Definiciones.md#d30) | $x_{k+1}=x_k+t_kd_k$ |
| [Armijo](Optimizacion_Definiciones.md#d33) | $f(x_k+t_kd_k)\leq f(x_k)+\alpha t_kg_k^Td_k$ |
| [Newton](Optimizacion_Definiciones.md#d41) | $H_kd_k=-g_k$ |
| [Secante quasi-Newton](Optimizacion_Definiciones.md#d45) | $B_{k+1}s_k=y_k$ |
| [Curvatura BFGS](Optimizacion_Definiciones.md#d47) | $y_k^Ts_k>0$ |
| [Dualidad](Optimizacion_Definiciones.md#d80) | $g(\lambda,\nu)\leq d^*\leq p^*\leq f_0(x)$ |
| [Slater](Optimizacion_Definiciones.md#d82) | $\bar x\in\operatorname{relint}D$, $f_i(\bar x)<0$, $A\bar x=b$ implican [dualidad fuerte](Optimizacion_Definiciones.md#d80) en el caso convexo |
| [Punto de silla](Optimizacion_Definiciones.md#d83) | $L(x^*,\lambda)\leq L(x^*,\lambda^*)\leq L(x,\lambda^*)$ (solo desigualdades) |
| [KKT](Optimizacion_Definiciones.md#d84) | [Factibilidad primal](Optimizacion_Definiciones.md#d09) y dual, $\nabla_x L=0$, $\lambda_i f_i=0$ |

---

### 9.4. Ejercicios de repaso

Para practicar, conviene identificar primero qué cuestión plantea cada ejercicio: modelización, caracterización matemática del óptimo, diseño del algoritmo o interpretación de resultados numéricos.

| Ejercicio | Qué practicar |
|---|---|
| [KKT](Optimizacion_Definiciones.md#d84) ([§7.16.5](#7165-ejemplo-completo-resolver-kkt-con-dos-restricciones)) | Resolver $\min x^2$ con $1\leq x\leq2$ mediante análisis de [restricciones activas](Optimizacion_Definiciones.md#d67) y verificar el certificado dual |
| [LP](Optimizacion_Definiciones.md#d71) en dos dimensiones ([§8.1](#81-ejemplo-resuelto-programación-lineal-en-dos-dimensiones)) | [Región factible](Optimizacion_Definiciones.md#d08), [vértices](Optimizacion_Definiciones.md#d73), [rectas de nivel](Optimizacion_Definiciones.md#d10) y verificación con `linprog` |
| Transporte ([§8.2](#82-ejemplo-resuelto-problema-de-transporte)) | Modelar transporte con variables $x_{ij}\geq0$, costes $\sum_{ij}c_{ij}x_{ij}$, capacidades de depósitos y demandas de destinos |
| Comparación de [solvers](Optimizacion_Definiciones.md#d52) ([§5.1](#51-ejercicio-1-comparar-tres-solvers-sobre-una-función-escalar)) | Comparar `fminbnd`, `fminsearch` y `fminunc` para $10-5e^{-(x-0.5)^2}+x^2$ |
| Clasificación de estacionarios ([§5.2](#52-ejercicio-2-encontrar-y-clasificar-todos-los-puntos-críticos)) | Resolver $\nabla f=0$, clasificar con [hessiana](Optimizacion_Definiciones.md#d18) y verificar gráficamente ([bloque 5](#5-prácticas-de-optimización-sin-restricciones)) |
| Función parametrizada ([§5.3](#53-ejercicio-3-una-función-no-convexa-dependiente-de-parámetros)) | Explorar inicialización y no [convexidad](Optimizacion_Definiciones.md#d59) en $(x-a)^2+(y-b)^2+P\cos(x)\sin(y)$ |
| [Newton escalar](Optimizacion_Definiciones.md#d38) ([§3.9](#39-newton-en-una-dimensión-búsqueda-de-raíces)) | Newton escalar para $(x-1)^2+0.1(x-1)^4$, desde $1.5$ y $4$ |
| [Newton multidimensional](Optimizacion_Definiciones.md#d41) ([§3.11](#311-newton-multidimensional-dos-interpretaciones)) | Newton vectorial para $(x-1)^2+2(y+1)^2+0.1(x-1)^4+0.1(y+1)^4$ |
| [Newton amortiguado](Optimizacion_Definiciones.md#d42) ([§3.12](#312-damped-newton-y-salvaguardas)) | Newton amortiguado para $e^x-x$ |
| [Newton protegido](Optimizacion_Definiciones.md#d42) ([§4.4](#44-función-de-rosenbrock-como-problema-de-prueba)) | Newton protegido con [Armijo](Optimizacion_Definiciones.md#d33) frente a `fminsearch` en [Rosenbrock](Optimizacion_Definiciones.md#d56) |

Para los ejercicios de Newton escalar y multidimensional, usa 50 iteraciones como máximo y tolerancias de $10^{-8}$ para el residuo y el paso. Para Newton protegido en Rosenbrock usa $\|g_k\|_2<10^{-6}$, máximo 1000 iteraciones, Armijo con $\alpha=0.25$, $\beta=0.5$ y hasta 30 intentos por iteración. Compara con `fminsearch` desde $(-1,0)$. Registra iteraciones, evaluaciones, coste final, [norma](Optimizacion_Definiciones.md#d01) del [gradiente](Optimizacion_Definiciones.md#d16) y motivo de parada.

[↑ Volver al índice](#índice)

---

## Bibliografía complementaria

Boyd y Vandenberghe, *Convex Optimization* (Cambridge University Press); Hansson y Andersen, *Optimization for Learning and Control*; Nocedal y Wright, capítulos *Sequential Quadratic Programming* y *Quadratic Programming*. Complementaria: Ben-Tal y Nemirovski, *Lectures on Modern Convex Optimization: Analysis, Algorithms, and Engineering Applications*; Borwein y Lewis, *Convex Analysis*; Hansen, *Discrete Inverse Problems: Insight and Algorithms*; Quarteroni, Sacco y Saleri, *Numerical Mathematics*. Véase también Rockafellar (1993), *Lagrange multipliers and optimality*, SIAM Review 35(2), 183–238.
