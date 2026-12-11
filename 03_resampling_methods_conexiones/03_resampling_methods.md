# DVM — Block 3: Resampling methods

**Apuntes de estudio · Máster en Modelling for Science and Engineering (UAB)**

Basados en `Bootstrap1-eng-ho.pdf`, `PermutationTests.pdf`, `Permutation_exercises.pdf`, `bootparexample.pdf`, `Bangkok_HIV.pdf` y `patch.R` del bloque 3. Se unifica la notación y se condensan las diapositivas repetidas. Los resultados numéricos de los ejemplos con simulaciones son los publicados en los materiales, no nuevas ejecuciones de R. Las aclaraciones o discrepancias detectadas se indican explícitamente.


**Edición didáctica.** Se integran los preliminares desarrollados y se mantienen la estructura, los gráficos, los ejercicios y los desarrollos teóricos de la edición de estudio. Cada apartado comienza con una breve situación motivadora («Para empezar»), construida para estos apuntes. Estos ejemplos y las aclaraciones matemáticas son material pedagógico complementario, no contenidos oficiales adicionales del temario.

## Cómo leer estos apuntes

El bloque estudia dos formas de construir distribuciones de referencia a partir de datos observados. Primero aprenderemos a aproximar la incertidumbre de una estimación; después, a construir contrastes de hipótesis cuando existe una simetría bajo la hipótesis nula. El nexo entre ambas partes es la idea de repetir computacionalmente una operación sobre los datos, pero veremos que la justificación matemática es diferente.

**Itinerario recomendado:** [lenguaje y notación](#fundamentos) → [problema de estimación](#sec-1) → [bootstrap paramétrico](#sec-2) → [distribución empírica](#sec-3) → [bootstrap no paramétrico](#sec-4) → [consistencia](#sec-5) → [intercambiabilidad](#sec-6) → [test exacto](#sec-7-1) → [diseños especiales](#sec-9) → [ejercicios](#sec-15). Los preliminares priorizan los esquemas de texto y contienen solo dos gráficos compactos. Se mantienen los siete gráficos originales de los capítulos posteriores.


<a id="indice"></a>
## Índice navegable

- [Preliminares: lenguaje probabilístico y estadístico](#fundamentos)
- [0. Mapa del bloque](#sec-0)
- [1. El problema estadístico](#sec-1)
- [2. Bootstrap paramétrico](#sec-2)
- [3. Distribución empírica (EDF)](#sec-3)
- [4. Bootstrap no paramétrico](#sec-4)
- [5. Convergencia, errores y limitaciones](#sec-5)
- [6. Fundamento: intercambiabilidad](#sec-6)
- [7. Dos muestras independientes](#sec-7)
- [8. Elección del estadístico y qué se está contrastando](#sec-8)
- [9. Tests condicionales](#sec-9)
- [10. Diseños pareados, correlación y regresión](#sec-10)
- [11. Series temporales y datos circulares](#sec-11)
- [12. Datos multivariantes: Schilling](#sec-12)
- [13. Datos funcionales](#sec-13)
- [14. Intervalos de confianza por inversión de tests](#sec-14)
- [15. Ejercicio 1 — Catalizadores (exacto a mano)](#sec-15)
- [16. Ejercicio 2 — Consumo de combustible (pareado a mano)](#sec-16)
- [17. Ejercicio 3 — Defectos agrupados (runs)](#sec-17)
- [18. Ejercicios 4–9 — Qué saber hacer y qué interpretan](#sec-18)
- [19. Plantillas mínimas de R](#sec-19)
- [20. Esquema de decisión](#sec-20)
- [21. Preguntas de autoevaluación](#sec-21)

<a id="fundamentos"></a>
## Preliminares: lenguaje probabilístico y estadístico

El propósito de este capítulo es establecer el lenguaje que utilizaremos en el resto del bloque. En particular, nos interesa distinguir tres objetos que aparecerán continuamente: la distribución de una población, los datos que obtenemos de ella y la distribución de las cantidades que calculamos a partir de esos datos.

Esta distinción es importante porque los métodos de remuestreo no se limitan a calcular una estimación a partir de una muestra. También permiten estudiar cómo cambiaría esa estimación si repitiésemos el experimento, o determinar qué resultados serían esperables bajo una determinada hipótesis.

Para entender estas ideas, comenzaremos por construir el marco probabilístico y después introduciremos los objetos propios de la inferencia estadística.

**Índice de los preliminares**

- [P.1. Espacio de probabilidad](#p1)
- [P.2. Variables aleatorias y sus leyes](#p2)
- [P.3. Función de distribución acumulada](#p3)
- [P.4. Muestra aleatoria simple](#p4)
- [P.5. Parámetros, funcionales y modelos](#p5)
- [P.6. Estadísticos y estimadores](#p6)
- [P.7. Distribución empírica y principio plug-in](#p7)
- [P.8. Remuestreo](#p8)
- [P.9. Contrastes de hipótesis](#p9)
- [P.10. Relación entre los dos métodos del bloque](#p10)

<a id="p1"></a>
### P.1. Espacio de probabilidad

Comenzaremos describiendo matemáticamente un experimento cuyo resultado no conocemos de antemano.

**Definición P.1 (espacio de probabilidad).** Un espacio de probabilidad es una terna

$$
(\Omega,\mathcal A,P),
$$

donde:

- $\Omega$ es un conjunto no vacío, denominado **espacio muestral**, cuyos elementos representan los posibles resultados elementales del experimento.
- $\mathcal A\subseteq\mathcal P(\Omega)$ es una **$\sigma$-álgebra** sobre $\Omega$, es decir, una familia de subconjuntos que contiene a $\Omega$ y es cerrada bajo complementarios y uniones numerables. Sus elementos se denominan sucesos. Aquí $\mathcal P(\Omega)$ denota el conjunto de todos los subconjuntos de $\Omega$.
- $P:\mathcal A\to[0,1]$ es una **medida de probabilidad**: satisface $P(\Omega)=1$ y es numerablemente aditiva.

Esta última propiedad significa que, para cualquier sucesión de sucesos disjuntos dos a dos $A_1,A_2,\ldots\in\mathcal A$,

$$
P\left(\bigcup_{k=1}^{\infty}A_k\right)
=\sum_{k=1}^{\infty}P(A_k).
$$

En consecuencia, el espacio de probabilidad especifica cuáles son los resultados posibles, a qué sucesos podemos asignar una probabilidad y cómo se comportan esas probabilidades.

**Ejemplo.** Consideremos el lanzamiento de un dado equilibrado. Podemos tomar

$$
\Omega=\{1,2,3,4,5,6\},\qquad
\mathcal A=\mathcal P(\Omega),\qquad
P(A)=\frac{|A|}{6},
$$

donde $|A|$ es el número de elementos del conjunto $A$. Si nos interesa obtener un número par, el suceso correspondiente es $A=\{2,4,6\}$ y su probabilidad es $P(A)=1/2$.

```text
Resultado del dado:   1   2   3   4   5   6
Pertenece a A:       no  sí  no  sí  no  sí
                         ↑       ↑       ↑
P(A) = 3/6 = 1/2
```


En aplicaciones estadísticas, sin embargo, los elementos de $\Omega$ no tienen por qué ser números. Por ejemplo, podrían representar individuos seleccionados de una población. Lo que habitualmente queremos estudiar son cantidades numéricas asociadas a esos individuos. Para ello introducimos las variables aleatorias.

<a id="p2"></a>
### P.2. Variables aleatorias y sus leyes

#### P.2.1. Variable aleatoria

**Definición P.2 (variable aleatoria real).** Dado un espacio de probabilidad $(\Omega,\mathcal A,P)$, una variable aleatoria real es una aplicación medible

$$
X:(\Omega,\mathcal A)\longrightarrow(\mathbb R,\mathcal B(\mathbb R)),
$$

donde $\mathcal B(\mathbb R)$ es la $\sigma$-álgebra de Borel, generada por los subconjuntos abiertos de $\mathbb R$.

Que $X$ sea medible significa que, para todo $B\in\mathcal B(\mathbb R)$,

$$
X^{-1}(B)=\{\omega\in\Omega:X(\omega)\in B\}\in\mathcal A.
$$

La medibilidad es precisamente la propiedad que permite asignar probabilidades a sucesos expresados en términos de $X$.

**Ejemplo.** Supongamos que seleccionamos aleatoriamente a una persona y medimos su presión arterial sistólica. El resultado elemental $\omega$ identifica a la persona seleccionada; la variable aleatoria $X$ le asigna su presión arterial.

```text
Espacio muestral                         Espacio de valores
     Ω                                            ℝ
 ┌───────────┐
 │    ω₁ ────┼─────────────────────────────────► 120
 │    ω₂ ────┼────────────── X ─────────────────► 135
 │    ω₃ ────┼─────────────────────────────────► 118
 └───────────┘
```


Si $B=(-\infty,125]$, el ejemplo anterior permite ver la diferencia entre un conjunto de valores y su preimagen:

```text
Valores de X:      120       135       118
                     ↑         ↑         ↑
Personas:           ω₁        ω₂        ω₃
En B:               sí        no        sí

X⁻¹(B) = {ω₁, ω₃}  ⊂ Ω       B ⊂ ℝ
```

La preimagen es un conjunto de resultados elementales; $B$ es un conjunto de números.

En adelante, si escribimos $\{X\in B\}$, nos estaremos refiriendo al suceso $X^{-1}(B)$ en el espacio muestral. Esta abreviatura nos permitirá trabajar directamente con los valores de la variable sin mencionar continuamente a $\Omega$.

#### P.2.2. Ley de una variable aleatoria

Una vez definida $X$, podemos preguntarnos qué probabilidad tiene de tomar valores en cada subconjunto medible de $\mathbb R$. Esto conduce a una nueva medida de probabilidad, definida ahora sobre el espacio de valores.

**Definición P.3 (ley).** La ley de una variable aleatoria real $X$ es la medida de probabilidad $\mu_X$ sobre $(\mathbb R,\mathcal B(\mathbb R))$ dada por

$$
\mu_X(B):=P(X^{-1}(B))=P(X\in B),
\qquad B\in\mathcal B(\mathbb R).
$$

También se denomina **medida imagen** de $P$ por $X$ y se denota por $\mathcal L(X)$ o $X_*P$.

```text
   (Ω, A, P)                     (ℝ, B(ℝ), μₓ)
       │                                  │
       └──────── aplicación X ────────────►│
       │                                  │
       └────── P(X⁻¹(B)) = μₓ(B) ─────────┘
```

**Ejemplo de medida imagen.** Si cuatro resultados elementales son equiprobables y dos producen el mismo valor, sus probabilidades se suman:

```text
   Ω (peso 1/4 cada uno)       Valores de X       Ley de X
          ω₁ ───────────────────► 1                1/4
          ω₂ ─────┐
                  ├─────────────► 2                1/2
          ω₃ ─────┘
          ω₄ ───────────────────► 3                1/4
```

No se asigna el mismo peso a cada valor distinto de $X$: el peso depende de todos los resultados que tienen ese valor como imagen.

**Observación.** Dos variables aleatorias pueden tener la misma ley sin ser la misma aplicación. Por ejemplo, los resultados del primer y segundo lanzamiento de un dado equilibrado tienen la misma distribución, pero no tienen por qué coincidir en cada realización del experimento.

Esta distinción será útil en el bootstrap: podremos generar nuevas variables aleatorias a partir de una determinada ley sin exigir que reproduzcan exactamente los valores de los datos originales.

<a id="p3"></a>
### P.3. Función de distribución acumulada

La ley $\mu_X$ caracteriza completamente el comportamiento probabilístico de $X$, pero está definida sobre todos los conjuntos de Borel. Para variables reales podemos describir la misma información mediante una función de una sola variable real.

**Definición P.4 (función de distribución acumulada).** La función de distribución acumulada (*cumulative distribution function*, CDF) de $X$ es la función

$$
F:\mathbb R\longrightarrow[0,1],
$$

definida por

$$
F(t):=P(X\leq t)=\mu_X(({-\infty},t]).
$$

Por ejemplo, conocer $F(b)$ y $F(a)$ permite calcular la probabilidad de que $X$ se encuentre en el intervalo $(a,b]$:

$$
P(a<X\leq b)=F(b)-F(a),\qquad a<b.
$$

**Proposición P.1.** Toda CDF es no decreciente, continua por la derecha y satisface

$$
\lim_{t\to-\infty}F(t)=0,
\qquad
\lim_{t\to+\infty}F(t)=1.
$$

Además, determina de manera única la ley de $X$. Recíprocamente, toda función con estas propiedades es la CDF de alguna ley de probabilidad sobre $\mathbb R$.

No necesitaremos demostrar aquí el resultado de existencia y unicidad de la medida. Lo importante para el resto del bloque es que conocer $F$ equivale a conocer la ley de $X$.

**Ejemplo.** Supongamos que $X$ toma los valores $1$, $2$ y $3$ con probabilidades $1/4$, $1/2$ y $1/4$, respectivamente. Entonces

$$
F(t)=\begin{cases}
0, & t<1,\\
1/4, & 1\leq t<2,\\
3/4, & 2\leq t<3,\\
1, & t\geq 3.
\end{cases}
$$

```text
 F(t)
  1  │                      ●──────────
 3/4 │             ●────────○
 1/4 │    ●────────○
  0  ├────○────────────────────────────► t
          1        2        3

      ● extremo incluido   ○ extremo excluido
```


Cada salto de la CDF tiene magnitud igual a la probabilidad del valor correspondiente. En la [sección P.7](#p7) construiremos una función escalonada análoga a partir de los datos observados, que nos permitirá aproximar una CDF desconocida.


**Convenio de notación.** Utilizaremos $F$ tanto para la CDF como para la medida de probabilidad que esta determina cuando no exista ambigüedad. Por ejemplo, $\int g(x)\,dF(x)$ denotará la integral de una función medible $g$ respecto de esa medida, siempre que la integral esté definida.

<a id="p4"></a>
### P.4. Muestra aleatoria simple

Hasta ahora hemos descrito el comportamiento probabilístico de una sola variable aleatoria. Supongamos que desconocemos su ley $F$ y queremos obtener información sobre ella mediante varias observaciones.

Para precisar cómo se generan dichas observaciones, necesitamos introducir la independencia.

**Definición P.5 (independencia mutua).** Las variables aleatorias reales $X_1,\ldots,X_n$ son mutuamente independientes si, para cualquier elección de conjuntos de Borel $B_1,\ldots,B_n$,

$$
P(X_1\in B_1,\ldots,X_n\in B_n)
=\prod_{i=1}^{n}P(X_i\in B_i).
$$

En particular, conocer el resultado de una de las observaciones no modifica la distribución de las restantes.

**Ejemplo.** Consideremos dos variables con la misma ley, cada una con probabilidad $1/2$ de valer 0 o 1. Comparemos sus probabilidades conjuntas:

```text
    Independientes             X₂ = X₁ (dependientes)
          X₂                         X₂
          0     1                    0     1
    0    1/4   1/4             0    1/2    0
X₁  1    1/4   1/4         X₁  1     0    1/2
```

Ambas parejas tienen las mismas leyes marginales. Solo la primera cumple la factorización: por ejemplo, $P(X_1=0,X_2=1)=1/4$ en la primera y $0$ en la segunda.

**Definición P.6 (muestra aleatoria simple).** Una muestra aleatoria simple de tamaño $n$ de una ley $F$ es una colección de variables aleatorias $X_1,\ldots,X_n$ mutuamente independientes y con la misma ley $F$. Escribiremos

$$
X_1,\ldots,X_n\overset{\mathrm{i.i.d.}}{\sim}F.
$$

La abreviatura i.i.d. procede de *independent and identically distributed* (independientes e idénticamente distribuidas).

Agrupamos estas variables aleatorias en el vector aleatorio

$$
\mathbf X=(X_1,\ldots,X_n):\Omega\longrightarrow\mathbb R^n.
$$

Para un resultado elemental observado $\omega_0\in\Omega$, la **muestra observada** es

$$
\mathbf x=\mathbf X(\omega_0)=(x_1,\ldots,x_n)\in\mathbb R^n,
\qquad x_i=X_i(\omega_0).
$$

```text
            Población
         Ley F desconocida
                 │
                 │ Muestreo independiente
                 ▼
           (X₁, ..., Xₙ)       vector aleatorio
                 │
                 │ Evaluación en ω₀ ∈ Ω
                 ▼
           (x₁, ..., xₙ)       datos observados
```


El vector aleatorio $\mathbf X$ es una aplicación; $\mathbf x$ es una de sus realizaciones, no otra variable aleatoria.

**Observación.** La hipótesis i.i.d. es un supuesto del modelo, no una propiedad automática de cualquier conjunto de datos. Por ejemplo, las observaciones registradas sucesivamente a lo largo del tiempo pueden no ser independientes. En esos casos, los mecanismos de remuestreo deberán respetar la estructura de dependencia. Volveremos sobre este punto en la [sección 11](#sec-11).

<a id="p5"></a>
### P.5. Parámetros, funcionales y modelos estadísticos

Con frecuencia no necesitamos recuperar toda la ley $F$. Puede bastarnos conocer alguna de sus características, como su valor medio. Para expresar estas características matemáticamente, introducimos los funcionales.

#### P.5.1. Funcionales y parámetros

Denotemos por $\mathcal F$ una colección de leyes de probabilidad que consideramos posibles para la población.

**Definición P.7 (funcional estadístico).** Un funcional real sobre $\mathcal F$ es una aplicación

$$
T:\mathcal F\longrightarrow\mathbb R.
$$

Si la verdadera ley de la población es $F\in\mathcal F$, la cantidad

$$
\theta:=T(F)
$$

es el **parámetro de interés**. En este planteamiento frecuentista, $F$ y $\theta$ son fijos, aunque generalmente desconocidos.

**Ejemplo.** Si $\int |x|\,dF(x)<\infty$, la esperanza de una variable con ley $F$ se define por

$$
\mathbb E_F[X]:=\int_{\mathbb R}x\,dF(x).
$$

Por tanto, el funcional media es

$$
T(F)=\int_{\mathbb R}x\,dF(x),
$$

y el correspondiente parámetro de interés es la media poblacional $\mu=T(F)$.

Podemos representar el problema de la siguiente manera:

**Recuadro de seguimiento 1 — ¿Qué queremos conocer?**

Utilizaremos un mismo ejemplo a lo largo de P.5–P.9. Supongamos que una variable aleatoria $X$ puede tomar los valores $1,2,3$ y que su verdadera ley poblacional $F$ es la siguiente:

```text
            LEY POBLACIONAL F

      Valor de X       1     2     3
      Probabilidad    1/2   1/4   1/4
                       │
                       │ T: calcular la media de la ley
                       ▼
              θ = 1·1/2 + 2·1/4 + 3·1/4
                       = 1.75
```

Nuestro objetivo es conocer la media poblacional $\theta=T(F)=1.75$. Conviene distinguir los tres objetos: $F$ es una ley de probabilidad; $T$ es la función que recibe una ley y devuelve su media; $\theta$ es el número obtenido al aplicar $T$ a la verdadera ley.

En un problema real no conoceríamos $F$ ni, por tanto, $\theta$. Aquí los especificamos únicamente para poder comprobar las cuentas de los próximos recuadros. No utilizaremos el valor $1.75$ para construir el estimador.


La ley $F$ es desconocida, de modo que no podemos calcular directamente $T(F)$ en general. Tendremos que utilizar la información aportada por la muestra.

#### P.5.2. Modelos paramétricos y no paramétricos

**Definición P.8 (modelo estadístico).** Un modelo estadístico es una colección de leyes de probabilidad que se consideran posibles para los datos. En el caso de una muestra i.i.d., especificar una familia $\mathcal F$ de leyes poblacionales induce una familia de leyes conjuntas para la muestra.

Un modelo es **paramétrico** cuando la familia de leyes puede describirse mediante un parámetro de dimensión finita:

$$
\mathcal F=\{F_\eta:\eta\in\Theta\},
\qquad \Theta\subseteq\mathbb R^d.
$$

Por ejemplo, la familia de distribuciones Bernoulli está parametrizada por $p\in[0,1]$, donde $P(X=1)=p$ y $P(X=0)=1-p$.


En un modelo **no paramétrico**, en cambio, no se restringe la ley a una familia de dimensión finita de este tipo. Esto no significa que no haya supuestos ni parámetros de interés: podemos querer estimar una media o una probabilidad sin especificar una forma paramétrica para $F$.

```text
Datos observados
       │
       ├── Modelo normal: estimar (μ, σ²) → ley normal ajustada
       │                                      │
       │                                      └── media = μ estimada
       │
       └── Sin imponer normalidad: estimar directamente la media
```

El parámetro que identifica una ley dentro de un modelo y el parámetro de interés no tienen necesariamente la misma dimensión.

**Recuadro de seguimiento 2 — El modelo, la ley y el parámetro de interés.**

Supongamos que sabemos que $X$ solo puede tomar los valores $1,2,3$, pero desconocemos sus probabilidades. Podemos considerar el modelo $\mathcal F$ formado por todas las leyes sobre esos tres valores. Basta especificar $\eta=(p_1,p_2)$, pues $p_3=1-p_1-p_2$, con $p_1,p_2\geq0$ y $p_1+p_2\leq1$.

| Parámetro del modelo $\eta$ | Ley $F_\eta$: masas en $1,2,3$ | Media $T(F_\eta)$ |
|---|---|---:|
| $(1/2,1/4)$ | $(1/2,1/4,1/4)$ (ley verdadera del ejemplo) | 1.75 |
| $(1/4,1/2)$ | $(1/4,1/2,1/4)$ | 2 |
| $(3/8,1/2)$ | $(3/8,1/2,1/8)$ | 1.75 |

```text
       η = (p₁,p₂) ──► Fη ────── T ──────► θ = T(Fη)
       dos números      ley                 un número
```

El modelo $\mathcal F$ es la colección de leyes posibles; cada $\eta$ identifica una ley concreta dentro de esa colección. El funcional $T$ extrae solamente la característica que nos interesa, en este caso la media. Observá que dos leyes diferentes pueden tener la misma media: conocer $\theta$ no equivale a conocer toda la ley $F$.

La distinción entre ambos modelos nos será útil cuando estudiemos las dos variantes del bootstrap: el paramétrico ([sección 2](#sec-2)) y el no paramétrico ([sección 4](#sec-4)).

<a id="p6"></a>
### P.6. Estadísticos y estimadores

#### P.6.1. Del parámetro al estimador

Ya hemos identificado la cantidad que queremos estimar, $\theta=T(F)$, y disponemos de una muestra aleatoria $\mathbf X$. Ahora necesitamos una regla que transforme los datos en una aproximación de $\theta$.

**Definición P.9 (estadístico).** Un estadístico real es una función medible

$$
s:\mathbb R^n\longrightarrow\mathbb R
$$

aplicada a la muestra aleatoria, que no depende de parámetros desconocidos. La cantidad $s(\mathbf X)$ es, por tanto, una variable aleatoria: la función (s) es determinista, pero al componerla con el vector aleatorio (\mathbf X) obtenemos una variable aleatoria real:

$$
s(\mathbf X)=s\circ\mathbf X:\Omega\longrightarrow\mathbb R.
$$

**Definición P.10 (estimador).** Un estimador de un parámetro $\theta$ es un estadístico utilizado para aproximar su valor. Lo denotaremos por

$$
\hat\theta=s(\mathbf X).
$$

Dada una realización observada $\mathbf x$, llamaremos **estimación** al valor concreto $s(\mathbf x)$. Usaremos también $\hat\theta_{\mathrm{obs}}$ cuando necesitemos enfatizar esta diferencia.

**Ejemplo.** Si nuestro objetivo es estimar la media poblacional $\mu$, una elección natural es la media muestral

$$
\hat\mu=\overline X:=\frac{1}{n}\sum_{i=1}^n X_i.
$$

Si observamos los datos $(2,4,6)$, la estimación resultante es $\overline x=4$.

**Recuadro de seguimiento 3 — Del parámetro desconocido a la estimación observada.**

Retomemos la ley del recuadro 1. Extraemos cuatro observaciones independientes de $F$ y elegimos como estimador de su media poblacional la media muestral:

$$
s(z_1,z_2,z_3,z_4)=\frac{z_1+z_2+z_3+z_4}{4}.
$$

```text
 POBLACIÓN (fija)                 F ── T ──► θ = 1.75
                                  │          desconocido
                                  │ muestreo i.i.d.
                                  ▼
 ANTES DE OBSERVAR            X = (X₁,X₂,X₃,X₄) ── s ──► θ̂ = s(X)
                                  │                         │
                                  │ evaluar en ω₀           │ evaluar en ω₀
                                  ▼                         ▼
 DESPUÉS DE OBSERVAR          x = (1,2,2,3) ─────── s ──► θ̂_obs = 2
```

Antes de observar los datos, $\hat\theta=s(\mathbf X)$ es una variable aleatoria, porque distintas muestras producen distintas medias. Una vez observada $\mathbf x=(1,2,2,3)$, obtenemos la estimación fija $s(\mathbf x)=8/4=2$.

El funcional $T$ y la función $s$ calculan medias, pero tienen dominios diferentes: $T$ recibe una ley y $s$ recibe un vector de números. La estimación $2$ se obtiene sin conocer la media poblacional $1.75$; en este ejemplo podemos comprobar que la diferencia es $0.25$.


#### P.6.2. Distribución muestral de un estimador

Como el estimador es una función de una muestra aleatoria, tiene una ley de probabilidad, en el sentido de la [sección P.2](#p2).

**Definición P.11 (distribución muestral).** La distribución muestral de $\hat\theta$ es su ley bajo el modelo poblacional $F$:

$$
\mathcal L_F(\hat\theta)=\mathcal L_F\bigl(s(X_1,\ldots,X_n)\bigr).
$$

El subíndice $F$ indica que la distribución de la muestra y, por tanto, la del estimador, están determinadas por la ley poblacional.

```text
                        Misma ley F
                             │
              ┌──────────────┼──────────────┐
              ▼              ▼              ▼
         Muestra 1      Muestra 2      Muestra 3
          (2,4,6)        (1,2,3)        (4,5,6)
              │              │              │
              ▼              ▼              ▼
              4              2              5
              └──────────────┼──────────────┘
                             ▼
                   Valores del estimador
```

**Ejemplo complementario.** Si las observaciones son independientes y siguen una normal de media 0 y varianza 1, la media de cuatro observaciones tiene distribución normal de media 0 y varianza $1/4$. En el siguiente gráfico, el centro coincide, pero la distribución de la media es más estrecha.

![Distribución poblacional frente a distribución de la media de cuatro observaciones](figures/preliminares/p15_distribucion_muestral.png)

Esto muestra por qué la distribución de los datos y la distribución de un estimador son objetos distintos. El gráfico representa densidades teóricas, no datos simulados.

El dibujo muestra tres realizaciones ilustrativas del mismo estimador, la media muestral. No constituyen su distribución exacta, sino que permiten imaginar qué ocurre al repetir el experimento.


**Recuadro de seguimiento 4 — La ley de una observación y la ley de un estimador.**

Si repitiéramos el muestreo de cuatro observaciones i.i.d. de la misma ley $F$, cada muestra produciría una media diferente (aunque algunas podrían coincidir):

```text
                           F (misma ley poblacional)
                           │
           ┌───────────────┼─────────────────┐
           ▼               ▼                 ▼
       (1,2,2,3)       (1,1,1,2)         (3,3,3,3)     ...
           │ s             │ s               │ s
           ▼               ▼                 ▼
           2              1.25               3          ...
```

Estas son posibles realizaciones, no una simulación ni una lista de resultados equiprobables. Comparemos ahora algunas probabilidades exactas:

| Ley de una observación $X_i$ | Probabilidad | Ley de la media $\hat\theta$ | Probabilidad |
|---|---:|---|---:|
| $X_i=1$ | $1/2$ | $\hat\theta=1$ | $1/16$ |
| $X_i=2$ | $1/4$ | $\hat\theta=1.25$ | $1/8$ |
| $X_i=3$ | $1/4$ | $\hat\theta=3$ | $1/256$ |

Por ejemplo, para que la media valga $1$, las cuatro observaciones deben valer $1$: por independencia, $P_F(\hat\theta=1)=(1/2)^4=1/16$. Para obtener una media de $1.25$ deben aparecer tres unos y un dos, en cualquiera de las cuatro posiciones, con probabilidad $4(1/2)^3(1/4)=1/8$.

La distribución muestral $\mathcal L_F(\hat\theta)$ asigna probabilidades a todas las medias posibles, no a las observaciones individuales. La estimación $2$ del recuadro 3 es solamente uno de sus posibles valores.

Esta es la dificultad fundamental del bootstrap: queremos conocer la distribución muestral de $\hat\theta$, pero esa distribución depende de una ley $F$ que normalmente desconocemos.

| Objeto | Notación | Naturaleza |
|---|---|---|
| Ley poblacional | $F$ | Fija, desconocida |
| Parámetro | $\theta=T(F)$ | Fijo, desconocido |
| Muestra | $\mathbf X$ | Vector aleatorio |
| Datos observados | $\mathbf x$ | Vector fijo tras observarlo |
| Estimador | $\hat\theta=s(\mathbf X)$ | Variable aleatoria |
| Estimación observada | $s(\mathbf x)$ | Valor fijo tras observarlo |
| Distribución muestral | $\mathcal L_F(\hat\theta)$ | Ley del estimador, generalmente desconocida |

¿Cómo podemos aproximar esa ley desconocida? Una primera estrategia consiste en aproximar $F$ a partir de los datos y utilizar la aproximación como si fuese la población. La siguiente sección introduce una de las formas más directas de hacerlo.

<a id="p7"></a>


### P.7. Distribución empírica y principio plug-in

#### P.7.1. De los datos a una ley de probabilidad

Dada una muestra observada $x_1,\ldots,x_n$, podemos construir una nueva medida de probabilidad que asigna un peso $1/n$ a cada observación. Para expresarla necesitamos introducir la función indicadora y la medida de Dirac.

**Definición P.12 (función indicadora).** Dado un conjunto $A\subseteq E$, se define su función indicadora como

$$
\begin{aligned}
\mathbf 1_A:E&\longrightarrow\{0,1\}\\
y&\longmapsto
\begin{cases}
1, & y\in A,\\
0, & y\notin A.
\end{cases}
\end{aligned}
$$


Utilizaremos también $\mathbf 1_{\{x_i\leq t\}}$ para indicar si la condición $x_i\leq t$ se cumple.

**Definición P.13 (medida de Dirac).** Dado $a\in\mathbb R$, la medida de Dirac en $a$ es la medida de probabilidad sobre el espacio medible $(\mathbb R,\mathcal B(\mathbb R))$ definida por

$$
\begin{aligned}
\delta_a:\mathcal B(\mathbb R)&\longrightarrow[0,1]\\
B&\longmapsto\mathbf 1_B(a).
\end{aligned}
$$

Es decir, concentra toda su masa en el punto $a$. Por tanto, cualquier conjunto medible que contenga a $a$ tiene medida 1, y cualquier conjunto medible que no lo contenga tiene medida 0.

```text
        B₁                          B₂
    ┌───────────┐              ┌───────────┐
────┼─────●─────┼──────► ℝ     ┼───────────┼────●────► ℝ
          a                                     a

       δₐ(B₁) = 1                  δₐ(B₂) = 0
```

Obsérvese que la función indicadora y la medida de Dirac utilizan la misma relación de pertenencia, pero tienen dominios diferentes:

```text
 FUNCIÓN INDICADORA                  MEDIDA DE DIRAC

 Fijamos el conjunto A.             Fijamos el punto a.
 Variamos el punto y.                Variamos el conjunto B.

          1_A                              δₐ
    E ──────────► {0,1}         ℬ(ℝ) ──────────► [0,1]
    y ──────────► 1_A(y)           B ──────────► δₐ(B)
```

La medida de Dirac nos permite, por tanto, asociar una medida de probabilidad a cada observación individual.

**Definición P.14 (medida empírica).** Dada una muestra aleatoria $X_1,\ldots,X_n$, definimos la medida empírica como

$$
P_n:=\frac1n\sum_{i=1}^n\delta_{X_i}.
$$

Como cada $X_i$ es una variable aleatoria y no un número fijo, el punto en el que cada medida de Dirac concentra su masa depende del resultado del experimento. Por ello, $P_n$ es una **medida aleatoria**.

Denotemos por $\mathcal P(\mathbb R)$ el conjunto de medidas de probabilidad sobre $(\mathbb R,\mathcal B(\mathbb R))$. Podemos expresar la medida empírica como una aplicación

$$
\begin{aligned}
P_n:\Omega&\longrightarrow\mathcal P(\mathbb R)\\
\omega&\longmapsto
\frac1n\sum_{i=1}^n\delta_{X_i(\omega)}.
\end{aligned}
$$

Mientras que una variable aleatoria real asigna un número a cada $\omega\in\Omega$, una medida aleatoria asigna una medida. Formalmente, se exige que, para cada conjunto medible fijo $B$, la aplicación $\omega\mapsto P_n(\omega)(B)$ sea medible.

```text
              X                         Φ
     Ω ──────────────► ℝⁿ ───────────────────► 𝒫(ℝ)

     ω₁ ──────────► (1,2,2,3) ──────────► ¼δ₁ + ½δ₂ + ¼δ₃

     ω₂ ──────────► (1,1,1,3) ──────────► ¾δ₁ + ¼δ₃

     ω₃ ──────────► (2,2,2,2) ──────────► δ₂


     Ω ──────────────────────────────────────► 𝒫(ℝ)
                       Pₙ = Φ ∘ X
```

Una vez realizado el experimento, para un determinado $\omega_0\in\Omega$, obtenemos la muestra observada $x_i=X_i(\omega_0)$ y, por tanto, una medida empírica fija:

$$
P_n^{\mathrm{obs}}:=P_n(\omega_0)
=\frac1n\sum_{i=1}^n\delta_{x_i}.
$$

Esta medida está definida sobre el mismo espacio medible que las medidas de Dirac:

$$
\begin{aligned}
P_n^{\mathrm{obs}}:\mathcal B(\mathbb R)&\longrightarrow[0,1]\\
B&\longmapsto\frac1n\sum_{i=1}^n\mathbf 1_B(x_i).
\end{aligned}
$$

Su masa en un conjunto $B$ es la proporción de observaciones que pertenecen a él. Si un mismo valor aparece varias veces, su masa es la suma de los pesos de todas sus apariciones.

```text
 Muestra observada:       [1]  [2]  [2]  [3]
                           │    │    │    │
 Peso individual:         1/4  1/4  1/4  1/4
                           │    │    │    │
 Conjunto B = [1,2]:       ✓    ✓    ✓    ✗
                           │    │    │
                           └────┴────┘
                                │
                                ▼
                      P₄_obs(B) = 3/4
```

**Recuadro de seguimiento — Objetos aleatorios y sus realizaciones.**

En nuestro ejemplo, el mismo resultado elemental $\omega_0$ determina las cuatro observaciones, su media y la medida empírica:

```text
 OBJETO ALEATORIO                    REALIZACIÓN EN ω₀
 ────────────────────────────────────────────────────────────
 Xᵢ : Ω → ℝ                     ───► xᵢ = Xᵢ(ω₀)
 Variable aleatoria                   Número (por ejemplo, 1)

 X : Ω → ℝ⁴                     ───► x = (1,2,2,3)
 Vector aleatorio                     Vector de números

 θ̂ = s(X) : Ω → ℝ               ───► θ̂_obs = 2
 Estimador aleatorio                  Estimación fija

 P₄ : Ω → 𝒫(ℝ)                  ───► P₄_obs = ¼δ₁ + ½δ₂ + ¼δ₃
 Medida empírica aleatoria            Medida de probabilidad fija
```

En particular, $P_4^{\mathrm{obs}}([1,2])=3/4$, porque tres de los cuatro datos pertenecen al intervalo. Si observáramos otra muestra, por ejemplo $(1,1,1,3)$, obtendríamos otra medida, $3\delta_1/4+\delta_3/4$. La medida empírica $P_4$ es aleatoria antes del experimento precisamente porque depende de la muestra; $P_4^{\mathrm{obs}}$ es una realización concreta de esa medida.

Recordando la definición de CDF de la [sección P.3](#p3), obtenemos la **función de distribución empírica** (*empirical distribution function*, EDF):

$$
\begin{aligned}
F_n(t)&:=P_n(({-\infty},t])\\
&=\frac1n\sum_{i=1}^n\delta_{X_i}(({-\infty},t])\\
&=\frac1n\sum_{i=1}^n\mathbf 1_{\{X_i\leq t\}}.
\end{aligned}
$$

**Ejemplo.** Si los datos observados son $(1,2,2,3)$, la medida empírica es

$$
P_n^{\mathrm{obs}}=\frac14\delta_1+\frac12\delta_2+\frac14\delta_3.
$$

```text
 Muestra observada       Masa empírica             CDF empírica
                         P₄_obs({t})               F₄_obs(t)
                             ▲                         ▲
                         1   │                     1   │              ●─────►
                             │                         │
    ┌───┬───┐            3/4 │                     3/4 │        ●─────○
    │ 1 │ 2 │                │                         │
    ├───┼───┤            1/2 │        ●            1/2 │
    │ 2 │ 3 │                │        │                │
    └───┴───┘            1/4 │  ●     │     ●      1/4 │  ●─────○
                             │  │     │     │          │
                         0   └──┴─────┴─────┴──► t 0   ├──○─────────────────► t
                                1     2     3             1     2     3
```


Es la misma ley discreta utilizada como ejemplo en la sección P.3, pero ahora no la hemos supuesto conocida: la hemos construido a partir de cuatro observaciones.

**Recuadro de seguimiento 5 — De la muestra a una aproximación de la ley poblacional.**

Con los datos $\mathbf x=(1,2,2,3)$ construimos la medida empírica dando a cada observación un peso de $1/4$. Como el valor $2$ aparece dos veces, acumula una masa de $2/4$.

| Valor $t$ | Masa verdadera $F(\{t\})$ | Masa empírica $P_4^{\mathrm{obs}}(\{t\})$ | CDF verdadera $F(t)$ | EDF observada $F_4^{\mathrm{obs}}(t)$ |
|---:|---:|---:|---:|---:|
| 1 | $1/2$ | $1/4$ | $1/2$ | $1/4$ |
| 2 | $1/4$ | $1/2$ | $3/4$ | $3/4$ |
| 3 | $1/4$ | $1/4$ | $1$ | $1$ |

La medida empírica $P_4^{\mathrm{obs}}$ y la EDF observada $F_4^{\mathrm{obs}}$ son dos representaciones de la misma ley: la primera asigna probabilidades a conjuntos y la segunda las acumula hasta un umbral $t$. Por ejemplo, $F_4^{\mathrm{obs}}(2)=P_4^{\mathrm{obs}}(({-\infty},2])=1/4+1/2=3/4$.

La verdadera ley $F$ no se conoce en la práctica. La ley empírica sí se puede calcular, y constituye una aproximación de $F$, no una copia exacta: en nuestro ejemplo las masas en $1$ y $2$ son diferentes.

#### P.7.2. Principio plug-in

Recordemos que el parámetro de interés tiene la forma $\theta=T(F)$ ([sección P.5](#p5)). Si la ley empírica $F_n$ constituye una buena aproximación de $F$, parece natural sustituir la distribución desconocida por la distribución empírica y aplicar el mismo funcional.

**Definición P.15 (estimador plug-in empírico).** Si $T$ está definido sobre las distribuciones empíricas consideradas, el estimador plug-in de $\theta=T(F)$ es

$$
\hat\theta:=T(F_n).
$$

El principio plug-in no es un procedimiento específico para estimar la media, sino un método general para construir estimadores de parámetros definidos mediante funcionales de la ley poblacional.

La idea consiste en sustituir la ley desconocida $F$ por la ley empírica $F_n$, manteniendo inalterado el funcional $T$.

```text
                   Ley poblacional F
                     (desconocida)
                           │
          ┌────────────────┼────────────────┐
          │                │                │
       T_media          T_varianza       T_mediana
          │                │                │
          ▼                ▼                ▼
          μ                σ²               m

                  Parámetros poblacionales


             Muestra aleatoria X₁,...,Xₙ
                           │
                           │ Construcción de
                           │ la ley empírica
                           ▼
                   Ley empírica Fₙ
                           │
          ┌────────────────┼────────────────┐
          │                │                │
       T_media          T_varianza       T_mediana
          │                │                │
          ▼                ▼                ▼
          μ̂                σ̂²               m̂

                   Estimadores plug-in
```

**Ejemplo 1 (media).** Si el parámetro de interés es la media poblacional,

$$
\mu=T(F)=\int_{\mathbb R}x\,dF(x),
$$

su estimador plug-in es

$$
\hat\mu=T(F_n)=\frac1n\sum_{i=1}^n X_i=\overline X.
$$

**Ejemplo 2 (varianza).** Si el parámetro de interés es la varianza poblacional,

$$
\sigma^2=T(F)=
\int_{\mathbb R}x^2\,dF(x)
-\left(\int_{\mathbb R}x\,dF(x)\right)^2,
$$

su estimador plug-in es

$$
\begin{aligned}
\hat\sigma^2=T(F_n)
&=\frac1n\sum_{i=1}^n X_i^2-\overline X^2\\
&=\frac1n\sum_{i=1}^n(X_i-\overline X)^2.
\end{aligned}
$$

**Ejemplo 3 (mediana).** Si el parámetro de interés es la mediana poblacional, definida como el cuantil de orden $1/2$,

$$
m=T(F)=\inf\left\{x\in\mathbb R:F(x)\geq\frac12\right\},
$$

su estimador plug-in es

$$
\hat m=T(F_n)=
\inf\left\{x\in\mathbb R:F_n(x)\geq\frac12\right\}.
$$

En los tres casos, el procedimiento es el mismo. Lo único que cambia es el funcional que define el parámetro de interés.

**Observación.** No todo estimador es necesariamente un estimador plug-in. Por ejemplo, si las observaciones son i.i.d. y tienen varianza finita, para $n>1$ podemos distinguir:

$$
\underbrace{
\frac1n\sum_{i=1}^n(X_i-\overline X)^2
}_{\text{Estimador plug-in}}
\qquad
\underbrace{
\frac1{n-1}\sum_{i=1}^n(X_i-\overline X)^2
}_{\text{Estimador insesgado}}
$$

Ambos estiman la varianza poblacional, pero responden a criterios de construcción diferentes.

A continuación, retomaremos el caso de la media para estudiar con mayor detalle cómo se relaciona el principio plug-in con los conceptos de funcional, estadístico y distribución empírica introducidos anteriormente.

**Recuadro de seguimiento 6 — El principio plug-in une los dos caminos.**

En el recuadro 3 estimamos la media poblacional directamente a partir de los datos. Ahora podemos obtener la misma estimación aplicando el funcional media a la ley empírica del recuadro 5.

```text
 POBLACIÓN

 F (ley verdadera) ────── T ─────► θ = T(F) = 1.75
        │                           media desconocida
        │ muestreo i.i.d.
        ▼
 X = (X₁,X₂,X₃,X₄)
        │ observar
        ▼
 x = (1,2,2,3)
        │
        ├─────────────────────────────────────┐
        │                                     │
        ▼                                     ▼
 CAMINO PLUG-IN                         CAMINO DIRECTO
 Construir F₄_obs                       sobre el vector x
 (masas 1/4, 2/4, 1/4)                  │
        │                                     │
        │ T: media de una ley                │ s: media del vector
        ▼                                     ▼
 1·1/4 + 2·2/4 + 3·1/4                 (1 + 2 + 2 + 3)/4
        │                                     │
        ▼                                     ▼
 T(F₄_obs) = 2                             s(x) = 2
        └──────────────────┬──────────────────┘
                           ▼
                       θ̂_obs = 2
```

La idea del plug-in es conservar el mismo funcional $T$ que define el parámetro y cambiar únicamente la ley sobre la que se aplica:

$$
\underbrace{T(F)}_{\theta\,\text{ desconocido}}
\quad\longrightarrow\quad
\underbrace{T(F_4)}_{\hat\theta\,\text{ aleatorio}}
\quad\xrightarrow{\text{observar}}\quad
\underbrace{T(F_4^{\mathrm{obs}})}_{\hat\theta_{\mathrm{obs}}=2}.
$$

Para la media, el camino plug-in y el directo coinciden incluso antes de observar la muestra: $T(F_4)=s(\mathbf X)=\overline X$. Esto no convierte a la ley empírica en la verdadera ley, ni significa que todos los estimadores sean plug-in. El desarrollo siguiente demuestra la igualdad para la media.


**Ejemplo.** Para el funcional media de la sección P.5,

$$
\begin{aligned}
T(F_n)
&=\int_{\mathbb R}x\,dF_n(x)\\
&=\int_{\mathbb R}x\,dP_n(x)\\
&=\frac1n\sum_{i=1}^n\int_{\mathbb R}x\,d\delta_{X_i}(x)\\
&=\frac1n\sum_{i=1}^n X_i\\
&=\overline X.
\end{aligned}
$$

Así obtenemos exactamente la media muestral definida en la [sección P.6](#p6). Lo que antes habíamos presentado como una elección natural de estimador resulta ser, en realidad, una aplicación particular del principio plug-in.

**Observación.** El esquema de aproximación no es por sí mismo una demostración de que $T(F_n)$ se aproxime a $T(F)$. Necesitamos precisar en qué sentido converge $F_n$ y qué propiedades debe satisfacer $T$. Estas cuestiones se desarrollarán en las [secciones 3](#sec-3) y [5](#sec-5).

#### P.7.3. Aproximación paramétrica de la ley

Si disponemos de un modelo paramétrico $\{F_\eta:\eta\in\Theta\}$, podemos estimar el parámetro del modelo mediante un estimador $\hat\eta$ basado en la muestra y utilizar la ley ajustada $F_{\hat\eta}$ en lugar de $F_n$.

El funcional de interés puede calcularse entonces mediante

$$
\hat\theta=T(F_{\hat\eta}).
$$

Conviene distinguir $\eta$, que identifica la ley dentro del modelo, de $\theta$, que es la característica que queremos estimar. Pueden coincidir, pero no tienen por qué hacerlo.

Con los datos $(1,2,2,3)$, la diferencia se aprecia en las posibles observaciones generadas:

```text
                          Datos: 1, 2, 2, 3
                                 │
                 ┌───────────────┴───────────────┐
                 ▼                               ▼
           Ley empírica                   Normal ajustada
       masas: 1/4, 1/2, 1/4              media 2, varianza 1/2 (*)
                 │                               │
          Valores: 1, 2, 3             Valores: cualquier real
```

(*) Usando la varianza con divisor $n$ para ajustar el modelo normal. En ambos casos la media ajustada es 2, pero las leyes generadoras son diferentes.

Hemos llegado así a dos formas de aproximar $F$: una mediante el modelo ajustado y otra mediante la medida empírica. Ambas servirán como distribuciones generadoras en el bootstrap.

<a id="p8"></a>
### P.8. Remuestreo

#### P.8.1. Idea general

En la [sección P.6](#p6) vimos que para conocer la distribución muestral de un estimador sería útil repetir muchas veces el experimento original. El inconveniente es que habitualmente solo disponemos de una muestra.

**Definición P.16 (remuestreo).** Llamaremos remuestreo al conjunto de procedimientos que construyen muestras artificiales o configuraciones transformadas a partir de los datos originales o de un modelo ajustado a ellos.

Denotaremos por $\mathbf X^{*(b)}$ la $b$-ésima muestra artificial, por $B$ el número de réplicas generadas y por

$$
\hat\theta_b^*:=s(\mathbf X^{*(b)})
$$

el estimador calculado sobre la réplica $b$.

                    MUESTRA ORIGINAL
                   ┌─────────────────┐
                   │  2  4  5  7  9  │
                   └────────┬────────┘
                            │
                    θ̂ = 5.4
                            │
                 Remuestreo con reemplazo
                            │
          ┌─────────┬───────┴────────┬─────────┐
          ▼         ▼                ▼         ▼

       Réplica 1  Réplica 2       Réplica 3  Réplica B
      ┌─────────┐ ┌─────────┐    ┌─────────┐ ┌─────────┐
      │2 2 5 7 9│ │4 4 5 9 9│    │2 4 4 5 7│ │7 7 9 2 9│
      └────┬────┘ └────┬────┘    └────┬────┘ └────┬────┘
           │           │              │           │
           ▼           ▼              ▼           ▼
        θ̂*₁=5.0     θ̂*₂=6.2        θ̂*₃=4.4     θ̂*ᵦ=6.8
           │           │              │           │
           └───────────┴──────┬───────┴───────────┘
                              ▼
                 Colección de estimaciones

                  {5.0, 6.2, 4.4, ..., 6.8}
                              │
                              ▼
                  Distribución empírica
                 de los estimadores remuestreados

#### P.8.2. Bootstrap: una primera descripción

En el **bootstrap** sustituimos la ley poblacional desconocida por una aproximación de esa ley construida a partir de los datos y generamos nuevas muestras a partir de esa aproximación. Si denotamos por $\widetilde F$ la ley generadora (es decir, la ley que aproxima a la ley poblacional), las dos alternativas estudiadas en el bloque son

$$
\widetilde F=
\begin{cases}
F_{\hat\eta},&\text{bootstrap paramétrico},\\
F_n,&\text{bootstrap no paramétrico}.
\end{cases}
$$

En estas expresiones se considera que la muestra original ya está observada, de modo que la ley generadora se mantiene fija al crear las réplicas.

Para una muestra i.i.d., generamos $n$ observaciones independientes de $\widetilde F$ en cada réplica:

$$
X_1^{*(b)},\ldots,X_n^{*(b)}
\overset{\mathrm{i.i.d.}}{\sim}\widetilde F.
$$

En el caso **paramétrico**, las observaciones se generan a partir de la distribución paramétrica ajustada $F_{\hat\eta}$. Cada extracción es independiente de las anteriores y no modifica la ley generadora. Los valores generados no tienen por qué coincidir con los observados en la muestra original.

En el caso **no paramétrico**, las observaciones se generan a partir de la distribución empírica $F_n$. Esto equivale a seleccionar observaciones originales uniformemente y **con reemplazo**: después de cada selección, la observación sigue estando disponible para ser elegida de nuevo.

Por tanto, el mecanismo probabilístico es el mismo en ambos casos: generar observaciones independientes a partir de una ley que permanece fija. La diferencia reside exclusivamente en cómo se construye dicha ley generadora.

**Ejemplo.** Consideremos una muestra observada $\mathbf x=(1,2,3)$ y supongamos que el estimador de interés es la media muestral, cuyo valor observado es $\hat\theta=2$.

En el bootstrap paramétrico, podemos asumir un modelo normal y estimar sus parámetros por máxima verosimilitud, obteniendo $\hat\mu=2$ y $\hat\sigma^2=2/3$. En el bootstrap no paramétrico, construimos directamente la distribución empírica, que asigna una probabilidad $1/3$ a cada una de las tres observaciones originales.

El procedimiento completo puede representarse esquemáticamente de la siguiente manera:

```text
                                        MUESTRA ORIGINAL
                                            [1, 2, 3]
                                                |
                                   Construir la ley generadora
                                                |
                       +------------------------+------------------------+
                       v                                                 v
             BOOTSTRAP PARAMETRICO                           BOOTSTRAP NO PARAMETRICO
                       |                                                 |
              Ajustar una normal                             Construir la ley empirica
                   N(2, 2/3)                                            F_n
                       |                                                 |
             Simular de la normal                             Muestrear con reemplazo
                       |                                                 |
       +---------------+---------------+                 +---------------+---------------+
       v               v               v                 v               v               v
   Replica 1       Replica 2       Replica 3         Replica 1       Replica 2       Replica 3
 [1.2,2.4,3.0]   [0.8,1.7,2.3]   [2.1,3.0,3.6]        [1,1,3]         [2,3,2]         [3,3,3]
       |               |               |                 |               |               |
       v               v               v                 v               v               v
 Media = 2.20    Media = 1.60    Media = 2.90      Media = 1.67    Media = 2.33    Media = 3.00
       |               |               |                 |               |               |
       +---------------+---------------+                 +---------------+---------------+
                       |                                                 |
                       v                                                 v
            {2.20, 1.60, 2.90, ...}                           {1.67, 2.33, 3.00, ...}
                       |                                                 |
                       v                                                 v
            Distribucion bootstrap                            Distribucion bootstrap
                  parametrica                                     no parametrica
```

En ambos casos, una vez construida la ley generadora $\widetilde F$, repetimos el procedimiento de generación de muestras artificiales $B$ veces. Sobre cada réplica aplicamos la misma función estadística $s$ que utilizamos sobre la muestra original:

$$
\hat\theta_b^*
=
s(\mathbf X^{*(b)}),
\qquad b=1,\ldots,B.
$$

Obtenemos así una colección de estimaciones

$$
\hat\theta_1^*,\hat\theta_2^*,\ldots,\hat\theta_B^*,
$$

cuya distribución empírica aproxima la distribución bootstrap del estimador, es decir, su distribución muestral bajo la ley generadora $\widetilde F$.

Obsérvese que la diferencia entre ambos procedimientos se encuentra exclusivamente en la construcción de $\widetilde F$. Una vez fijada esta ley, los pasos posteriores son conceptualmente idénticos.

En definitiva, **el bootstrap intenta reproducir artificialmente el proceso de muestreo poblacional utilizando una aproximación de la ley poblacional desconocida**, con el objetivo de estudiar la distribución muestral del estimador de interés.


**Recuadro de seguimiento 7 — Del muestreo original al bootstrap.**

Ya hemos obtenido una estimación, $\hat\theta_{\mathrm{obs}}=2$. Ahora queremos aproximar la distribución muestral de $\hat\theta$ (recuadro 4), para estudiar cuánto podría variar la estimación. Como desconocemos $F$, en el bootstrap no paramétrico utilizamos $F_4^{\mathrm{obs}}$ como ley generadora.

```text
 MUNDO REAL (distribución que queremos conocer)

 F verdadera ── 4 extracciones i.i.d. ──► X ── s ──► θ̂
      │                                               │
      │ aproximamos F                                 │ aproximamos
      ▼                                               ▼ su ley
 F₄_obs ────── 4 extracciones i.i.d. ────► X* ─ s ──► θ̂*

 MUNDO BOOTSTRAP (distribución que podemos calcular)
```

La muestra original $\mathbf x=(1,2,2,3)$ permanece fija. Generamos cada réplica extrayendo cuatro datos con reemplazo, y aplicamos la misma función $s$ a cada muestra artificial:

```text
 Datos originales:  [1] [2] [2] [3]   →   θ̂_obs = 2
                         │
                         │ remuestreo con reemplazo
             ┌───────────┼───────────┐
             ▼           ▼           ▼
          (1,1,2,3)   (2,2,2,2)   (2,3,3,3)   ...
             │           │           │
             ▼           ▼           ▼
           1.75         2.00        2.75       ...
             └───────────┼───────────┘
                         ▼
              Distribución de las medias bootstrap
```

Estas réplicas son ilustrativas. La ley empírica $F_4^{\mathrm{obs}}$ describe **una extracción bootstrap**, mientras que la distribución bootstrap de $\hat\theta^*$ describe la media de cuatro extracciones. Por ejemplo, la probabilidad de que esa media sea $1$ es $(1/4)^4=1/256$, frente a $(1/2)^4=1/16$ en el mundo real.

La ley bootstrap ideal se obtiene de todas las réplicas posibles, con sus probabilidades; generar $B$ réplicas permite aproximarla numéricamente. Aumentar $B$ mejora esa aproximación, pero no corrige por sí solo la diferencia entre la ley empírica y la verdadera ley poblacional.

La idea es utilizar la variación de las réplicas para aprender acerca de la variabilidad del estimador original. La validez de esta aproximación y sus condiciones se estudian en las [secciones 1](#sec-1) a [5](#sec-5). En diseños no i.i.d. puede ser necesario adaptar el procedimiento a la estructura de los datos.

Los tests de permutaciones también generan nuevas configuraciones a partir de los datos, pero su objetivo es diferente. Antes de describirlos, necesitamos introducir el lenguaje de los contrastes de hipótesis.

<a id="p9"></a>
### P.9. Contrastes de hipótesis

#### P.9.1. Hipótesis nula y alternativa

En las secciones anteriores estudiamos cómo utilizar una muestra para obtener información acerca de una ley poblacional desconocida $F$. En particular, nos interesaba estimar algún parámetro de dicha ley y estudiar la distribución muestral de su estimador.

Ahora nos plantearemos una pregunta diferente. En lugar de preguntarnos cuánto vale un determinado parámetro, formularemos una afirmación acerca de la ley $F$ e investigaremos si los datos observados proporcionan evidencia en contra de esa afirmación.

Consideremos, por ejemplo, una moneda que lanzamos diez veces. Representamos cada lanzamiento mediante una variable aleatoria:

$$
X_i=
\begin{cases}
1 & \text{si obtenemos cara},\\
0 & \text{si obtenemos cruz}.
\end{cases}
$$

Suponemos que los lanzamientos son independientes y que todos siguen la misma ley:

$$
X_i\sim\operatorname{Bernoulli}(p).
$$

El parámetro $p$ representa la probabilidad de obtener cara y es desconocido.

Supongamos que observamos la siguiente muestra:

$$
\mathbf x=(1,1,1,1,0,1,1,1,1,1).
$$

Hemos obtenido nueve caras y una cruz.

Con estos mismos datos podemos formular dos preguntas diferentes:

```text
            Muestra observada
        x = (1,1,1,1,0,1,1,1,1,1)
                     │
          ┌──────────┴──────────┐
          ▼                     ▼
      ESTIMACIÓN             CONTRASTE

 ¿Cuánto vale p?        ¿Podría ser p = 0.5?

       p̂ = 0.9          ¿Es razonable obtener
                         nueve caras con una
                         moneda equilibrada?
```

En el primer caso, construimos una estimación del parámetro desconocido. En el segundo, investigamos una afirmación concreta acerca de dicho parámetro.

Esta segunda pregunta es la que motiva los contrastes de hipótesis.

**Definición P.17 (hipótesis estadísticas).** Sean $\mathcal F_0$ y $\mathcal F_1$ dos subconjuntos disjuntos y no vacíos del modelo estadístico $\mathcal F$. Consideraremos las hipótesis

$$
H_0:F\in\mathcal F_0,
\qquad
H_1:F\in\mathcal F_1.
$$

Denominaremos a $H_0$ **hipótesis nula** y a $H_1$ **hipótesis alternativa**. Frecuentemente se toma $\mathcal F_1=\mathcal F\setminus\mathcal F_0$.

En nuestro ejemplo, el modelo estadístico es

$$
\mathcal F=
\{\operatorname{Bernoulli}(p):p\in[0,1]\}.
$$

Si queremos investigar si la moneda está equilibrada, podemos formular:

$$
\begin{aligned}
H_0 &: p=1/2,\\
H_1 &: p\neq 1/2.
\end{aligned}
$$

Equivalentemente,

$$
\mathcal F_0=
\{\operatorname{Bernoulli}(1/2)\},
$$

$$
\mathcal F_1=
\{\operatorname{Bernoulli}(p):p\neq 1/2\}.
$$

```text
           Espacio de parámetros

          H₁          H₀          H₁
     ◄────────────────●────────────────►
     0               0.5               1

     Monedas       Moneda          Monedas
     sesgadas      equilibrada     sesgadas
     hacia cruz                    hacia cara
```

Cuando una hipótesis contiene una única ley poblacional, como ocurre aquí con $H_0$, se denomina **hipótesis simple**. Cuando contiene varias leyes posibles, se denomina **hipótesis compuesta**.

Una vez formuladas las hipótesis, ¿cómo podemos utilizar nuestras diez observaciones para decidir si rechazamos $H_0$?

La idea fundamental será suponer provisionalmente que $H_0$ es cierta y estudiar qué resultados podríamos obtener en esas condiciones. Después compararemos esos posibles resultados con el que realmente hemos observado.

Si el resultado observado es suficientemente extremo bajo $H_0$, tendremos evidencia en su contra.

Esto no significa que sea imposible obtener nueve caras con una moneda equilibrada. Precisamente porque es posible, necesitamos cuantificar hasta qué punto ese resultado es excepcional.

---

#### P.9.2. Estadístico de contraste y nivel

**Elección del estadístico de contraste**

Recordemos que, en las secciones anteriores, definimos un estadístico como una función medible de la muestra:

$$
s:\mathbb R^n\longrightarrow\mathbb R.
$$

Al aplicarla a la muestra aleatoria $\mathbf X$, obtenemos una variable aleatoria $s(\mathbf X)$ y, al aplicarla a una muestra observada $\mathbf x$, obtenemos un valor concreto $s(\mathbf x)$.

Un **estadístico de contraste** no es un objeto matemático diferente. Es simplemente un estadístico que hemos elegido para utilizarlo en un contraste de hipótesis.

En esta sección utilizaremos la letra mayúscula $S$ para identificar la función elegida como estadístico de contraste:

$$
S(\mathbf X)=s(\mathbf X).
$$

La elección de la mayúscula es únicamente una convención de notación. Seguimos trabajando con los mismos estadísticos que en las secciones anteriores.

Volvamos al problema de la moneda:

$$
H_0:p=1/2,
\qquad
H_1:p\neq 1/2.
$$

Si la moneda está equilibrada, esperamos obtener aproximadamente cinco caras en diez lanzamientos. Por tanto, observar un número de caras muy alejado de cinco podría constituir evidencia contra $H_0$.

Podemos comenzar definiendo el número de caras como el estadístico

$$
K(\mathbf X)=\sum_{i=1}^{10}X_i.
$$

Sin embargo, nos interesan tanto los resultados con muchas caras como los resultados con pocas caras. Obtener nueve caras y obtener una sola cara son resultados igualmente extremos respecto de lo que esperamos de una moneda equilibrada.

Por ello, elegimos como estadístico de contraste la distancia entre el número de caras y cinco:

$$
\boxed{
S(\mathbf X)=|K(\mathbf X)-5|
}
$$

Veamos cómo actúa esta función sobre los distintos resultados posibles:

| Número de caras $K$ | Estadístico $S=|K-5|$ |
|---:|---:|
| 0 | 5 |
| 1 | 4 |
| 2 | 3 |
| 3 | 2 |
| 4 | 1 |
| 5 | 0 |
| 6 | 1 |
| 7 | 2 |
| 8 | 3 |
| 9 | 4 |
| 10 | 5 |

```text
Número de caras K:

   0   1   2   3   4   5   6   7   8   9   10
   │   │   │   │   │   │   │   │   │   │    │
   ▼   ▼   ▼   ▼   ▼   ▼   ▼   ▼   ▼   ▼    ▼
   5   4   3   2   1   0   1   2   3   4    5

Valor del estadístico S
```

Ahora los resultados que intuitivamente consideramos más incompatibles con una moneda equilibrada reciben valores más grandes del estadístico $S$.

Esto es lo que queremos decir cuando afirmamos que un estadístico de contraste permite **detectar discrepancias entre los datos y la hipótesis nula**.

También podríamos haber utilizado la media muestral:

$$
S'(\mathbf X)=\left|\overline X-\frac12\right|.
$$

En este caso,

$$
S'(\mathbf X)=\frac{S(\mathbf X)}{10},
$$

por lo que ambos estadísticos ordenan los posibles resultados exactamente de la misma manera.

La elección del estadístico depende de la hipótesis que queremos investigar. Si nuestra hipótesis alternativa hubiera sido $H_1:p>1/2$, nos interesaría detectar exclusivamente un exceso de caras y podríamos utilizar directamente $S(\mathbf X)=K(\mathbf X)$.

**Distribución muestral del estadístico bajo la hipótesis nula**

Hemos construido un estadístico que asigna valores grandes a los resultados que consideramos más extremos respecto de $H_0$.

Sin embargo, todavía no sabemos qué valores de $S$ son suficientemente grandes como para rechazar la hipótesis nula.

Para responder a esta pregunta recurriremos a un concepto que ya conocemos: la distribución muestral de un estadístico.

Si suponemos que $H_0$ es cierta, entonces

$$
X_i\overset{\mathrm{i.i.d.}}{\sim}
\operatorname{Bernoulli}(1/2).
$$

Por tanto,

$$
K(\mathbf X)=\sum_{i=1}^{10}X_i
\sim\operatorname{Binomial}(10,1/2).
$$

Conocemos, pues, la distribución muestral de $K$ bajo $H_0$:

$$
P_{H_0}(K=k)=
\binom{10}{k}\left(\frac12\right)^{10}.
$$

Podemos calcular a partir de ella la distribución muestral de $S=|K-5|$.

```text
          Suponemos provisionalmente H₀ cierta
                   Xᵢ ~ Bernoulli(0.5)
                            │
                            ▼
                 X₁, X₂, ..., X₁₀
                            │
                            ▼
                       K = Σ Xᵢ
                            │
                            ▼
                    K ~ Bin(10,0.5)
                            │
                            ▼
                       S = |K-5|
                            │
                            ▼
                 Distribución de S bajo H₀
```

La distribución resultante es:

| $S$ | Valores correspondientes de $K$ | $P_{H_0}(S=s)$ |
|---:|:---:|---:|
| 0 | 5 | 252/1024 |
| 1 | 4, 6 | 420/1024 |
| 2 | 3, 7 | 240/1024 |
| 3 | 2, 8 | 90/1024 |
| 4 | 1, 9 | 20/1024 |
| 5 | 0, 10 | 2/1024 |

Podemos representarla esquemáticamente:

```text
Probabilidad bajo H₀

S = 0   ████████████
S = 1   █████████████████████
S = 2   ████████████
S = 3   ████▌
S = 4   █
S = 5   ▏
```

Observamos que los valores 4 y 5 del estadístico son muy poco frecuentes cuando la moneda está equilibrada.

Esta distribución constituye nuestra referencia: nos permite saber qué valores puede tomar el estadístico y con qué probabilidad, suponiendo que $H_0$ sea cierta.

Obsérvese que no hemos estimado la ley poblacional a partir de la muestra observada. En este cálculo utilizamos la ley especificada por la propia hipótesis nula.

**Del estadístico a la decisión: regla de rechazo**

Una vez elegido el estadístico y conocida su distribución bajo $H_0$, necesitamos establecer una regla que transforme su valor en una decisión.

Por ejemplo, podríamos decidir rechazar $H_0$ siempre que

$$
S(\mathbf x)\geq4.
$$

Esto equivale a rechazar la hipótesis nula cuando obtenemos cero, una, nueve o diez caras.

```text
Muestra observada x
         │
         ▼
Calcular S(x)
         │
         ▼
    ¿S(x) ≥ 4?
      ╱     ╲
    Sí       No
    │         │
    ▼         ▼
Rechazar   No rechazar
   H₀          H₀
```

Para formalizar matemáticamente esta decisión introducimos la función $\varphi$.

**Definición P.18 (regla de rechazo).** Una regla de rechazo no aleatorizada es una función medible

$$
\varphi:\mathbb R^n\longrightarrow\{0,1\},
$$

donde

$$
\varphi(\mathbf x)=
\begin{cases}
1 & \text{si rechazamos }H_0,\\
0 & \text{si no rechazamos }H_0.
\end{cases}
$$

En nuestro ejemplo, esta función es

$$
\varphi(\mathbf x)=
\begin{cases}
1 & \text{si }S(\mathbf x)\geq4,\\
0 & \text{si }S(\mathbf x)<4.
\end{cases}
$$

O, utilizando una función indicadora,

$$
\boxed{
\varphi(\mathbf x)=
\mathbf 1_{\{S(\mathbf x)\geq4\}}
}
$$

De manera más general, cuando los valores grandes de $S$ se consideran más extremos bajo la hipótesis nula, podemos construir una regla de rechazo mediante

$$
\varphi(\mathbf x)=
\mathbf 1_{\{S(\mathbf x)\geq c\}},
$$

donde $c$ es un umbral que debemos determinar.

La relación entre ambos objetos matemáticos es, por tanto, la siguiente:

$$
\underbrace{\mathbf x}_{\text{muestra}}
\xrightarrow{\ S\ }
\underbrace{S(\mathbf x)}_{\text{valor del estadístico}}
\xrightarrow{\ \mathbf 1_{\{\cdot\geq c\}}\ }
\underbrace{\varphi(\mathbf x)}_{\text{decisión}}.
$$

El estadístico $S$ cuantifica una característica de los datos relevante para el contraste. La función $\varphi$ utiliza ese valor para tomar una decisión.

El conjunto de todas las muestras que conducen al rechazo de $H_0$ se denomina **región crítica**:

$$
C=\{\mathbf x:\varphi(\mathbf x)=1\}.
$$

Para la regla de rechazo anterior,

$$
C=\{\mathbf x:S(\mathbf x)\geq c\}.
$$

En consecuencia, el estadístico $S$, la función $\varphi$ y la región crítica $C$ son tres objetos relacionados, pero diferentes.

**¿Cómo elegimos el umbral de rechazo?**

Hasta ahora hemos propuesto rechazar $H_0$ cuando $S\geq4$. Pero ¿por qué cuatro y no tres o cinco?

El problema es que, aunque la hipótesis nula sea cierta, podemos observar resultados extremos simplemente por azar.

Por ejemplo, una moneda perfectamente equilibrada puede producir diez caras consecutivas. Si rechazáramos $H_0$ después de observar ese resultado, estaríamos cometiendo un error, pues la moneda realmente estaría equilibrada.

Este error se denomina **error de tipo I**: rechazar la hipótesis nula cuando esta es cierta.

Como no conocemos la verdadera ley poblacional, no podemos garantizar que nuestra decisión sea correcta en cada experimento. Lo que sí podemos hacer es diseñar una regla de rechazo cuya probabilidad de cometer este tipo de error esté controlada.

**Definición P.19 (nivel de significación).** Para $0<\alpha<1$, un contraste tiene nivel $\alpha$ si

$$
\sup_{F\in\mathcal F_0}
P_F(\varphi(\mathbf X)=1)
\leq\alpha.
$$

Es decir, cualquiera que sea la ley verdadera dentro de la hipótesis nula, la probabilidad de rechazarla erróneamente no supera $\alpha$.

En el caso de una hipótesis nula simple,

$$
H_0:F=F_0,
$$

la condición se reduce a

$$
P_{F_0}(\varphi(\mathbf X)=1)
\leq\alpha.
$$

Si utilizamos una regla de rechazo de la forma

$$
\varphi(\mathbf X)=
\mathbf 1_{\{S(\mathbf X)\geq c\}},
$$

obtenemos

$$
P_{F_0}(\varphi(\mathbf X)=1)
=
P_{F_0}(S(\mathbf X)\geq c).
$$

Por tanto, debemos elegir un umbral $c$ que satisfaga

$$
\boxed{
P_{F_0}(S(\mathbf X)\geq c)\leq\alpha.
}
$$

Volvamos a la moneda. Supongamos que queremos diseñar un contraste de nivel $\alpha=0.05$.

Podemos comparar diferentes umbrales de rechazo:

| Umbral $c$ | Probabilidad de rechazo bajo $H_0$ | ¿Cumple el nivel 0.05? |
|---:|---:|:---:|
| 1 | 0.7539 | No |
| 2 | 0.3438 | No |
| 3 | 0.1094 | No |
| 4 | 0.0215 | Sí |
| 5 | 0.0020 | Sí |

Elegimos $c=4$, puesto que es el menor umbral que satisface la condición y, entre estas reglas de rechazo, el que permite rechazar ante un mayor conjunto de resultados sin superar el nivel fijado.

Nuestra regla de rechazo queda así:

```text
Distribución del número de caras bajo H₀

K =  0   ▏                         Rechazar
K =  1   █                         Rechazar
K =  2   ████
K =  3   ████████████
K =  4   █████████████████████
K =  5   █████████████████████████
K =  6   █████████████████████
K =  7   ████████████
K =  8   ████
K =  9   █                         Rechazar
K = 10   ▏                         Rechazar
```

Bajo $H_0$, las $2^{10}=1024$ secuencias de lanzamientos son equiprobables. Las regiones de rechazo contienen $1+10+10+1=22$ secuencias.

Por tanto,

$$
P_{H_0}(\varphi(\mathbf X)=1)
=
\frac{22}{1024}
\approx0.0215<0.05.
$$

El nivel nominal que hemos fijado es $0.05$, mientras que la probabilidad efectiva de cometer un error de tipo I es aproximadamente $0.0215$.

En un contraste discreto no siempre podemos alcanzar exactamente el nivel nominal mediante una regla no aleatorizada.

Finalmente, recuperamos nuestra muestra observada, en la que obtuvimos nueve caras:

$$
S(\mathbf x)=|9-5|=4.
$$

Como $4\geq4$, rechazamos $H_0$ al nivel de significación del 5 %.

**Interpretación frecuentista del nivel de significación**

Imaginemos que disponemos de una moneda que sabemos que está equilibrada y repetimos muchas veces el experimento completo de diez lanzamientos.

```text
                   Moneda equilibrada
                           │
         ┌─────────┬───────┴───────┬─────────┐
         ▼         ▼               ▼         ▼
    Experimento Experimento     Experimento ...
         1           2               3
         │           │               │
         ▼           ▼               ▼
       K = 6       K = 9           K = 4
         │           │               │
         ▼           ▼               ▼
       S = 1       S = 4           S = 1
         │           │               │
         ▼           ▼               ▼
       φ = 0       φ = 1           φ = 0
                     │
                     ▼
               Error de tipo I
```

En algunos experimentos rechazaremos erróneamente $H_0$, aunque la moneda esté equilibrada.

Si repetimos el procedimiento un número suficientemente grande de veces, la proporción de experimentos en los que cometemos este error tenderá a $0.0215$.

Esto es lo que controla el nivel de significación: la frecuencia de errores de nuestro procedimiento cuando la hipótesis nula es cierta. No nos proporciona la probabilidad de que una hipótesis rechazada sea verdadera.

**Recuadro de seguimiento 8 — De la hipótesis nula a la regla de rechazo.**

Volvamos a los datos $\mathbf x=(1,2,2,3)$. Esta vez no queremos estimar la media: queremos investigar si el valor $3$ aparece más frecuentemente de lo que predice la ley del recuadro 1. Tomamos esa ley como referencia hipotética $F_0$:

$$
H_0:F=F_0,\qquad H_1:P_F(X=3)>1/4,
$$

con masas de $F_0$ iguales a $(1/2,1/4,1/4)$ en $1,2,3$, respectivamente. $H_0$ especifica una ley completa, mientras que $H_1$ se concentra en una característica: un exceso de observaciones iguales a $3$. No pretende abarcar todas las leyes distintas de $F_0$. Elegimos por ello el estadístico

$$
S(\mathbf X)=\sum_{i=1}^{4}\mathbf 1_{\{X_i=3\}}.
$$

```text
 BAJO H₀                              MUESTRA OBSERVADA
 F = F₀                               x = (1,2,2,3)
    │                                          │
    ▼                                          ▼
 P(Xᵢ = 3) = 1/4                      Contar los valores 3
    │                                          │
    ▼                                          ▼
 S ~ Binomial(4,1/4)                  S(x) = 1
```

Bajo $H_0$, cada indicador es Bernoulli$(1/4)$ y los cuatro son independientes. Por tanto, conocemos la distribución nula de $S$. Para diseñar una regla de rechazo de la forma $S\geq c$ al nivel $\alpha=0.05$, comparamos sus probabilidades de cola:

| Umbral $c$ | $P_{H_0}(S\geq c)$ | ¿Cumple el nivel 0.05? |
|---:|---:|:---:|
| 1 | $175/256\approx0.6836$ | No |
| 2 | $67/256\approx0.2617$ | No |
| 3 | $13/256\approx0.0508$ | No |
| 4 | $1/256\approx0.0039$ | Sí |

Elegimos $c=4$, el menor umbral admisible. Así, $\varphi(\mathbf x)=\mathbf 1_{\{S(\mathbf x)\geq4\}}$. La región crítica contiene únicamente la muestra $(3,3,3,3)$; la probabilidad efectiva de error de tipo I es $1/256$, menor que el nivel nominal del 5 %.

Como hemos observado un solo $3$, $S(\mathbf x)=1<4$: **no rechazamos $H_0$**. El siguiente recuadro recuperará este resultado utilizando el p-valor en lugar de fijar primero el umbral de rechazo.

---

#### P.9.3. p-valor

**Motivación**

Hasta ahora hemos seguido el siguiente procedimiento:

```text
Fijar un nivel de significación α
                │
                ▼
Conocer la distribución de S bajo H₀
                │
                ▼
Determinar un umbral de rechazo c
                │
                ▼
Calcular S(x) y compararlo con c
                │
                ▼
      Rechazar o no rechazar H₀
```

Este procedimiento nos proporciona una decisión para un nivel de significación concreto.

Sin embargo, también podría interesarnos cuantificar directamente hasta qué punto es extremo el resultado observado, sin limitarnos inicialmente a una decisión binaria.

Para ello introducimos el **p-valor**.

Recuperemos la distribución de nuestro estadístico bajo la hipótesis nula y señalemos el valor que hemos observado:

```text
Distribución de S bajo H₀

S = 0   ████████████
S = 1   █████████████████████
S = 2   ████████████
S = 3   ████▌
S = 4   █                      ◄── Valor observado
S = 5   ▏                      ◄── Valor más extremo
```

Hemos observado $s_{\mathrm{obs}}=4$.

Queremos calcular la probabilidad de que, si $H_0$ fuera cierta, obtuviéramos un valor del estadístico al menos tan extremo como el observado.

Como hemos construido $S$ de manera que sus valores grandes representan resultados más extremos, esta probabilidad es

$$
p_{\mathrm{obs}}=
P_{H_0}(S\geq4).
$$

Debemos incluir tanto el valor observado como todos los valores más extremos:

$$
\begin{aligned}
p_{\mathrm{obs}}
&=P_{H_0}(S=4)+P_{H_0}(S=5)\\
&=\frac{20}{1024}+\frac{2}{1024}\\
&=\frac{22}{1024}\\
&\approx0.0215.
\end{aligned}
$$

Es decir, si la moneda estuviera equilibrada, la probabilidad de obtener un resultado al menos tan extremo como el que hemos observado sería aproximadamente del 2.15 %.

Obsérvese que, como estamos realizando un contraste bilateral, consideramos extremos tanto un exceso como un defecto de caras.

```text
    Resultados al menos tan extremos
           como el observado

    ▼   ▼                           ▼   ▼
    0   1   2   3   4   5   6   7   8   9   10
    █████                           █████
    └───┘                           └───┘
 Cola izquierda                   Cola derecha

           S = |K-5| ≥ 4

    p_obs = P(K ≤ 1) + P(K ≥ 9)
```

En general, cuando conocemos la distribución nula de un estadístico $S$ y sus valores grandes representan resultados más extremos, podemos construir el p-valor observado mediante

$$
\boxed{
p_{\mathrm{obs}}
=
P_{H_0}(S\geq s_{\mathrm{obs}})
}
$$

donde

$$
s_{\mathrm{obs}}=S(\mathbf x).
$$

La fórmula anterior compara nuestro resultado con la distribución muestral del estadístico bajo la hipótesis nula.

En el caso de una distribución continua, puede representarse esquemáticamente como el área de una cola:

```text
Densidad de S bajo H₀

           ╭─────╮
          ╱       ╲
         ╱         ╲
        ╱           ╲
 ______╱             ╲░░░░░░░░______
──────────────────────│──────────────► s
                      │
                     s_obs

                   ░ Área = p_obs
```

En una hipótesis nula simple, la distribución de referencia viene determinada por la única ley poblacional que contiene $H_0$. En hipótesis compuestas, la elección de esta distribución requiere una justificación adicional.

**Relación entre el p-valor y el nivel de significación**

El p-valor permite tomar una decisión mediante una regla especialmente sencilla:

$$
\varphi(\mathbf x)=
\mathbf 1_{\{p(\mathbf x)\leq\alpha\}}.
$$

Es decir, rechazamos $H_0$ cuando

$$
\boxed{p_{\mathrm{obs}}\leq\alpha.}
$$

En nuestro ejemplo, hemos obtenido $p_{\mathrm{obs}}\approx0.0215$. Por tanto:

| Nivel de significación $\alpha$ | Decisión |
|---:|---|
| 0.10 | Rechazamos $H_0$ |
| 0.05 | Rechazamos $H_0$ |
| 0.025 | Rechazamos $H_0$ |
| 0.01 | No rechazamos $H_0$ |

Para esta familia de reglas de rechazo, el p-valor es el menor nivel de significación al que rechazaríamos la hipótesis nula.

En la práctica, el nivel de significación utilizado para tomar la decisión debe establecerse antes de examinar los resultados.

**El p-valor como estadístico**

Hasta ahora hemos hablado del p-valor observado, que es un número concreto calculado a partir de nuestra muestra.

Sin embargo, si realizáramos otro experimento, obtendríamos otra muestra, otro valor de $S$ y, en consecuencia, otro p-valor.

```text
Muestra aleatoria X
         │
         ▼
       S(X)
         │
         ▼
       p(X)
```

Por tanto, el propio p-valor es también un estadístico: una función de la muestra aleatoria.

Esta observación permite definir formalmente qué propiedades debe satisfacer un p-valor para que pueda utilizarse en un contraste de hipótesis.

**Definición P.20 (p-valor válido).** Un p-valor es un estadístico $p(\mathbf X)$ con valores en $[0,1]$ tal que, para todo $u\in[0,1]$ y toda ley $F\in\mathcal F_0$,

$$
\boxed{
P_F(p(\mathbf X)\leq u)\leq u.
}
$$

La notación $p(\mathbf X)$ representa aquí el estadístico denominado p-valor, no el parámetro $p$ de la distribución Bernoulli.

¿Por qué exigimos esta propiedad?

Recordemos que queremos rechazar $H_0$ cuando el p-valor sea menor o igual que $\alpha$. La probabilidad de rechazar erróneamente $H_0$, suponiendo que la verdadera ley pertenece a $\mathcal F_0$, es entonces

$$
\begin{aligned}
P_F(\varphi(\mathbf X)=1)
&=P_F(p(\mathbf X)\leq\alpha)\\
&\leq\alpha.
\end{aligned}
$$

Por tanto, la definición de p-valor válido garantiza precisamente que la regla de rechazo construida a partir de él controle el error de tipo I.

**Distribución muestral del p-valor**

Como el p-valor es un estadístico, también posee una distribución muestral.

Podemos calcular, para cada resultado posible de nuestro experimento, el p-valor que obtendríamos:

| Número de caras $K$ | $S=\lvert K-5\rvert$ | p-valor |
|:---:|---:|---:|
| 0, 10 | 5 | 0.0020 |
| 1, 9 | 4 | 0.0215 |
| 2, 8 | 3 | 0.1094 |
| 3, 7 | 2 | 0.3438 |
| 4, 6 | 1 | 0.7539 |
| 5 | 0 | 1.0000 |

Ahora podemos preguntarnos, por ejemplo, cuál es la probabilidad de obtener un p-valor menor o igual que 0.05 cuando la moneda está equilibrada.

Consultando la tabla, vemos que esto solamente sucede cuando obtenemos cero, una, nueve o diez caras. Por tanto,

$$
P_{H_0}(p(\mathbf X)\leq0.05)
=
\frac{22}{1024}
\approx0.0215
\leq0.05.
$$

Esta es una ilustración concreta de la propiedad que acabamos de exigir en la definición P.20.

En general, la función de distribución del p-valor bajo $H_0$ debe satisfacer

$$
F_p(u)=P_{H_0}(p(\mathbf X)\leq u)\leq u.
$$

![CDF exacta del p-valor unilateral de diez lanzamientos de una moneda equilibrada, frente a la diagonal u](figures/preliminares/p28_validez.png)

El gráfico ilustra esta misma propiedad para un contraste unilateral, en el que se utiliza $K$ directamente como estadístico de contraste.

La diagonal representa la función $u\mapsto u$, mientras que los escalones representan la función de distribución del p-valor. La segunda nunca supera a la primera.

En un contraste discreto, el p-valor solamente puede tomar determinados valores, por lo que su función de distribución presenta escalones. En el caso de una hipótesis nula simple y una construcción mediante una distribución nula continua, el p-valor tiene distribución uniforme en $[0,1]$, y ambas curvas coinciden.

**¿Qué significa y qué no significa un p-valor?**

Un p-valor pequeño indica que el resultado observado es extremo según la distribución de referencia establecida por $H_0$ y el estadístico elegido.

No significa que la probabilidad de que $H_0$ sea verdadera sea pequeña.

En nuestro ejemplo,

$$
P_{H_0}(S\geq s_{\mathrm{obs}})
\approx0.0215
$$

no significa que

$$
P(H_0\text{ cierta}\mid\mathbf X=\mathbf x)
=0.0215.
$$

Son probabilidades conceptualmente diferentes. La primera se calcula suponiendo que $H_0$ es cierta. La segunda requeriría un marco probabilístico adicional que asignara probabilidades a las propias hipótesis.

De la misma manera, no rechazar $H_0$ tampoco demuestra que esta sea verdadera: simplemente significa que no hemos encontrado suficiente evidencia para rechazarla mediante el procedimiento utilizado.

**Recuadro de seguimiento 9 — El p-valor observado y su validez.**

Continuamos el contraste del recuadro 8: $H_0:F=F_0$, $H_1:P_F(X=3)>1/4$ y $S(\mathbf X)$ cuenta los valores iguales a $3$. La distribución de referencia es $S\sim\operatorname{Binomial}(4,1/4)$ bajo $H_0$. Con nuestra muestra $\mathbf x=(1,2,2,3)$, hemos observado $s_{\mathrm{obs}}=1$.

```text
 Distribución de S bajo H₀             Cola del p-valor

 S = 0       81/256   ████████████     No se incluye
 S = 1      108/256   ████████████████ ◄── Valor observado
 S = 2       54/256   ████████         ┐
 S = 3       12/256   ██               ├─ Más extremos
 S = 4        1/256   ▏                ┘

             p_obs = (108 + 54 + 12 + 1)/256
```

El p-valor suma la probabilidad de obtener el valor observado o uno mayor, porque la alternativa es unilateral de cola derecha:

$$
p_{\mathrm{obs}}=P_{H_0}(S\geq1)
=1-\left(\frac34\right)^4
=\frac{175}{256}\approx0.6836.
$$

Es decir, si la ley poblacional fuera $F_0$, aproximadamente el 68.4 % de las muestras de tamaño cuatro contendrían al menos un $3$. No es un resultado extremo y, como $p_{\mathrm{obs}}>0.05$, no rechazamos $H_0$, igual que en el recuadro 8.

Pero el p-valor observado es solo una realización del estadístico $p(\mathbf X)$. Si repitiéramos el muestreo, podríamos obtener los siguientes p-valores:

| $S(\mathbf X)$ | $P_{H_0}(S=s)$ | p-valor $P_{H_0}(S\geq s)$ |
|---:|---:|---:|
| 0 | $81/256$ | $1$ |
| 1 | $108/256$ | $175/256$ |
| 2 | $54/256$ | $67/256$ |
| 3 | $12/256$ | $13/256$ |
| 4 | $1/256$ | $1/256$ |

Por ejemplo, bajo $H_0$ solo obtenemos un p-valor menor o igual que $0.05$ cuando $S=4$:

$$
P_{H_0}(p(\mathbf X)\leq0.05)=\frac{1}{256}\leq0.05.
$$

De hecho, en cada valor posible $u$ del p-valor, la probabilidad acumulada $P_{H_0}(p(\mathbf X)\leq u)$ es exactamente $u$; entre esos valores permanece constante y no supera $u$. Por ello, este procedimiento produce un **p-valor válido** según la definición P.20, aunque su distribución no sea uniforme.

La validez es una propiedad del procedimiento bajo $H_0$, no del número $0.6836$ considerado aisladamente. No rechazar $H_0$ tampoco demuestra que $F=F_0$: solamente indica que el contraste no ha encontrado suficiente evidencia de un exceso de valores iguales a $3$.

---

#### P.9.4. ¿Qué ocurre si no conocemos la distribución nula?

En los dos ejemplos anteriores hemos podido realizar el contraste porque conocíamos la distribución muestral del estadístico bajo $H_0$.

En particular, hemos seguido los siguientes pasos:

```text
  Hipótesis nula H₀
          │
          ▼
  Ley poblacional bajo H₀
          │
          ▼
  Ley de la muestra aleatoria X
          │
          ▼
  Distribución muestral de S(X)
          │
          ▼
  Comparación con el valor observado
          │
          ▼
        p-valor
```

En estos ejemplos, el paso más importante, obtener la distribución de $S$ bajo $H_0$, pudo resolverse analíticamente utilizando la distribución binomial.

Sin embargo, en problemas más complejos podemos encontrarnos con estadísticos cuya distribución bajo la hipótesis nula no conocemos o resulta difícil de calcular.

```text
         Datos observados x
                 │
                 ▼
          Calcular S(x)
                 │
                 ▼
              s_obs
                 │
                 │       ¿Con qué distribución
                 │        debemos compararlo?
                 │                 │
                 │                 ▼
                 └───────────────  ?
                                   │
                                   ▼
                     No podemos calcular todavía
                              el p-valor
```

Este será precisamente uno de los problemas que abordaremos mediante las técnicas de remuestreo.

En particular, estudiaremos cómo las **pruebas de permutaciones** permiten construir, bajo determinadas condiciones, una distribución de referencia válida para el contraste sin necesidad de conocer analíticamente la distribución muestral del estadístico.

Su fundamento será una propiedad de simetría de la distribución conjunta de las observaciones denominada intercambiabilidad, que definiremos formalmente en la [sección 6](#sec-6).

Por ahora, basta comprender que las permutaciones no introducen una nueva manera de interpretar los contrastes de hipótesis. Introducen una manera de obtener la distribución de referencia que necesitamos para realizar esos contrastes.

```text
                      Contraste de hipótesis
                                │
                                ▼
                 Necesitamos una distribución
                     de referencia bajo H₀
                                │
               ┌────────────────┴────────────────┐
               ▼                                 ▼
      Podemos obtenerla                 No podemos obtenerla
       analíticamente                    fácilmente de forma
                                              analítica
               │                                 │
               ▼                                 ▼
     Ejemplo: distribución              Podemos recurrir a
           binomial                     permutaciones válidas,
                                        si H₀ y el diseño
                                         lo permiten
               │                                 │
               └────────────────┬────────────────┘
                                ▼
                  Comparar el valor observado
                    con dicha distribución
                                │
                                ▼
                             p-valor
```

<a id="p10"></a>
### P.10. Relación entre los dos métodos del bloque

Los preliminares nos permiten comprender por qué el bootstrap y los tests de permutaciones, aunque se apoyan ambos en el remuestreo, responden a problemas matemáticamente diferentes.

En el bootstrap partimos del problema de estimación desarrollado en las [secciones P.5](#p5) y [P.6](#p6). La distribución muestral de $\hat\theta$ depende de la ley desconocida $F$. Para aproximarla, sustituimos $F$ por una ley construida a partir de la muestra y generamos réplicas de ella.

En los tests de permutaciones partimos del problema de contraste introducido en la [sección P.9](#p9). Queremos construir una distribución de referencia compatible con $H_0$. En lugar de estimar necesariamente la ley poblacional completa, aprovechamos transformaciones permitidas por la hipótesis nula para construir esa referencia.

```text
                         Datos observados
                                │
                ┌───────────────┴────────────────┐
                ▼                                ▼
             BOOTSTRAP                   TEST DE PERMUTACIONES
                │                                │
       Aproximar la ley F             Imponer la referencia bajo H₀
                │                                │
       Generar nuevas muestras           Transformar los datos
                │                                │
       Recalcular el estimador        Recalcular el estadístico S
                │                                │
                ▼                                ▼
       Aproximar incertidumbre          Calcular un p-valor
```

En un ejemplo de dos grupos, la diferencia entre las operaciones se ve directamente en los valores:

```text
Datos:                  A = [1, 2]      B = [3, 4]

Bootstrap de la media global (no paramétrico):
   [1, 2, 3, 4]   →   [1, 1, 3, 4]   →   media = 2.25
                       se repite 1; falta 2

Permutación de etiquetas (si es válida bajo H₀):
   A=[1, 2], B=[3, 4]  →  A*=[1, 3], B*=[2, 4]
                          mismos cuatro valores
                          media(B*) - media(A*) = 1
```

El bootstrap del ejemplo cambia los valores seleccionados; la permutación conserva los valores y cambia su asignación a los grupos.

El capítulo siguiente comenzará por precisar qué entendemos por incertidumbre de un estimador. Introduciremos el sesgo, la varianza, el error estándar y los intervalos de confianza. A partir de esas definiciones, podremos formular el objetivo del bootstrap de manera precisa.

[Volver al índice](#indice)

---

<a id="sec-0"></a>
## 0. Mapa del bloque

**Para empezar.** Imaginá que medimos la duración de cinco baterías. Podemos preguntarnos dos cosas: «¿Con qué precisión estimé su duración típica?» o «¿Hay evidencia de que una marca dura más que otra?». Para la primera queremos reproducir la variación de una estimación; para la segunda, generar resultados compatibles con la ausencia de diferencias. Estas dos preguntas organizan todo el bloque.

```text
RESAMPLING METHODS
│
├── Bootstrap: ¿cuánto varía mi estimador?
│   ├── Paramétrico: simular de F_{θ̂}
│   ├── No paramétrico: remuestrear de F_n con reemplazo
│   ├── Distribución empírica y principio plug-in
│   └── Sesgo, varianza, error estándar, intervalos
│
└── Permutation tests: ¿es compatible lo observado con H₀?
    ├── Intercambiabilidad bajo H₀
    ├── Distribución condicional exacta / Monte Carlo
    ├── Dos muestras, datos pareados y asociación
    ├── Tests condicionales, regresión y series temporales
    └── Datos circulares, multivariantes y funcionales
```

| | Bootstrap no paramétrico | Bootstrap paramétrico | Permutaciones |
|---|---|---|---|
| Objetivo principal | Aproximar distribución de un estimador | Ídem, bajo un modelo | Contrastar una hipótesis nula |
| Distribución de partida | $F_n$ | $F_{\hat\theta}$ | Distribución condicional bajo $H_0$ |
| Operación | Con reemplazo | Generar datos del modelo | Reordenar sin reemplazo dentro de cada réplica |
| Valores observados | Pueden repetirse u omitirse | Pueden aparecer valores nuevos | Se conservan (según la transformación permitida) |
| Fundamento | Plug-in y regularidad | Adecuación del modelo | Intercambiabilidad |

[Volver al índice](#indice)

---

# Parte I. Bootstrap

<a id="sec-1"></a>
## 1. El problema estadístico

**Para empezar.** Pesamos cinco manzanas y obtenemos una media de 150 g. ¿Es una buena estimación del peso medio de todas las manzanas? Con otro conjunto de cinco podríamos obtener 145 o 157 g. No nos basta con conocer 150 g: necesitamos medir cuánto varía ese cálculo de una muestra a otra. Si solo tenemos esas cinco manzanas, ¿cómo podemos aproximar esa variabilidad? Ese es el problema que resolverá el bootstrap.

En inferencia no solo interesa encontrar un número que aproxime un parámetro: también queremos saber cuánto variaría ese número al repetir el experimento. Esta distinción entre estimación y distribución muestral será el punto de partida del bootstrap.

Recuperemos la distinción entre estimador y distribución muestral de [P.6](#p6).

**Definición (sesgo, varianza y error estándar).** Para un estimador real $\hat\theta$ de un parámetro fijo $\theta$, suponiendo que existen los momentos correspondientes,

$$b_F(\hat\theta)=E_F[\hat\theta]-\theta,\qquad v_F(\hat\theta)=E_F[(\hat\theta-E_F\hat\theta)^2],\qquad SE_F(\hat\theta)=\sqrt{v_F(\hat\theta)}.$$

El sesgo mide un desplazamiento sistemático; la varianza, la dispersión alrededor de la esperanza. El error cuadrático medio (ECM) es la esperanza del cuadrado del error. Descomponiendo $\hat\theta-\theta=(\hat\theta-E_F\hat\theta)+(E_F\hat\theta-\theta)$, obtenemos

$$\begin{aligned}
\operatorname{ECM}_F(\hat\theta)&=E_F[(\hat\theta-\theta)^2]\\
&=v_F(\hat\theta)+b_F(\hat\theta)^2,
\end{aligned}$$

pues el término cruzado tiene esperanza cero.

El sesgo y la varianza son características de la distribución muestral. Si queremos delimitar una región plausible para el parámetro, necesitamos además el concepto de cuantil.

**Definición (cuantil e intervalo de confianza).** Para una CDF $G$ y $0<u<1$, $q_u(G)=\inf\{t:G(t)\ge u\}$. Un intervalo de confianza de nivel $1-\alpha$ es un intervalo aleatorio $[L(X),U(X)]$ cuyo procedimiento satisface $P_F(L(X)\le\theta\le U(X))\ge1-\alpha$ para las leyes consideradas. Un intervalo aproximado pretende alcanzar esa cobertura aproximadamente, por ejemplo asintóticamente. Una vez observados los datos, los extremos son fijos; la cobertura se refiere a repeticiones del muestreo.

Denotamos por $z_u$ el cuantil de la normal estándar. El intervalo de Wald tiene la forma $\hat\theta\pm z_{1-\alpha/2}\widehat{SE}$, cuando el error estandarizado es aproximadamente normal y el error estándar está bien estimado. El intervalo percentil usa cuantiles de las réplicas bootstrap, como formalizaremos en la [sección 4.4](#sec-4-4).

**Esquema 1 — ¿Qué queremos conocer?**

```text
            Población F (desconocida)
                     │
              muestreo de n datos
                     ▼
              x₁, x₂, ..., xₙ
                     │ T
                     ▼
              estimación θ̂
                     │
         ¿Cuánto cambiaría si repitiese
             la toma de la muestra?
                     ▼
        distribución muestral de θ̂
```

Sea $X_1,\ldots,X_n\overset{iid}{\sim}F$, y sea $\theta=T(F)$ el parámetro que queremos estimar. Una vez elegido $\hat\theta=T(F_n)$, interesa conocer su precisión: sesgo, varianza, distribución del error $\hat\theta-\theta$ e intervalos de confianza.

Por ejemplo, si $\mu=E[X]$, $\sigma^2=\operatorname{Var}(X)<\infty$, $\bar X=n^{-1}\sum_i X_i$ y $s^2=(n-1)^{-1}\sum_i(X_i-\bar X)^2$ para $n\ge2$, la independencia permite calcular:

$$\hat\mu=\bar X,\qquad \operatorname{Var}(\bar X)=\frac{\sigma^2}{n},\qquad \widehat{\operatorname{Var}}(\bar X)=\frac{s^2}{n}.$$

Para otros estadísticos no disponemos necesariamente de una fórmula analítica. En una familia con densidad o función de masa $f(x;\eta)$, la verosimilitud para datos i.i.d. es $L(\eta)=\prod_i f(x_i;\eta)$; un estimador de máxima verosimilitud maximiza $L$ (o su logaritmo). Para estimadores de máxima verosimilitud, bajo condiciones de regularidad, se puede aproximar la varianza mediante $[nI(\theta)]^{-1}$, con información de Fisher $I(\theta)=E_\theta[(\partial_\theta\log f(X;\theta))^2]$. El bootstrap es otra estrategia: aproximar numéricamente la distribución muestral.

Si conociéramos $F$, podríamos simular muestras y recalcular el estimador para aproximar su distribución muestral. Como no conocemos $F$, necesitamos una aproximación. La primera posibilidad consiste en suponer una familia paramétrica; la segunda, en utilizar la distribución empírica, que estudiaremos en las [secciones 3](#sec-3) y [4](#sec-4).

<a id="sec-2"></a>
## 2. Bootstrap paramétrico

**Para empezar.** Lanzamos una moneda 20 veces y observamos 12 caras. Estimamos su probabilidad de cara como 0.6. ¿Qué pasaría si repitiésemos los 20 lanzamientos? No conocemos la probabilidad verdadera, pero podemos simular una moneda con probabilidad 0.6, repetir el experimento y recalcular la proporción. Así obtenemos una aproximación de cuánto podría variar nuestra estimación.

Supongamos que $F=F_\eta$ pertenece a una familia conocida, con parámetro desconocido $\eta$. Queremos estudiar $\theta=T(F_\eta)$.

El símbolo $\hat\eta$ designa el ajuste a la muestra observada; $\hat\theta=T(F_{\hat\eta})$ es la cantidad estimada. En cada réplica se distingue el modelo generador fijo $F_{\hat\eta}$ del nuevo ajuste $F_{\hat\eta^*}$. La diferencia $\hat\theta^*-\hat\theta$ imita el error $\hat\theta-\theta$.

1. Ajustar el modelo a la muestra original y obtener $\hat\eta$.
2. Generar $X_1^*,\ldots,X_n^*\overset{iid}{\sim}F_{\hat\eta}$ (o simular el diseño completo si hay estructura).
3. Reajustar el modelo a la nueva muestra y calcular $\hat\theta^*$.
4. Repetir $B$ veces y estudiar la distribución de $\hat\theta_1^*,\ldots,\hat\theta_B^*$.

**Esquema 2 — Bootstrap paramétrico.** Se mantiene fijo el modelo ajustado al simular cada réplica; se recalcula el estimador en cada muestra.

```text
Muestra original ── ajuste ──> F_{η̂}
                               │
                 ┌─────────────┼─────────────┐
                 ▼             ▼             ▼
               X*₁           X*₂           X*ᴮ
               (n datos)     (n datos)     (n datos)
                 │             │             │
                 ▼             ▼             ▼
                θ̂*₁          θ̂*₂   ...    θ̂*ᴮ
                 └─────────────┼─────────────┘
                               ▼
                   distribución de réplicas
```

**Ejemplo de prevalencia.** Se observan 3 éxitos entre 20 sujetos. $\hat p=0.15$. Simulamos $K_b^*\sim\operatorname{Bin}(20,0.15)$ y calculamos $p_b^*=K_b^*/20$. Los apuntes obtienen un IC percentil del 95% de $(0,0.35)$ con 1000 réplicas, frente al Wald sin truncar $(-0.0065,0.3065)$. La cobertura del percentil no está garantizada por el mero hecho de simular; la discreción y la cercanía a los límites del parámetro importan.

```r
p_hat <- 3/20
p_star <- rbinom(1000, size = 20, prob = p_hat)/20
quantile(p_star, c(.025, .975))
```

El ejemplo anterior muestra cómo simular un estadístico sencillo a partir de una ley binomial. En captura-recaptura, el mecanismo de muestreo cambia: el número de éxitos se obtiene extrayendo sin reemplazo de una población finita. La receta bootstrap sigue siendo la misma, pero la ley generadora debe corresponder al diseño.

<a id="sec-2-1"></a>
### 2.1. Captura-recaptura

**Para empezar.** Queremos estimar cuántos peces hay en un lago. Marcamos 10, los liberamos y al día siguiente capturamos otros 10: dos llevan marca. Si aproximadamente una quinta parte de la población está marcada, estimaríamos unos 50 peces. Pero con otra captura podríamos encontrar uno o tres marcados. ¿Cómo cuantificamos esa incertidumbre? Simulamos nuevas capturas en una población de tamaño estimado.

Se capturan y marcan $n_1$ individuos. Se liberan y después se capturan $n_2$; de estos, $m$ estaban marcados. Si $N$ es el tamaño de la población, la relación $n_1/N\approx m/n_2$ conduce a Lincoln-Petersen:

$$\hat N_{LP}=\frac{n_1n_2}{m}.$$

Chapman propone una corrección de sesgo que, además, está definida cuando $m=0$:

$$\hat N_C=\frac{(n_1+1)(n_2+1)}{m+1}-1.$$

Con $n_1,n_2$ fijos, el número de recapturas tiene distribución hipergeométrica:

$$P(M=k)=\frac{\binom{n_1}{k}\binom{N-n_1}{n_2-k}}{\binom{N}{n_2}}.$$

La estimación de la varianza de Chapman que aparece en las diapositivas es:

$$\widehat{\operatorname{Var}}(\hat N_C)=\frac{(n_1+1)(n_2+1)(n_1-m)(n_2-m)}{(m+2)(m+1)^2}.$$

Para $n_1=5,n_2=8,m=2$: $\hat N_{LP}=20$, $\hat N_C=17$, varianza estimada $27$ e IC normal aproximado $17\pm10$.

Bootstrap: usar $\hat N_C$ como población ajustada, simular $M^*\sim\operatorname{Hypergeom}(\hat N_C,n_1,n_2)$, volver a aplicar Chapman y calcular los cuantiles. Si el tamaño ajustado no es entero, hay que especificar cómo convertirlo en un tamaño poblacional válido.

Supuestos: población cerrada; muestras aleatorias; igual probabilidad de captura; el marcaje no modifica la probabilidad posterior; no se pierden marcas. Un bootstrap basado en este modelo no elimina el sesgo producido por violar esos supuestos.

**Aplicación epidemiológica:** `Bangkok_HIV.pdf` (Mastro et al., 1994) utiliza dos fuentes de captura para estimar la población de consumidores de opiáceos de Bangkok en 1991. Obtiene 36 600 (IC 95%: 31 538–41 662). Es un ejemplo de captura-recaptura, no de validación del bootstrap. Discute dependencia entre capturas, heterogeneidad y problemas de identificación.

En captura-recaptura hemos simulado la variable realmente observada (número de recapturas). En supervivencia aplicaremos la misma idea a un caso donde no siempre se observa directamente la variable de interés.

<a id="sec-2-2"></a>
### 2.2. Supervivencia con censura

**Para empezar.** Seguimos a tres pacientes durante un estudio: dos presentan el evento a los 4 y 7 meses, pero del tercero solo sabemos que seguía libre del evento al terminar el seguimiento, a los 10 meses. Esos 10 meses no son su tiempo hasta el evento. Al simular estudios nuevos, tenemos que reproducir tanto los tiempos hasta el evento como la posibilidad de que el seguimiento termine antes.

En `bootparexample.pdf`, los tiempos verdaderos $T_i$ siguen una log-logística:

$$f(t;\alpha,\beta)=\frac{(\beta/\alpha)(t/\alpha)^{\beta-1}}{[1+(t/\alpha)^\beta]^2},\quad t>0.$$

Se simula $U\sim U(0,1)$ y se aplica la transformada inversa:

$$T=\alpha\left(\frac{U}{1-U}\right)^{1/\beta}.$$

Censura independiente $C\sim\operatorname{Exp}(0.5)$; observamos $Y=\min(T,C)$ y $\Delta=\mathbf1_{\{T\le C\}}$. El ejemplo original usa $n=200$, $\alpha=2$, $\beta=1.5$; hay 86 eventos y 114 censuras. Se ajusta con `survreg(..., dist="loglogistic")`, con $\hat\alpha=\exp(\text{intercepto})$ y $\hat\beta=1/\text{scale}$.

Para cada réplica se simulan tanto los tiempos como la censura, se construyen $(Y^*,\Delta^*)$ y se reajusta. El PDF usa $B=500$ y mantiene el mecanismo de censura simulado. Resultados:

| Parámetro | IC percentil | IC normal |
|---|---|---|
| $\alpha$ | (1.55, 2.15) | (1.51, 2.12) |
| $\beta$ | (1.63, 2.27) | (1.59, 2.22) |

Idea: reproducir la estructura observacional, no solo generar tiempos de supervivencia ignorando la censura. El remuestreo no paramétrico adaptado a datos de supervivencia no se desarrolla en este bloque.

<a id="sec-3"></a>
## 3. Distribución empírica (EDF)

**Para empezar.** Tenemos los datos 1, 2, 2 y 5. No sabemos si proceden de una distribución normal ni de ninguna otra familia conocida. ¿Podemos construir una distribución directamente con ellos? Sí: damos a cada observación un peso de 1/4; el valor 2 recibe en total 1/2. Esta pequeña distribución será nuestra población aproximada.

Hasta aquí hemos supuesto una familia paramétrica. ¿Qué ocurre si no tenemos motivos para elegir una? Recuperemos la medida empírica de los [preliminares](#fundamentos). Su interés no es solo descriptivo: proporciona una estimación de la ley completa, a partir de la cual construiremos el bootstrap no paramétrico.

Denotaremos por $\delta_a$ la medida de Dirac en $a$, es decir, $\delta_a(A)=\mathbf1_{\{a\in A\}}$. La medida empírica $P_n$ asigna a un conjunto la proporción de observaciones que caen en él.

<a id="sec-3-1"></a>
### 3.1. Definición y propiedades

**Para empezar.** Con esos cuatro valores, ¿qué proporción es menor o igual que 2? Tres de cuatro, es decir, 3/4. Para 1 obtenemos 1/4 y para 5 obtenemos 1. Si repetimos esta pregunta para todos los umbrales, construimos una función escalonada que aproxima la CDF poblacional (véase [P.7](#p7)).

$$F_n(x)=\frac1n\sum_{i=1}^n\mathbf1_{\{X_i\le x\}}.$$

Es la CDF de la medida $P_n=\frac1n\sum_i\delta_{X_i}$. Coloca masa $1/n$ en cada observación; si hay repeticiones, las masas se acumulan. Es escalonada y continua por la derecha.

La forma escalonada es consecuencia de que cada observación contribuye con un salto cuando se supera su valor. Para estudiar su error en un punto, aprovechamos que cada indicador solo puede tomar dos valores.

Para $x$ fijo, los indicadores son i.i.d. Bernoulli$(F(x))$. Por tanto:

$$nF_n(x)\sim\operatorname{Bin}(n,F(x)),$$
$$E[F_n(x)]=F(x),\qquad \operatorname{Var}(F_n(x))=\frac{F(x)(1-F(x))}{n}.$$

El teorema central del límite (TCL) afirma que, para variables i.i.d. de media $\mu$ y varianza finita positiva $\sigma^2$, $\sqrt n(\bar X-\mu)/\sigma\xrightarrow{d}\mathcal N(0,1)$, donde $\xrightarrow{d}$ denota convergencia en distribución. Aplicándolo a los indicadores (y considerando aparte los casos degenerados $F(x)=0,1$), obtenemos:

$$\sqrt n(F_n(x)-F(x))\xrightarrow{d}\mathcal N(0,F(x)(1-F(x))).$$

Para $s\le t$, el producto de indicadores es $\mathbf1_{\{X_i\le s\}}$, luego

$$\operatorname{Cov}(F_n(s),F_n(t))=\frac{F(s)(1-F(t))}{n}.$$

Las propiedades anteriores describen la distribución empírica como estimador de $F(x)$ para cada $x$. Podemos justificar además su elección mediante la idea de máxima verosimilitud definida en la [sección 1](#sec-1), ahora sin restringirnos a una familia paramétrica finito-dimensional.

<a id="sec-3-2"></a>
### 3.2. Estimador no paramétrico de máxima verosimilitud

**Para empezar.** Observamos tres valores distintos: 1, 4 y 8. Si queremos asignarles probabilidades para que sea lo más probable posible obtener esos tres datos independientes, ¿conviene dar casi todo el peso al 1? No: dejaríamos poca probabilidad para los otros dos. Repartir el peso en tercios maximiza el producto de las tres probabilidades. A continuación veremos la justificación general.

Si las observaciones son distintas, asignarles masas $p_1,\ldots,p_n$ da una verosimilitud proporcional a $\prod_i p_i$ (el factor $n!$ de la presentación corresponde a la muestra no ordenada). Con $\sum_i p_i\le1$, la desigualdad media aritmética–geométrica implica

$$\prod_i p_i\le\left(\frac{\sum_i p_i}{n}\right)^n\le (1/n)^n.$$

La igualdad se alcanza para $p_i=1/n$. Si hay empates, la masa de cada valor es su frecuencia relativa. Así se obtiene $F_n$.

<a id="sec-3-3"></a>
### 3.3. Convergencia uniforme: Glivenko–Cantelli

**Para empezar.** Queremos estimar la CDF de los tiempos de espera en urgencias. Que nuestra aproximación acierte bastante bien la proporción de esperas inferiores a 30 minutos no garantiza que acierte para 10, 60 o 120 minutos. Necesitamos controlar el mayor error vertical de toda la curva. Glivenko–Cantelli y DKW responden precisamente a esa pregunta.

Recordemos que converger puntualmente significa controlar el error para cada $x$ fijo. Converger uniformemente significa controlar simultáneamente todos los $x$ mediante el supremo del error. La notación $\xrightarrow{a.s.}$ significa convergencia casi segura: el límite se cumple en un evento de probabilidad uno.

La convergencia puntual es insuficiente para controlar toda la función simultáneamente. El teorema de Glivenko–Cantelli afirma que, para cualquier CDF $F$,

$$D_n=\sup_{x\in\mathbb R}|F_n(x)-F(x)|\xrightarrow{a.s.}0.$$

Es decir, la EDF converge uniformemente casi seguramente a $F$.

**Desigualdad DKW (Dvoretzky–Kiefer–Wolfowitz, constante de Massart):**

$$P(D_n>\varepsilon)\le 2e^{-2n\varepsilon^2}.$$

Igualando el lado derecho a $\alpha$, obtenemos una banda simultánea de confianza de nivel al menos $1-\alpha$:

$$F_n(x)\pm\sqrt{\frac{\log(2/\alpha)}{2n}}.$$

Se pueden truncar los extremos a $[0,1]$. Para $\alpha=.05$: semiancho 0.192 si $n=50$ y 0.136 si $n=100$. No depende de la forma de $F$.

**Esquema 3 — Una CDF empírica y su distancia a F.** Cada salto tiene altura 1/n si no hay empates. La distancia supremo es la mayor separación vertical, no horizontal.

```text
F(x)
 1 ┤                              ┌──────── Fₙ
   │                       ┌──────┘  ······ F
   │                 ┌─────┘ ········
   │            ┌────┘  ···↑··
   │       ┌────┘ ······   │ diferencia vertical
   │   ┌───┘ ·····         ↓ en un x fijo
 0 ┼───┘····─────────────────────────── x
       x₁  x₂   x₃   x₄    x₅    x₆
```

La banda DKW rodea a toda la escalera con un semiancho fijo; no es una colección de intervalos puntuales del 95%.

![Ejemplo didáctico simulado: 50 observaciones N(0,1), CDF teórica y banda simultánea DKW al 95%.](figures/01_edf_dkw.png)

*Ejemplo didáctico simulado: 50 observaciones N(0,1), CDF teórica y banda simultánea DKW al 95%.*

Mientras Glivenko–Cantelli describe la desaparición del error uniforme, Donsker estudia las fluctuaciones a escala $\sqrt n$. Un **puente browniano estándar** es un proceso gaussiano centrado $B(u)$, $0\le u\le1$, de covarianza $\min(u,v)-uv$; puede representarse como $B(u)=W(u)-uW(1)$ para un movimiento browniano estándar $W$. Así, $B(0)=B(1)=0$ casi seguramente. La notación $s\wedge t$ significa $\min(s,t)$.

**Donsker:** $\sqrt n(F_n-F)$ converge en distribución a un proceso gaussiano centrado, $B(F(x))$, donde $B$ es un puente browniano, con covarianza $F(s\wedge t)-F(s)F(t)$. Si $F$ es continua, $\sqrt nD_n$ tiene como límite la distribución de Kolmogorov. Para $F$ discontinua, esta última afirmación requiere matizarse (aclaración matemática a las diapositivas).

Ya tenemos una ley estimada y un resultado que controla su error. El siguiente paso consiste en trasladar esa aproximación a las cantidades que dependen de la ley.

<a id="sec-3-4"></a>
### 3.4. Principio plug-in

**Para empezar.** Queremos estimar la probabilidad de que una espera supere 30 minutos. En una muestra de cinco esperas, dos superan ese límite. La probabilidad estimada es 2/5: hemos calculado sobre la distribución empírica la misma característica que nos interesaba de la población. Esta sustitución sistemática es el principio plug-in.

Si el parámetro es un funcional de la distribución $\theta=T(F)$, sustituir $F$ por su estimador $F_n$ produce $\hat\theta=T(F_n)$.

| Parámetro | Funcional $T(F)$ | Estimador plug-in |
|---|---|---|
| Media | $\int x\,dF(x)$ | $\bar X$ |
| Varianza | $\int(x-\mu)^2\,dF(x)$ | $n^{-1}\sum_i(X_i-\bar X)^2$ |
| Cuantil $p$ | $F^{-1}(p)$ | $X_{(\lceil np\rceil)}$ |
| Probabilidad de cola | $1-F(c)$ | $n^{-1}\sum_i\mathbf1_{\{X_i>c\}}$ |
| Correlación | $\rho(F)$ (bivariante) | $r$ |
| Distancia a $F_0$ | $\sup_x|F(x)-F_0(x)|$ | $\sup_x|F_n(x)-F_0(x)|$ |

Plug-in no significa insesgado: la varianza plug-in divide por $n$. Si $T$ es continuo en la topología adecuada, la convergencia de la distribución estimada permite deducir la consistencia de $T(F_n)$. No toda función de $F$ es continua respecto de la distancia uniforme entre CDFs (los momentos requieren control adicional).

<a id="sec-4"></a>
## 4. Bootstrap no paramétrico

**Para empezar.** Solo tenemos cuatro tiempos de espera: 5, 8, 12 y 20 minutos. ¿Cuánto varía su mediana? Sin elegir una familia de distribuciones, podemos colocar esos cuatro valores en una bolsa, sacar cuatro veces devolviendo cada papel y recalcular la mediana. Al repetirlo obtenemos una colección de medianas que aproxima su variabilidad.

El [bootstrap paramétrico](#sec-2) simulaba desde un modelo ajustado. Ahora podemos sustituir ese modelo por $F_n$, cuya construcción y convergencia acabamos de estudiar. La idea es aplicar el [principio plug-in](#sec-3-4) no solo al parámetro, sino también a la ley del estimador.

<a id="sec-4-1"></a>
### 4.1. El principio: plug-in un nivel más arriba

**Para empezar.** Con los datos 2, 4 y 6 estimamos la media poblacional como 4. Ahora sacamos una muestra artificial, por ejemplo 2, 2 y 6, cuya media es 10/3. En el mundo original ignoramos la diferencia entre nuestra media y la verdadera; en el mundo artificial sí conocemos la diferencia entre 10/3 y 4. Repetir esa comparación nos permite aproximar la distribución del error original.

El sesgo, la varianza y la distribución de un estimador también son funcionales de $F$. Por ejemplo,

$$\operatorname{Bias}_F(\hat\theta)=E_F[T(F_n)]-T(F).$$

Sustituimos la distribución desconocida $F$ por $F_n$ también en estas cantidades.

```text
Mundo real:       F ── muestreo ──> F_n   ── T ──> θ̂
                  θ = T(F)                        error θ̂ − θ

Mundo bootstrap: F_n ─ remuestreo > F_n*  ── T ──> θ̂*
                  θ̂ = T(F_n)                      error θ̂* − θ̂
```

Escribiremos $P_*,E_*,\operatorname{Var}_*$ para la probabilidad, esperanza y varianza condicionales a la muestra original. En cada réplica se generan índices independientes uniformes en $\{1,\ldots,n\}$, de modo que $X_i^*\mid X\sim F_n$. La CDF empírica de esos datos es $F_n^*$, y el nuevo estimador es $\hat\theta^*=T(F_n^*)$.

La aproximación fundamental es

$$\mathcal L_F(\hat\theta-\theta)\approx\mathcal L_*(\hat\theta^*-\hat\theta\mid X_1,\ldots,X_n).$$

El asterisco indica que la muestra original se considera fija. La variabilidad procede exclusivamente del remuestreo. No estamos creando información nueva sobre la población; estamos aproximando cómo variaría el estimador si volviéramos a muestrear.

<a id="sec-4-2"></a>
### 4.2. Bootstrap ideal y Monte Carlo

**Para empezar.** Con solo dos datos, 1 y 3, hay cuatro muestras ordenadas posibles al extraer dos veces con reemplazo: (1,1), (1,3), (3,1) y (3,3). Sus medias son 1, 2, 2 y 3. Podemos calcular la distribución exacta sin simular nada. Con cien datos habría $100^{100}$ secuencias: entonces resulta mucho más práctico simular una parte de ellas.

Si $\hat\theta=T_n(X_1,\ldots,X_n)$, su varianza verdadera puede escribirse

$$\operatorname{Var}_F(\hat\theta)=\int\cdots\int[T_n(x_1,\ldots,x_n)-E_F(\hat\theta)]^2\prod_{i=1}^n dF(x_i).$$

El bootstrap ideal sustituye $F$ por $F_n$ en la integral y en la esperanza. Hay $n^n$ secuencias de índices equiprobables. Para estadísticos simétricos hay $\binom{2n-1}{n}$ vectores de multiplicidades posibles, que no son equiprobables en general.

**Definición (Monte Carlo).** Aproximar una esperanza o probabilidad mediante promedios de cantidades simuladas. La ley de los grandes números garantiza, para réplicas i.i.d. integrables, que el promedio converge a la esperanza al aumentar el número de réplicas. Aquí esta convergencia se entiende condicionalmente a los datos originales.

El bootstrap habitual aproxima la integral por Monte Carlo: tomar $B$ muestras de tamaño $n$, con reemplazo, de las observaciones originales. Para cada muestra, calcular $\hat\theta_b^*=T(F_{n,b}^*)$.

**Esquema 4 — Remuestreo con reemplazo.** Ejemplo ilustrativo con la muestra de cinco observaciones de las diapositivas. Cada fila es una muestra completa, no una única extracción.

```text
Original:     [1] [2] [3] [5] [7]       media = 3.6
               │   │   │   │   │
               └───┴───┴───┴───┘  bolsa de 5 valores
                       │
           extraer 5 veces, devolviendo cada valor
                       │
Réplica 1:    [1] [1] [2] [5] [7]       media = 3.2
Réplica 2:    [1] [2] [2] [5] [7]       media = 3.4
Réplica 3:    [1] [2] [2] [3] [7]       media = 3.0
                         ...
                       ▼
               distribución de medias*
```

En la primera réplica se repite el 1 y se omite el 3. La probabilidad de cada secuencia de índices es 1/5⁵; diferentes secuencias pueden dar la misma media.

![Distribución bootstrap ideal de la media: enumeración de las 5⁵ = 3125 secuencias de índices, no una simulación.](figures/02_bootstrap_means.png)

*Distribución bootstrap ideal de la media: enumeración de las 5⁵ = 3125 secuencias de índices, no una simulación.*

Por la ley de los grandes números, con $n$ fijo y $B\to\infty$, las medias Monte Carlo convergen a sus valores bootstrap ideales si son integrables. Esto **no implica** que el bootstrap ideal coincida con la verdadera distribución muestral para ese $n$.

<a id="sec-4-3"></a>
### 4.3. Fórmulas

**Para empezar.** Un estimador vale 10 en los datos originales. Tres réplicas dan 9, 10 y 11. Su promedio es 10, pero eso no significa que no haya incertidumbre: las réplicas se dispersan alrededor de ese valor. Queremos distinguir el desplazamiento del promedio respecto de 10 de la dispersión de las réplicas. Las fórmulas siguientes cuantifican ambas cosas.

Las definiciones de [sesgo y varianza](#sec-1) se aplican ahora en el mundo bootstrap. Los análogos ideales son $E_*(\hat\theta^*)-\hat\theta$ y $\operatorname{Var}_*(\hat\theta^*)$. Como normalmente no podemos enumerar todas las muestras, sustituimos las esperanzas por promedios Monte Carlo. Esta es la razón de las siguientes fórmulas, no una colección de reglas independientes.

Media de las réplicas:
$$\bar\theta^*=\frac1B\sum_{b=1}^B\hat\theta_b^*.$$

Estimador del sesgo:
$$\hat b_{boot}=\bar\theta^*-\hat\theta.$$

Estimador corregido por sesgo:
$$\hat\theta_{bc}=\hat\theta-\hat b_{boot}=2\hat\theta-\bar\theta^*.$$

Varianza y error estándar:
$$\hat v_{boot}=\frac1{B-1}\sum_{b=1}^B(\hat\theta_b^*-\bar\theta^*)^2,\qquad SE_{boot}=\sqrt{\hat v_{boot}}.$$

Las diapositivas usan tanto $B-1$ (p. 19) como $B$ (p. 22). Con $B-1$ es la varianza muestral usual de las réplicas (`var`/`sd` de R); con $B$ es la varianza de su distribución empírica. Ambas convergen al mismo valor ideal al crecer $B$.

CDF estimada:
$$\hat G^*(t)=\frac1B\sum_b\mathbf1_{\{\hat\theta_b^*\le t\}}.$$

**Ejercicio de las diapositivas.** Muestra $(1,2,3,5,7)$, $\bar x=3.6$. Tres medias bootstrap: 3.2, 3.4, 3.0. Entonces $\bar\theta^*=3.2$, $\hat b=-0.4$, $\hat v=0.04$ con divisor $B-1$, y $SE=0.2$. La corrección sería $4.0$. Pero no se justifica afirmar que es insesgada: el bootstrap ideal de la media tiene sesgo cero. Aquí el sesgo estimado procede de usar solo tres réplicas.

En efecto, para la media, $E_*(\bar X^*)=\bar X$ y $\operatorname{Var}_*(\bar X^*)=n^{-2}\sum_i(x_i-\bar x)^2$. El ejemplo ilustra la diferencia entre error de simulación y sesgo real.

El error estándar describe la dispersión con un único número. Los cuantiles permiten usar más información de la distribución bootstrap. Recuperemos ahora la [definición de intervalo de confianza](#sec-1).

<a id="sec-4-4"></a>
### 4.4. Intervalos de confianza

**Para empezar.** Estimamos un parámetro en 10. Tras muchas réplicas, el 2.5% queda por debajo de 8 y el 2.5% por encima de 13 (supongamos que esos son los cuantiles). Podemos usar 8 y 13 como extremos de un intervalo percentil. Otra posibilidad es partir de 10 y añadir o restar un múltiplo del error estándar. Son dos formas de aprovechar la misma distribución de réplicas.

**Percentil:** si $q^*_u$ es el cuantil $u$ de las réplicas,
$$IC_{1-\alpha}=[q^*_{\alpha/2},q^*_{1-\alpha/2}].$$

**Normal:**
$$IC_{1-\alpha}=\hat\theta\pm z_{1-\alpha/2}SE_{boot}.$$

Los materiales presentan principalmente estos dos intervalos. El percentil es razonable cuando la distribución del estimador está aproximadamente centrada, es simétrica y tiene colas que decrecen rápidamente. No tiene cobertura exacta universal. El intervalo normal requiere una aproximación normal adecuada y puede ser inadecuado ante asimetría o sesgo.

**Esquema 5 — Intervalos bootstrap.** El percentil corta la distribución de las réplicas; el normal usa la estimación original como centro y el SE como escala.

```text
Distribución de θ̂* (esquemática)
                    ╭──╮
                  ╭─╯  ╰──╮
               ╭──╯       ╰────╮
        ───────╯               ╰─────────
              │                 │
         q*₀.₀₂₅           q*₀.₉₇₅
              ├─────────────────┤  IC percentil

              θ̂ − 1.96 SE       θ̂ + 1.96 SE
                   ├────────┼────────┤  IC normal
                            θ̂
```

En una distribución asimétrica, los dos procedimientos pueden dar intervalos diferentes.

![Ejemplo complementario: distribución bootstrap ideal de la mediana de (1, 2, 3, 5, 7), con intervalos calculados sobre las mismas réplicas. Las barras no representan cobertura observada.](figures/03_bootstrap_intervals.png)

*Ejemplo complementario: distribución bootstrap ideal de la mediana de (1, 2, 3, 5, 7), con intervalos calculados sobre las mismas réplicas. Las barras no representan cobertura observada.*

Cobertura: probabilidad de que el procedimiento incluya el parámetro verdadero en muestras repetidas. Eficiencia: no producir intervalos innecesariamente amplios. Aumentar $B$ no asegura ninguna de las dos.

<a id="sec-4-5"></a>
### 4.5. Ejemplo bioequivalencia (patch)

**Para empezar.** Queremos saber si un parche nuevo produce un efecto suficientemente parecido al antiguo. Medir a cada sujeto con ambos parches y con placebo permite comparar efectos dentro de la misma persona. Si construimos muestras artificiales mezclando tratamientos de personas distintas, perdemos esa información. La solución es remuestrear sujetos completos y recalcular la medida de bioequivalencia.

Ocho sujetos reciben tres parches: placebo, antiguo y nuevo. La condición de bioequivalencia de las diapositivas es

$$\theta=\frac{|E(\text{new})-E(\text{old})|}{E(\text{old})-E(\text{placebo})}\le0.2.$$

Definimos $Y_i=\text{new}_i-\text{old}_i$, $Z_i=\text{old}_i-\text{placebo}_i$, y se estima $|\bar Y|/\bar Z$ (suponiendo $\bar Z>0$). Se remuestrean los sujetos completos, no los tres tratamientos de manera independiente. El IC percentil publicado en las diapositivas es $(0.1821,0.3852)$; no queda completamente por debajo del umbral 0.2, por lo que no demuestra bioequivalencia.

**Discrepancia en las fuentes:** `patch.R` calcula tanto $\bar Y/\bar Z$ como $\overline{|Y|}/\bar Z$. El segundo no es $|\bar Y|/\bar Z$ en general; el primero es la versión sin valor absoluto. No confundir estos tres estimandos. El script también incluye jackknife-after-bootstrap para estudiar el error estándar del error estándar; es material complementario, no desarrollado en la teoría principal. Para cada sujeto excluye las réplicas donde aparece, obtiene $s_{(-i)}^*$ y calcula $\sqrt{(n-1)n^{-1}\sum_i(s_{(-i)}^*-\bar s^*)^2}$.

<a id="sec-4-6"></a>
### 4.6. Implementación en R

**Para empezar.** Tenemos cinco datos y queremos la incertidumbre de la mediana. En lugar de escribir manualmente miles de muestras, podemos dar a R dos instrucciones: cómo elegir los índices y cómo calcular la mediana de los valores elegidos. La función `boot` automatiza la repetición; nosotros debemos especificar qué constituye una observación y qué estadístico queremos calcular.

`boot::boot` recibe los datos, una función del estadístico con argumentos `data, indices`, y el número de réplicas `R`. Ejemplo reproducible de estructura, sin reproducir semillas o resultados de las slides:

```r
library(boot)
stat <- function(x, i) median(x[i])
x <- c(1, 2, 3, 5, 7)
out <- boot(x, statistic = stat, R = 9999)
out$t0                          # estimación original
mean(out$t) - out$t0            # sesgo bootstrap
sd(out$t)                       # error estándar
quantile(out$t, c(.025, .975))  # IC percentil
hist(out$t)
```

En datos multivariantes o pareados, `i` debe seleccionar filas/unidades completas.

<a id="sec-5"></a>
## 5. Convergencia, errores y limitaciones

**Para empezar.** A partir de cinco datos hacemos un millón de réplicas. El histograma resultante es muy estable. ¿Significa eso que conocemos con gran precisión la distribución poblacional? No: seguimos teniendo solo cinco datos. Aumentar las simulaciones reduce el ruido del cálculo, pero no corrige necesariamente una mala aproximación de la población. Hay que separar estos dos errores.

Las fórmulas de la [sección 4.3](#sec-4-3) estiman cantidades bootstrap. Para saber cuándo estiman bien las cantidades poblacionales debemos distinguir dos límites: el tamaño muestral $n\to\infty$ y el número de simulaciones $B\to\infty$.

Un estimador es **consistente** si $\hat\theta_n\xrightarrow{P}\theta$, es decir, $P(|\hat\theta_n-\theta|>\varepsilon)\to0$ para todo $\varepsilon>0$. La consistencia bootstrap es una afirmación diferente: la ley condicional del error bootstrap, con la normalización apropiada, debe aproximar la ley del error real. Por ejemplo, en un caso regular a escala $\sqrt n$, ambas leyes deben aproximar la misma distribución límite. Esta distinción explica por qué la [convergencia de $F_n$](#sec-3-3) no es por sí sola una prueba de validez bootstrap.

Hay dos fuentes de error distintas:

- **Error estadístico:** diferencia entre $F$ y la distribución ajustada $\hat F$. Depende de $n$, del modelo y del funcional.
- **Error de simulación:** diferencia entre el bootstrap ideal y su aproximación con $B$ réplicas. Disminuye al aumentar $B$.

**Esquema 6 — Dos errores diferentes.**

```text
Distribución muestral real
          │
          │ error estadístico (depende de n y del modelo)
          ▼
Distribución bootstrap ideal
          │
          │ error Monte Carlo (depende de B)
          ▼
Distribución de B réplicas calculadas
```

Aumentar B mejora la última aproximación, no la primera.

Para justificar el bootstrap no paramétrico ordinario se necesita consistencia de $F_n$, un estimador compatible con el principio plug-in y regularidad del funcional. Las diapositivas mencionan diferenciabilidad de Hadamard, que permite resultados de tipo método delta funcional bajo las hipótesis apropiadas. La mera consistencia del estimador no garantiza consistencia bootstrap.

La diferenciabilidad de Hadamard, mencionada en el material, es una forma de aproximación lineal estable ante perturbaciones del argumento. Más precisamente, para un funcional $T$ sobre un espacio normado, la derivada tangencial $\dot T_F$ es lineal y continua y verifica $[T(F+t_jh_j)-T(F)]/t_j\to\dot T_F(h)$ cuando $t_j\to0$ con $t_j\ne0$, $h_j\to h$ y los argumentos pertenecen al dominio, con $h$ en el espacio tangente correspondiente. Esta propiedad permite trasladar una convergencia de procesos como la de [Donsker](#sec-3-3) a ciertos funcionales. No se desarrolla aquí una demostración general del método delta funcional.

**Ejemplo de fallo (aclaración del caso extremo citado en las slides):** si $M_n=\max_i X_i$ y el máximo observado es único, $M_n^*\le M_n$ y

$$P_*(M_n^*=M_n)=1-(1-1/n)^n\longrightarrow 1-e^{-1}\approx0.632.$$

Esta masa puntual persiste en el bootstrap aunque la población continua no tenga esa masa. El bootstrap ordinario puede fallar para extremos.

Otros contextos que requieren modificaciones: censura, datos faltantes, modelos lineales y generalizados, series temporales, datos dependientes y outliers. No se debe destruir la estructura del diseño. El material no desarrolla block bootstrap, BCa ni bootstrap-t; no se incluyen como temario.

Cuántas réplicas: los apuntes mencionan 1000 como habitual y 50–100 para estadísticas muy costosas; sesgos y errores estándar suelen requerir menos que cuantiles de cola o tests. Inspeccionar siempre el histograma de las réplicas. El coste crece linealmente con $B$ si se fija el coste por réplica.

[Volver al índice](#indice)

---

# Parte II. Permutation tests

En la primera parte hemos construido una distribución artificial para aproximar una ley desconocida. El objetivo cambia ahora: no queremos estimar necesariamente un parámetro, sino decidir si los datos son compatibles con una hipótesis nula. En lugar de ajustar una ley y confiar en la consistencia del ajuste, buscaremos transformaciones que, bajo $H_0$, no cambien la ley de los datos. Esta es la diferencia fundamental con el [bootstrap no paramétrico](#sec-4-1).

<a id="sec-6"></a>
## 6. Fundamento: intercambiabilidad

**Para empezar.** Repartimos al azar cuatro plantas entre dos tratamientos. Si ninguno produce efecto, ¿por qué habría de importar qué etiqueta recibe cada planta? Bajo esa hipótesis, cambiar las etiquetas según el diseño no debería cambiar la ley de los resultados. Podemos comparar lo que observamos con lo que habría ocurrido con otras asignaciones admisibles. Esa simetría es el fundamento del test.

En [P.9](#p9) definimos los contrastes de hipótesis. Ahora precisamos la condición que permite construir su referencia por permutación.

Sea $Z$ el vector de datos y $g$ una transformación de su espacio muestral. Decimos que su ley es **invariante** por $g$ si $gZ\overset d=Z$, donde $\overset d=$ significa igualdad en distribución. La intercambiabilidad es el caso particular en el que las transformaciones son permutaciones de las coordenadas.

La cuestión central de toda esta parte será identificar cuáles de esas transformaciones son admisibles para la hipótesis concreta. No basta con que una operación pueda ejecutarse en R: debe existir una justificación probabilística.

Un test de permutaciones genera la distribución de un estadístico **bajo $H_0$**, aprovechando que la distribución de los datos es invariante ante ciertas transformaciones.

Una colección $Z_1,\ldots,Z_N$ es intercambiable si, para cualquier permutación $\pi$,

$$ (Z_1,\ldots,Z_N)\overset d=(Z_{\pi(1)},\ldots,Z_{\pi(N)}).$$

Ser i.i.d. implica intercambiabilidad, pero no es necesario que siempre sean independientes. En un diseño pareado, por ejemplo, solo se autorizan intercambios dentro de las parejas.

**Definición (parámetro de molestia y suficiencia).** Un parámetro de molestia es un parámetro desconocido que no constituye el objeto del contraste. Un estadístico $S$ es suficiente para un parámetro si la distribución condicional de la muestra dado $S$ no depende de ese parámetro. Para un contraste podemos buscar suficiencia dentro del modelo restringido por $H_0$; la [sección 9](#sec-9) desarrolla esta estrategia.

Dos justificaciones de los apuntes:

- **No paramétrica:** bajo $H_0$ los datos son intercambiables; condicionamos a los valores observados.
- **Paramétrica condicional:** condicionamos a un estadístico suficiente para los parámetros de molestia bajo $H_0$; la distribución condicional no depende de ellos.

En experimentos aleatorizados, la intercambiabilidad de las asignaciones bajo la hipótesis nula de ausencia de efecto viene dada por el diseño (argumento de Fisher). En estudios observacionales es una hipótesis que hay que justificar. Para generalizar a una población se necesitan condiciones adicionales de muestreo; la aleatorización por sí sola no vuelve representativas las unidades.

Empezaremos con el diseño más sencillo para ver cómo una simetría se convierte en una probabilidad de cola. Después reutilizaremos el mismo razonamiento, modificando únicamente las transformaciones permitidas.

<a id="sec-7"></a>
## 7. Dos muestras independientes

**Para empezar.** Dos plantas del grupo A crecen 1 y 2 cm; dos del grupo B crecen 3 y 4 cm. B parece crecer más. Si los grupos tienen la misma distribución, podemos repartir esos cuatro valores en dos grupos de dos de todas las maneras posibles. Así averiguamos si una diferencia como la observada es frecuente o excepcional bajo la igualdad de distribuciones.

$$X_1,\ldots,X_m\overset{iid}{\sim}F,\qquad Y_1,\ldots,Y_n\overset{iid}{\sim}G.$$

Las dos muestras son independientes. Queremos contrastar $H_0:F=G$ contra una alternativa especificada.

Concatenamos $Z=(X_1,\ldots,X_m,Y_1,\ldots,Y_n)$ y conservamos los tamaños de grupo. Bajo $H_0$ cada asignación de $m$ etiquetas X y $n$ etiquetas Y es igualmente probable. Hay

$$M=\binom{m+n}{m}=\frac{(m+n)!}{m!n!}$$

asignaciones, cada una de probabilidad $1/M$ condicional a los valores observados (contando por índices, incluso con empates).

**Por qué no $N!$:** los estadísticos habituales son simétricos dentro de cada grupo. Cada partición aparece $m!n!$ veces entre todas las permutaciones.

**Esquema 7 — Bootstrap frente a permutación.** Las letras A y B denotan grupos. Ejemplo didáctico con cuatro valores distintos.

```text
Original         A: [1, 2]    B: [3, 4]

BOOTSTRAP DENTRO DE CADA GRUPO (si el diseño lo exige)
                 A: [1, 1]    B: [4, 3]
                    ↑ repetir y omitir valores es posible

PERMUTACIÓN BAJO H₀: F = G
                 A: [1, 4]    B: [2, 3]
                 A: [2, 3]    B: [1, 4]
                 A: [3, 4]    B: [1, 2]
                    ↑ todos los valores se conservan
                    ↑ tamaños de grupo también
```

En el ejemplo de permutación hay 6 asignaciones posibles, no 4! ni 4⁴.

<a id="sec-7-1"></a>
### 7.1. Distribución y p-valor exactos

**Para empezar.** En el ejemplo anterior hay seis formas de asignar dos valores a cada grupo. Si usamos como estadístico la media de B menos la de A, la diferencia observada es 2 y solo una asignación la alcanza. La probabilidad de obtener una diferencia al menos tan grande bajo la referencia uniforme es 1/6. Esa proporción es el p-valor exacto unilateral.

**Definición (estadístico de contraste).** Es una función de los datos que asigna un valor a cada muestra. Para una alternativa de cola derecha, los valores grandes deben corresponder a desviaciones relevantes respecto de $H_0$. La elección del estadístico determina a qué alternativas es sensible el contraste; la validez de la referencia depende de la intercambiabilidad.

Llamaremos distribución nula condicional a la ley de ese estadístico al elegir uniformemente una asignación admisible, manteniendo fijos los datos combinados. Usaremos de nuevo $P_*,E_*$, como en la [sección 4.1](#sec-4-1), pero ahora para esta aleatorización, no para el bootstrap.

Sea $T_0=T(X,Y)$ el valor observado. Para cada asignación $a$, calcular $T_a^*$. La CDF condicional es

$$F_{T^*}(t)=\frac1M\sum_a\mathbf1_{\{T_a^*\le t\}}.$$

Si valores grandes de $T$ favorecen $H_1$, el p-valor exacto es

$$p=\frac{\#\{a:T_a^*\ge T_0\}}{M}.$$

Si valores pequeños favorecen $H_1$, sustituir $\ge$ por $\le$. Se incluyen empates y la asignación original. Rechazamos si $p\le\alpha$. Por discreción, el nivel es como máximo $\alpha$ (no necesariamente exactamente $\alpha$).

**Esquema 8 — El p-valor es una probabilidad de cola.** Para una alternativa de cola derecha:

```text
Frecuencia bajo H₀
        │            ▄█▄
        │          ▄█████▄
        │        ▄█████████▄
        │     ▄███████████████▒▒▄
        └────────────────────┬───────── T*
                             T₀
                             └─ cola ≥ T₀
```

La zona de cola cuenta las asignaciones con un estadístico tan extremo como el observado (incluyendo los empates). No es la probabilidad de que H₀ sea verdadera.

La validez se obtiene porque, bajo $H_0$, la asignación observada tiene la misma distribución que las asignaciones que generan la referencia. No depende de normalidad ni del TCL.

**Justificación del nivel.** Ordenemos de mayor a menor los $M$ valores del estadístico, incluyendo repeticiones. Para una asignación de rango $r$ (sin empates), el p-valor es $r/M$. Por tanto, como máximo $\lfloor M\alpha\rfloor$ asignaciones tienen $p\le\alpha$. Con empates, todos los valores empatados reciben el mayor rango de su bloque y el número de rechazos solo puede disminuir. Bajo la uniformidad condicional, $P_*(p\le\alpha)\le\lfloor M\alpha\rfloor/M\le\alpha$. Al integrar sobre los datos condicionados, se obtiene el control del nivel no condicional. Este argumento es el que reutilizaremos en los [ejercicios a mano](#sec-15).

<a id="sec-7-2"></a>
### 7.2. Monte Carlo

**Para empezar.** Con 20 personas por grupo hay más de 137 000 millones de asignaciones posibles. No hace falta recorrerlas todas: si sorteamos 999 y 49 dan un resultado al menos tan extremo como el observado, la regla que estudiaremos devuelve $(49+1)/1000=0.05$. Estamos aproximando la distribución de referencia, no aumentando la muestra de personas.

Ya sabemos calcular el p-valor si podemos enumerar las asignaciones. Si el espacio crece demasiado, volvemos a emplear [Monte Carlo](#sec-4-2): en vez de calcular una proporción sobre todo el espacio, aproximamos esa proporción con una muestra de asignaciones. El +1 incorpora la asignación observada; bajo la nula, su rango junto con las réplicas aleatorias proporciona una regla válida (conservadora en presencia de empates).

Cuando $M$ es grande, simular $B$ asignaciones aleatorias y usar la corrección +1:

$$\hat p=\frac{1+\sum_{b=1}^B\mathbf1_{\{T_b^*\ge T_0\}}}{B+1}.$$

El mínimo es $1/(B+1)$; el mínimo exacto posible es al menos $1/M$ y puede ser superior por simetrías o empates. Con $B=999$, el mínimo es 0.001. No reportar $p=0$.

Si $K$ es el número de réplicas al menos tan extremas como la observada y las asignaciones se eligen independientemente, $K\mid\text{datos}\sim\operatorname{Bin}(B,p)$. La incertidumbre Monte Carlo es aproximadamente

$$SE(\hat p)\approx\sqrt{p(1-p)/B}.$$

Con $p\approx0.05$, los valores $B=99$, $999$ y $9999$ producen errores estándar de aproximadamente 0.022, 0.007 y 0.002. Si el p-valor está cerca de $\alpha$, aumentar $B$. Un intervalo binomial para $p$ cuantifica el error de simulación, no la incertidumbre de un efecto poblacional.

<a id="sec-7-3"></a>
### 7.3. Tests bilaterales

**Para empezar.** Comparamos dos fármacos sin saber cuál podría funcionar mejor. Una diferencia de +4 puntos nos interesa tanto como una de −4. Si la referencia está centrada en cero, podemos contar las permutaciones cuya diferencia en valor absoluto sea al menos 4. Si la referencia es asimétrica, debemos definir con más cuidado qué significa «igual de extremo».

Hasta ahora la alternativa determinaba una dirección. Una alternativa bilateral no especifica el signo de la desviación. Para construir el p-valor debemos definir qué significa «al menos tan extremo» en ambos lados. Escribiremos $p_{izq}=P_*(T^*\le T_0)$ y $p_{der}=P_*(T^*\ge T_0)$.

Alternativas propuestas en las slides:

$$p_{abs}=P_*(|T^*|\ge|T_0|),$$
$$p_{cent}=P_*(|T^*-E_*T^*|\ge|T_0-E_*T^*|),$$
$$p_{2colas}=\min(1,2\min(p_{izq},p_{der})).$$

En Monte Carlo se usa la fórmula +1 para cada probabilidad de cola y se puede sustituir la esperanza por la media de réplicas. En distribuciones simétricas centradas en cero las definiciones coinciden idealmente (con posibles diferencias por discreción y simulación). Si la distribución es asimétrica pueden diferir. Elegir la regla antes de mirar los datos.

<a id="sec-8"></a>
## 8. Elección del estadístico y qué se está contrastando

**Para empezar.** Dos tratamientos dan resultados con medias casi iguales, pero en uno aparecen muchos valores extremos. Una diferencia de medias podría pasar por alto ese cambio; comparar las CDF puede detectarlo. El mecanismo de permutación es el mismo, pero la pregunta científica determina qué número conviene recalcular en cada réplica.

En la [sección 7.1](#sec-7-1) hemos separado dos decisiones: la ley de referencia y el estadístico. Esta separación permite emplear estadísticos muy distintos manteniendo la misma justificación del nivel. Definimos antes algunos de los que aparecen en la tabla:

- La mediana es el cuantil de orden $1/2$; una media recortada elimina una fracción prefijada de los valores de cada extremo antes de promediar.
- Un rango es la posición de una observación al ordenar los datos combinados (con rangos medios si hay empates). Wilcoxon suma los rangos de un grupo.
- El estadístico de Welch divide la diferencia de medias por una estimación de su error estándar; se define explícitamente en la [sección 8.1](#sec-8-1).
- Kolmogorov–Smirnov y Cramér–von Mises comparan las CDF empíricas, respectivamente mediante una distancia máxima y una discrepancia cuadrática acumulada. Recuperan la idea de distancia entre CDFs de la [sección 3.3](#sec-3-3).

El estadístico se elige según la alternativa que interesa; el procedimiento de permutar no obliga a usar una media.

| Estadístico | Alternativa a la que es sensible |
|---|---|
| $\bar X-\bar Y$ | Diferencia de medias |
| Diferencia de medianas, medias recortadas | Cambio de localización, menos sensible a extremos |
| Suma de rangos de Wilcoxon | Diferencias de orden/localización |
| Welch $t$ | Diferencia de medias estandarizada |
| Kolmogorov–Smirnov | Cualquier diferencia entre CDFs |
| Cramér–von Mises | Diferencias acumuladas entre CDFs |

Sean $F_m,G_n$ las CDFs empíricas y $N=m+n$.

$$D=\sup_x|F_m(x)-G_n(x)|=\max_{z_i}|F_m(z_i)-G_n(z_i)|,$$

$$W=\frac{mn}{N^2}\left[\sum_{i=1}^m(F_m(X_i)-G_n(X_i))^2+\sum_{j=1}^n(F_m(Y_j)-G_n(Y_j))^2\right].$$

Ambos se contrastan por la cola derecha.

**Ejemplo de lluvia (`lluvia.txt`):** 26 nubes sembradas y 26 naturales. Para la alternativa de mayor lluvia con siembra, el estadístico diferencia de medias da $p\approx0.024$ (9999 permutaciones), medianas y rangos 0.011, KS 0.041. El Welch clásico da 0.03068. Los p-valores son distintos porque cada estadístico es sensible a aspectos diferentes. Elegir a posteriori el menor invalida el nivel nominal.

<a id="sec-8-1"></a>
### 8.1. Igualdad de distribuciones no es igualdad de medias

**Para empezar.** Dos máquinas producen piezas cuyo peso medio es 100 g. Una produce piezas muy cercanas a 100 y la otra tiene mucha variabilidad. ¿Es legítimo mezclar sus pesos como si procedieran de la misma ley solo porque las medias son iguales? No. Para contrastar igualdad de medias hay que tener en cuenta esa diferencia de escalas, en particular si los tamaños de grupo son distintos.

Llamaremos **heterocedasticidad** a la existencia de varianzas distintas entre grupos. La igualdad de distribuciones empleada en la [sección 7](#sec-7) es una hipótesis más fuerte que la igualdad de medias. Si las varianzas son diferentes, se rompe la simetría necesaria para la exactitud del procedimiento, incluso cuando la diferencia de medias poblacional es cero.

$$H_0:F=G\implies \mu_X=\mu_Y$$

si las medias existen, pero la implicación recíproca es falsa. Si las varianzas difieren, las observaciones no son intercambiables aunque las medias coincidan.

Varianza real de la diferencia de medias:
$$V_{real}=\sigma_X^2/m+\sigma_Y^2/n.$$

Varianza condicional de la diferencia permutada, con $s_Z^2$ la varianza combinada con divisor $N-1$:
$$V_{perm}=s_Z^2(1/m+1/n).$$

Para medias iguales y tamaños suficientemente grandes, $s_Z^2\approx(m\sigma_X^2+n\sigma_Y^2)/N$. Con $m=10,\sigma_X=3,n=40,\sigma_Y=1$, $V_{real}=0.925$ y $V_{perm}\approx0.325$: referencia demasiado estrecha, exceso de falsos positivos. Al invertir tamaños ocurre lo contrario.

**Esquema 9 — El problema de permutar con varianzas distintas.** La distribución permutada puede ser demasiado estrecha respecto a la distribución real bajo igualdad de medias.

```text
Densidad                 /\        referencia permutada
                         /  \
                       _/    \_
                 ·····/········\·····  distribución real
             ····   _/          \_   ····
          ──────────────────┼──────────────── T
                            0
```

Si la referencia es más estrecha, una observación relativamente frecuente bajo la nula de medias iguales puede parecer extrema. Studentizar busca corregir el problema asintóticamente.

![Aproximaciones normales con las varianzas del ejemplo de §8.1. No son las distribuciones empíricas de una nueva simulación.](figures/04_heteroscedasticity.png)

*Aproximaciones normales con las varianzas del ejemplo de [§8.1](#sec-8-1). No son las distribuciones empíricas de una nueva simulación.*

**Definición (studentización).** Dividir una cantidad por una estimación de su error estándar. La razón de hacerlo aquí es que la diferencia bruta no tiene la misma escala bajo el muestreo verdadero y la permutación. Al estandarizar ambas distribuciones con su propia estimación de escala, podemos buscar una referencia asintótica común.

**Studentization:** usar

$$T_W=\frac{\bar X-\bar Y}{\sqrt{S_X^2/m+S_Y^2/n}}.$$

Hay que recalcular tanto el numerador como el denominador en cada permutación. Sigue siendo exacto bajo $F=G$ y es asintóticamente válido para igualdad de medias con varianzas distintas bajo condiciones de regularidad; no se vuelve un test exacto finito para esa hipótesis más débil.

Resultados de simulación del material, nivel nominal 0.05:

| $(m,\sigma_X;n,\sigma_Y)$ | Diferencia de medias | Welch permutado |
|---|---:|---:|
| (10,3;40,1) | 0.269 | 0.052 |
| (40,3;10,1) | 0.001 | 0.042 |
| (25,3;25,1) | 0.044 | 0.044 |

<a id="sec-9"></a>
## 9. Tests condicionales

**Para empezar.** Nos dan una moneda cuya probabilidad de cara desconocemos. En seis lanzamientos observamos tres caras; queremos saber si el orden parece aleatorio, no estimar la probabilidad de cara. Si fijamos que hay exactamente tres caras, todas las secuencias con ese total tienen la misma probabilidad bajo lanzamientos i.i.d. Hemos eliminado el parámetro desconocido sin estimarlo.

En las dos muestras, al fijar los datos combinados, obteníamos asignaciones uniformes bajo la nula. Ahora buscaremos la misma uniformidad partiendo de un modelo paramétrico con parámetros de molestia. Utilizaremos la [definición de suficiencia](#sec-6) para identificar qué variable debemos mantener fija.

<a id="sec-9-1"></a>
### 9.1. Bernoulli: mensaje del buzo

**Para empezar.** Recibimos seis bits: 010101. Hay tres unos. ¿Parece un mensaje deliberadamente alternante o simple ruido? Si el ruido genera bits i.i.d. con una probabilidad desconocida de uno, podemos comparar el patrón con las veinte secuencias que tienen tres unos. La proporción de unos permanece fija; lo que examinamos es el orden.

Una variable Bernoulli$(p)$ vale 1 con probabilidad $p$ y 0 con probabilidad $1-p$. Para una secuencia binaria de longitud $N$, la distancia de Hamming a otra secuencia es $d(y,z)=\sum_{i=1}^N\mathbf1_{\{y_i\ne z_i\}}$, el número de posiciones diferentes. La emplearemos después de eliminar el parámetro desconocido $p$.

Bajo $H_0$, los bits son i.i.d. Bernoulli$(p)$ con $p$ desconocido. Condicionando en $S=\sum_iY_i=s$, estadístico suficiente para $p$, cualquier secuencia con $s$ unos tiene probabilidad

$$P(Y=y\mid S=s)=\frac{p^s(1-p)^{N-s}}{\binom Ns p^s(1-p)^{N-s}}=\frac1{\binom Ns}.$$

El parámetro de molestia desaparece. El test detecta una señal alternante $I_1=0101\cdots$, $I_2=1010\cdots$. Con distancia de Hamming $d$:

$$T(y)=\max(d(y,I_1),d(y,I_2)).$$

Como los patrones son complementarios, $d(y,I_1)+d(y,I_2)=N$; $T=N-\min(d(y,I_1),d(y,I_2))$. Así, valores **grandes** indican cercanía a uno de los patrones.

En el mensaje de 24 bits hay 10 unos, $T_0=20$ y $\binom{24}{10}=1\,961\,256$ asignaciones. Si $a$ unos caen en las 12 posiciones donde $I_1$ vale uno, hay $\binom{12}{a}\binom{12}{10-a}$ configuraciones y $d(y,I_1)=22-2a$. Para $T\ge20$ basta $a\le1$ o $a\ge9$. Por simetría:

$$p=\frac{2[\binom{12}{0}\binom{12}{10}+\binom{12}{1}\binom{12}{9}]}{\binom{24}{10}}=\frac{5412}{1961256}\approx0.00276.$$

Este conteo es una derivación a partir del ejemplo de las slides. Evidencia contra la hipótesis de ruido i.i.d.

<a id="sec-9-2"></a>
### 9.2. Regresión logística condicional

**Para empezar.** Estudiamos si una avería depende de la temperatura. En cuatro ensayos a temperaturas de 10, 15, 20 y 25 grados observamos dos averías, ambas a temperaturas bajas. Si la temperatura no influyese, y la probabilidad de avería fuera común, las dos etiquetas de avería podrían ocupar cualquier par de posiciones. Fijar ese total permite evaluar la asociación sin conocer la probabilidad común.

La transformación logit se define por $\operatorname{logit}(p)=\log[p/(1-p)]$ para $0<p<1$. El modelo logístico relaciona este logaritmo de las odds con una combinación lineal de covariables. El estadístico de Wald para la pendiente es $\hat\beta/\widehat{SE}(\hat\beta)$ bajo la nula $\beta=0$. El argumento condicional es el mismo que en el [mensaje del buzo](#sec-9-1), aunque ahora la alternativa depende de una covariable.

Modelo $\operatorname{logit}(p_i)=\alpha+\beta x_i$, con $x_i$ fijos y respuestas Bernoulli independientes. La verosimilitud es proporcional a

$$\frac{\exp(\alpha\sum_i y_i+\beta\sum_i x_i y_i)}{\prod_i(1+e^{\alpha+\beta x_i})}.$$

Bajo $H_0:\beta=0$, condicionar en $\sum y_i=s$ elimina $\alpha$ y permite permutar las etiquetas 0/1. $\sum_i x_i y_i$ es un estadístico natural para la pendiente (cola según el signo de la alternativa). También se puede permutar y reajustar calculando el estadístico $z$ de Wald. Las diapositivas usan el ejemplo de daños en juntas y temperatura de lanzamiento: 7 respuestas positivas de 23 observaciones, $\binom{23}{7}=245157$ asignaciones, $p$ exacto unilateral 0.0045. Permutar las etiquetas no contrasta el intercepto, porque conserva el número de positivos.

<a id="sec-10"></a>
## 10. Diseños pareados, correlación y regresión

**Para empezar.** En un estudio de presión arterial podemos comparar dos grupos de personas, dos mediciones de una misma persona o la relación con la edad. Aunque todos sean contrastes, no deberíamos permutar del mismo modo: a veces la unidad es la persona, a veces una etiqueta y a veces solo la parte de una respuesta que no explica otra variable. El diseño decide qué podemos modificar.

En estos diseños no siempre podemos intercambiar observaciones individuales libremente. Un par, una relación entre variables o un efecto de regresión pueden formar parte de la estructura que queremos conservar. Apliquemos la regla de la [sección 6](#sec-6): identificar qué transformación deja invariante la ley bajo la hipótesis nula.

<a id="sec-10-1"></a>
### 10.1. Datos pareados

**Para empezar.** Medimos la presión de tres personas antes y después de un tratamiento. Cada persona tiene su nivel basal. Si intercambiamos al azar valores entre personas, confundimos diferencias individuales con el efecto del tratamiento. Bajo una hipótesis que permite intercambiar ambas condiciones dentro de cada sujeto, podemos invertir cada diferencia sin romper las parejas.

Datos $(X_i,Y_i)$, $i=1,\ldots,n$. Bajo $H_0$ las dos condiciones son intercambiables dentro de cada pareja. Si las parejas son independientes (o el diseño permite cambios independientes), existen $2^n$ asignaciones equiprobables.

Definimos $d_i=X_i-Y_i$. Intercambiar la pareja equivale a cambiar el signo de $d_i$:

$$d_i^*=\varepsilon_i d_i,\qquad \varepsilon_i\in\{-1,+1\},\qquad T^*=\frac1n\sum_i\varepsilon_i d_i.$$

Se contrasta con $\bar d$, usando $2^n$ cambios de signo o una simulación. No mezclar todos los valores de ambos grupos. Para una diferencia de una sola muestra, esta regla requiere simetría bajo la nula, no solo media cero.

**Esquema 10 — Qué se puede permutar en un diseño pareado.**

```text
                     original              permutado
                  X       Y                X       Y
Sujeto 1         [a] ─── [b]              [b] ─── [a]   d₁ → −d₁
Sujeto 2         [c] ─── [d]              [c] ─── [d]   d₂ →  d₂
Sujeto 3         [e] ─── [f]              [f] ─── [e]   d₃ → −d₃

Nunca intercambiar b con e: pertenecen a sujetos distintos.
```

<a id="sec-10-2"></a>
### 10.2. Asociación / correlación

**Para empezar.** Tenemos tres personas con edades 20, 40 y 60 y presiones 110, 125 y 140. Parece haber una asociación positiva. Para construir una referencia bajo independencia, dejamos las edades fijas y reasignamos las tres presiones a las personas. Conservamos ambos conjuntos de valores, pero rompemos su correspondencia original.

A diferencia del [diseño pareado anterior](#sec-10-1), aquí no queremos contrastar la igualdad de dos condiciones, sino la asociación entre variables. La independencia $X\perp Y$ significa $P(X\in A,Y\in C)=P(X\in A)P(Y\in C)$ para conjuntos medibles. Si ambas variables tienen varianza positiva y finita, la correlación poblacional de Pearson es $\rho=\operatorname{Cov}(X,Y)/(\sigma_X\sigma_Y)$. Su estimador muestral es

$$r=\frac{\sum_i(x_i-\bar x)(y_i-\bar y)}{\sqrt{\sum_i(x_i-\bar x)^2\sum_i(y_i-\bar y)^2}}.$$

Spearman es Pearson aplicado a los rangos; Kendall mide concordancia de pares (en ausencia de empates, la proporción de pares concordantes menos la de discordantes).

Datos pareados $(X_i,Y_i)$ i.i.d. Bajo $H_0:X\perp Y$, fijamos los $X_i$ y permutamos los $Y_i$ (hay $n!$ asignaciones por índices). Se recalcula Pearson, Spearman o Kendall según la alternativa de interés.

$$T_0=r(X,Y),\qquad T^*=r(X,Y_\pi).$$

**Esquema 11 — Permutar una variable respecto de la otra.**

```text
Original:       X₁ ─ Y₁      X₂ ─ Y₂      X₃ ─ Y₃
Permutación:    X₁ ─ Y₃      X₂ ─ Y₁      X₃ ─ Y₂

Conservamos todos los X y todos los Y;
cambiamos los emparejamientos para construir la referencia nula.
```

**Aclaración importante:** algunas slides dicen «no correlación», pero la intercambiabilidad de los $Y_i$ respecto de los $X_i$ se justifica por independencia, no únicamente por $\rho=0$. Puede existir dependencia no lineal con correlación cero.

El ejemplo de `airquality` da $r=0.3483$ y p-valor permutado bilateral 0.0003. El texto de la slide dice que ninguna permutación lo alcanza; eso es incompatible con 0.0003 y $B=9999$ usando +1 (implicaría dos réplicas extremas). Conservar el procedimiento, no la frase contradictoria.

<a id="sec-10-3"></a>
### 10.3. ANOVA con $k$ muestras

**Para empezar.** Comparamos el crecimiento de plantas con tres fertilizantes. Una opción sería hacer tres comparaciones por parejas; otra es preguntar de una vez si las medias de los grupos están más separadas de lo que esperaríamos bajo igualdad de distribuciones. Comparamos la variabilidad entre grupos con la variabilidad interna y volvemos a calcular esa razón al reasignar las etiquetas.

ANOVA significa análisis de la varianza. Sean $z_{ij}$ las observaciones del grupo $i$, de tamaño $n_i$, $\bar z_i$ su media y $\bar z$ la media global, con $N=\sum_i n_i$. Las sumas de cuadrados entre grupos y dentro de grupos son

$$SS_{between}=\sum_{i=1}^k n_i(\bar z_i-\bar z)^2,\qquad SS_{within}=\sum_{i=1}^k\sum_{j=1}^{n_i}(z_{ij}-\bar z_i)^2.$$

Se cumple $SS_{total}=SS_{between}+SS_{within}$, al desarrollar el cuadrado de $z_{ij}-\bar z$ y observar que las desviaciones dentro de cada grupo suman cero. Esta descomposición motiva la razón $F$: una separación grande entre grupos respecto de la dispersión interna favorece la alternativa. La reasignación de etiquetas generaliza la [sección 7](#sec-7) a $k$ grupos.

Se mantienen los tamaños de cada grupo y se permutan las etiquetas, bajo igualdad de distribuciones. Número de asignaciones $N!/(n_1!\cdots n_k!)$. Estadístico:

$$F=\frac{SS_{between}/(k-1)}{SS_{within}/(N-k)}.$$

Cola derecha. En `chickwts`, $F_0=15.3648$, ninguna de las 9999 permutaciones lo alcanza: $p=0.0001$. No es necesario asumir residuos normales si la intercambiabilidad está justificada.

<a id="sec-10-4"></a>
### 10.4. Modelo lineal: Freedman–Lane

**Para empezar.** Queremos saber si la dosis de un fármaco explica la presión arterial después de tener en cuenta la edad. Si permutamos directamente las presiones, también destruimos la relación con la edad, que puede existir incluso cuando la dosis no tiene efecto. La idea de Freedman–Lane es conservar la parte explicada por la edad y permutar los residuos del modelo que no incluye la dosis.

Un modelo lineal expresa la respuesta como suma de efectos lineales de covariables y un error. Llamaremos modelo completo al que contiene todos los efectos considerados y modelo reducido al que impone las restricciones de $H_0$. Un residuo es la diferencia entre respuesta observada y respuesta ajustada; no debe confundirse con el error verdadero, que no observamos. En un contraste de coeficiente se puede emplear $t=\hat\beta_j/\widehat{SE}(\hat\beta_j)$ bajo la nula $\beta_j=0$.

Para contrastar todos los efectos (salvo intercepto), puede ser admisible permutar $Y$ bajo la nula global si las respuestas son intercambiables. Para un solo coeficiente con otros efectos presentes, no: se destruirían asociaciones que deben mantenerse bajo $H_0$.

Ejemplo: $Y=\beta_0+\beta_1X_1+\beta_2X_2+\epsilon$, $H_0:\beta_2=0$.

1. Ajustar modelo completo y guardar $t_0$ del coeficiente $\beta_2$.
2. Ajustar modelo reducido $Y\sim X_1$; guardar $\hat Y_R$ y residuos $e_R$.
3. Permutar residuos y formar $Y^*=\hat Y_R+\pi(e_R)$.
4. Reajustar modelo completo a $Y^*$ y obtener $t_b^*$.
5. Calcular el p-valor de $|t_b^*|\ge|t_0|$ con +1.

**Esquema 12 — Freedman–Lane.**

```text
Y ── ajuste reducido (X₁) ──> Ŷ_R + e_R
                               │       │
                               │       └── permutar ──> π(e_R)
                               │                           │
                               └─────────────┬─────────────┘
                                             ▼
                                   Y* = Ŷ_R + π(e_R)
                                             │
                                      ajuste completo
                                        (X₁ y X₂)
                                             ▼
                                          t* de β₂
```

Se preserva la parte ajustada del modelo reducido. Solo se permutan sus residuos.

En `mtcars`, para `hp` controlando `wt`, $t_0=-3.52$, $p_{FL}=0.0023$. Es un procedimiento habitualmente aproximado: los residuos ajustados no tienen por qué ser exactamente intercambiables incluso con errores i.i.d. (matización de las diapositivas). El diseño y la estructura de errores importan.

<a id="sec-11"></a>
## 11. Series temporales y datos circulares

**Para empezar.** Las mediciones de temperatura a lo largo del día y las horas a las que llegan pacientes a urgencias tienen algo en común: un número aislado no describe toda su estructura. En el primer caso importa el orden; en el segundo, las horas se repiten cada 24 horas. Los tests deben reflejar esas propiedades en sus estadísticos y transformaciones.

<a id="sec-11-1"></a>
### 11.1. Series temporales

**Para empezar.** Comparamos las series 1, 1, 1, 5, 5, 5 y 1, 5, 1, 5, 1, 5. Contienen los mismos valores, pero la primera agrupa valores similares y la segunda alterna. Si queremos saber si el orden observado contiene información, necesitamos un estadístico sensible a valores vecinos y una referencia obtenida al reordenar la serie bajo una hipótesis que lo permita.

Una serie temporal es una colección de observaciones ordenadas en el tiempo. Un retardo (lag) $j$ compara valores separados por $j$ instantes. Para una serie $x_1,\ldots,x_N$, definimos la autocorrelación muestral habitual

$$r_j=\frac{\sum_{i=1}^{N-j}(x_i-\bar x)(x_{i+j}-\bar x)}{\sum_{i=1}^N(x_i-\bar x)^2}.$$

Un correlograma representa $r_j$ frente a $j$. El estadístico de Durbin–Watson, aplicado habitualmente a residuos $e_i$, es $\sum_{i=2}^N(e_i-e_{i-1})^2/\sum_{i=1}^N e_i^2$. Ljung–Box combina autocorrelaciones de varios retardos; su fórmula aparece abajo. Como en el [ejemplo de asociación](#sec-10-2), permutar destruye una estructura: en este caso, el orden temporal.

Las slides consideran $H_0:X_i=\mu+Z_i$, con $Z_i$ i.i.d. y $E Z_i=0$. Bajo esta nula fuerte, el orden no aporta información y se puede permutar la serie. Ruido blanco en el sentido de mera incorrelación no basta necesariamente.

Estadísticos: autocorrelación en un lag prefijado, máximo de autocorrelaciones en varios lags, Ljung–Box, Durbin–Watson. Por ejemplo,

$$Q(h)=N(N+2)\sum_{j=1}^h\frac{r_j^2}{N-j}.$$

Se recalculan tras cada reordenación. Si miramos primero el correlograma y elegimos el lag más significativo, el nivel se altera. Alternativa: prefijar una estadística global, como $\max_{j\le h}r_j$.

Producción semanal: $r_1=0.112,p=0.23$; $r_4=0.235,p=0.069$; máximo de los primeros cinco lags, $p=0.33$; Ljung–Box $Q(5)=2.61,p=0.77$. No hay evidencia de dependencia. Hormona luteinizante: $r_1=0.576$, $p=0.0001$.

<a id="sec-11-2"></a>
### 11.2. Datos circulares

**Para empezar.** Dos pacientes llegan a las 23:00 y a la 01:00. Su media aritmética es 12:00, justo al lado opuesto del día. Lo razonable sería situar su centro a medianoche. Para evitar este problema representamos las horas como puntos de una circunferencia y calculamos su dirección media.

Una variable circular es una magnitud periódica, de modo que dos valores separados por un período completo representan el mismo punto. La media aritmética ordinaria puede ser engañosa cerca del punto de cierre del círculo; utilizaremos vectores unitarios y su resultante. La función `atan2` devuelve el ángulo del vector de componentes horizontal y vertical indicadas, teniendo en cuenta su cuadrante.

Para horas $h_i$, usar $\theta_i=2\pi h_i/24$. Sean $A=\sum_i\sin\theta_i$, $C=\sum_i\cos\theta_i$.

$$\bar\theta=\operatorname{atan2}(A,C),\qquad V=1-\frac{\sqrt{A^2+C^2}}{n}.$$

La dirección media solo está definida si la resultante no es nula. $V=0$ cuando todos coinciden y se acerca a 1 cuando la resultante se anula. Volver a horas mediante $m=24\bar\theta/(2\pi)\pmod{24}$.

**Esquema 13 — La distancia circular.** Las horas cercanas a medianoche están próximas, aunque sus números sean muy diferentes.

```text
                     00 h
                23 h  │  01 h
                   ╭──┴──╮
              18 h ┤  ·  ├ 06 h
                   ╰──┬──╯
                     12 h

23 h → 01 h: distancia circular = 2 h, no 22 h.
```

Dos muestras: permutar las etiquetas bajo igualdad de distribuciones. Estadísticos $\min(|m_1-m_2|,24-|m_1-m_2|)$ y $|V_1-V_2|$. Ejemplo de llegadas a urgencias en dos días: diferencia circular 4.66 h, diferencia de varianzas 0.166, p-valores 0.11 y 0.48.

<a id="sec-12"></a>
## 12. Datos multivariantes: Schilling

**Para empezar.** Tenemos dos grupos de pacientes descritos por edad y presión arterial. Por separado, las variables podrían parecer semejantes, pero al dibujarlas juntas quizá aparezcan agrupaciones diferentes. ¿Cómo medir esa separación sin reducir cada persona a un único valor? Schilling mira si los vecinos más próximos de cada punto suelen pertenecer al mismo grupo.

El [test de dos muestras](#sec-7) continúa siendo válido para vectores: la intercambiabilidad concierne a observaciones completas. Lo que cambia es la elección del estadístico. Una distancia euclídea entre vectores $u,v$ es $\|u-v\|_2=\sqrt{\sum_{j=1}^d(u_j-v_j)^2}$. Un vecino de orden $r$ es el punto que ocupa la posición $r$ al ordenar los demás puntos según su distancia. Schilling utiliza esas relaciones para medir si las etiquetas se concentran espacialmente.

Dos muestras independientes de vectores $X_i,Y_j\in\mathbb R^d$, con $H_0:F=G$. No existe un orden natural total que generalice directamente los rangos univariantes. Schilling emplea vecinos próximos.

Juntamos $N=m+n$ puntos. $I_i(r)=1$ si el punto $i$ y su $r$-ésimo vecino más próximo pertenecen al mismo grupo (distancia euclídea; excluir el propio punto y desempatar aleatoriamente). Entonces

$$T_{N,k}=\frac{1}{Nk}\sum_{i=1}^N\sum_{r=1}^k I_i(r).$$

Es la proporción de conexiones dirigidas entre vecinos que tienen la misma etiqueta. Valores grandes favorecen la alternativa.

**Esquema 14 — Schilling: posiciones fijas, etiquetas móviles.** Ejemplo de seis puntos, con un vecino por punto (las flechas son dirigidas).

```text
Etiquetas originales             Una reasignación

 A₁ ⇄ A₂                          B₁ ⇄ A₂
  ↑                                ↑
 A₃       B₄ ⇄ B₅                 A₃       A₄ ⇄ B₅
                 ↑                                ↑
                B₆                               B₆

 6/6 aristas de igual etiqueta     1/6 aristas de igual etiqueta
```

Los seis puntos y sus relaciones de vecindad no cambian. Únicamente cambia el conteo de coincidencias de etiqueta.

![Ejemplo didáctico con dos grupos de tres puntos, k=1. Las flechas muestran el vecino más próximo de cada punto.](figures/05_schilling.png)

*Ejemplo didáctico con dos grupos de tres puntos, k=1. Las flechas muestran el vecino más próximo de cada punto.*

**Esperanza bajo $H_0$ (derivación):** para cualquier arista fija, la probabilidad de dos etiquetas X es $m/N\,(m-1)/(N-1)$; para dos Y es $n/N\,(n-1)/(N-1)$. Por linealidad,

$$E_*T_{N,k}=\frac{m(m-1)+n(n-1)}{N(N-1)}.$$

No se requiere independencia entre aristas. Con $m=n=50$, el valor es $0.495$.

La tabla de vecinos depende solo de los puntos, no de las etiquetas: se calcula una sola vez. Cada permutación cuesta $O(Nk)$ para recontar coincidencias. Estandarizar variables cuando las escalas sean diferentes; los empates requieren una regla independiente de las etiquetas. Elegir $k$ antes de contrastar.

Resultados de `iris` en las slides, Versicolor vs Virginica:

| Variables | $T_{N,3}$ | p | $T_{N,10}$ | p |
|---|---:|---:|---:|---:|
| Sépalos (2D) | 0.593 | 0.008 | 0.589 | 0.002 |
| Todas (4D) | 0.927 | 0.001 | 0.908 | 0.001 |

Un $k$ moderado puede reducir variabilidad. El ejercicio 8 ilustra que $k=1$ puede perder potencia y que los resultados cambian ligeramente con desempates aleatorios.

<a id="sec-13"></a>
## 13. Datos funcionales

**Para empezar.** Registramos una curva de glucosa de 24 horas por paciente. Queremos comparar dos tratamientos. Intercambiar al azar medidas de las 8:00 y las 18:00 destruiría la forma de cada curva. En cambio, podemos comparar curvas completas y, bajo igualdad de sus leyes y con unidades independientes, permutar las etiquetas de los pacientes.

Una observación funcional es una función aleatoria: cada unidad aporta una trayectoria completa, no una colección de sujetos independientes. Podemos extender [Schilling](#sec-12) reemplazando la distancia entre vectores por una distancia entre funciones. Otra posibilidad es definir una profundidad, es decir, una medida de centralidad relativa a la colección de curvas, para construir rangos como en la [sección 8](#sec-8).

Las observaciones son curvas $X_i(t)$ sobre un intervalo $J$; en la práctica se observan sobre una malla $t_1,\ldots,t_L$, con coordenadas correlacionadas. Se contrasta igualdad de leyes de procesos:

$$H_0:\mathcal L(X)=\mathcal L(Y).$$

Se permutan **curvas completas**, no instantes dentro de ellas.

**Esquema 15 — Una curva es una observación.**

```text
Grupo A:   A₁(t) ~~~╭─╮~~~     A₂(t) ~~╭──╮~~
Grupo B:   B₁(t) ~╭────╮~      B₂(t) ~~╭─╮~~~

Permutar:  Grupo A = {A₁(t), B₂(t)}
           Grupo B = {B₁(t), A₂(t)}

No se intercambian t₁, t₂, ... dentro de una misma curva.
```

![Curvas sintéticas para ilustrar la unidad de permutación, no datos de NO₂ de Barcelona.](figures/06_functional.png)

*Curvas sintéticas para ilustrar la unidad de permutación, no datos de NO₂ de Barcelona.*

Dos alternativas estudiadas:

**Schilling funcional:** calcular vecinos mediante $d(X,Y)=\|X-Y\|_{L^2(J)}=(\int_J|X(t)-Y(t)|^2dt)^{1/2}$. En una malla común equiespaciada la distancia euclídea de los vectores produce el mismo orden de vecinos.

**Wilcoxon sobre profundidad:** asignar una profundidad a cada curva del conjunto combinado; ordenar las curvas y comparar suma de rangos. Para $U_i=U_{(j)}$ sin empates, profundidad univariante de Fraiman–Muñiz tal como figura en las slides:

$$D_N(U_i)=\frac12-\left|\frac12-\left(\frac jN-\frac1{2N}\right)\right|.$$

Profundidad funcional:
$$I(X_i)=\int_J D_N(X_i(t))\,dt,$$

aproximada por suma sobre la malla. Mayor profundidad significa mayor centralidad. Las profundidades se calculan sobre la muestra combinada; la permutación cambia etiquetas. El método es especialmente sensible a diferencias de centralidad/profundidad; no necesariamente a todas las diferencias de ley.

Aplicación: curvas horarias de NO₂ en Barcelona, 2014 frente a 2015, separando días laborables y no laborables. En Sants se detecta cambio en laborables, no claramente en no laborables. Las slides comparan también con Horváth–Kokoszka basado en componentes principales funcionales, sin desarrollar su teoría.

<a id="sec-14"></a>
## 14. Intervalos de confianza por inversión de tests

**Para empezar.** Queremos estimar cuánto cambia el peso con un tratamiento. Contrastamos sucesivamente tres efectos hipotéticos: 0, 1 y 2 kg. Si rechazamos 0 y 2 pero no 1, sabemos cuáles de esos candidatos siguen siendo compatibles con el test al nivel elegido. Al examinar todos los candidatos, los valores no rechazados forman un conjunto de confianza (un intervalo si ese conjunto es conexo).

Al estudiar [intervalos bootstrap](#sec-4-4), construimos extremos mediante cuantiles o errores estándar. Existe otra forma de construir un conjunto de confianza: conservar exactamente los valores del parámetro que no serían rechazados por un contraste de nivel $\alpha$. Si $p(\delta_0)$ es el p-valor asociado a cada candidato, definimos $C(X)=\{\delta_0:p(\delta_0)>\alpha\}$. Para el verdadero $\delta$, por la validez del contraste,

$$P_\delta(\delta\in C(X))=1-P_\delta(p(\delta)\le\alpha)\ge1-\alpha.$$

Por tanto, el control del nivel demostrado en la [sección 7.1](#sec-7-1) se transforma directamente en control de cobertura. Para obtener un intervalo se requiere además que el conjunto sea un intervalo; no se deduce únicamente de la validez del test.

Supongamos un modelo de desplazamiento $Y\overset d=X+\delta$. Para cada candidato $\delta_0$,

$$H_0:\delta=\delta_0\quad\iff\quad X\overset d=Y-\delta_0.$$

Aplicamos un test de dos muestras a $X$ y $Y-\delta_0$. El conjunto de valores no rechazados al nivel $\alpha$ es el conjunto de confianza de nivel al menos $1-\alpha$ si los tests son válidos. En el modelo de desplazamiento con diferencia de medias y colas adecuadas, obtenemos un intervalo.

**Esquema 16 — Invertir un test.** Se contrasta cada desplazamiento candidato. Si el conjunto de aceptación es conexo, se obtiene un intervalo.

```text
p(δ₀)
   │              ╭────╮
   │           ╭──╯    ╰──╮
 α ├───────────┼──────────┼──────────
   │       ╭───╯          ╰───╮
   └───────────┬──────────┬────────── δ₀
               L          U
     rechazado │ aceptado │ rechazado
               ├──────────┤  IC por inversión
```

Esquema cualitativo: la curva real puede ser escalonada y el conjunto no rechazado no tiene por qué ser un intervalo para cualquier test.

Usar la misma colección de permutaciones para cada valor de la malla reduce el ruido Monte Carlo al comparar valores vecinos. La malla introduce una aproximación adicional de los extremos.

Ejemplo lluvia: en escala logarítmica el desplazamiento implica efecto multiplicativo. $\delta\in(0.14,1.93)$ y $e^\delta\in(1.15,6.89)$. Ejemplo PlantGrowth (control vs tratamiento 2): diferencia de medias $0.494$, $p=0.045$, IC permutado $(0.01,0.99)$ y clásico $(0.008,0.980)$.

[Volver al índice](#indice)

---

# Parte III. Ejercicios del curso

`Permutation_exercises.pdf` (2026–2027) especifica: ejercicios **1–3 a mano**, ejercicios **4–9 con R**, $B=9999$ salvo indicación distinta o cálculo exacto. Los siguientes desarrollos conservan las preguntas centrales y condensan las soluciones oficiales.

<a id="sec-15"></a>
## 15. Ejercicio 1 — Catalizadores (exacto a mano)

**Para empezar.** Dos catalizadores producen rendimientos distintos en siete ensayos. Nos preguntamos si el rendimiento de A es excepcionalmente alto bajo una asignación aleatoria. No hace falta probar las 35 asignaciones una por una: podemos buscar cuáles alcanzan la suma observada. Es la aplicación directa de [7.1](#sec-7-1).

**Teoría que se aplica:** [dos muestras independientes](#sec-7), [p-valor exacto](#sec-7-1) y [rangos](#sec-8). El objetivo del ejercicio es convertir la definición de p-valor en un problema de conteo, no enumerar mecánicamente todas las asignaciones.

Datos: A = (72.4,75.1,78.3), B = (68.2,70.5,71.9,74.0). La asignación fue aleatoria; bajo ausencia de efecto las etiquetas son intercambiables por diseño.

Número de asignaciones: $\binom73=35$. Para la alternativa A superior, $T=\bar A-\bar B$, con $T_0=4.1167$.

Sea $S_A$ la suma del grupo A y $S=510.4$ la suma total. Entonces

$$T=\frac{S_A}{3}-\frac{S-S_A}{4}=\frac7{12}S_A-\frac S4.$$

Es creciente en $S_A$, así que basta contar las ternas con $S_A\ge225.8$. Ordenar todos los datos; las dos sumas mayores son $78.3+75.1+74.0=227.4$ y $78.3+75.1+72.4=225.8$. La siguiente es 225.3. Por tanto $p=2/35=0.0571$ y no se rechaza al 5%.

**Esquema 17 — Ejercicio 1: ordenar en vez de enumerar 35 casos.**

```text
Datos ordenados: 68.2  70.5  71.9  72.4  74.0  75.1  78.3
        B     B     B     A     B     A     A

Mayor suma:                         74.0 + 75.1 + 78.3 = 227.4  ✓
Suma observada:              72.4        + 75.1 + 78.3 = 225.8  ✓
Siguiente:              71.9             + 75.1 + 78.3 = 225.3  ✗

2 de 35 asignaciones alcanzan o superan T₀.
```

![Distribución exacta del estadístico del ejercicio 1, con las dos asignaciones de cola derecha señaladas.](figures/07_catalysts.png)

*Distribución exacta del estadístico del ejercicio 1, con las dos asignaciones de cola derecha señaladas.*

Mínimo posible: $1/35=0.0286$. Solo se puede rechazar al 5% si A contiene las tres observaciones mayores.

Suma de rangos de A: $4+6+7=17$. Solo $(4,6,7)$ y $(5,6,7)$ dan suma al menos 17. El mismo p-valor. Welch unilateral: $p=0.061$ según la hoja.

<a id="sec-16"></a>
## 16. Ejercicio 2 — Consumo de combustible (pareado a mano)

**Para empezar.** Probamos cada coche con y sin aditivo. ¿Comparamos todos los consumos como si fueran coches distintos? No: interesa el cambio de cada coche. La permutación válida del ejercicio intercambia las condiciones dentro de cada pareja y reduce el problema a contar cambios de signo.

**Teoría que se aplica:** [cambios de signo en datos pareados](#sec-10-1) y [colas bilaterales](#sec-7-3). Respecto del ejercicio anterior cambia el espacio de transformaciones; la definición de p-valor no cambia.

Diferencias sin menos con aditivo: $d=(0.4,0.7,-0.1,0.5,0.3,0.6)$. Bajo ausencia de efecto, intercambiar condiciones dentro de cada coche. $2^6=64$ configuraciones. $T_0=\bar d=0.4$; suma 2.4.

Partimos de todos los signos positivos: suma $S_{max}=2.6$. Si cambiamos a negativo un subconjunto de magnitudes cuya suma es $s$, la nueva suma es $2.6-2s$. Para superar o igualar 2.4:

$$2.6-2s\ge2.4\iff s\le0.1.$$

Solo el subconjunto vacío y el formado por 0.1. Así $p_{der}=2/64=0.03125$. Por simetría $p_{bil}=4/64=0.0625$. El contraste unilateral rechaza al 5%; el bilateral no. Mínimo unilateral 1/64. El t pareado unilateral da aproximadamente 0.009, con hipótesis adicionales de normalidad para la referencia exacta.

**Esquema 18 — Ejercicio 2: cambios de signo.**

```text
Magnitudes:     0.4  0.7  0.1  0.5  0.3  0.6
Todos +:         +    +    +    +    +    +     suma 2.6  ✓
Observado:       +    +    −    +    +    +     suma 2.4  ✓
Otro ejemplo:    −    +    +    +    +    +     suma 1.8  ✗

Sólo se admite restar hasta 0.2 de la suma máxima;
cambiar un signo de magnitud a reduce la suma en 2a.
```

<a id="sec-17"></a>
## 17. Ejercicio 3 — Defectos agrupados (runs)

**Para empezar.** Una fábrica encuentra varios defectos consecutivos. Cinco defectos repartidos a lo largo de la producción no transmiten la misma información que cinco juntos. Si fijamos su número, podemos estudiar si el agrupamiento observado resulta extraño comparando el número de bloques de símbolos iguales.

**Teoría que se aplica:** [Bernoulli y condicionamiento](#sec-9-1), junto con la [permutación del orden temporal](#sec-11-1). El estadístico se elige para detectar agrupación, mientras que el total de defectos permanece fijo para eliminar el parámetro desconocido.

Secuencia `GGGDDDDGGGGGGD`, 14 posiciones, 5 defectos, 9 no defectos. Bajo i.i.d. Bernoulli con probabilidad de defecto desconocida, se condiciona en el total de defectos. Todas las $\binom{14}{5}=2002$ secuencias son equiprobables.

$R$ = número de bloques máximos de símbolos iguales (runs). Observado $R=4$. Agrupamiento implica pocos runs, cola izquierda.

**Esquema 19 — Ejercicio 3: reconocer runs.** Cada barra separa dos bloques máximos de símbolos iguales.

```text
Observado:  G G G │ D D D D │ G G G G G G │ D     R = 4
              1         2           3        4

R = 2:      G G G G G G G G G │ D D D D D
R = 3:      G G │ D D D D D │ G G G G G G G
R = 4:      G G │ D D │ G G G G G G G │ D D D

En todos los ejemplos: 9 G, 5 D; cambia el orden.
```

- $R=2$: dos posibilidades, todos los D juntos seguidos de G, o al revés.
- $R=3$: G–D–G permite 8 particiones positivas de los 9 G; D–G–D permite 4 de los 5 D. Total 12.
- $R=4$: necesariamente G–D–G–D o D–G–D–G. Cada patrón divide los 9 G en dos bloques no vacíos (8 opciones) y los 5 D en dos (4 opciones). Total $2\cdot8\cdot4=64$.

Por tanto
$$p=P_*(R\le4)=\frac{2+12+64}{2002}=0.03896.$$

La hoja pide enumerar el último apartado en R, pero el conteo anterior permite resolverlo íntegramente a mano (ampliación derivada del enunciado). Regla general útil: dividir $a$ símbolos iguales en $b$ bloques no vacíos da $\binom{a-1}{b-1}$ composiciones.

<a id="sec-18"></a>
## 18. Ejercicios 4–9 — Qué saber hacer y qué interpretan

**Para empezar.** Ya sabemos contar asignaciones a mano. ¿Qué cambia cuando hay muchos datos, varios estadísticos o medidas multivariantes? El cálculo se delega a R, pero todavía debemos decidir qué permutar, qué estadístico usar y qué hipótesis estamos contrastando. Estos ejercicios practican esas decisiones.

Vuelve a las secciones correspondientes antes de programar cada ejercicio: [elección del estadístico (4)](#sec-8), [heterocedasticidad (5)](#sec-8-1), [correlación (6)](#sec-10-2), [ANOVA (7)](#sec-10-3), [Schilling (8)](#sec-12), [inversión de tests (9)](#sec-14).

| Nº | Tema y método | Resultado de la hoja |
|---|---|---|
| 4 | PlantGrowth control vs trt1: permutar etiquetas; comparar medias, medianas, medias recortadas y KS con las mismas permutaciones | p = 0.240, 0.108, 0.192, 0.416. Escoger el menor tras mirar datos eleva rechazo simulado de 5.9% a 8.6%. |
| 5 | Simular medias iguales y varianzas distintas; comparar diferencia bruta y Welch permutado | Ver tabla [§8.1](#sec-8-1). Explicar mediante varianzas real y permutada. |
| 6 | Anscombe: Pearson y Kendall, permutar Y | Pearson similar en los cuatro conjuntos, pero p permutados distintos. Caso 4: p exacto 1/11 ≈ 0.091. |
| 7 | InsectSprays C, D, E: permutar etiquetas y recalcular F | F = 5.487; p = 0.0073; clásico 0.0088; Kruskal–Wallis 0.0064. |
| 8 | Schilling en iris: calcular vecinos una vez, permutar etiquetas, comparar k y escalado | Sépalos k=1 no significativo; k≥3 detecta diferencia. Cuatro variables p≈0.001 con B=999 en el ejemplo. Simulación del nivel: 4.75%. |
| 9 | Invertir test en PlantGrowth control vs trt2, desplazamiento | IC 95% (0.01,0.99), excluye cero. |

**Anscombe, caso 4:** diez puntos tienen $x=8$ y uno $x=19$. Con los $Y$ permutados, Pearson depende únicamente de cuál se empareja con $x=19$. Solo el mayor $Y$ produce un $|r|$ tan extremo como el observado. Hay 11 posibilidades equiprobables: $p=1/11$. Ilustra que compartir un coeficiente de correlación no implica compartir la distribución nula condicional.

<a id="sec-19"></a>
## 19. Plantillas mínimas de R

**Para empezar.** Imaginá que ya resolviste un contraste con cuatro valores a mano y ahora recibís 200. No cambia la definición del p-valor, solo la manera de calcularlo. Las funciones siguientes reproducen los pasos matemáticos anteriores; conviene reconocer en el código la transformación, el estadístico y el conteo de resultados extremos.

No son transcripciones completas de los scripts oficiales, sino versiones condensadas de su lógica.

### Dos muestras (simulación)

**Para empezar.** Si enumerar todas las asignaciones resulta inviable, sorteamos etiquetas de grupo, conservamos sus tamaños y contamos las diferencias extremas.

```r
perm_test <- function(x, y, stat, B = 9999,
                      alternative = "two.sided") {
  m <- length(x); z <- c(x, y); N <- length(z)
  t0 <- stat(x, y)
  tp <- replicate(B, {
    i <- sample.int(N, m)
    stat(z[i], z[-i])
  })
  extreme <- switch(alternative,
    greater = tp >= t0,
    less = tp <= t0,
    two.sided = abs(tp) >= abs(t0))
  list(statistic = t0, p = (1 + sum(extreme))/(B + 1))
}
mean_diff <- function(x, y) mean(x) - mean(y)
welch <- function(x, y) (mean(x)-mean(y)) /
  sqrt(var(x)/length(x) + var(y)/length(y))
```

La regla bilateral implementada es la de valor absoluto respecto de cero. Para otras definiciones usar las fórmulas de [§7.3](#sec-7-3).

### Dos muestras (enumeración exacta)

**Para empezar.** Con tres observaciones en total y un grupo de tamaño uno solo hay tres asignaciones; podemos recorrerlas todas y calcular la proporción exacta.

```r
z <- c(72.4, 75.1, 78.3, 68.2, 70.5, 71.9, 74.0)
t0 <- mean(z[1:3]) - mean(z[4:7])
tp <- combn(seq_along(z), 3,
            FUN = function(i) mean(z[i]) - mean(z[-i]))
mean(tp >= t0 - 1e-10) # tolerancia numérica para empates
```

### Pareado y asociación

**Para empezar.** En un diseño antes/después cambiamos signos de diferencias; para contrastar independencia entre dos variables, permutamos una respecto de la otra. Son dos operaciones distintas.

```r
B <- 9999
d <- c(.4, .7, -.1, .5, .3, .6)
t0 <- mean(d)
tp <- replicate(B, mean(d * sample(c(-1,1), length(d), TRUE)))
(1 + sum(tp >= t0 - 1e-10))/(B + 1)

# Con vectores x, y de pares independientes bajo H0:
# r0 <- cor(x, y)
# rp <- replicate(B, cor(x, sample(y)))
# (1 + sum(abs(rp) >= abs(r0)))/(B + 1)
```

### Schilling

**Para empezar.** Una vez identificados los vecinos de cada punto, no necesitamos recalcular las distancias al permutar etiquetas; basta con contar las coincidencias.

```r
schilling_nn <- function(Z, k) {
  D <- as.matrix(dist(Z)); diag(D) <- Inf
  N <- nrow(Z)
  nn <- vapply(seq_len(N), function(i)
    order(D[i, ], runif(N))[seq_len(k)], integer(k))
  t(matrix(nn, nrow = k, ncol = N))
}
schilling_T <- function(nn, lab) {
  mean(lab[nn] == lab[row(nn)])
}
schilling_test <- function(Z, lab, k, B = 9999) {
  nn <- schilling_nn(Z, k)
  t0 <- schilling_T(nn, lab)
  tp <- replicate(B, schilling_T(nn, sample(lab)))
  list(T = t0, p = (1 + sum(tp >= t0))/(B + 1))
}
```

Se supone $1\le k<N$. Las plantillas se han redactado para estudio; no se han ejecutado en R en esta preparación.

[Volver al índice](#indice)

---

# Parte IV. Repaso antes del examen

<a id="sec-20"></a>
## 20. Esquema de decisión

**Para empezar.** Con una muestra de 30 pacientes queremos un intervalo para la mediana; con dos mediciones por paciente queremos contrastar un efecto. El primer problema sugiere bootstrap; el segundo, un test de permutaciones pareado si se cumple su hipótesis de simetría. Este mapa ayuda a decidir antes de escribir ninguna fórmula.

```text
¿Quiero precisión de un estimador o contrastar una nula?
│
├─ Precisión → BOOTSTRAP
│   ¿Familia paramétrica razonable? → simular modelo ajustado
│   ¿Muestra iid sin modelo? → remuestrear n índices con reemplazo
│   Calcular θ̂*, sesgo, SE, IC; distinguir n de B
│
└─ Contraste → PERMUTACIONES (si H₀ da intercambiabilidad)
    ├─ 2 grupos → etiquetas; elegir m de N
    ├─ k grupos → etiquetas conservando tamaños
    ├─ Pareado → signos dentro de cada pareja
    ├─ Asociación → permutar Y respecto de X
    ├─ Bernoulli con p desconocido → condicionar en número de 1
    ├─ Regresión parcial → residuos modelo reducido (aproximado)
    ├─ Serie iid bajo H₀ → permutar orden
    └─ Curvas o vectores → permutar unidades completas
    Elegir T y cola ANTES de ver p; enumerar o simular con +1
```

<a id="sec-21"></a>
## 21. Preguntas de autoevaluación

**Para empezar.** Antes de mirar las fórmulas, probá explicar en voz alta qué se mantiene fijo, qué cambia y qué queremos aproximar en un bootstrap o en un test de permutaciones. Si podés hacerlo, estas preguntas te ayudarán a comprobar si también dominás la justificación matemática.

1. ¿Por qué la media de una muestra bootstrap ideal no introduce sesgo? ¿Qué cambia con $B$ finito?
2. ¿Cómo deduces la esperanza y la varianza de $F_n(x)$ a partir de Bernoulli? ¿Y su covarianza en dos puntos?
3. ¿Qué distingue Glivenko–Cantelli de la convergencia puntual? ¿Cómo se construye una banda DKW?
4. ¿Qué significa que $T$ es un funcional? ¿Por qué el bootstrap es un plug-in de segundo nivel?
5. ¿Por qué $n^n$ muestras bootstrap ideales y no $n!$? ¿Por qué $\binom{N}{m}$ asignaciones en permutaciones?
6. ¿Qué error disminuye cuando $B\to\infty$ con $n$ fijo? ¿Por qué puede fallar el bootstrap del máximo?
7. ¿Cuándo usar bootstrap paramétrico? ¿Qué estructura debe conservarse en supervivencia o datos pareados?
8. ¿Qué justifica un test de permutaciones? ¿Es suficiente que dos grupos tengan la misma media?
9. ¿Cómo se calcula el p-valor exacto y el Monte Carlo? ¿Por qué se añade 1? ¿Qué ocurre si hay empates?
10. ¿Cómo resuelves a mano los ejercicios 1–3 sin listar todas las permutaciones?
11. ¿Qué significa studentizar? ¿Por qué ayuda frente a heterocedasticidad?
12. ¿Qué parámetro se elimina al condicionar en la suma de Bernoulli? ¿Cómo se justifica la uniformidad condicional?
13. ¿Por qué correlación cero no justifica en general permutar Y? ¿Por qué permutar Y directamente no sirve para testar un único coeficiente controlando otros?
14. ¿Cómo deduces $E_*T_{N,k}$ de Schilling? ¿Por qué no hay que recalcular vecinos?
15. ¿Cómo se obtiene un intervalo de confianza invirtiendo tests? ¿Qué supuesto adicional se necesita para el procedimiento de desplazamiento?

**Prioridad sugerida de estudio (no predicción del examen):** dominar primero el fundamento matemático, las fórmulas de bootstrap, la EDF y los ejercicios de permutaciones a mano. Después estudiar studentization, contraste condicional, Schilling y las extensiones a otros diseños. Los ejercicios 4–9 requieren R según la hoja, pero sus justificaciones matemáticas también son útiles para preguntas teóricas.

## Referencias internas para volver a las fuentes

- `Bootstrap1-eng-ho.pdf`: pp. 1–10 bootstrap paramétrico; pp. 10–17 EDF, Glivenko–Cantelli, DKW, Donsker y plug-in; pp. 18–28 bootstrap no paramétrico, estimación y limitaciones.
- `PermutationTests.pdf`: pp. 2–27 dos muestras y fundamento; pp. 28–31 test condicional; pp. 32–39 parejas, correlación, comparación con bootstrap; pp. 40–49 regresión y series temporales; pp. 50–64 datos circulares, multivariantes y funcionales.
- `Permutation_exercises.pdf`: pp. 1–6, nueve ejercicios con soluciones.
- `bootparexample.pdf`: bootstrap paramétrico en supervivencia con censura.
- `Bangkok_HIV.pdf`: aplicación epidemiológica de captura-recaptura.
- `patch.R`: bioequivalencia y jackknife-after-bootstrap.
- `Permutaciones.R`, `permutation_examples.R` y `lluvia.txt`: material práctico del bloque para acompañar el estudio; no se reproducen íntegramente en esta guía.
