# Optimización determinista

Máster en Modelling for Science and Engineering (UAB) · Curso 2026–2027

Apuntes de las clases hasta el 9 de diciembre de 2026. Se sigue el orden de las diapositivas, agrupando las repeticiones y adelantando únicamente los conceptos matemáticos imprescindibles para entender un método. Las prácticas y entregas se separan de la teoría. La notación se unifica en todo el documento.

## Índice

1. [Formulación de un problema de optimización](#1-formulación-de-un-problema-de-optimización)
2. [Optimización sin restricciones](#2-optimización-sin-restricciones)
3. [Optimización sin restricciones en MATLAB](#3-optimización-sin-restricciones-en-matlab)
4. [Optimización convexa](#4-optimización-convexa)
5. [Programación lineal](#5-programación-lineal)
6. [Dualidad lagrangiana y condiciones KKT](#6-dualidad-lagrangiana-y-condiciones-kkt)
7. [Prácticas y entregas](#7-prácticas-y-entregas)

---

## 1. Formulación de un problema de optimización

*Fuente principal: `02_1stand2ndClass.pdf`, pp. 3–28. Se incorporan aquí las definiciones de óptimo local y restricción activa de `08_ConvexOpt_261125.pdf`, pp. 8–17, para no repetirlas posteriormente.*

### 1.1. Funciones y conjuntos asociados

Trabajaremos en espacios euclídeos de dimensión finita. Los vectores se consideran columnas; $x^Ty$ denota el producto escalar y $\|x\|_2=\sqrt{x^Tx}$ la norma euclídea. Escribiremos $x\leq y$ para indicar una desigualdad componente a componente entre vectores de la misma dimensión.

**Definición (dominio, codominio e imagen).** Dada una aplicación $f:X\to Y$, llamamos dominio a $X$, codominio a $Y$ e imagen al conjunto $f(X)=\{f(x):x\in X\}\subseteq Y$.

En optimización resulta útil permitir valores reales extendidos, es decir, funciones $f:X\to\overline{\mathbb R}$, donde $\overline{\mathbb R}=\mathbb R\cup\{-\infty,+\infty\}$.

**Definición (dominio efectivo).** Se define

$$
\operatorname{dom} f:=\{x\in X:f(x)<+\infty\}.
$$

Una función es **propia** si $\operatorname{dom} f\neq\varnothing$ y $f(x)>-\infty$ para todo $x\in X$. Por tanto, para una función propia el dominio efectivo es precisamente el conjunto donde toma valores reales finitos. Asignar $+\infty$ fuera de un conjunto permite representar una restricción dentro de la propia función.

**Definición (conjunto de subnivel y epígrafo).** Sea $f:X\to\overline{\mathbb R}$. Para $a\in\mathbb R$ definimos

$$
S_a(f):=\{x\in X:f(x)\leq a\},\qquad
\operatorname{epi}f:=\{(x,t)\in X\times\mathbb R:f(x)\leq t\}.
$$

El primero es un subconjunto del espacio de las variables; el segundo añade una coordenada real. Para $f(x)=x^2$, se tiene $S_1(f)=[-1,1]$ y $\operatorname{epi}f=\{(x,t):t\geq x^2\}$, la región situada sobre la parábola, incluida su frontera.

### 1.2. Problema, factibilidad y solución

**Definición (problema de minimización).** Dados un conjunto $M\subseteq\mathbb R^n$ y una función objetivo $f_0:M\to\mathbb R$, el problema

$$
\min_{x\in M} f_0(x)
$$

consiste en buscar un punto de $M$ con el menor valor posible de $f_0$. El vector $x$ es la variable de decisión y $M$ es el conjunto factible. En un problema determinista se consideran fijados los datos que definen el objetivo y las restricciones.

Una forma habitual de especificar $M$ utiliza funciones objetivo y de restricción definidas sobre un dominio común $D\subseteq\mathbb R^n$:

$$
\begin{aligned}
\text{minimizar}_{x\in D}\quad &f_0(x)\\
\text{sujeto a}\quad &f_i(x)\leq0,\quad i=1,\ldots,m,\\
&h_j(x)=0,\quad j=1,\ldots,p.
\end{aligned}
$$

Aquí $f_i:D\to\mathbb R$ ($i=0,\ldots,m$) y $h_j:D\to\mathbb R$ ($j=1,\ldots,p$); $D$ es la intersección de los dominios donde todas estas funciones son finitas. Definimos las aplicaciones vectoriales $F=(f_1,\ldots,f_m)^T:D\to\mathbb R^m$ y $h=(h_1,\ldots,h_p)^T:D\to\mathbb R^p$. El conjunto factible es

$$
M=\{x\in D:F(x)\leq0,\ h(x)=0\}.
$$

No hay que confundir $D$, donde podemos evaluar las funciones, con $M$, donde se cumplen las restricciones. Una desigualdad $f_i(x)\leq b_i$ se transforma en $f_i(x)-b_i\leq0$. Una maximización de $f_0$ se transforma en la minimización de $-f_0$.

Si $M\neq\varnothing$, el problema es factible; si $M=\varnothing$, es infactible. Si no existen restricciones explícitas ($m=p=0$), el problema es sin restricciones explícitas y $M=D$. Si además $D=\mathbb R^n$, no hay restricciones de dominio.

**Definición (valor óptimo y conjunto de soluciones).**

$$
p^*:=\inf_{x\in M}f_0(x),\qquad
X^*:=\operatorname{argmin}_{x\in M}f_0(x)=\{x\in M:f_0(x)=p^*\}.
$$

El ínfimo es la mayor cota inferior de los valores alcanzables. El mínimo existe cuando esa cota se alcanza. El operador $\arg\min$ devuelve el **conjunto de puntos** que alcanzan el mínimo, no su valor. Si $X^*\neq\varnothing$ y $x^*\in X^*$, entonces $f_0(x^*)=p^*$.

| Problema | Valor óptimo | ¿Se alcanza? |
|---|---:|---|
| $\min_{x\in\mathbb R}x^2$ | $0$ | Sí, $x^*=0$ |
| $\inf_{x>0}x$ | $0$ | No |
| $\inf_{x\in\mathbb R}x$ | $-\infty$ | No; no acotado inferiormente |
| $\inf_{x\in\varnothing}x^2$ | $+\infty$ | No; infactible |

Estas cuatro situaciones son distintas. Un valor óptimo finito no garantiza que exista un minimizador.

**Definición (óptimo global y local).** Un punto $x^*\in M$ es un mínimo global si

$$
\forall x\in M,\quad f_0(x^*)\leq f_0(x).
$$

Es un mínimo local si existe $r>0$ tal que

$$
\forall x\in M\cap B(x^*,r),\quad f_0(x^*)\leq f_0(x),
$$

donde $B(x^*,r)=\{x:\|x-x^*\|_2<r\}$. Es estricto si la desigualdad es estricta para todos los puntos distintos de $x^*$ (en el entorno, si hablamos de mínimo local). Todo mínimo global es local; el recíproco no es cierto en general.

**Definición (restricción activa, inactiva y redundante).** En un punto factible $x$, la desigualdad $f_i(x)\leq0$ es activa si $f_i(x)=0$, e inactiva si $f_i(x)<0$. Las igualdades se satisfacen siempre con igualdad. Una restricción es redundante si eliminarla del problema deja inalterado $M$. Ser inactiva en un punto no equivale a ser redundante.

### 1.3. Problemas equivalentes

Dos formulaciones son equivalentes cuando puede recuperarse una solución de una a partir de una solución de la otra y viceversa. No es necesario que sus espacios de variables coincidan.

**Reformulación mediante el epígrafo.** Sea $M$ el conjunto factible original. Se sustituye $\min_{x\in M} f_0(x)$ por

$$
\begin{aligned}
\min_{(x,t)\in M\times\mathbb R}\quad &t\\
\text{sujeto a}\quad &f_0(x)\leq t.
\end{aligned}
$$

Para cada $x$ fijo, el menor $t$ admisible es $f_0(x)$. Por tanto, si $x^*$ minimiza el problema original, $(x^*,f_0(x^*))$ minimiza el nuevo. Recíprocamente, si $(\hat x,\hat t)$ minimiza el nuevo problema, necesariamente $\hat t=f_0(\hat x)$, pues de lo contrario podríamos disminuir $\hat t$. Luego $\hat x$ minimiza el original.

**Variables de holgura (slack).** La condición $f_i(x)\leq0$ equivale a que exista $s_i\geq0$ tal que $f_i(x)+s_i=0$. El nuevo problema utiliza $(x,s)\in\mathbb R^{n+m}$ como variable de decisión. Recuperamos $x$ proyectando la solución sobre sus primeras $n$ coordenadas. La holgura $s_i=-f_i(x)$ mide cuánto margen queda hasta el límite de esa restricción.

### 1.4. Familias de problemas

La clasificación depende tanto de las variables como de las funciones. En optimización discreta las variables toman valores discretos (por ejemplo, enteros); en la continua pueden variar sobre regiones continuas. Un problema es lineal si el objetivo y las restricciones son afines; de otro modo es no lineal. La convexidad, que se desarrolla en el [capítulo 4](#4-optimización-convexa), es otra propiedad: existen problemas no lineales convexos y problemas no lineales no convexos.

**Ejemplo (mínimos cuadrados, least squares).** Dados $A\in\mathbb R^{k\times n}$ y $b\in\mathbb R^k$, se busca $x\in\mathbb R^n$ tal que $Ax$ se aproxime a $b$. Definimos el residuo $r(x)=Ax-b\in\mathbb R^k$ y el objetivo

$$
f(x)=\|r(x)\|_2^2=\sum_{i=1}^k(a_i^Tx-b_i)^2,
$$

donde $a_i^T$ es la fila $i$ de $A$. El problema es $\min_{x\in\mathbb R^n}f(x)$. Si las ecuaciones no pueden satisfacerse simultáneamente, el mínimo proporciona el mejor ajuste en norma euclídea. Cuando $k<n$, el sistema está subdeterminado y suele ser necesario incorporar información previa para seleccionar una solución.

Dos variantes introducidas en clase son:

- Mínimos cuadrados ponderados: $\min_x\sum_{i=1}^k w_i(a_i^Tx-b_i)^2$, con pesos fijados $w_i>0$.
- Regularización: $\min_x\big(\|Ax-b\|_2^2+\lambda\|x\|_2^2\big)$, con $\lambda>0$ fijado. El segundo término penaliza soluciones de gran norma.

**Ejemplo (programación lineal, LP).** Dados $c\in\mathbb R^n$, $G\in\mathbb R^{m\times n}$ y $b\in\mathbb R^m$, el problema $\min_x c^Tx$ sujeto a $Gx\leq b$ es lineal. El vector $c$ y la matriz $G$ son datos, no variables de decisión. En el [capítulo 5](#5-programación-lineal) estudiaremos su geometría y resolución.

---

## 2. Optimización sin restricciones

*Fuente: `03_OPTIMIZATION_Unconstrained_nopausesWithExample.pdf`, pp. 3–53. Los conceptos diferenciales y el Newton escalar se apoyan también en `11_Delivery 1.pdf`, pp. 1–3.*

Consideremos a partir de ahora $f:\mathbb R^n\to\mathbb R$ y el problema $\min_{x\in\mathbb R^n}f(x)$. Primero necesitamos saber cómo reconocer un posible óptimo. Después veremos cómo aproximarlo numéricamente.

### 2.1. Información diferencial y puntos estacionarios

Sea $f$ diferenciable. Su gradiente es la aplicación

$$
\nabla f:\mathbb R^n\to\mathbb R^n,\qquad
x\mapsto\begin{pmatrix}\partial_1 f(x)\\\vdots\\\partial_n f(x)\end{pmatrix}.
$$

**Definición (derivada direccional).** Para $d\in\mathbb R^n$, se define, cuando existe,

$$
D_df(x)=\lim_{t\downarrow0}\frac{f(x+td)-f(x)}t.
$$

Si $f$ es diferenciable en $x$, $D_df(x)=\nabla f(x)^Td$. Así, el gradiente permite obtener la variación de primer orden de $f$ en cualquier dirección.

**Definición (punto estacionario).** Un punto $x$ es estacionario si $\nabla f(x)=0$. Si $x^*$ es un mínimo local de una función diferenciable sin restricciones, necesariamente $\nabla f(x^*)=0$. No es suficiente: $f(x)=-x^2$ tiene derivada nula en $0$, pero es un máximo.

Si $f\in C^2(\mathbb R^n)$, definimos la hessiana

$$
H_f(x)=\nabla^2 f(x)=\left(\frac{\partial^2f}{\partial x_i\partial x_j}(x)\right)_{i,j=1}^n\in\mathbb R^{n\times n}.
$$

Es simétrica por la continuidad de las derivadas segundas. Para una matriz simétrica $H$, escribimos $H\succeq0$ (semidefinida positiva) si $d^THd\geq0$ para todo $d$, y $H\succ0$ (definida positiva) si $d^THd>0$ para todo $d\neq0$. Las versiones negativas invierten los signos. Una matriz es indefinida si su forma cuadrática toma valores positivos y negativos.

El desarrollo de Taylor de segundo orden proporciona

$$
f(x+d)=f(x)+\nabla f(x)^Td+\tfrac12d^TH_f(x)d+o(\|d\|_2^2),\quad d\to0.
$$

El término $o(\|d\|_2^2)$ indica un error que, dividido por $\|d\|_2^2$, tiende a cero. Si $\nabla f(x)=0$, el término cuadrático determina el comportamiento local cuando es definido o indefinido.

**Criterio de segundo orden.** En un punto estacionario de $f\in C^2$:

| Hessiana | Conclusión |
|---|---|
| $H_f(x)\succ0$ | Mínimo local estricto |
| $H_f(x)\prec0$ | Máximo local estricto |
| $H_f(x)$ indefinida | Punto de silla: hay valores mayores y menores arbitrariamente cerca |
| Semidefinida pero singular | El criterio no decide en general |

En particular, $H_f(x^*)\succeq0$ es necesario para un mínimo local, pero no suficiente. Por ejemplo, $x^4$ y $-x^4$ tienen segunda derivada nula en $0$ y comportamientos opuestos.

### 2.2. Métodos iterativos y convergencia

Un método iterativo parte de $x_0\in\mathbb R^n$ y construye sucesivamente $x_1,x_2,\ldots$. Denotamos por $k$ el número de iteración, no una componente del vector. Su objetivo es aproximar una solución $x^*$, pero la convergencia no es automática.

Si el algoritmo genera una sucesión con $f(x_{k+1})\leq f(x_k)$, todos los iterados pertenecen al subnivel $S_{f(x_0)}(f)$. Si este conjunto es cerrado y $x_k\to\bar x$, entonces $\bar x$ permanece en el subnivel. Si $f$ es continua en $\mathbb R^n$, todo subnivel es cerrado por ser la preimagen de $(-\infty,a]$. Si además es acotado, es compacto; en ese caso, por continuidad, $f$ alcanza un mínimo en el subnivel y también en todo $\mathbb R^n$. La compacidad no asegura por sí sola que nuestro algoritmo converja.

**Definición (orden de convergencia).** Sea $x_k\to x^*$ y $e_k=\|x_k-x^*\|_2$. Si los errores son no nulos a partir de cierta iteración, se estudia el cociente

$$
\lim_{k\to\infty}\frac{e_{k+1}}{e_k^q}=C.
$$

Para $q>1$ y $0<C<\infty$ se habla de orden exacto $q$. Para $q=1$, la convergencia lineal requiere $0<C<1$. Los casos principales de las diapositivas son:

| $q$ | $C$ | Comportamiento |
|---|---|---|
| 1 | 1 | Típicamente sublineal |
| 1 | $0<C<1$ | Lineal |
| 1 | 0 | Superlineal |
| 2 | $0<C<\infty$ | Cuadrático |
| 3 | $0<C<\infty$ | Cúbico |

En los teoremas de Newton se utiliza habitualmente la cota $e_{k+1}\leq C e_k^2$ cerca de la solución; también permite convergencias aún más rápidas. Como $x^*$ suele ser desconocido, en la práctica se controlan cantidades calculables, como $\|\nabla f(x_k)\|_2$ y $\|x_{k+1}-x_k\|_2$, junto con un máximo de iteraciones. Son criterios de parada, no pruebas generales de optimalidad global.

### 2.3. Direcciones de descenso

**Definición (dirección de descenso en el sentido de las diapositivas).** Dado $x$, un vector no nulo $d$ es una dirección de descenso si existe $t>0$ tal que $f(x+td)<f(x)$.

Para construir algoritmos a partir del gradiente utilizamos una condición local más fuerte:

$$
\nabla f(x)^Td<0.
$$

En efecto, por diferenciabilidad, $f(x+td)=f(x)+t\nabla f(x)^Td+o(t)$. Si el producto escalar es negativo, existe $\varepsilon>0$ tal que $f(x+td)<f(x)$ para todo $t\in(0,\varepsilon)$. El recíproco no es necesario: para $f(x)=-x^2$ en $x=0$, cualquier dirección no nula produce descenso aunque el gradiente sea cero.

El esquema de un método de descenso es

$$
x_{k+1}=x_k+t_kd_k,
$$

con $d_k\in\mathbb R^n$ una dirección de descenso y $t_k>0$ la longitud de paso. En cada iteración se plantean dos preguntas: qué dirección elegir y cuánto avanzar en ella. Primero estudiaremos la segunda cuestión suponiendo que la dirección ya está fijada.

### 2.4. Búsqueda lineal (line search)

Fijados $x_k$ y $d_k$, definimos una función de una sola variable:

$$
\psi_k:[0,+\infty)\to\mathbb R,\qquad t\mapsto f(x_k+td_k).
$$

Cada valor de $t$ corresponde a un punto de la semirrecta que parte de $x_k$ en dirección $d_k$.

**Búsqueda lineal exacta.** Si $\psi_k$ alcanza su mínimo, elegimos

$$
t_k\in\operatorname{argmin}_{t\geq0}\psi_k(t).
$$

Es decir, $t_k$ es un escalar que satisface $\psi_k(t_k)\leq\psi_k(t)$ para todo $t\geq0$. El valor mínimo es $\psi_k(t_k)$ y el nuevo punto es $x_k+t_kd_k$. El problema original en $n$ dimensiones se reduce, para elegir este paso, a una minimización en una dimensión. Esta minimización también puede ser costosa o no alcanzar su ínfimo.

**Ejemplo.** Para $f(x)=x^2$, $x_k=2$, $d_k=-1$, resulta $\psi_k(t)=(2-t)^2$. El mínimo se alcanza en $t_k=2$, con valor $0$, y el nuevo punto es $2-2=0$.

### 2.5. Backtracking y condición de Armijo

En lugar de resolver exactamente el problema anterior, podemos aceptar cualquier paso que produzca una disminución suficientemente grande.

Fijamos $0<\alpha<1$ y $0<\beta<1$. Suponemos $g_k^Td_k<0$, donde $g_k=\nabla f(x_k)$.

**Definición (condición de Armijo).** Un paso $t>0$ satisface la condición de descenso suficiente cuando

$$
f(x_k+td_k)\leq f(x_k)+\alpha t g_k^Td_k.
$$

La reducción real debe ser al menos una fracción $\alpha$ de la reducción predicha por el término lineal $-t g_k^Td_k$. El lado derecho es menor que $f(x_k)$; por tanto, un paso aceptado produce descenso estricto.

El algoritmo de backtracking comienza con $t=1$. Si Armijo no se cumple, reemplaza $t$ por $\beta t$ y vuelve a comprobarlo. Se elige el primer elemento de $1,\beta,\beta^2,\ldots$ que satisface la condición. Después se actualiza $x_{k+1}=x_k+t_kd_k$.

¿Por qué termina en aritmética exacta? Por diferenciabilidad, $\psi_k(t)=\psi_k(0)+t\psi_k'(0)+o(t)$ y $\psi_k'(0)=g_k^Td_k<0$. Luego

$$
\psi_k(t)-\psi_k(0)-\alpha t\psi_k'(0)=(1-\alpha)t\psi_k'(0)+o(t)<0
$$

para $t>0$ suficientemente pequeño. Como $\beta^j\to0$, algún intento satisface Armijo. En una implementación conviene limitar también el número de intentos.

Geométricamente se compara la curva $\psi_k(t)$ con la recta de pendiente $\alpha\psi_k'(0)$. Si $\alpha$ se acerca a 1, se exige más descenso; si es pequeño, la condición es menos exigente. Un $\beta$ pequeño reduce el paso más bruscamente y puede dar pasos innecesariamente cortos.

### 2.6. Métodos de región de confianza (trust region)

La búsqueda lineal fija una dirección y busca su longitud. La región de confianza plantea una alternativa: construir una aproximación de $f$ alrededor de $x_k$ y buscar directamente el desplazamiento que optimiza dicha aproximación en un entorno limitado.

**Modelo local.** Fijemos $x_k$, supongamos $f\in C^2$ y definamos $g_k=\nabla f(x_k)$ y $H_k=\nabla^2 f(x_k)$. A partir de Taylor, construimos la aplicación

$$
\begin{aligned}
m_k:\mathbb R^n&\longrightarrow\mathbb R,\\
d&\longmapsto f(x_k)+g_k^Td+\tfrac12d^TH_kd.
\end{aligned}
$$

La variable de esta función es el **desplazamiento** $d$, no la posición absoluta. Por ejemplo, $m_k(0)=f(x_k)$ y $m_k(d)$ aproxima $f(x_k+d)$. En algunas diapositivas el modelo se escribe en función de la posición, como $m_k(x_k+d)$; aquí usamos siempre el desplazamiento para evitar mezclar las dos notaciones. También puede sustituirse $H_k$ por una aproximación simétrica.

**Subproblema de región de confianza.** Fijado un radio $\delta_k>0$, definimos la bola cerrada $C_k=\{d\in\mathbb R^n:\|d\|_2\leq\delta_k\}$. Elegimos

$$
d_k\in\operatorname{argmin}_{d\in C_k}m_k(d).
$$

Esto significa que $d_k\in C_k$ y $m_k(d_k)\leq m_k(d)$ para todo $d\in C_k$. El símbolo $\min_{d\in C_k}m_k(d)$ representa el **valor** mínimo, mientras que $d_k$ es un vector que lo alcanza. El mínimo existe porque $C_k$ es compacta y $m_k$ continua. No es necesario que el punto candidato $x_k+d_k$ minimice la función original: solo se ha optimizado el modelo.

**Acuerdo entre modelo y objetivo.** Si $m_k(0)-m_k(d_k)>0$, calculamos

$$
\rho_k=\frac{f(x_k)-f(x_k+d_k)}{m_k(0)-m_k(d_k)}.
$$

El numerador es la reducción real y el denominador la predicha. Si $\rho_k\approx1$, las reducciones coinciden aproximadamente; si $\rho_k>1$, el descenso real supera al previsto; si $\rho_k\leq0$, no hay mejora real. El candidato se acepta cuando el cociente supera un umbral de aceptación positivo elegido por el algoritmo; en caso contrario se mantiene $x_{k+1}=x_k$. Si el acuerdo es malo, se disminuye el radio ($\delta_{k+1}=\gamma_{\rm dec}\delta_k$, $0<\gamma_{\rm dec}<1$); si es bueno y el paso está cerca de la frontera, puede aumentarse ($\delta_{k+1}=\min(\gamma_{\rm inc}\delta_k,\delta_{\max})$, $\gamma_{\rm inc}>1$); en otro caso se mantiene.

**Ejemplo de clase: $f(x)=x^4$.** Partimos de $x_0=1$, $\delta_0=1$. Puesto que $f(1)=1$, $f'(1)=4$ y $f''(1)=12$, el modelo es $m_0(d)=1+4d+6d^2$. Debemos minimizar esta parábola sobre $[-1,1]$:

$$
m_0'(d)=4+12d=0\quad\Longrightarrow\quad d_0=-\tfrac13.
$$

Es un mínimo global del modelo porque $m_0''=12>0$ y es admisible porque $|d_0|\leq1$. El candidato es $x_0+d_0=2/3$. Ahora calculamos

$$
\begin{aligned}
\text{reducción predicha}&=1-m_0(-1/3)=2/3,\\
\text{reducción real}&=1-f(2/3)=65/81,\\
\rho_0&=(65/81)/(2/3)=65/54\approx1.204.
\end{aligned}
$$

La reducción es incluso mayor de la predicha: se acepta $x_1=2/3$. Como el desplazamiento no está cerca de la frontera de la bola, no hace falta aumentar el radio por ese criterio.

> **Idea central.** La región de confianza limita cuánto confiamos en Taylor; Armijo limita cuánto avanzamos en una dirección. Ambos intentan obtener pasos adecuados, pero resuelven subproblemas distintos.

### 2.7. Descenso por gradiente

Hasta ahora hemos dado por conocida $d_k$. La primera forma de elegirla utiliza únicamente información de primer orden.

**Definición (dirección de máximo descenso euclídeo).** Si $g_k\neq0$, consideramos el problema $\min_{\|v\|_2=1}g_k^Tv$. Por Cauchy–Schwarz,

$$
g_k^Tv\geq-\|g_k\|_2,
$$

con igualdad para $v=-g_k/\|g_k\|_2$. Así, entre los vectores unitarios, el gradiente negativo normalizado produce la derivada direccional más negativa. Podemos usar directamente $d_k=-g_k$, absorbiendo su norma en la longitud del paso.

**Método de descenso por gradiente.** Dado $x_0$, se calcula

$$
x_{k+1}=x_k-t_k\nabla f(x_k),\qquad t_k>0.
$$

Es un método de primer orden porque no necesita la hessiana. El paso puede ser constante ($t_k=t$), elegido mediante búsqueda lineal, o estimado mediante información de iteraciones anteriores.

Con un paso constante demasiado grande pueden aparecer oscilaciones o divergencia. Por ejemplo, para $f(x)=x^2/2$, la iteración es $x_{k+1}=(1-t)x_k$. Con $x_0\neq0$, converge a $0$ exactamente cuando $|1-t|<1$, es decir, $0<t<2$. Esto ilustra por qué el tamaño del paso importa incluso para una función sencilla.

**Paso de Barzilai–Borwein (BB2).** A partir de $k=1$ disponemos de los vectores

$$
s_{k-1}=x_k-x_{k-1},\qquad y_{k-1}=\nabla f(x_k)-\nabla f(x_{k-1}).
$$

El paso estudiado en clase es el escalar

$$
t_k^{\rm BB2}=\frac{s_{k-1}^Ty_{k-1}}{y_{k-1}^Ty_{k-1}}.
$$

La expresión requiere $y_{k-1}\neq0$ y produce un paso positivo si $s_{k-1}^Ty_{k-1}>0$. En la práctica se protege el cociente ante denominadores pequeños o pasos inadmisibles. A diferencia de Armijo, esta fórmula no garantiza que $f$ disminuya en todas las iteraciones. La primera iteración necesita un paso elegido por otro procedimiento.

### 2.8. Newton: de resolver ecuaciones a minimizar funciones

Para comprender Newton conviene separar dos problemas: resolver una ecuación no lineal y encontrar un mínimo. La conexión es la condición de estacionariedad.

#### 2.8.1. Newton escalar

Sea $F:\mathbb R\to\mathbb R$ diferenciable. Queremos encontrar una raíz, es decir, $\bar x$ tal que $F(\bar x)=0$. La aproximación lineal en $x_k$ es $F(x_k+d)\approx F(x_k)+F'(x_k)d$. Imponemos que esta aproximación sea cero y, si $F'(x_k)\neq0$, obtenemos

$$
x_{k+1}=x_k-\frac{F(x_k)}{F'(x_k)}.
$$

Si $F\in C^2$ cerca de una raíz simple ($F(\bar x)=0$, $F'(\bar x)\neq0$), Newton converge al menos cuadráticamente desde puntos iniciales suficientemente próximos. Es una garantía local. Lejos de la raíz, el denominador puede ser demasiado pequeño o el iterado puede alejarse de la solución.

En minimización unidimensional usamos $F=f'$, de modo que $F'=f''$ y

$$
x_{k+1}=x_k-\frac{f'(x_k)}{f''(x_k)}.
$$

El método busca un estacionario de $f$; después hay que comprobar que es un mínimo. Los criterios de parada de la Delivery 1 son $|F(x_k)|<\mathrm{tol}_2$ y $|x_{k+1}-x_k|<\mathrm{tol}_1$, con un máximo de iteraciones.

#### 2.8.2. Newton para sistemas

Sea $F:\mathbb R^n\to\mathbb R^n$ diferenciable. El jacobiano $J_F(x)\in\mathbb R^{n\times n}$ tiene entradas $(J_F)_{ij}=\partial F_i/\partial x_j$. La aproximación de primer orden del sistema es $F(x_k+d)\approx F(x_k)+J_F(x_k)d$. Newton calcula $d_k$ resolviendo

$$
J_F(x_k)d_k=-F(x_k),\qquad x_{k+1}=x_k+d_k.
$$

Si el jacobiano es invertible, el sistema lineal tiene una única solución. En minimización se toma $F=\nabla f$; por tanto, $J_F=H_f$.

#### 2.8.3. Newton en optimización

En cada iteración de minimización se resuelve

$$
H_kd_k=-g_k,\qquad x_{k+1}=x_k+d_k.
$$

Cuando $H_k$ es invertible, $d_k=-H_k^{-1}g_k$. En código no se forma la inversa: se resuelve el sistema lineal.

La misma ecuación se obtiene a partir del modelo cuadrático $m_k$ de la sección 2.6, esta vez sin restringir el desplazamiento. Derivando con respecto a $d$ tenemos $\nabla_d m_k(d)=g_k+H_kd$. Al igualarlo a cero se obtiene la ecuación de Newton. Si $H_k\succ0$, el estacionario es el único minimizador del modelo; si $H_k$ es indefinida, el estacionario es una silla del modelo y este no está acotado inferiormente.

Además, con $H_k\succ0$ y $g_k\neq0$,

$$
g_k^Td_k=-g_k^TH_k^{-1}g_k<0.
$$

Por tanto, el paso de Newton apunta en una dirección de descenso. Esto no implica que el paso completo $t_k=1$ disminuya la función original, porque Taylor es una aproximación local.

**Newton amortiguado (damped Newton).** Se mantiene la dirección anterior pero se actualiza $x_{k+1}=x_k+t_kd_k$, con $t_k$ elegido mediante Armijo. Si $H_k$ es singular, el sistema es numéricamente inestable o $g_k^Td_k\geq0$ con $g_k\neq0$, una salvaguarda estudiada en la entrega consiste en usar $d_k=-g_k$. También se puede recurrir a una región de confianza. Las diapositivas mencionan regularización cúbica como alternativa, sin desarrollar su algoritmo: si la hessiana es Lipschitz con constante $L_2$ en norma de operador, el modelo de Taylor admite una cota superior $f(x+d)\leq m(d)+\frac{L_2}{6}\|d\|_2^3$, donde $m$ es el modelo cuadrático en $x$. El término cúbico controla el error de aproximación.

### 2.9. Métodos quasi-Newton

Newton requiere evaluar el jacobiano (o la hessiana en minimización) y resolver un sistema lineal en cada iteración. Los métodos quasi-Newton reemplazan esa matriz por una aproximación que aprovecha la información de iteraciones anteriores.

#### 2.9.1. Secante

En una dimensión, si $F'$ no está disponible, aproximamos $F'(x_k)$ por la pendiente de la recta secante entre $(x_{k-1},F(x_{k-1}))$ y $(x_k,F(x_k))$:

$$
F'(x_k)\approx\frac{F(x_k)-F(x_{k-1})}{x_k-x_{k-1}}.
$$

Sustituyendo en Newton se obtiene

$$
x_{k+1}=x_k-F(x_k)\frac{x_k-x_{k-1}}{F(x_k)-F(x_{k-1})}.
$$

Se necesitan dos puntos iniciales distintos y un denominador no nulo. No se evalúa la derivada exacta.

#### 2.9.2. Broyden (sistemas de ecuaciones)

Sea $F:\mathbb R^n\to\mathbb R^n$ el sistema que queremos anular. En lugar de $J_F(x_k)$ usamos una aproximación $B_k\in\mathbb R^{n\times n}$ y resolvemos $B_kd_k=-F(x_k)$. Tras calcular $x_{k+1}=x_k+d_k$, definimos

$$
s_k=x_{k+1}-x_k,\qquad q_k=F(x_{k+1})-F(x_k).
$$

La **ecuación secante** multidimensional es $B_{k+1}s_k=q_k$: queremos que la nueva matriz reproduzca la variación observada del sistema a lo largo del desplazamiento realizado. Una sola igualdad vectorial no determina las $n^2$ entradas de la matriz. La actualización de Broyden selecciona

$$
B_{k+1}=B_k+\frac{(q_k-B_ks_k)s_k^T}{s_k^Ts_k},\qquad s_k\neq0.
$$

Multiplicando por $s_k$ se verifica que $B_{k+1}s_k=B_ks_k+q_k-B_ks_k=q_k$. La corrección es de rango a lo sumo uno. Si se dispone de $P_k=B_k^{-1}$, se puede actualizar la inversa directamente mediante

$$
P_{k+1}=P_k+\frac{(s_k-P_kq_k)s_k^TP_k}{s_k^TP_kq_k},
$$

si el denominador es no nulo.

**Ejemplo de clase.** Para $F(x,y)=(x^2+y-3,x+y^2-3)^T$, $x_0=(1,1)^T$ y $B_0=2I$ (aproximación inicial, no el jacobiano exacto), tenemos $F(x_0)=(-1,-1)^T$. Resulta $x_1=(1.5,1.5)^T$ y $s_0=(0.5,0.5)^T$. Como $F(x_1)=(0.75,0.75)^T$, la diferencia es $q_0=(1.75,1.75)^T$. Sustituyendo en la actualización obtenemos

$$
B_1=\begin{pmatrix}2.75&0.75\\0.75&2.75\end{pmatrix},\qquad P_1=\begin{pmatrix}11/28&-3/28\\-3/28&11/28\end{pmatrix}.
$$

El ejemplo ilustra una actualización, no la resolución completa del sistema. **Discrepancia en la fuente:** la diapositiva 42 de `03_OPTIMIZATION_Unconstrained_nopausesWithExample.pdf` utiliza $(0.75,0.75)^T$ como diferencia $q_0$, aunque ese vector corresponde a $F(x_1)$, no a $F(x_1)-F(x_0)$. Las matrices que muestra la diapositiva se obtienen a partir de ese dato; aquí se ha recalculado la actualización conforme a la definición.

#### 2.9.3. BFGS (minimización)

Para minimizar $f$, la aplicación cuya raíz buscamos es $F=\nabla f$. Su jacobiano es la hessiana, que es simétrica. Si queremos que la aproximación proporcione direcciones de descenso, interesa además que sea definida positiva. BFGS incorpora estas propiedades.

Sea $B_k\succ0$ una aproximación de $H_f(x_k)$. La dirección se obtiene resolviendo $B_kd_k=-g_k$. Se elige un paso $t_k$ mediante búsqueda lineal y se actualiza $x_{k+1}=x_k+t_kd_k$. Después se calculan

$$
s_k=x_{k+1}-x_k,\qquad y_k=g_{k+1}-g_k.
$$

La nueva matriz debe satisfacer $B_{k+1}s_k=y_k$, mantener simetría y, si se cumple la condición de curvatura $s_k^Ty_k>0$, conservar definitud positiva. La fórmula es

$$
B_{k+1}=B_k-\frac{B_ks_ks_k^TB_k}{s_k^TB_ks_k}+\frac{y_ky_k^T}{y_k^Ts_k}.
$$

Si multiplicamos por $s_k$, los dos primeros términos se cancelan y queda $y_k$. La condición de curvatura es necesaria para que exista una matriz definida positiva que satisfaga la ecuación secante: $s_k^Ty_k=s_k^TB_{k+1}s_k>0$. Bajo esa condición y $B_k\succ0$, la actualización BFGS también es definida positiva.

Las diapositivas motivan esta fórmula como una actualización de cambio pequeño, sujeta a simetría y ecuación secante. Más concretamente, si se escoge una matriz invertible $W$ con $WW^Ts_k=y_k$, se estudia el problema de minimizar $\|W^{-1}(B-B_k)W^{-T}\|_F$ sobre matrices simétricas $B$ tales que $Bs_k=y_k$. La norma de Frobenius es $\|A\|_F=(\sum_{ij}a_{ij}^2)^{1/2}$. Se trata de un problema auxiliar cuya variable es la matriz $B$, no el vector $x$. Las diapositivas no exigen desarrollar su resolución.

En implementación puede actualizarse la aproximación de la hessiana inversa en lugar de la hessiana. L-BFGS conserva solo un número limitado de pares $(s_k,y_k)$, lo cual reduce la memoria utilizada en problemas de dimensión elevada.

| Método | Dirección o ecuación | Información utilizada |
|---|---|---|
| Gradiente | $d_k=-g_k$ | Gradiente |
| Newton | $H_kd_k=-g_k$ | Gradiente y hessiana exacta |
| BFGS | $B_kd_k=-g_k$ | Gradientes y aproximación de curvatura |

---

## 3. Optimización sin restricciones en MATLAB

*Fuente: `04_Unconst_LinkMatlabTheory.pdf`, pp. 3–36. Se agrupan las diapositivas con pausas y contenidos repetidos.*

Los algoritmos anteriores describen cómo construir los iterados. MATLAB ofrece funciones que implementan diferentes estrategias. Es importante distinguir entre el problema matemático que queremos resolver y el procedimiento que utiliza una función concreta.

### 3.1. `fminbnd`: minimización escalar acotada

Busca un mínimo local de una función continua $f:[a,b]\to\mathbb R$ en un intervalo fijo. Combina búsqueda de sección áurea (reduce el intervalo comparando valores) e interpolación parabólica (ajusta una parábola a evaluaciones de la función para proponer otro punto).

```matlab
fun = @(x) (x-1).^2;
[x,fval,exitflag,output] = fminbnd(fun,-2,3);
```

No utiliza derivadas. Aunque se incluye en el bloque de minimización sin restricciones, el intervalo sí constituye una restricción. No garantiza un mínimo global si hay varios mínimos locales, y en los extremos puede ser necesario evaluar las fronteras explícitamente.

### 3.2. `fminsearch`: Nelder–Mead

Busca un mínimo local de $f:\mathbb R^n\to\mathbb R$ sin derivadas. Su estado es un simplex: la envolvente convexa de $n+1$ puntos afínmente independientes de $\mathbb R^n$ (un segmento si $n=1$, un triángulo si $n=2$).

El algoritmo ordena los vértices según sus valores de $f$ y modifica el simplex mediante reflexiones, expansiones, contracciones o reducciones, intentando desplazarlo hacia regiones con valores menores. No es el método simplex de programación lineal del capítulo 5: ambos comparten un término geométrico, pero resuelven problemas distintos.

```matlab
fun = @(x) (x(1)-1)^2 + 2*(x(2)+1)^2;
[x,fval,exitflag,output] = fminsearch(fun,[0;0]);
```

Es útil cuando no se dispone de derivadas; puede resultar poco eficiente o poco fiable en funciones complicadas y dimensiones grandes. La convergencia global no está garantizada.

### 3.3. `fminunc`: quasi-Newton y trust region

`fminunc` pertenece a Optimization Toolbox. Resuelve problemas de minimización sin restricciones mediante estrategias quasi-Newton o de región de confianza. Según la configuración estudiada en clase, quasi-Newton puede aproximar el gradiente numéricamente si no se proporciona; trust region requiere suministrarlo.

```matlab
opts = optimoptions('fminunc','Algorithm','quasi-newton');
[x,fval,exitflag,output] = fminunc(fun,[0;0],opts);
```

Podemos proporcionar el gradiente analítico escribiendo una función con dos salidas:

```matlab
function [f,g] = objective(x)
    f = (x(1)-1)^2 + 2*(x(2)+1)^2;
    g = [2*(x(1)-1); 4*(x(2)+1)];
end
```

```matlab
opts = optimoptions('fminunc','Algorithm','trust-region', ...
                    'SpecifyObjectiveGradient',true);
[x,fval,exitflag,output] = fminunc(@objective,[0;0],opts);
```

Dar el gradiente evita parte del coste de aproximarlo por diferencias finitas. Las opciones de L-BFGS y los nombres concretos de tolerancias pueden depender de la versión instalada; las notas de clase distinguen `TolFun`, `TolX`, `OptimalityTolerance` y `StepTolerance`.

### 3.4. Cómo comparar solvers

| Función | Problema | Método de las diapositivas |
|---|---|---|
| `fminbnd` | Escalar en intervalo | Sección áurea e interpolación parabólica |
| `fminsearch` | Multivariable sin restricciones | Nelder–Mead |
| `fminunc` | Multivariable sin restricciones | Quasi-Newton / trust region |

`x` es el punto devuelto, `fval` el valor de la función, `exitflag` un código de terminación y `output` una estructura con información del proceso. Siempre que estén disponibles, se inspeccionan `output.iterations`, `output.funcCount` y `output.message`. Una iteración puede requerir múltiples evaluaciones de la función. Para comparar, hay que mantener iguales el objetivo y el punto inicial (cuando corresponda), aproximar las tolerancias y registrar si se proporcionaron derivadas.

**Ejemplo de clase: Rosenbrock.**

$$
f(x,y)=100(y-x^2)^2+(1-x)^2.
$$

Es no negativa y vale cero únicamente en $(1,1)$, por lo que dicho punto es su mínimo global único. Su valle curvo hace que sea útil para comparar métodos. Las diapositivas informan de 31 iteraciones y 32 evaluaciones para trust region con derivadas, 25–46 iteraciones y unas 106 evaluaciones en ejemplos BFGS, y 84 iteraciones y 1096 evaluaciones para un algoritmo genético. Son resultados de ejecuciones concretas, no cotas teóricas ni una comparación controlada. Las 1096 evaluaciones no corresponden a `fminsearch`.

---
## 4. Optimización convexa

*Fuentes: `08_ConvexOpt_261125.pdf`, pp. 4–22, y `09_ConvexOpt_02122026.pdf`, pp. 3–4.*

Hasta ahora hemos estudiado métodos que buscan disminuir una función o encontrar un estacionario. No sabemos, en general, si el resultado es un mínimo global. La convexidad proporciona precisamente una conexión entre propiedades locales y globales.

### 4.1. Conjuntos convexos

**Definición.** Un conjunto $C\subseteq\mathbb R^n$ es convexo si

$$
\forall x,y\in C,\quad\forall\theta\in[0,1],\qquad
\theta x+(1-\theta)y\in C.
$$

Los puntos de la forma $\theta x+(1-\theta)y$ recorren el segmento que une $x$ e $y$. Por tanto, un conjunto es convexo cuando contiene el segmento completo entre cualesquiera dos de sus puntos. Una bola, un semiespacio y un subespacio afín son convexos. Una corona circular no lo es: existen dos puntos cuyos puntos intermedios caen en el hueco.

Una **combinación convexa** de $x_1,\ldots,x_N$ es un vector $\sum_{i=1}^N\theta_i x_i$, con $\theta_i\geq0$ y $\sum_i\theta_i=1$. Por aplicación repetida de la definición, un conjunto convexo contiene todas las combinaciones convexas de sus puntos.

**Operaciones que preservan la convexidad.** La intersección de conjuntos convexos es convexa. También son convexas la imagen y la preimagen de un conjunto convexo mediante una aplicación afín $T:\mathbb R^n\to\mathbb R^q$, $T(x)=Ax+b$. En efecto, $T(\theta x+(1-\theta)y)=\theta T(x)+(1-\theta)T(y)$, lo cual permite trasladar combinaciones convexas de un espacio al otro.

### 4.2. Funciones convexas

**Definición.** Sea $C\subseteq\mathbb R^n$ convexo. Una función $f:C\to\mathbb R$ es convexa si

$$
\forall x,y\in C,\quad\forall\theta\in[0,1],\qquad
f(\theta x+(1-\theta)y)\leq\theta f(x)+(1-\theta)f(y).
$$

La gráfica de $f$ a lo largo de un segmento se encuentra por debajo de la cuerda que une los valores extremos. Una función es cóncava si $-f$ es convexa. Toda función afín es a la vez convexa y cóncava.

Para funciones propias de valor extendido se aplica la definición sobre su dominio efectivo, que debe ser convexo. El epígrafo de una función convexa es convexo: si $(x,t),(y,s)\in\operatorname{epi}f$, entonces

$$
f(\theta x+(1-\theta)y)\leq\theta f(x)+(1-\theta)f(y)\leq\theta t+(1-\theta)s.
$$

También son convexos sus subniveles: si $f(x),f(y)\leq a$, la desigualdad de convexidad implica $f(\theta x+(1-\theta)y)\leq a$.

Para conectar esta definición con los métodos diferenciales anteriores, recordamos dos criterios habituales (complemento matemático breve): sobre un dominio abierto y convexo, una función diferenciable es convexa si y solo si

$$
f(y)\geq f(x)+\nabla f(x)^T(y-x),\qquad\forall x,y\in C.
$$

Si es $C^2$, es convexa si y solo si $H_f(x)\succeq0$ para todo $x\in C$. La condición se refiere a todos los puntos del dominio, no únicamente a un estacionario. Por ejemplo, $\nabla^2\|Ax-b\|_2^2=2A^TA\succeq0$, de modo que mínimos cuadrados es un problema convexo aunque el objetivo no sea lineal.

### 4.3. Construcciones que preservan la convexidad

Las diapositivas destacan las siguientes construcciones. En cada caso interesa distinguir cuáles son las variables de la función resultante.

**Normas.** Una norma $\|\cdot\|$ en $\mathbb R^n$ es convexa por homogeneidad y desigualdad triangular. Su norma dual se define mediante

$$
\|y\|_*:=\sup_{\|x\|\leq1}y^Tx,\qquad y\in\mathbb R^n.
$$

Aquí $y$ es el argumento de la norma dual; para cada $y$ fijo se toma el supremo de la función lineal $x\mapsto y^Tx$ sobre la bola unidad de la norma original. La norma dual también es convexa.

**Función indicadora de un conjunto.** Para $C\subseteq\mathbb R^n$ definimos

$$
I_C(x)=\begin{cases}0,&x\in C,\\+\infty,&x\notin C.\end{cases}
$$

No es la indicadora de probabilidad que toma valores $0$ y $1$. Es una función de valor extendido que permite representar una restricción: minimizar $f+I_C$ equivale a minimizar $f$ sobre $C$. Es convexa si y solo si $C$ es convexo.

**Ínfimo parcial.** Sea $f:\mathbb R^n\times\mathbb R^q\to\mathbb R\cup\{+\infty\}$ convexa conjuntamente en $(x,y)$. Definimos una nueva función

$$
g(x):=\inf_{y\in\mathbb R^q}f(x,y).
$$

Para calcular $g(x)$ mantenemos $x$ fijo y tomamos el ínfimo con respecto a $y$. El resultado es una función de $x$, no de $(x,y)$. Si $g$ no toma el valor $-\infty$, es convexa (posiblemente de valor extendido). Por ejemplo, para $f(x,y)=(x-y)^2+y^2$ en $\mathbb R^2$, el minimizador para cada $x$ fijo es $y=x/2$, y $g(x)=x^2/2$.

Finalmente, el cuadrado de una función convexa no negativa es convexo. Estas propiedades permiten reconocer nuevos objetivos convexos a partir de otros ya conocidos.

### 4.4. Problema de optimización convexa

**Definición (forma estándar).** El problema

$$
\begin{aligned}
\min_{x\in D}\quad &f_0(x)\\
\text{sujeto a}\quad &f_i(x)\leq0,\quad i=1,\ldots,m,\\
&Ax=b
\end{aligned}
$$

es una formulación convexa si $f_0,f_1,\ldots,f_m$ son convexas sobre el dominio común convexo $D$, y las igualdades son afines ($A\in\mathbb R^{p\times n}$, $b\in\mathbb R^p$). El conjunto factible

$$
M=D\cap\bigcap_{i=1}^m S_0(f_i)\cap\{x:Ax=b\}
$$

es convexo por las propiedades anteriores. Así, minimizamos una función convexa sobre un conjunto convexo.

Que una igualdad esté definida por una función convexa no basta: $x^2=1$ tiene conjunto factible $\{-1,1\}$, que no es convexo. Por eso se exigen igualdades afines en la forma estándar. Puede haber formulaciones que no cumplen estas condiciones sintácticas pero admiten una reformulación convexa equivalente.

**Teorema (todo mínimo local es global).** Sea $M$ no vacío y convexo y $f_0:M\to\mathbb R$ convexa. Entonces todo mínimo local de $f_0$ sobre $M$ es global.

*Demostración.* Sea $x^*$ un mínimo local y supongamos que existe $y\in M$ con $f_0(y)<f_0(x^*)$. Para $t\in(0,1)$, definimos $x_t=(1-t)x^*+ty\in M$. Por convexidad,

$$
f_0(x_t)\leq(1-t)f_0(x^*)+tf_0(y)<f_0(x^*).
$$

Pero $\|x_t-x^*\|_2=t\|y-x^*\|_2\to0$ cuando $t\downarrow0$, contradiciendo la optimalidad local. $\square$

Este resultado explica la importancia de la convexidad en optimización. No asegura existencia ni unicidad de soluciones, pero elimina la posibilidad de tener un mínimo local que sea peor que el global. Cuando no hay restricciones y $f$ es convexa y diferenciable, la condición $\nabla f(x^*)=0$ es además suficiente por la desigualdad de primer orden.

---

## 5. Programación lineal

*Fuentes: `08_ConvexOpt_261125.pdf`, pp. 23–30; `09_ConvexOpt_02122026.pdf`, pp. 5–16.*

### 5.1. Formulación general y estándar

**Definición (programa lineal, LP).** Dados $c\in\mathbb R^n$, $G\in\mathbb R^{m\times n}$, $g\in\mathbb R^m$, $A\in\mathbb R^{p\times n}$ y $b\in\mathbb R^p$, un programa lineal general se escribe

$$
\begin{aligned}
\min_{x\in\mathbb R^n}\quad &c^Tx\\
\text{sujeto a}\quad &Gx\leq g,\\
&Ax=b.
\end{aligned}
$$

Un término constante en el objetivo puede eliminarse sin alterar los minimizadores. Como el objetivo y las restricciones son afines, el problema es convexo.

**Forma estándar del simplex.** Se escribe $\min_x c^Tx$ sujeto a $Ax=b$ y $x\geq0$. Para transformar la formulación general, introducimos holguras $s\geq0$ y, para cada variable sin restricción de signo, dos variables no negativas $x^+,x^-$ tales que $x=x^+-x^-$. Resulta

$$
\begin{aligned}
\min_{x^+,x^-,s}\quad &c^Tx^+-c^Tx^-\\
\text{sujeto a}\quad &Gx^+-Gx^-+s=g,\\
&Ax^+-Ax^-=b,\\
&x^+,x^-,s\geq0.
\end{aligned}
$$

La variable del problema transformado es el vector concatenado $(x^+,x^-,s)$. Si una variable original ya está restringida a ser no negativa, no hace falta descomponerla.

### 5.2. Geometría y vértices

**Definición (poliedro y vértice).** Un poliedro es un conjunto definido por un número finito de desigualdades afines (las igualdades pueden escribirse como dos desigualdades). Un vértice, o punto extremo, de un conjunto convexo $M$ es un punto $v\in M$ que no puede escribirse como combinación convexa estricta de dos puntos distintos de $M$. Es decir, si $v=\theta a+(1-\theta)b$ con $a,b\in M$ y $0<\theta<1$, entonces $a=b=v$.

En dos dimensiones un poliedro acotado y con interior no vacío es un polígono convexo. Los conjuntos de nivel de $c^Tx$ son hiperplanos paralelos; desplazar el hiperplano en la dirección de $c$ aumenta el valor del objetivo.

**Ejemplo de clase.** Consideremos

$$
\begin{aligned}
\max_{x,y}\quad &Z(x,y)=3x+2y\\
\text{sujeto a}\quad &x+y\leq4,\quad x\leq3,\quad y\leq3,\\
&x,y\geq0.
\end{aligned}
$$

El conjunto factible es un pentágono. Los vértices y los valores del objetivo son:

| Vértice | Coordenadas | $Z$ |
|---|---|---:|
| A | $(0,0)$ | 0 |
| B | $(3,0)$ | 9 |
| C | $(3,1)$ | 11 |
| D | $(1,3)$ | 9 |
| E | $(0,3)$ | 6 |

Las rectas de nivel $3x+2y=k$ tienen pendiente $-3/2$. Al aumentar $k$ hasta el último contacto con el polígono obtenemos $k=11$ en $(3,1)$. En ese punto están activas $x\leq3$ y $x+y\leq4$.

**Proposición (optimalidad de un vértice en el caso acotado).** Sea $M$ un poliedro no vacío y acotado con vértices $v_1,\ldots,v_N$. Todo punto $x\in M$ se representa como $x=\sum_{i=1}^N\alpha_i v_i$, con $\alpha_i\geq0$ y $\sum_i\alpha_i=1$. Por linealidad,

$$
\min_i c^Tv_i\leq c^Tx=\sum_i\alpha_i c^Tv_i\leq\max_i c^Tv_i.
$$

Como los vértices son factibles, los extremos de esta desigualdad son los valores mínimo y máximo sobre $M$. Por tanto, existe al menos un vértice óptimo. No se afirma que todos los óptimos sean vértices: si maximizamos $x+y$ en el ejemplo anterior, todo el segmento entre $(3,1)$ y $(1,3)$ es óptimo. La afirmación para poliedros acotados no debe trasladarse sin hipótesis a poliedros arbitrarios.

### 5.3. Método simplex

Enumerar todos los vértices puede ser demasiado caro. El método simplex utiliza la representación en forma estándar para desplazarse entre soluciones básicas factibles, buscando mejorar el objetivo.

Sea $Ax=b$, $x\geq0$, con $A\in\mathbb R^{p\times n}$ de rango fila completo. Una **base** es una elección de $p$ columnas linealmente independientes que forman una matriz cuadrada invertible $A_B$. Separando las variables básicas $x_B$ y no básicas $x_N$, se tiene $A_Bx_B+A_Nx_N=b$. Al fijar $x_N=0$ obtenemos $x_B=A_B^{-1}b$. La solución básica es factible si $x_B\geq0$. En forma estándar, las soluciones básicas factibles corresponden a vértices.

Un pivote cambia una variable de la base por una que no estaba en ella. La elección de la variable entrante se realiza según el efecto sobre el objetivo (coste reducido); la de la saliente, según qué variable básica llega primero a cero al aumentar la entrante. Este segundo criterio conserva la factibilidad. Un pivote degenerado puede cambiar la base sin cambiar el punto.

**Ejemplo de clase: primer pivote.** Introducimos las holguras $s_1,s_2,s_3\geq0$ en el LP anterior:

$$
x+y+s_1=4,\qquad x+s_2=3,\qquad y+s_3=3.
$$

El objetivo de maximización se escribe $Z-3x-2y=0$. Inicialmente las variables básicas son las holguras, y las no básicas son $x=y=0$.

| Base | $x$ | $y$ | $s_1$ | $s_2$ | $s_3$ | RHS |
|---|---:|---:|---:|---:|---:|---:|
| $s_1$ | 1 | 1 | 1 | 0 | 0 | 4 |
| $s_2$ | 1 | 0 | 0 | 1 | 0 | 3 |
| $s_3$ | 0 | 1 | 0 | 0 | 1 | 3 |
| $Z$ | -3 | -2 | 0 | 0 | 0 | 0 |

La última columna es el lado derecho de las ecuaciones. Con esta convención de signos, el coeficiente negativo de $x$ en la fila $Z$ indica que aumentar $x$ permite mejorar el objetivo. Elegimos $x$ como entrante. Manteniendo $y=0$, las holguras cumplen $s_1=4-x$, $s_2=3-x$, $s_3=3$. Para preservar la factibilidad podemos aumentar $x$ hasta $\min(4/1,3/1)=3$, momento en que $s_2=0$. Por tanto, $s_2$ sale de la base.

Las operaciones $R_1\gets R_1-R_2$ y $R_Z\gets R_Z+3R_2$ producen:

| Base | $x$ | $y$ | $s_1$ | $s_2$ | $s_3$ | RHS |
|---|---:|---:|---:|---:|---:|---:|
| $s_1$ | 0 | 1 | 1 | -1 | 0 | 1 |
| $x$ | 1 | 0 | 0 | 1 | 0 | 3 |
| $s_3$ | 0 | 1 | 0 | 0 | 1 | 3 |
| $Z$ | 0 | -2 | 0 | 3 | 0 | 9 |

Al fijar las nuevas variables no básicas $y=s_2=0$, obtenemos $(x,y)=(3,0)$ y $Z=9$. Ahora el objetivo es $Z=9+2y-3s_2$; aumentar $y$ mejora el valor. Con $s_2=0$, $s_1=1-y$ y $s_3=3-y$, de modo que $y$ entra y $s_1$ sale al alcanzar $y=1$. Se llega a $(3,1)$. Sustituyendo $y=1-s_1+s_2$ obtenemos $Z=11-2s_1-s_2\leq11$ para todas las soluciones factibles. Hemos alcanzado el óptimo sin enumerar los cinco vértices.

### 5.4. MATLAB para problemas restringidos

`linprog` resuelve programas lineales, y `fmincon` problemas no lineales con restricciones. Ambos pertenecen a Optimization Toolbox. La convención de MATLAB es minimizar.

Para el ejemplo anterior, con variable $z=(x,y)^T$:

```matlab
c = [-3;-2];
A = [1 1; 1 0; 0 1];
b = [4;3;3];
[z,fval,exitflag,output] = linprog(c,A,b,[],[],[0;0],[]);
Zmax = -fval;
```

La sintaxis completa estudiada para restricciones no lineales es

```matlab
x = fmincon(fun,x0,A,b,Aeq,beq,lb,ub,nonlcon);
```

Aquí `nonlcon` devuelve dos vectores `[c,ceq]` correspondientes a $c(x)\leq0$ y $ceq(x)=0$. Los demás argumentos especifican $Ax\leq b$, $Aeq\,x=beq$ y $lb\leq x\leq ub$. `fmincon` busca un mínimo local; la convexidad, cuando se demuestra, proporciona garantías adicionales. Las diapositivas mencionan métodos de punto interior, SQP y otros, pero todavía no desarrollan sus algoritmos.

### 5.5. De programación lineal a dualidad

Podemos demostrar directamente el óptimo del ejemplo sin usar simplex. Si $(x,y)$ es factible, entonces

$$
3x+2y=2(x+y)+x\leq2\cdot4+3=11.
$$

Como $(3,1)$ alcanza esta cota superior, es globalmente óptimo. La cota se obtiene combinando restricciones con coeficientes no negativos. En el siguiente capítulo generalizaremos este procedimiento a problemas de minimización, construyendo cotas inferiores mediante multiplicadores de Lagrange.

---

## 6. Dualidad lagrangiana y condiciones KKT

*Fuentes: `09_ConvexOpt_02122026.pdf`, pp. 16–24, y `13_ConvexOpt_09122026.pdf`, pp. 3–16.*

### 6.1. Lagrangiano

Partimos del problema del capítulo 1, que ahora llamamos **problema primal**:

$$
p^*=\inf_{x\in M}f_0(x),\qquad M=\{x\in D:F(x)\leq0,\ h(x)=0\}.
$$

No suponemos todavía que sea convexo. El objetivo es construir una cota inferior de $p^*$ que no exija conocer de antemano el conjunto de minimizadores.

**Definición (Lagrangiano).** La función lagrangiana es la aplicación

$$
\begin{aligned}
L:D\times\mathbb R^m\times\mathbb R^p&\longrightarrow\mathbb R,\\
(x,\lambda,\nu)&\longmapsto f_0(x)+\sum_{i=1}^m\lambda_i f_i(x)+\sum_{j=1}^p\nu_jh_j(x).
\end{aligned}
$$

Los vectores $\lambda=(\lambda_1,\ldots,\lambda_m)^T$ y $\nu=(\nu_1,\ldots,\nu_p)^T$ se denominan multiplicadores de Lagrange, asociados respectivamente a las desigualdades y a las igualdades. También se llaman variables duales. Cuando construimos cotas inferiores restringimos $\lambda\in\mathbb R^m_+$; $\nu$ no tiene restricción de signo.

¿Por qué esta elección? Para cualquier $x\in M$, tenemos $f_i(x)\leq0$ y $h_j(x)=0$. Si $\lambda_i\geq0$, entonces $\lambda_i f_i(x)\leq0$. De ahí se deduce

$$
L(x,\lambda,\nu)\leq f_0(x)\qquad\forall x\in M,\ \lambda\geq0,\ \nu\in\mathbb R^p.
$$

Todavía no tenemos una cota de $p^*$: la desigualdad depende de $x$. El siguiente paso elimina esa dependencia.

### 6.2. Función dual y problema dual

**Definición (función dual).** Para cada par de multiplicadores $(\lambda,\nu)$ fijo, consideramos la función de la variable primal $x\mapsto L(x,\lambda,\nu)$ y tomamos su ínfimo sobre el dominio común $D$:

$$
\begin{aligned}
g:\mathbb R^m\times\mathbb R^p&\longrightarrow\mathbb R\cup\{-\infty\},\\
(\lambda,\nu)&\longmapsto\inf_{x\in D}L(x,\lambda,\nu).
\end{aligned}
$$

Suponemos $D\neq\varnothing$. El resultado es un número, que puede ser $-\infty$. No es un valor de $x$, ni se trata de minimizar sobre $M$: las restricciones del primal ya se han incorporado a $L$. La función $g$ solo depende de los multiplicadores.

Para cualquier $x\in M$ y $\lambda\geq0$,

$$
g(\lambda,\nu)\leq L(x,\lambda,\nu)\leq f_0(x).
$$

Tomando el ínfimo sobre $x\in M$, concluimos que $g(\lambda,\nu)\leq p^*$. Por tanto, cada par de multiplicadores admisible produce una cota inferior. La función dual es cóncava, aun si el primal no es convexo, porque es el ínfimo puntual de funciones afines de $(\lambda,\nu)$ (una para cada $x\in D$).

**Definición (problema dual lagrangiano).** Buscamos la mejor de estas cotas inferiores:

$$
d^*:=\sup_{\lambda\geq0,\ \nu\in\mathbb R^p}g(\lambda,\nu).
$$

La variable del dual es $(\lambda,\nu)$, no $x$. El conjunto dual factible de valores finitos es $\{(\lambda,\nu):\lambda\geq0,\ g(\lambda,\nu)>-\infty\}$. El dual es una maximización cóncava sobre un conjunto convexo, incluso si el primal no es convexo.

### 6.3. Dualidad débil y fuerte

**Teorema (dualidad débil).** Para el problema primal y su dual se cumple $d^*\leq p^*$, independientemente de la convexidad. Se deduce tomando el supremo de $g(\lambda,\nu)\leq p^*$ sobre los multiplicadores admisibles.

Si los valores son finitos, para cualquier $x$ primal factible y $(\lambda,\nu)$ dual factible tenemos

$$
\underbrace{g(\lambda,\nu)}_{\text{cota inferior}}\leq d^*\leq p^*\leq\underbrace{f_0(x)}_{\text{cota superior}}.
$$

La diferencia $p^*-d^*$ es la **brecha de dualidad óptima**. La diferencia calculable $f_0(x)-g(\lambda,\nu)$ es una cota superior del error en valor objetivo $f_0(x)-p^*$. Si la primera y última cantidades de la cadena coinciden, tenemos un certificado de optimalidad global.

**Definición (dualidad fuerte).** Hay dualidad fuerte cuando $d^*=p^*$. Esto no se deduce únicamente de la dualidad débil ni de la convexidad sin hipótesis adicionales.

**Teorema (condición de Slater).** Consideremos un problema convexo en forma estándar con igualdades $Ax=b$. Si existe $\bar x\in\operatorname{relint}D$ tal que

$$
f_i(\bar x)<0\quad(i=1,\ldots,m),\qquad A\bar x=b,
$$

entonces hay dualidad fuerte. Si $p^*$ es finito, el óptimo dual se alcanza. El interior relativo $\operatorname{relint}D$ es el interior de $D$ respecto a su envolvente afín (el menor espacio afín que contiene $D$). Por ejemplo, un segmento en $\mathbb R^2$ tiene interior ordinario vacío, pero sus puntos no extremos pertenecen al interior relativo.

Slater exige la existencia de un punto estrictamente factible, no que el óptimo sea estrictamente factible. Es suficiente, no necesaria: puede haber dualidad fuerte sin que Slater se cumpla.

### 6.4. Caracterización max–min y punto de silla

Para simplificar, consideremos solo desigualdades. Si fijamos $x\in D$, podemos calcular el supremo de $L(x,\lambda)$ con respecto a $\lambda\geq0$:

$$
\sup_{\lambda\geq0}L(x,\lambda)=\begin{cases}
f_0(x),&x\in M,\\
+\infty,&x\notin M.
\end{cases}
$$

Si $x$ es factible, todos los términos $\lambda_i f_i(x)$ son no positivos y el supremo se alcanza con $\lambda=0$. Si no es factible, alguna $f_i(x)>0$; basta hacer $\lambda_i\to+\infty$ para que el Lagrangiano tienda a $+\infty$.

Al tomar el ínfimo de esta expresión en $x\in D$ recuperamos el primal. Si intercambiamos el orden de las operaciones, obtenemos el dual:

$$
\underbrace{\sup_{\lambda\geq0}\inf_{x\in D}L(x,\lambda)}_{d^*}\leq
\underbrace{\inf_{x\in D}\sup_{\lambda\geq0}L(x,\lambda)}_{p^*}.
$$

Si ambos óptimos se alcanzan y hay dualidad fuerte con valor finito, $(x^*,\lambda^*)$ es un **punto de silla** del Lagrangiano:

$$
L(x^*,\lambda)\leq L(x^*,\lambda^*)\leq L(x,\lambda^*)
$$

para todo $x\in D$ y $\lambda\geq0$. Con los multiplicadores óptimos fijos, $x^*$ minimiza $L$; con $x^*$ fijo, $\lambda^*$ maximiza $L$. No se busca minimizar simultáneamente con respecto a ambas variables.

### 6.5. Condiciones de Karush–Kuhn–Tucker (KKT)

Supongamos ahora que las funciones del primal son diferenciables y que el punto considerado pertenece al interior de su dominio común $D$. Si existen soluciones primal y dual óptimas con brecha cero, entonces

$$
g(\lambda^*,\nu^*)=L(x^*,\lambda^*,\nu^*)=f_0(x^*).
$$

La primera igualdad implica que $x^*$ minimiza $L(\cdot,\lambda^*,\nu^*)$ y, por tanto, su gradiente respecto a $x$ se anula. La segunda implica que $\sum_i\lambda_i^* f_i(x^*)=0$, ya que las igualdades primales se cumplen. Cada sumando es no positivo; por consiguiente, cada uno debe ser cero. Junto con las restricciones primales y duales obtenemos las cuatro condiciones KKT.

**Definición (sistema KKT).** Un triple $(x^*,\lambda^*,\nu^*)$ satisface KKT si cumple simultáneamente:

1. Factibilidad primal: $x^*\in D$, $f_i(x^*)\leq0$, $h_j(x^*)=0$ para todo $i,j$.
2. Factibilidad dual: $\lambda_i^*\geq0$ para todo $i$ (los $\nu_j^*$ son libres).
3. Estacionariedad primal:

   $$
   \nabla_x L(x^*,\lambda^*,\nu^*)=\nabla f_0(x^*)+\sum_{i=1}^m\lambda_i^*\nabla f_i(x^*)+\sum_{j=1}^p\nu_j^*\nabla h_j(x^*)=0\in\mathbb R^n.
   $$

4. Holgura complementaria: $\lambda_i^*f_i(x^*)=0$ para cada $i$.

La holgura complementaria permite estudiar las restricciones por casos:

- Si $f_i(x^*)<0$ (inactiva), necesariamente $\lambda_i^*=0$.
- Si $\lambda_i^*>0$, necesariamente $f_i(x^*)=0$ (activa).
- Si $f_i(x^*)=0$, el multiplicador puede ser positivo o cero.

El último punto es importante: una restricción activa no tiene por qué poseer un multiplicador estrictamente positivo.

**Cuándo caracterizan un óptimo.** Bajo las hipótesis de diferenciabilidad y dominio interior utilizadas en clase:

| Problema | Papel de KKT |
|---|---|
| Convexo con Slater | Necesarias (existen multiplicadores adecuados) y suficientes para optimalidad global |
| Convexo sin Slater | Suficientes, pero podrían no ser necesarias |
| No convexo | Necesarias en mínimos locales bajo cualificaciones adecuadas de las restricciones; no suficientes en general |

En el caso convexo, la suficiencia se comprende porque, con $\lambda^*\geq0$, $L(\cdot,\lambda^*,\nu^*)$ es convexa (las igualdades son afines). La estacionariedad implica que $x^*$ la minimiza globalmente; la factibilidad y la holgura complementaria dan $g(\lambda^*,\nu^*)=f_0(x^*)$, certificando el óptimo. En problemas no convexos, la estacionariedad puede identificar puntos que no son mínimos. Las diapositivas no desarrollan todavía una teoría general de cualificaciones ni condiciones de segundo orden restringidas.

### 6.6. Ejemplo completo de clase: minimizar $x^2$ en $[1,2]$

Escribimos el primal como $\min_x x^2$ sujeto a $1-x\leq0$ y $x-2\leq0$. Es convexo y $\bar x=3/2$ cumple Slater. Construimos

$$
L(x,\lambda_1,\lambda_2)=x^2+\lambda_1(1-x)+\lambda_2(x-2).
$$

Las incógnitas del sistema KKT son $x\in\mathbb R$ y $\lambda_1,\lambda_2\geq0$:

$$
\begin{cases}
1\leq x\leq2,\\
\lambda_1,\lambda_2\geq0,\\
2x-\lambda_1+\lambda_2=0,\\
\lambda_1(1-x)=0,\\
\lambda_2(x-2)=0.
\end{cases}
$$

Analizamos los tres casos posibles:

| Caso | Holgura complementaria | Estacionariedad y conclusión |
|---|---|---|
| $x=1$ | $\lambda_2=0$ | $\lambda_1=2$, admisible |
| $1<x<2$ | $\lambda_1=\lambda_2=0$ | $2x=0$, imposible |
| $x=2$ | $\lambda_1=0$ | $\lambda_2=-4$, inadmisible |

Luego $x^*=1$, $\lambda_1^*=2$, $\lambda_2^*=0$. Por convexidad, este triple certifica optimalidad global.

También podemos calcular explícitamente la función dual. Para multiplicadores fijos, minimizamos $L$ sobre $D=\mathbb R$, no sobre $[1,2]$. Como es una parábola de coeficiente cuadrático positivo, su minimizador se obtiene con $\partial_x L=0$:

$$
x(\lambda_1,\lambda_2)=\frac{\lambda_1-\lambda_2}{2}.
$$

Sustituyendo este valor en $L$ obtenemos

$$
g(\lambda_1,\lambda_2)=\lambda_1-2\lambda_2-\frac{(\lambda_1-\lambda_2)^2}{4}.
$$

En $(\lambda_1^*,\lambda_2^*)=(2,0)$ resulta $g(2,0)=1=f_0(1)$. La cadena de dualidad obliga a que $d^*=p^*=1$.

### 6.7. Qué falta en el temario

La última clase del material disponible presenta KKT como puente entre la formulación y los algoritmos para problemas restringidos. Anuncia que la siguiente clase perturbará la holgura complementaria para introducir métodos de punto interior y utilizará CVX en MATLAB. No se desarrolla aquí ese contenido porque todavía no aparece explicado en las fuentes disponibles. No hay que confundir los problemas que aparecen anunciados en el índice general del curso con los temas ya impartidos.

---

## 7. Prácticas y entregas

Esta sección reúne las aplicaciones de la teoría. Los enunciados son una guía para estudiar y preparar las entregas; no se presentan resultados de ejecución MATLAB que no hayan sido obtenidos realmente. Se separan de los capítulos teóricos para no interrumpir su progresión.

### 7.1. Prácticas de optimización sin restricciones

*Fuente: `05_PracticalExercises18112026.pdf`; scripts de apoyo: `06_unconstrained_optimization_starter_18112026.m` y `07_unconstrained_optimization_completed_ex1and2.m`.*

**Ejercicio 1.** Para $f(x)=10-5e^{-(x-0.5)^2}+x^2$, representar la función en $[-2,2]$, obtener su mínimo sobre el intervalo con `fminbnd` y comparar con `fminsearch` y `fminunc` desde $x_0=-2$. El primer solver está restringido al intervalo; los otros dos no. Comparar valores finales, iteraciones, evaluaciones y mensajes de parada. La coincidencia de tres resultados no constituye por sí misma una demostración de optimalidad global.

**Ejercicio 2.** Encontrar y clasificar los puntos estacionarios de

$$
f(x,y)=x^3+y^3+3x^2-3y^2-8.
$$

El gradiente y la hessiana son

$$
\nabla f(x,y)=\begin{pmatrix}3x(x+2)\\3y(y-2)\end{pmatrix},\qquad H_f(x,y)=\begin{pmatrix}6x+6&0\\0&6y-6\end{pmatrix}.
$$

| Punto | Autovalores de $H_f$ | Clasificación |
|---|---|---|
| $(0,0)$ | $6,-6$ | Silla |
| $(0,2)$ | $6,6$ | Mínimo local estricto |
| $(-2,0)$ | $-6,-6$ | Máximo local estricto |
| $(-2,2)$ | $-6,6$ | Silla |

No hay mínimo global porque $f(x,0)\to-\infty$ cuando $x\to-\infty$. Las gráficas de superficie y contorno ilustran el comportamiento, pero la clasificación se justifica con la hessiana.

**Ejercicio 3.** Minimizar $f(x,y)=(x-a)^2+(y-b)^2+P\cos(x)\sin(y)$, con $a=b=P=10$, usando `fminunc` desde $(20,50)$ y al menos otros dos puntos iniciales. Estudiar la clasificación mediante la hessiana y comparar si diferentes inicializaciones conducen a distintos mínimos.

### 7.2. Delivery 1: implementación de Newton

*Fuente: `11_Delivery 1.pdf`, pp. 1–5.*

El objetivo es implementar los métodos del apartado 2.8, no limitarse a llamar a un solver. El caso escalar requiere las funciones `Newton` y `CALCfun`, con la interfaz indicada en el enunciado.

**Tarea 1.** Para $f(x)=(x-1)^2+0.1(x-1)^4$, se utiliza $F(x)=2(x-1)+0.4(x-1)^3$ y $F'(x)=2+1.2(x-1)^2$. El mínimo exacto es $1$. Ejecutar desde $x_0=1.5$ y $x_0=4$, con 50 iteraciones máximas y tolerancias $10^{-8}$ para el paso y residuo. Guardar la sucesión de iterados y representar $|x_{k+1}-x_k|$. Controlar denominadores demasiado pequeños y valores no finitos.

**Tarea 2.** Para

$$
f(x,y)=(x-1)^2+2(y+1)^2+0.1(x-1)^4+0.1(y+1)^4,
$$

el mínimo exacto es $(1,-1)$, con valor $0$. El gradiente y la hessiana se obtienen derivando cada sumando; esta última es diagonal con entradas $2+1.2(x-1)^2$ y $4+1.2(y+1)^2$. Implementar Newton vectorial mediante `d = -H\g`, desde $(1.5,-0.5)$ y $(4,2)$. Usar 50 iteraciones máximas y tolerancias $10^{-8}$ en norma de gradiente o paso. Representar la norma del gradiente en escala vertical logarítmica.

**Desafío opcional 1.** Newton amortiguado para $f(x)=e^x-x$, desde $x_0=-3$, con Armijo ($\alpha=0.25$, $\beta=0.5$). Registrar pasos aceptados y error de valor objetivo, cuyo mínimo exacto es $1$. Comparar con el comportamiento del paso completo.

**Desafío opcional 2.** Newton protegido para Rosenbrock desde $(-1,0)$. Comprobar el criterio de parada antes del test de dirección; si el sistema falla, el paso no es finito o no es de descenso, utilizar $-g_k$. Buscar el paso mediante Armijo con un máximo de 30 intentos, tolerancia de gradiente $10^{-6}$ y máximo de 1000 iteraciones. Comparar con `fminsearch`. El enunciado permite elegir un único desafío para obtener la puntuación adicional.

### 7.3. Ejemplos de programación lineal

*Fuente: `10_LPExampleStatements.pdf`.*

**LP bidimensional.** Maximizar $5x_1+4x_2$ sujeto a $x_1+x_2\leq5$, $10x_1+6x_2\leq45$ y $x_1,x_2\geq0$. Los vértices son $(0,0)$, $(4.5,0)$, $(3.75,1.25)$ y $(0,5)$. Evaluando el objetivo obtenemos respectivamente $0$, $22.5$, $23.75$ y $20$. El óptimo es $(3.75,1.25)$. Debe verificarse con `linprog` y representarse la región factible.

**Transporte.** Hay tres depósitos y cinco destinos, con costes unitarios $c_{ij}$. Sea $x_{ij}\geq0$ la cantidad transportada del depósito $i$ al destino $j$. El programa lineal es

$$
\begin{aligned}
\min_{(x_{ij})}\quad &\sum_{i=1}^3\sum_{j=1}^5c_{ij}x_{ij}\\
\text{sujeto a}\quad &\sum_{j=1}^5x_{ij}\leq a_i,\quad i=1,2,3,\\
&\sum_{i=1}^3x_{ij}=b_j,\quad j=1,\ldots,5,\\
&x_{ij}\geq0.
\end{aligned}
$$

Los datos del enunciado son $a=(600,50,100)^T$, $b=(30,50,40,30,40)^T$ y

$$
C=\begin{pmatrix}3&5&4&7&8\\8&7&9&1&2\\3&1&2&6&5\end{pmatrix}.
$$

Para `linprog` se organizan las 15 variables en un vector (por ejemplo, columna a columna mediante `X(:)` en MATLAB); los coeficientes del objetivo y las matrices de restricciones deben respetar ese mismo orden. Las disponibilidades son cotas superiores, no cantidades que sea obligatorio transportar.

### 7.4. Delivery 2: modelización, optimización restringida y dualidad

*Fuente: `12_Statement1204.pdf`, pp. 1–5; indicaciones complementarias en `13_delivery 2 indications.txt`.*

Se exige formular y caracterizar cada problema, justificar el algoritmo, aportar código y verificar los resultados. Se debe resolver al menos un ejercicio con CVX y comparar con la función correspondiente de MATLAB. Las indicaciones de la profesora insisten en identificar qué restricciones realmente limitan la solución, en lugar de tratar todos los datos como necesariamente vinculantes.

**Ejercicio 1: taller artesanal.** Sean $x_1$ y $x_2$ las cantidades de cerámica y cobre. El objetivo es maximizar $200x_1+600x_2$, sujeto a $x_1+x_2\leq80$, $x_1-x_2\leq30$ y las condiciones de disponibilidad descritas en el enunciado, además de no negatividad. La frase de las 160 horas se refiere literalmente a la cerámica; no establece de forma inequívoca un límite de horas conjunto. Hay que declarar la interpretación adoptada y, si las cantidades representan objetos indivisibles, distinguir el modelo entero de la relajación continua. No se introduce aquí una restricción de horas totales que no figure expresamente en el enunciado.

**Ejercicio 2: impuesto inflacionario.** Para $I(x)=xM_0e^{-\alpha x}$, $\alpha=0.2$ y $M_0>0$ fijado, se busca maximizar respecto a la tasa $x$. La derivada es $I'(x)=M_0e^{-\alpha x}(1-\alpha x)$, de modo que el candidato es $x^*=1/\alpha=5$. La derivada cambia de positiva a negativa allí. Si $M_0=0$, el objetivo es idénticamente nulo y no hay un óptimo único. El intervalo de 0 a 100 euros del enunciado corresponde a $M_0$, no a un intervalo de inflación expresado en las mismas unidades. Reutilizar Newton escalar sobre $F=I'$ y comparar con `fminbnd` aplicado a $-I$ sobre un intervalo de tasas justificado.

**Ejercicio 3: reparto de agua.** Sean $x_j\geq0$ las cantidades de agua y $p_j=P_j(x_j)$ las producciones. La disponibilidad es $W=Q-R$. El objetivo de maximización es el beneficio total, ingresos menos costes:

$$
B(p)=\sum_{j=1}^3\big[c_j(p_j)p_j-C_j(p_j)\big].
$$

Los datos son

| $j$ | $P_j(x_j)$ | Coste $C_j(p_j)$ | Precio $c_j(p_j)$ |
|---|---|---|---|
| 1 | $0.4x_1^{0.9}$ | $3p_1^{1.3}$ | $12-p_1$ |
| 2 | $0.5x_2^{0.8}$ | $5p_2^{1.2}$ | $20-1.5p_2$ |
| 3 | $0.6x_3^{0.7}$ | $6p_3^{1.15}$ | $28-2.5p_3$ |

El modelo puede formularse usando seis variables $(x,p)$, con $p_j=P_j(x_j)$ y $\sum_jx_j\leq W$, o eliminando las producciones por sustitución. El beneficio en función de $p$ es cóncavo en el ortante no negativo; no se debe deducir automáticamente que el beneficio compuesto en función de $x$ sea cóncavo en todo su dominio. La composición con funciones cóncavas exige condiciones adicionales. Una formulación no lineal puede resolverse con `fmincon` y verificarse mediante KKT.

Para la parte lagrangiana que pide el enunciado, se supone provisionalmente que todas las variables son positivas y la disponibilidad está activa. Usando minimización de $-B$, definimos las cuatro igualdades $h_j(x,p)=p_j-P_j(x_j)=0$ y $h_4(x,p)=\sum_jx_j-W=0$. El Lagrangiano es

$$
L(x,p,\nu,\lambda)=-B(p)+\sum_{j=1}^3\nu_j[p_j-P_j(x_j)]+\lambda\left(\sum_jx_j-W\right).
$$

El vector de incógnitas es $z=(x,p,\nu,\lambda)\in\mathbb R^{10}$. Debe resolverse el sistema $F(z)=\nabla_zL(z)=0$ mediante una adaptación de Newton para sistemas de la Delivery 1. La matriz jacobiana del sistema es $J_F(z)=\nabla_z^2L(z)$. En este caso se busca un cero de un sistema, no un mínimo de $L$ con respecto a todas las variables: el sistema incluye multiplicadores y su jacobiano puede ser indefinido. Si se usa amortiguación, debe justificarse con un criterio apropiado para el residuo del sistema, no con la disminución de $L$.

La condición de igualdad para el agua es provisional. Hay que verificar la factibilidad de la solución para el problema original, el signo $\lambda\geq0$ y la condición $\lambda(\sum_j x_j-W)=0$. Si la disponibilidad queda inactiva, se impone $\lambda=0$ y no $\sum_j x_j=W$. El enunciado pide estudiar valores de $W$ por debajo y por encima de 38.2 y analizar el beneficio y el multiplicador de disponibilidad. Con la convención adoptada, el multiplicador representa el beneficio marginal de aumentar el recurso, cuando la interpretación de sensibilidad es válida.

Finalmente, se pide comparar con A* tras discretizar el recurso, no implementar A*. Si $M=W/\Delta w$ unidades indivisibles se distribuyen por completo entre tres empresas, el número de asignaciones finales es

$$
\#\{(a_1,a_2,a_3)\in\mathbb Z_{\geq0}^3:a_1+a_2+a_3=M\}=\binom{M+2}{2}.
$$

Para $W=30$ y $\Delta w=1,0.1,0.01$, resultan $496$, $45\,451$ y $4\,504\,501$ asignaciones, respectivamente. Son los estados finales con consumo exacto, como especifica la pista del enunciado; si permitimos consumo parcial, cambia la cuenta. Esta comparación ilustra cómo aumenta el espacio de búsqueda al reducir el paso de discretización. El grafo, pesos y heurística admisible deben formularse como parte de la entrega.

---

## Fuentes

- `01_Motivation_30092026.pdf`: objetivos y bibliografía del curso.
- `02_1stand2ndClass.pdf`: formulación, equivalencia, ejemplos de LS y LP.
- `03_OPTIMIZATION_Unconstrained_nopausesWithExample.pdf`: métodos iterativos, descenso, búsqueda lineal, región de confianza, gradiente, Newton y quasi-Newton.
- `04_Unconst_LinkMatlabTheory.pdf`: correspondencia entre teoría y funciones MATLAB.
- `05_PracticalExercises18112026.pdf` y scripts `06_...m`, `07_...m`: prácticas sin restricciones.
- `08_ConvexOpt_261125.pdf`: convexidad, reformulaciones, LP y funciones MATLAB restringidas.
- `09_ConvexOpt_02122026.pdf`: mínimo local/global, geometría de LP, simplex y dualidad.
- `10_LPExampleStatements.pdf`: ejercicios de programación lineal.
- `11_Delivery 1.pdf`: Newton escalar y vectorial, desafíos opcionales.
- `12_Statement1204.pdf` y `13_delivery 2 indications.txt`: Delivery 2.
- `13_ConvexOpt_09122026.pdf`: dualidad fuerte, Slater, condiciones KKT y ejemplo.

Bibliografía recomendada por la asignatura: Boyd y Vandenberghe, *Convex Optimization*; Hansson y Andersen, *Optimization for Learning and Control*; Nocedal y Wright, *Numerical Optimization* (temas de programación cuadrática y SQP).
