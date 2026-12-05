# Optimización determinista

**Master's Degree in Modelling for Science and Engineering — UAB, 2026–2027**  
Apuntes integrados a partir de las diapositivas de Judit Chamorro Servent.

## Índice

1. [Formulación de problemas de optimización](#1-formulación-de-problemas-de-optimización)
2. [Convexidad y condiciones de optimalidad](#2-convexidad-y-condiciones-de-optimalidad)
3. [Mínimos cuadrados y programación lineal](#3-mínimos-cuadrados-y-programación-lineal)
4. [Métodos iterativos y búsqueda de paso](#4-métodos-iterativos-y-búsqueda-de-paso)
5. [Métodos de optimización sin restricciones](#5-métodos-de-optimización-sin-restricciones)
6. [Dualidad lagrangiana](#6-dualidad-lagrangiana)
7. [Conexión con MATLAB](#7-conexión-con-matlab)
8. [Síntesis y ejercicios de referencia](#8-síntesis-y-ejercicios-de-referencia)
9. [Fuentes y alcance](#9-fuentes-y-alcance)

**Objetivo.** Identificar, formular y resolver problemas de optimización, prestando especial atención a los problemas convexos. La distinción fundamental no es entre problemas lineales y no lineales, sino entre convexos y no convexos.

**Notación.** Usaremos $x_k$ para el iterado, $x^*$ para una solución óptima, $g_k=\nabla f(x_k)$ y $H_k=\nabla^2f(x_k)$. Las referencias indican las páginas físicas de cada PDF. Los recuadros señalados como *Complemento* son desarrollos matemáticos añadidos a las diapositivas para facilitar el estudio.

---

## 1. Formulación de problemas de optimización

*Fuentes: 1stand2ndClass, pp. 3–22; ConvexOpt_261125, pp. 8–17.*

### 1.1. Problema general y forma estándar

Un problema de minimización consiste en elegir una variable de decisión $x\in\mathbb R^n$ que minimice una función objetivo o de coste (*objective function*) $f_0$ dentro de un conjunto factible (*feasible set*) $M$:

$$\min_{x\in M} f_0(x).$$

La forma estándar general es

$$
\boxed{\begin{aligned}
\min_x\quad &f_0(x)\\
\text{s.a.}\quad &f_i(x)\leq 0,\qquad i=1,\ldots,m,\\
&h_j(x)=0,\qquad j=1,\ldots,p.
\end{aligned}}
$$

Las restricciones pueden ser de igualdad, desigualdad o ambas. Si $m=p=0$, el problema no tiene restricciones explícitas. Las restricciones $f_i(x)\leq b_i$ se llevan a la forma estándar restando $b_i$; una desigualdad de tipo $\geq$ se multiplica por $-1$. Maximizar $f$ equivale a minimizar $-f$.

La optimización puede ser discreta (las elecciones pertenecen a un conjunto discreto, habitualmente finito en las aplicaciones) o continua. Un problema lineal tiene objetivo y restricciones afines; uno no lineal incluye alguna función no afín. La linealidad es un caso particular de convexidad, no un requisito general de ella.

### 1.2. Dominio efectivo y factibilidad

La recta real extendida es $\overline{\mathbb R}=\mathbb R\cup\{-\infty,+\infty\}$. Para una función $f:X\to\overline{\mathbb R}$ se define

$$\operatorname{dom} f=\{x\in X:f(x)<+\infty\}.$$

Una función es propia (*proper*) si su dominio efectivo no es vacío y nunca vale $-\infty$. El dominio común del problema y el conjunto factible son

$$D=\bigcap_{i=0}^m\operatorname{dom} f_i\ \cap\ \bigcap_{j=1}^p\operatorname{dom}h_j,$$

$$M=\{x\in D:f_i(x)\leq0\ \forall i,\ h_j(x)=0\ \forall j\}.$$

El problema es factible si $M\neq\varnothing$. En general $M\subseteq D\subseteq\mathbb R^n$. El valor $+\infty$ permite representar puntos excluidos mediante la función objetivo.

### 1.3. Subniveles y epígrafo

El conjunto de subnivel (*sublevel set*) de altura $\alpha$ y el epígrafo (*epigraph*) son, respectivamente,

$$S_\alpha(f)=\{x:f(x)\leq\alpha\},\qquad \operatorname{epi}f=\{(x,t)\in X\times\mathbb R:f(x)\leq t\}.$$

El subnivel contiene los puntos cuyo coste no supera un umbral; el epígrafo contiene los puntos por encima de la gráfica, incluyendo la propia gráfica. En la figura de la p. 4 de 1stand2ndClass, el subnivel dibujado consta de dos intervalos separados: un subnivel no tiene por qué ser convexo.

### 1.4. Valor óptimo, solución y optimalidad local

$$p^*=\inf_{x\in M} f_0(x),\qquad X_{\mathrm{opt}}=\operatorname*{argmin}_{x\in M} f_0(x).$$

Un minimizador global $x^*$ satisface $f_0(x^*)\leq f_0(x)$ para todo $x\in M$. Es local si existe $\varepsilon>0$ tal que la desigualdad se cumple para todo $x\in M\cap B_\varepsilon(x^*)$.

| Situación | Consecuencia |
|---|---|
| Problema infactible | $M=\varnothing$, $p^*=+\infty$ por convenio |
| No acotado inferiormente | $p^*=-\infty$ |
| Ínfimo finito no alcanzado | No hay minimizador |
| Óptimo alcanzado (solvable) | Existe $x^*\in M$ con $f_0(x^*)=p^*$ |

*Complemento (ejemplos).* $f(x)=e^x$ en $\mathbb R$ tiene ínfimo $0$ no alcanzado. $f(x)=x$ en $\mathbb R$ no está acotada inferiormente. Ser factible y tener un ínfimo finito no garantiza que exista un mínimo.

### 1.5. Restricciones activas, inactivas y redundantes

En un punto factible $x$, la restricción $f_i(x)\leq0$ es **activa** si $f_i(x)=0$, e **inactiva** si $f_i(x)<0$. Las igualdades están activas en todos los puntos factibles. Una restricción es **redundante** si su eliminación no modifica $M$; no es lo mismo que ser inactiva en un punto concreto.

### 1.6. Problemas equivalentes

Dos problemas son equivalentes cuando las soluciones de uno se pueden recuperar a partir de las del otro y viceversa. No tienen necesariamente el mismo valor óptimo.

**Transformación del objetivo.** Una transformación estrictamente creciente conserva los minimizadores. Ejemplo: minimizar $\|Ax-b\|_2$ equivale a minimizar $\|Ax-b\|_2^2$.

**Variables de holgura (slack variables).**

$$f_i(x)\leq0\iff \exists s_i\geq0:\ f_i(x)+s_i=0.$$

La variable $s_i$ mide la holgura respecto al límite. Si $f_i$ es no lineal, convertir una desigualdad convexa en igualdad puede destruir la forma convexa estándar.

**Reformulación mediante el epígrafo.**

$$\min_{x\in M}f_0(x)\quad\longleftrightarrow\quad\begin{aligned}\min_{x,t}\ &t\\\text{s.a.}\ &f_0(x)\leq t,\quad x\in M.\end{aligned}$$

*Demostración.* Si $x^*$ minimiza el original, $(x^*,f_0(x^*))$ es factible para el nuevo problema y ningún $t$ menor puede ser factible. Recíprocamente, en un óptimo $(x^*,t^*)$ necesariamente $t^*=f_0(x^*)$, pues si la desigualdad fuera estricta se podría disminuir $t^*$. Por tanto $x^*$ minimiza el problema original. La reformulación conserva convexidad y tiene objetivo lineal.

---

## 2. Convexidad y condiciones de optimalidad

*Fuentes: ConvexOpt_261125, pp. 4–7, 18–22; ConvexOpt_02122026, pp. 3–4; Delivery 1, pp. 1–3; PracticalExercises18112026, p. 1.*

### 2.1. Conjuntos y funciones convexas

Un conjunto $C\subseteq\mathbb R^n$ es convexo si

$$\forall x,y\in C,\quad\forall\theta\in[0,1],\quad \theta x+(1-\theta)y\in C.$$

Esto significa que el segmento entre dos puntos del conjunto queda contenido en él. Una función $f$ con dominio convexo es convexa si

$$\boxed{f(\theta x+(1-\theta)y)\leq\theta f(x)+(1-\theta)f(y).}$$

Si la desigualdad es estricta para $x\neq y$ y $0<\theta<1$, es estrictamente convexa. Una función afín $f(x)=Ax+b$ satisface la igualdad; si es escalar, es simultáneamente convexa y cóncava.

### 2.2. Operaciones que preservan convexidad

La intersección de conjuntos convexos y las imágenes y preimágenes mediante aplicaciones afines son convexas. Los subniveles de una función convexa son convexos: si $f(x),f(y)\leq\alpha$, entonces $f(\theta x+(1-\theta)y)\leq\alpha$.

Las diapositivas también destacan las siguientes construcciones:

- El cuadrado de una función convexa no negativa es convexo.
- Toda norma es convexa, al igual que su norma dual $\|y\|_*=\sup_{\|x\|\leq1}y^Tx$.
- El ínfimo parcial $g(x)=\inf_y f(x,y)$ de una función conjuntamente convexa preserva convexidad si no toma $-\infty$.
- La función indicadora convexa $I_C(x)=0$ si $x\in C$ y $+\infty$ en caso contrario es convexa si y solo si $C$ lo es.

*Complemento.* El epígrafo de una función es convexo si y solo si la función es convexa (con la definición usual de función convexa extendida). Una suma de funciones convexas con coeficientes no negativos también es convexa.

### 2.3. Problema convexo en forma estándar

$$\boxed{\begin{aligned}\min_x\quad &f_0(x)\\\text{s.a.}\quad &f_i(x)\leq0,\quad i=1,\ldots,m,\\&Ax=b.\end{aligned}}$$

Las funciones $f_0,f_1,\ldots,f_m$ deben ser convexas y las igualdades afines. El conjunto factible es convexo por ser la intersección del dominio común, los subniveles $S_0(f_i)$ y el conjunto afín $\{x:Ax=b\}$.

La forma estándar es suficiente para reconocer un problema convexo. Una igualdad no afín podría describir excepcionalmente un conjunto convexo, pero no cumple el requisito sintáctico de esa forma estándar.

### 2.4. Teorema: todo mínimo local es global

**Teorema.** Sean $M$ convexo no vacío y $f:M\to\mathbb R$ convexa. Todo mínimo local de $f$ en $M$ es global.

*Demostración.* Supongamos que $x^*$ es mínimo local, pero existe $\bar x\in M$ con $f(\bar x)<f(x^*)$. Sea $x_t=(1-t)x^*+t\bar x$, con $0<t<1$. Por convexidad de $M$, $x_t\in M$, y por convexidad de $f$,

$$f(x_t)\leq (1-t)f(x^*)+tf(\bar x)<f(x^*).$$

Sin embargo, $\|x_t-x^*\|=t\|\bar x-x^*\|\to0$ cuando $t\to0^+$. Esto contradice que $x^*$ sea un mínimo local. $\square$

*Complemento.* Si $f$ es estrictamente convexa, no puede haber dos minimizadores distintos: el punto medio tendría un valor estrictamente inferior al mínimo. Esto garantiza unicidad **si existe** solución, no su existencia.

### 2.5. Gradiente, hessiana y clasificación de puntos críticos

Para una función diferenciable sin restricciones y un mínimo local interior se cumple la condición necesaria de primer orden

$$\nabla f(x^*)=0,\qquad \nabla f(x)=\left(\frac{\partial f}{\partial x_1},\ldots,\frac{\partial f}{\partial x_n}\right)^T.$$

La hessiana, para $f\in C^2$, es la matriz simétrica

$$H_f(x)=\nabla^2f(x)=\left(\frac{\partial^2f}{\partial x_i\partial x_j}\right)_{ij}.$$

En un punto estacionario:

| Hessiana | Clasificación |
|---|---|
| Definida positiva ($H\succ0$) | Mínimo local estricto |
| Definida negativa ($H\prec0$) | Máximo local estricto |
| Indefinida | Punto de silla |
| Semidefinida singular | Criterio no concluyente |

En dos dimensiones, $\Delta=f_{xx}f_{yy}-f_{xy}^2$. Si $\Delta<0$, hay silla; si $\Delta>0$ y $f_{xx}>0$, mínimo; si $\Delta>0$ y $f_{xx}<0$, máximo; si $\Delta=0$, el test no decide.

*Complemento: relación diferencial con la convexidad.* Sobre un dominio abierto y convexo, una función diferenciable es convexa si y solo si

$$f(y)\geq f(x)+\nabla f(x)^T(y-x),\qquad\forall x,y.$$

Si además $f\in C^2$, es equivalente a $\nabla^2 f(x)\succeq0$ en todo el dominio. La condición $\nabla^2 f(x)\succ0$ en todo el dominio es suficiente para convexidad estricta, pero no necesaria. Para una función convexa diferenciable en $\mathbb R^n$, $\nabla f(x^*)=0$ es necesaria y suficiente para que $x^*$ sea un mínimo global. Con restricciones, un óptimo de frontera no tiene por qué tener gradiente nulo.

**Ejemplo de las prácticas.** Para $f(x,y)=x^3+y^3+3x^2-3y^2-8$,

$$\nabla f=(3x^2+6x,\ 3y^2-6y)^T,\qquad H=\begin{pmatrix}6x+6&0\\0&6y-6\end{pmatrix}.$$

| Punto crítico | Clasificación |
|---|---|
| $(0,0)$ | Silla |
| $(0,2)$ | Mínimo local estricto |
| $(-2,0)$ | Máximo local estricto |
| $(-2,2)$ | Silla |

La función no está acotada inferiormente ($x\to-\infty$, con $y$ fijo), por lo que su mínimo local no es global.

---

## 3. Mínimos cuadrados y programación lineal

*Fuentes: 1stand2ndClass, pp. 23–28; ConvexOpt_261125, pp. 23–29; ConvexOpt_02122026, pp. 5–16.*

### 3.1. Mínimos cuadrados (least squares)

Dados $A\in\mathbb R^{k\times n}$ y $b\in\mathbb R^k$, buscamos $x\in\mathbb R^n$ tal que $Ax$ se aproxime a $b$:

$$\boxed{\min_x\|Ax-b\|_2^2.}$$

La formulación clásica de las diapositivas considera $k\geq n$; el método también está definido para $k<n$. Se aplica a ajuste de datos, estimación de parámetros y regresión.

*Complemento: derivación algebraica.*

$$\begin{aligned}f(x)&=x^TA^TAx-2b^TAx+b^Tb,\\\nabla f(x)&=2A^T(Ax-b),\\\nabla^2f(x)&=2A^TA\succeq0.\end{aligned}$$

La última afirmación se sigue de $v^TA^TAv=\|Av\|_2^2\geq0$. Por tanto el problema es convexo. Igualando el gradiente a cero se obtienen las ecuaciones normales

$$A^TAx^*=A^Tb.$$

Si $A$ tiene rango columna completo, la solución es única y $x^*=(A^TA)^{-1}A^Tb$. En caso contrario, el problema puede tener infinitos minimizadores. Numéricamente no conviene formar la inversa; para mínimos cuadrados suelen preferirse factorizaciones QR o SVD.

### 3.2. Mínimos cuadrados ponderados y regularización

Los mínimos cuadrados ponderados (*weighted least squares*) permiten dar distinto peso a las observaciones, por ejemplo ante errores con diferentes varianzas:

$$\min_x\sum_{i=1}^{k}w_i(a_i^Tx-b_i)^2=\min_x(Ax-b)^TW(Ax-b),\qquad w_i>0,$$

con $W=\operatorname{diag}(w_1,\ldots,w_k)$ y $a_i^T$ la fila $i$ de $A$.

En regularización cuadrática se añade una penalización:

$$\boxed{\min_x\|Ax-b\|_2^2+\lambda\|x\|_2^2,\qquad \lambda>0.}$$

$\lambda$ controla el compromiso entre ajuste y magnitud de la solución. En problemas inversos subdeterminados ($k<n$), las restricciones o la información a priori ayudan a seleccionar una solución; el ejemplo citado en clase es el problema inverso de electrocardiología.

*Complemento.* La regularización anterior conduce a $(A^TA+\lambda I)x^*=A^Tb$. Para $\lambda>0$, la matriz es definida positiva, por lo que existe una única solución.

### 3.3. Programación lineal (LP)

La función objetivo y las restricciones son afines:

$$\begin{aligned}\min_x\quad &c^Tx+d\\\text{s.a.}\quad &Gx\leq g,\\&Ax=b.\end{aligned}$$

La constante $d$ puede eliminarse sin cambiar los minimizadores. Dos formas frecuentes son la forma de desigualdades ($Gx\leq g$) y la **forma estándar del simplex**:

$$\boxed{\min_x c^Tx\quad\text{s.a. } Ax=b,\ x\geq0.}$$

Para obtener la forma estándar se introducen holguras $Gx+s=g$, $s\geq0$ y se descompone cada variable libre como $x_j=x_j^+-x_j^-$ con $x_j^+,x_j^-\geq0$. Es diferente de la forma estándar general del capítulo 1.

### 3.4. Geometría y teorema de los vértices

Cada desigualdad afín define un semiespacio, y su intersección con las igualdades define un poliedro convexo. Si el poliedro es acotado y no vacío, es un politopo y todo punto puede escribirse como combinación convexa de sus vértices $v_i$:

$$x=\sum_{i=1}^N\alpha_i v_i,\qquad \alpha_i\geq0,\quad \sum_i\alpha_i=1.$$

**Teorema.** Sobre un poliedro no vacío y acotado, una función lineal alcanza su mínimo (y máximo) en al menos un vértice.

*Demostración.* Por linealidad, $c^Tx=\sum_i\alpha_i c^Tv_i$. Una media ponderada nunca es inferior al menor de los valores ni superior al mayor. Por tanto,

$$\min_i c^Tv_i\leq c^Tx\leq\max_i c^Tv_i.$$

Como los vértices son factibles, ambas cotas se alcanzan. $\square$

El óptimo puede ser una cara o arista completa. Para poliedros no acotados, este enunciado requiere condiciones adicionales: no debe aplicarse automáticamente.

### 3.5. Ejemplo geométrico y método simplex

Ejemplo de ConvexOpt_02122026 (pp. 6–14):

$$\begin{aligned}\max_{x,y}\quad &3x+2y\\\text{s.a.}\quad &x+y\leq4,\quad x\leq3,\quad y\leq3,\quad x,y\geq0.\end{aligned}$$

| Vértice | $3x+2y$ |
|---|---:|
| $(0,0)$ | 0 |
| $(3,0)$ | 9 |
| $(3,1)$ | 11 |
| $(1,3)$ | 9 |
| $(0,3)$ | 6 |

Las rectas de nivel $3x+2y=k$ se desplazan paralelamente en la dirección del gradiente $(3,2)^T$ al aumentar $k$. La última recta que toca la región factible pasa por $(3,1)$; allí están activas $x=3$ y $x+y=4$. Si el objetivo fuese $x+y$, toda la arista que une $(3,1)$ y $(1,3)$ sería óptima.

El **simplex** recorre bases factibles en lugar de enumerar todos los vértices. Cada iteración selecciona una variable entrante mediante costes reducidos, una saliente mediante el test de cocientes y pivota para obtener otra base. En ausencia de degeneración, un pivote de mejora desplaza la solución a un vértice adyacente; un pivote degenerado puede dejar el punto sin cambios.

Añadiendo holguras, el ejemplo comienza con el tableau (convención de maximización $Z-3x-2y=0$):

| Base | $x$ | $y$ | $s_1$ | $s_2$ | $s_3$ | RHS |
|---|---:|---:|---:|---:|---:|---:|
| $s_1$ | 1 | 1 | 1 | 0 | 0 | 4 |
| $s_2$ | 1 | 0 | 0 | 1 | 0 | 3 |
| $s_3$ | 0 | 1 | 0 | 0 | 1 | 3 |
| $Z$ | -3 | -2 | 0 | 0 | 0 | 0 |

Entra $x$ (coeficiente más negativo en la fila $Z$); sale $s_2$ por $\min\{4/1,3/1\}=3$. El primer pivote da $(3,0)$, $Z=9$:

| Base | $x$ | $y$ | $s_1$ | $s_2$ | $s_3$ | RHS |
|---|---:|---:|---:|---:|---:|---:|
| $s_1$ | 0 | 1 | 1 | -1 | 0 | 1 |
| $x$ | 1 | 0 | 0 | 1 | 0 | 3 |
| $s_3$ | 0 | 1 | 0 | 0 | 1 | 3 |
| $Z$ | 0 | -2 | 0 | 3 | 0 | 9 |

Entra $y$ y sale $s_1$ (cociente mínimo $1$). Completando el segundo pivote:

| Base | $x$ | $y$ | $s_1$ | $s_2$ | $s_3$ | RHS |
|---|---:|---:|---:|---:|---:|---:|
| $y$ | 0 | 1 | 1 | -1 | 0 | 1 |
| $x$ | 1 | 0 | 0 | 1 | 0 | 3 |
| $s_3$ | 0 | 0 | -1 | 1 | 1 | 2 |
| $Z$ | 0 | 0 | 2 | 1 | 0 | 11 |

Ya no hay coeficientes negativos en la fila del objetivo: se obtiene $(x,y)=(3,1)$, $Z=11$. El método parte aquí de una base factible evidente; no siempre es así.

---

## 4. Métodos iterativos y búsqueda de paso

*Fuente: OPTIMIZATION_Unconstrained_nopausesWithExample, pp. 3–26.*

### 4.1. Iteraciones y existencia de solución

Un método iterativo genera $x_0,x_1,\ldots$ con el objetivo de aproximar una solución. La convergencia no está garantizada simplemente por ejecutar el algoritmo. Se necesita un punto inicial, una regla de actualización, criterios de parada y un presupuesto máximo de iteraciones.

Si $f(x_{k+1})\leq f(x_k)$, todos los iterados pertenecen al subnivel $S_{f(x_0)}$. Si es cerrado y $x_k\to\hat x$, el límite pertenece a ese subnivel. Si $f:\mathbb R^n\to\mathbb R$ es continua, los subniveles son cerrados por ser preimágenes de cerrados.

*Complemento.* Si además el subnivel inicial es compacto, la continuidad garantiza existencia de un minimizador en él y, por tanto, un mínimo global de $f$. Esto no garantiza por sí solo convergencia de todos los iterados a dicho mínimo.

### 4.2. Orden de convergencia

Sea $e_k=\|x_k-\hat x\|\to0$. Se estudia el cociente

$$\lim_{k\to\infty}\frac{e_{k+1}}{e_k^q}=C.$$

| Tipo de convergencia | Comportamiento asintótico |
|---|---|
| Sublineal típica | $e_{k+1}/e_k\to1$ |
| Lineal | $e_{k+1}/e_k\to C\in(0,1)$ |
| Superlineal | $e_{k+1}/e_k\to0$ |
| Cuadrática | $e_{k+1}/e_k^2\to C\in(0,\infty)$ |
| Cúbica | $e_{k+1}/e_k^3\to C\in(0,\infty)$ |

Con error inicial $10^{-1}$, una relación lineal exacta $e_{k+1}=0.1e_k$ produce $10^{-2},10^{-3},10^{-4},\ldots$; una cuadrática $e_{k+1}=e_k^2$ produce $10^{-2},10^{-4},10^{-8},\ldots$. Las tasas son locales/asintóticas, no estimaciones universales del tiempo de ejecución.

### 4.3. Dirección de descenso y esquema general

$$\boxed{x_{k+1}=x_k+t_kd_k,\qquad t_k>0.}$$

Las diapositivas llaman dirección de descenso en sentido amplio a un vector $d\neq0$ para el que existe algún $t>0$ tal que $f(x+td)<f(x)$. Para una función diferenciable, la condición práctica de descenso de primer orden es

$$\boxed{\nabla f(x)^Td<0.}$$

En efecto, por Taylor de primer orden, $f(x+td)=f(x)+t\nabla f(x)^Td+o(t)$. Si el término lineal es negativo, hay descenso para todo $t>0$ suficientemente pequeño. La condición es suficiente, no necesaria para la definición amplia: en $f(x)=-x^2$, $x=0$, hay descenso aunque el gradiente sea cero.

Los métodos de descenso separan dos decisiones: dirección $d_k$ y longitud $t_k$. No encontrar una dirección mediante un algoritmo particular no demuestra optimalidad global.

### 4.4. Exact line search

Dada $d_k$, se resuelve el problema unidimensional

$$t_k\in\operatorname*{argmin}_{t\geq0} f(x_k+td_k).$$

Si el mínimo existe, se elige el mejor paso a lo largo del rayo. Puede ser costoso resolverlo exactamente en cada iteración.

### 4.5. Backtracking line search y Armijo

En lugar del paso óptimo se busca una disminución suficiente:

$$\boxed{f(x_k+t_kd_k)\leq f(x_k)+\alpha t_k g_k^Td_k},\qquad 0<\alpha<1.$$

Se comienza con $t=1$ y se reduce multiplicativamente mediante $t\leftarrow\beta t$, con $0<\beta<1$, hasta satisfacer Armijo.

```text
Calcular g y una dirección d tal que gᵀd < 0
 t = 1
 mientras f(x + t*d) > f(x) + alpha*t*gᵀd:
     t = beta*t
 x = x + t*d
```

$\alpha$ regula la disminución exigida respecto a la predicción lineal y $\beta$ el factor de reducción. En la entrega: $\alpha=0.25$, $\beta=0.5$.

*Justificación de terminación.* Para $g^Td<0$, la expansión de Taylor implica que la desigualdad se cumple para $t$ suficientemente pequeño, pues $1-\alpha>0$. Como $\beta^j\to0$, el procedimiento termina en un número finito de reducciones en aritmética exacta. La condición no garantiza por sí sola que toda la sucesión converja a un óptimo. En código se añade un límite de intentos y se rechazan valores no finitos o fuera del dominio.

### 4.6. Métodos de región de confianza (trust region)

En vez de elegir primero una dirección y luego su longitud, construimos un modelo local $m_k$ y buscamos un paso dentro de una región de radio $\delta_k>0$:

$$\boxed{\min_{\|d\|\leq\delta_k}m_k(d)},\qquad m_k(d)=f(x_k)+g_k^Td+\tfrac12 d^TB_kd.$$

$B_k$ puede ser la hessiana exacta o una aproximación. Tras obtener un candidato $d_k$, se compara la reducción real con la predicha:

$$\rho_k=\frac{f(x_k)-f(x_k+d_k)}{m_k(0)-m_k(d_k)}$$

si la reducción predicha es positiva. Un cociente próximo a $1$ indica buen acuerdo; cercano a cero, escasa mejora real; negativo, empeoramiento; superior a $1$, mejora mayor de la predicha. Se acepta el candidato si el cociente supera el umbral elegido. Si el acuerdo es malo, se reduce el radio; si es bueno y el paso está cerca de la frontera, se aumenta; en otro caso suele mantenerse. Las diapositivas expresan las actualizaciones como $\delta_{k+1}=\gamma_{dec}\delta_k$ o $\min(\gamma_{inc}\delta_k,\delta_{max})$, con $0<\gamma_{dec}<1<\gamma_{inc}$.

**Ejemplo de clase: $f(x)=x^4$, $x_0=1$, $\delta_0=1$.**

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

---

## 5. Métodos de optimización sin restricciones

*Fuentes: OPTIMIZATION_Unconstrained_nopausesWithExample, pp. 27–53; Delivery 1, pp. 1–5; Unconst_LinkMatlabTheory, pp. 30–33.*

### 5.1. Gradient descent y steepest descent

La dirección más sencilla es $d_k=-g_k$. Siempre que $g_k\neq0$,

$$g_k^Td_k=-\|g_k\|_2^2<0.$$

El método es

$$\boxed{x_{k+1}=x_k-t_k\nabla f(x_k).}$$

¿Por qué se denomina descenso más pronunciado? Por Cauchy–Schwarz, para todo vector unitario $v$,

$$g_k^Tv\geq-\|g_k\|_2,$$

con igualdad cuando $v=-g_k/\|g_k\|_2$. Es, por tanto, la dirección de máxima disminución instantánea respecto a la norma euclídea.

El paso puede ser constante o variable. Un paso constante demasiado grande puede sobrepasar un mínimo y causar oscilaciones o divergencia; uno demasiado pequeño puede ralentizar el método. La búsqueda lineal adapta el paso a la geometría local.

**Complemento: ejemplo cuadrático.** Si $f(x)=\tfrac12 ax^2$, $a>0$, entonces $x_{k+1}=(1-ta)x_k$. Converge a cero desde cualquier punto inicial si $0<t<2/a$. Este ejemplo muestra por qué la curvatura condiciona la elección del paso.

### 5.2. Paso Barzilai–Borwein (BB2)

Se utilizan las diferencias de iterados y gradientes:

$$s_{k-1}=x_k-x_{k-1},\qquad y_{k-1}=g_k-g_{k-1}.$$

La variante que aparece en las diapositivas es

$$\boxed{t_k^{BB2}=\frac{s_{k-1}^Ty_{k-1}}{y_{k-1}^Ty_{k-1}}.}$$

Requiere $y_{k-1}\neq0$ y $s_{k-1}^Ty_{k-1}>0$ para obtener un paso positivo. Pueden imponerse cotas y recurrir a un paso alternativo si falla la condición. La dirección sigue siendo $-g_k$, pero el paso incorpora información de curvatura de las iteraciones previas. No garantiza descenso monótono.

### 5.3. Newton en una dimensión: búsqueda de raíces

Para resolver $F(x)=0$, Newton usa la aproximación lineal $F(x_k)+F'(x_k)(x-x_k)$ y obtiene

$$\boxed{x_{k+1}=x_k-\frac{F(x_k)}{F'(x_k)}.}$$

Para minimizar $f$, tomamos $F=f'$, con lo que

$$x_{k+1}=x_k-\frac{f'(x_k)}{f''(x_k)}.$$

Si la raíz es simple ($F'(x^*)\neq0$), $F$ tiene derivadas continuas hasta segundo orden cerca de la raíz y $x_0$ está suficientemente próximo, Newton converge al menos cuadráticamente. Si además $f''(x^*)>0$, la raíz del gradiente es un mínimo local estricto. Una raíz de $F$ no es necesariamente un mínimo.

Un paso puede fallar por denominador cercano a cero, valores no finitos o inicialización inadecuada. Rechazar iterados fuera de un intervalo es una salvaguarda limitada. Un Newton realmente protegido por intervalo mantiene un cambio de signo y puede usar bisección cuando el paso de Newton no es aceptable (Delivery 1, p. 2).

### 5.4. Método de la secante

Si no se dispone de $F'$, se aproxima mediante

$$F'(x_k)\approx\frac{F(x_k)-F(x_{k-1})}{x_k-x_{k-1}}.$$

Al sustituir en Newton se obtiene

$$\boxed{x_{k+1}=x_k-F(x_k)\frac{x_k-x_{k-1}}{F(x_k)-F(x_{k-1})}.}$$

Requiere dos puntos iniciales y diferencias no nulas. Aplicado a $F=f'$, evita calcular explícitamente $f''$. Esta idea motiva las ecuaciones secantes de quasi-Newton en dimensión superior.

### 5.5. Newton multidimensional: dos interpretaciones

**A. Minimizar el modelo cuadrático.** Para $f\in C^2$,

$$f(x_k+d)\approx m_k(d)=f(x_k)+g_k^Td+\tfrac12d^TH_kd.$$

La condición de estacionariedad del modelo es

$$\nabla_d m_k(d)=g_k+H_kd=0.$$

Si $H_k$ es definida positiva, este punto es su único mínimo. Si es invertible pero indefinida, es solo un punto estacionario del modelo.

**B. Resolver la ecuación del gradiente.** Aplicar Newton al sistema $F(x)=\nabla f(x)=0$ da $J_F(x)=H_f(x)$ y conduce a la misma ecuación.

$$\boxed{H_kd_k=-g_k,\qquad x_{k+1}=x_k+d_k.}$$

Formalmente $d_k=-H_k^{-1}g_k$ si la matriz es invertible. En código se resuelve el sistema, evitando calcular la inversa explícita:

```matlab
d = -H\g;
x = x + d;
```

Una hessiana singular puede dar ninguna o múltiples soluciones del sistema. Con $H_k\succ0$ y $g_k\neq0$, tenemos

$$g_k^Td_k=-g_k^TH_k^{-1}g_k<0.$$

Por tanto Newton proporciona una dirección de descenso. Con hessiana indefinida esa propiedad no está garantizada.

**Convergencia.** Bajo hipótesis locales adecuadas (hessiana no singular en la solución y suficientemente regular, por ejemplo localmente Lipschitz), el Newton de paso completo converge al menos cuadráticamente si parte suficientemente cerca. No se garantiza convergencia global ni que una raíz encontrada sea un mínimo.

Una hessiana densa necesita almacenamiento $O(n^2)$ y un sistema denso genérico cuesta típicamente $O(n^3)$ para resolverse por factorización. La información de curvatura puede reducir las iteraciones, pero incrementa el coste por iteración.

### 5.6. Damped Newton y salvaguardas

Newton amortiguado usa

$$\boxed{x_{k+1}=x_k+t_kd_k,\qquad H_kd_k=-g_k.}$$

Armijo permite reducir el paso cuando el completo no produce suficiente descenso. En el reto 2 de Delivery 1, si la dirección de Newton es no finita, el sistema no se puede resolver fiablemente o $g_k^Td_k\geq0$, se sustituye por $-g_k$. El gradiente debe comprobarse antes de ese test, pues en un punto estacionario no se necesita buscar dirección de descenso.

```text
Mientras no se alcance la tolerancia de gradiente ni el máximo de iteraciones:
    Resolver H*d = -g
    Si el sistema falla o d no es finita o gᵀd >= 0:
        d = -g
    Buscar t mediante Armijo (con máximo de intentos)
    Si la búsqueda falla, terminar informando del motivo
    x = x + t*d
```

**Regularización cúbica (diapositiva 37).** Si la hessiana es Lipschitz con constante $L_2$, el error del modelo de Taylor de segundo orden puede acotarse:

$$f(x+d)\leq f(x)+\nabla f(x)^Td+\tfrac12d^T\nabla^2f(x)d+\tfrac{L_2}{6}\|d\|_2^3.$$

El término cúbico permite construir un modelo superior que penaliza pasos grandes incluso cuando la hessiana no es definida positiva. Las diapositivas lo introducen como alternativa a trust region para funciones no convexas, sin desarrollar un algoritmo completo.

**Ejemplo de la entrega.** Para $f(x)=e^x-x$, $f'(x)=e^x-1$ y $f''(x)=e^x$, el minimizador único es $0$. Desde $x_0=-3$, el paso de Newton es $d=e^3-1\approx19.09$, de modo que un paso completo salta muy lejos del mínimo. Una búsqueda Armijo reduce ese paso antes de aceptarlo. El ejemplo muestra que una dirección de descenso no garantiza que cualquier longitud de paso produzca descenso.

### 5.7. Quasi-Newton: idea general

En lugar de recalcular una matriz de derivadas en cada iteración se construye una aproximación y se actualiza con diferencias observadas. Para optimización, $B_k\approx H_k$ y

$$B_kd_k=-g_k,\qquad x_{k+1}=x_k+t_kd_k.$$

La ecuación secante exige que el nuevo modelo reproduzca la diferencia de derivadas observada. La actualización debe conservar, en lo posible, las propiedades deseadas de la matriz y no modificarla más de lo necesario.

### 5.8. Broyden: actualización de la jacobiana

Para resolver $F:\mathbb R^n\to\mathbb R^n$, $F(x)=0$, se aproxima su jacobiana $J_F$ mediante $B_k$. Sean

$$s_k=x_{k+1}-x_k,\qquad q_k=F(x_{k+1})-F(x_k).$$

Se impone $B_{k+1}s_k=q_k$. La actualización de rango uno de Broyden es

$$\boxed{B_{k+1}=B_k+\frac{(q_k-B_ks_k)s_k^T}{s_k^Ts_k}.}$$

Multiplicando por $s_k$ se comprueba directamente que satisface la ecuación secante. No exige calcular una nueva jacobiana exacta; tampoco conserva necesariamente la simetría.

Si $P_k=B_k^{-1}$, la fórmula de Sherman–Morrison proporciona la actualización inversa

$$P_{k+1}=P_k+\frac{(s_k-P_kq_k)s_k^TP_k}{s_k^TP_kq_k},$$

si el denominador no es cero. Así se evita invertir explícitamente la nueva aproximación.

**Ejemplo de la p. 42.** Para $F(x,y)=(x^2+y-3,x+y^2-3)^T$, con $x_0=(1,1)^T$, $B_0=2I$, se obtiene $x_1=(1.5,1.5)^T$, $s_0=(0.5,0.5)^T$, $q_0=(0.75,0.75)^T$, y

$$B_1=\begin{pmatrix}1.75&-0.25\\-0.25&1.75\end{pmatrix},\qquad P_1=\begin{pmatrix}7/12&1/12\\1/12&7/12\end{pmatrix}.$$

### 5.9. BFGS: aproximación de la hessiana

El método Broyden–Fletcher–Goldfarb–Shanno se especializa en optimización. Se busca una aproximación simétrica y, en condiciones adecuadas, definida positiva. Definimos

$$s_k=x_{k+1}-x_k=t_kd_k,\qquad y_k=g_{k+1}-g_k$$

($y_k$ se denomina $z^{(k)}$ en las diapositivas de BFGS). La ecuación secante es

$$\boxed{B_{k+1}s_k=y_k.}$$

La actualización de la hessiana aproximada es

$$\boxed{B_{k+1}=B_k+\frac{y_ky_k^T}{y_k^Ts_k}-\frac{B_ks_ks_k^TB_k}{s_k^TB_ks_k}.}$$

La actualización es de rango dos. Si $B_k\succ0$ y se cumple la **condición de curvatura** $y_k^Ts_k>0$, la nueva matriz sigue siendo definida positiva. Esta condición es necesaria para que una matriz definida positiva satisfaga la ecuación secante, ya que $y_k^Ts_k=s_k^TB_{k+1}s_k>0$.

Para actualizar directamente la inversa aproximada $P_k=B_k^{-1}$, definimos $r_k=1/(y_k^Ts_k)$ y usamos

$$\boxed{P_{k+1}=(I-r_ks_ky_k^T)P_k(I-r_ky_ks_k^T)+r_ks_ks_k^T.}$$

El método calcula $d_k=-P_kg_k$, realiza una búsqueda lineal, calcula el nuevo gradiente y actualiza $P_k$. Armijo por sí sola no garantiza la condición de curvatura en problemas generales; se debe comprobar o emplear una estrategia que la asegure.

**Interpretación variacional.** Las diapositivas (pp. 50–53) presentan BFGS mediante el problema de buscar una matriz cercana a $B_k$, simétrica y que satisfaga la secante. En particular, muestran la norma de Frobenius ponderada

$$\min_{\widehat B}\|W^{-1}(\widehat B-B_k)W^{-T}\|_F\quad\text{s.a. }\widehat B=\widehat B^T,\ \widehat Bs_k=y_k,$$

con $W$ invertible y $WW^Ts_k=y_k$. Se conserva esta formulación tal como figura en clase como motivación de mínima modificación; la relación exacta entre la elección de norma ponderada y las distintas actualizaciones quasi-Newton no se demuestra en las diapositivas.

*Complemento.* Bajo hipótesis adecuadas, BFGS puede alcanzar convergencia superlineal. L-BFGS conserva un número limitado $\ell$ de pares recientes $(s_i,y_i)$ en vez de una matriz densa, con almacenamiento $O(\ell n)$, útil en gran dimensión.

### 5.10. Comparación de métodos

| Método | Dirección / estrategia | Derivadas | Observación |
|---|---|---|---|
| Gradient descent | $-g_k$ | Primeras | Paso sensible a la curvatura |
| BB2 | $-g_k$, paso adaptativo | Primeras | No necesariamente monótono |
| Newton | Resolver $H_kd=-g_k$ | Primeras y segundas | Convergencia cuadrática local bajo hipótesis |
| Damped Newton | Newton con búsqueda de paso | Primeras y segundas | Más robusto lejos del mínimo |
| Broyden | Jacobiana aproximada | Evaluaciones de $F$ | Para sistemas de ecuaciones |
| BFGS | Hessiana o inversa aproximada | Gradientes | Evita la hessiana exacta |
| Trust region | Minimizar un modelo acotado | Según el modelo | Control de validez del modelo |

---

## 6. Dualidad lagrangiana

*Fuente: ConvexOpt_02122026, pp. 16–24.*

### 6.1. Motivación: cotas y certificados

En el ejemplo lineal de la sección 3, $x+y\leq4$ y $x\leq3$ implican

$$3x+2y=2(x+y)+x\leq2\cdot4+3=11.$$

El punto factible $(3,1)$ alcanza 11, por lo que es óptimo. Una combinación ponderada de las restricciones permite certificar el valor óptimo sin enumerar los vértices. Para minimización, la dualidad lagrangiana construye cotas inferiores de manera sistemática.

### 6.2. Problema primal y función lagrangiana

Sea el problema primal de minimización en forma estándar (capítulo 1), no necesariamente convexo, con valor óptimo $p^*$ y dominio común $D$. La lagrangiana es

$$\boxed{L(x,\lambda,\nu)=f_0(x)+\sum_{i=1}^{m}\lambda_i f_i(x)+\sum_{j=1}^{p}\nu_j h_j(x).}$$

En notación vectorial $L=f_0+\lambda^Tf+\nu^Th$. Los multiplicadores son $\lambda\in\mathbb R^m$ (desigualdades) y $\nu\in\mathbb R^p$ (igualdades); al construir cotas inferiores se exige $\lambda\geq0$, mientras que $\nu$ no está restringido en signo. En las diapositivas se usa $\upsilon$ para el segundo multiplicador.

### 6.3. Función dual de Lagrange

$$\boxed{g(\lambda,\nu)=\inf_{x\in D}L(x,\lambda,\nu).}$$

El ínfimo se toma sobre **el dominio común $D$, no sobre $M$**. Si la lagrangiana no está acotada inferiormente en $x$, el valor de $g$ es $-\infty$.

**Teorema: cota inferior.** Para todo $\lambda\geq0$, todo $\nu$ y todo punto primal factible $x$,

$$\lambda^Tf(x)\leq0,\qquad \nu^Th(x)=0.$$

Por definición del ínfimo,

$$g(\lambda,\nu)\leq L(x,\lambda,\nu)\leq f_0(x).$$

Tomando el ínfimo sobre $M$:

$$\boxed{g(\lambda,\nu)\leq p^*.}$$

No se ha utilizado ninguna hipótesis de convexidad primal. $\square$

La función $g$ es cóncava, aun si el primal no es convexo, porque es el ínfimo puntual de funciones afines de los multiplicadores. En efecto, para cada $x$, el valor en una combinación convexa de dos multiplicadores es la misma combinación de los valores de $L$; al tomar ínfimos, se obtiene la desigualdad de concavidad.

### 6.4. Problema dual, factibilidad y brecha

Buscamos la mejor cota inferior posible:

$$\boxed{d^*=\sup_{\lambda\geq0,\nu\in\mathbb R^p}g(\lambda,\nu).}$$

Un punto dual factible tiene $\lambda\geq0$ y $g(\lambda,\nu)>-\infty$; es decir, pertenece a $\operatorname{dom}(-g)$ y satisface el signo exigido. El problema dual es convexo en el sentido de maximizar una función cóncava sobre un conjunto convexo.

**Dualidad débil:** $d^*\leq p^*$ siempre.

**Dualidad fuerte:** $d^*=p^*$, bajo condiciones adicionales. La convexidad por sí sola no basta en general.

Si ambos valores son finitos, la brecha de dualidad es $p^*-d^*\geq0$. Para cualquier punto primal factible y cualquier punto dual factible,

$$g(\lambda,\nu)\leq d^*\leq p^*\leq f_0(x).$$

*Complemento: certificado práctico.* Si $f_0(x)=g(\lambda,\nu)$, ambos puntos son óptimos. Si la diferencia es pequeña, acota el error de suboptimalidad primal $f_0(x)-p^*$.

### 6.5. Ejemplo algebraico adicional

Este ejemplo se añade para practicar la construcción de la función dual:

$$\min_x x^2\quad\text{s.a. }1-x\leq0.$$

El primal tiene $x^*=1$, $p^*=1$. La lagrangiana es $L(x,\lambda)=x^2+\lambda(1-x)$, $\lambda\geq0$. Minimizando en todo $\mathbb R$, obtenemos $x=\lambda/2$ y

$$g(\lambda)=\lambda-\frac{\lambda^2}{4}.$$

El máximo de esta parábola cóncava en $\lambda\geq0$ se alcanza en $\lambda^*=2$ y vale $1$. Por tanto $d^*=p^*=1$ en este ejemplo.

Las condiciones de Slater y KKT, y las demostraciones generales de dualidad fuerte, quedan fuera del desarrollo de los PDF disponibles. La diapositiva 24 remite a un vídeo sobre interpretación geométrica; no se ha utilizado su contenido externo.

---

## 7. Conexión con MATLAB

*Fuentes: Unconst_LinkMatlabTheory, pp. 3–36 (páginas físicas); ConvexOpt_261125, pp. 28–30; ConvexOpt_02122026, p. 15; Delivery 1.*

### 7.1. Clasificación de solvers

| Solver | Tipo de problema | Método | Toolbox |
|---|---|---|---|
| `fminbnd` | Escalar en intervalo acotado | Sección áurea e interpolación parabólica | MATLAB base |
| `fminsearch` | Sin restricciones | Nelder–Mead (orden cero) | MATLAB base |
| `fminunc` | Sin restricciones | Quasi-Newton o trust region | Optimization Toolbox |
| `linprog` | Programación lineal | Solver especializado de LP | Optimization Toolbox |
| `fmincon` | No lineal con restricciones | Solver de optimización restringida | Optimization Toolbox |

`fminbnd` busca un mínimo local dentro del intervalo, no garantiza el óptimo global si hay varios mínimos. Si interesa el mínimo en un intervalo cerrado, conviene comparar también los extremos. `fminsearch` solo utiliza evaluaciones de la función y puede depender del punto inicial. `fminunc` aproxima gradientes numéricamente si no se suministran, o utiliza los facilitados por el usuario; quasi-Newton utiliza BFGS en la configuración descrita en clase y una búsqueda lineal con interpolación cúbica. No debe identificarse automáticamente esa búsqueda con la implementación de Armijo de la entrega.

### 7.2. Nelder–Mead

Mantiene un simplex geométrico de $n+1$ vértices en dimensión $n$ (segmento, triángulo, tetraedro...). Ordena los vértices por coste y modifica el peor mediante reflexión respecto al centroide de los restantes, expansión si la reflexión funciona especialmente bien, contracción cuando es insuficiente o reducción de todo el simplex hacia el mejor vértice.

No es el método simplex de programación lineal: aquí el simplex se desplaza y deforma explorando una función no lineal; en LP se pivota entre bases de un conjunto factible fijo.

### 7.3. Sintaxis básica y gradientes analíticos

```matlab
[x, fval, exitflag, output] = fminbnd(fun, a, b);
[x, fval, exitflag, output] = fminsearch(fun, x0);
opts = optimoptions('fminunc', 'Algorithm', 'quasi-newton');
[x, fval, exitflag, output] = fminunc(fun, x0, opts);
```

Suministrar un gradiente analítico evita las evaluaciones extra necesarias para aproximarlo por diferencias finitas. Ejemplo de las diapositivas:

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

La función devuelve tanto el valor objetivo como el gradiente. El modo trust-region de `fminunc` requiere el gradiente suministrado. L-BFGS se puede configurar en versiones compatibles mediante las opciones de aproximación de hessiana; consultar `optimoptions('fminunc')` en la versión instalada.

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

### 7.4. Criterios de parada y lectura de resultados

Los criterios dependen del método. En una implementación propia se utilizan, por ejemplo,

$$\|g_k\|_2<\varepsilon_g,\qquad \|x_{k+1}-x_k\|_2<\varepsilon_x,\qquad |f(x_{k+1})-f(x_k)|<\varepsilon_f.$$

También se fija un máximo de iteraciones. El tamaño de paso o cambio de coste pequeños pueden indicar estancamiento, no necesariamente convergencia. Una norma de gradiente pequeña indica estacionariedad aproximada, no necesariamente mínimo. Para `fminbnd` o Nelder–Mead no se necesita un gradiente para ejecutar el algoritmo.

| Campo | Qué indica |
|---|---|
| `x`, `fval` | Punto calculado y su coste |
| `exitflag` | Estado de terminación del solver |
| `output.iterations` | Número de iteraciones |
| `output.funcCount` | Evaluaciones del objetivo |
| `output.message` | Motivo de parada |
| `output.algorithm` | Método utilizado, si está disponible |

Las opciones modernas incluyen `OptimalityTolerance` y `StepTolerance`; `TolFun` y `TolX` aparecen en interfaces anteriores y no son necesariamente equivalentes entre métodos. No todos los solvers proporcionan los mismos campos ni usan los mismos criterios de parada.

Para comparar métodos: usar la misma función, punto de partida y tolerancias comparables; registrar si se han suministrado derivadas y la versión de MATLAB; distinguir entre iteraciones y evaluaciones; comprobar el punto final, el coste y el motivo de parada. Un solver que realiza menos iteraciones no es necesariamente más rápido.

### 7.5. Rosenbrock como benchmark

$$f(x,y)=100(y-x^2)^2+(1-x)^2.$$

Tiene mínimo global único en $(1,1)$ con coste cero, porque ambos sumandos son no negativos y solo se anulan simultáneamente allí. No es globalmente convexa. Su valle curvo y estrecho hace que sea útil para comparar métodos.

Las diapositivas informan de ejemplos de trust region (31 iteraciones, 32 evaluaciones), BFGS (25–46 iteraciones, unas 106 evaluaciones) y algoritmo genético (84 iteraciones, 1096 evaluaciones). No son resultados reproducidos para estos apuntes ni comparaciones universales. En particular, los datos del algoritmo genético no corresponden a `fminsearch`.

---

## 8. Síntesis y ejercicios de referencia

### 8.1. Mapa conceptual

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
    └── Dualidad débil y fuerte
```

### 8.2. Relaciones fundamentales para repasar

| Concepto | Fórmula o propiedad |
|---|---|
| Convexidad | $f(\theta x+(1-\theta)y)\leq\theta f(x)+(1-\theta)f(y)$ |
| Estacionariedad sin restricciones | $\nabla f(x^*)=0$ |
| Dirección de descenso | $g_k^Td_k<0$ |
| Iteración de descenso | $x_{k+1}=x_k+t_kd_k$ |
| Armijo | $f(x_k+t_kd_k)\leq f(x_k)+\alpha t_kg_k^Td_k$ |
| Newton | $H_kd_k=-g_k$ |
| Secante quasi-Newton | $B_{k+1}s_k=y_k$ |
| Curvatura BFGS | $y_k^Ts_k>0$ |
| Dualidad | $g(\lambda,\nu)\leq d^*\leq p^*$ |

### 8.3. Ejercicios de las fuentes (sin convertir los apuntes en un solucionario)

| Enunciado | Qué practicar |
|---|---|
| LPExampleStatements, ejercicio 1 | Región factible, vértices, rectas de nivel y verificación con `linprog` |
| LPExampleStatements, ejercicio 2 | Modelar transporte con variables $x_{ij}\geq0$, costes $\sum_{ij}c_{ij}x_{ij}$, capacidades de depósitos y demandas de destinos |
| PracticalExercises, ejercicio 1 | Comparar `fminbnd`, `fminsearch` y `fminunc` para $10-5e^{-(x-0.5)^2}+x^2$ |
| PracticalExercises, ejercicio 2 | Resolver $\nabla f=0$, clasificar con hessiana y verificar gráficamente (cap. 2) |
| PracticalExercises, ejercicio 3 | Explorar inicialización y no convexidad en $(x-a)^2+(y-b)^2+P\cos(x)\sin(y)$ |
| Delivery 1, tarea 1 | Newton escalar para $(x-1)^2+0.1(x-1)^4$, desde $1.5$ y $4$ |
| Delivery 1, tarea 2 | Newton vectorial para $(x-1)^2+2(y+1)^2+0.1(x-1)^4+0.1(y+1)^4$ |
| Delivery 1, reto 1 | Newton amortiguado para $e^x-x$ |
| Delivery 1, reto 2 | Newton protegido con Armijo frente a `fminsearch` en Rosenbrock |

En la entrega se utilizan tolerancias de $10^{-8}$ en las tareas básicas y $10^{-6}$ para el gradiente del reto 2, con límites de iteraciones específicos. Consultar el enunciado original para requisitos de código, gráficos, evaluación y entrega.

---

## 9. Fuentes y alcance

Se han integrado los nueve PDF (191 páginas físicas) del proyecto, eliminando las repeticiones de definiciones, índices y animaciones de diapositivas. Las referencias por capítulo permiten localizar los desarrollos originales.

| Archivo original | Páginas | Contenido utilizado |
|---|---:|---|
| `Motivation_30092026.pdf` | 7 | Objetivos y contexto |
| `1stand2ndClass.pdf` | 29 | Formulación, equivalencia, LS y LP |
| `ConvexOpt_261125.pdf` | 31 | Convexidad, LP y solvers restringidos |
| `ConvexOpt_02122026.pdf` | 25 | Teoremas de convexidad y vértices, simplex, dualidad |
| `OPTIMIZATION_Unconstrained_nopausesWithExample.pdf` | 54 | Convergencia, descenso, Newton, quasi-Newton |
| `Unconst_LinkMatlabTheory.pdf` | 37 | Solvers y análisis numérico |
| `Delivery 1.pdf` | 5 | Newton escalar/vectorial, secante y salvaguardas |
| `PracticalExercises18112026.pdf` | 2 | Ejercicios y clasificación de estacionarios |
| `LPExampleStatements.pdf` | 1 | Problemas de LP y transporte |

### Precisiones y correcciones editoriales

- En `1stand2ndClass`, pp. 9 y 12, la definición de $M$ usa una desigualdad estricta, incompatible con la formulación $f_i(x)\leq b_i$. Aquí se utiliza $\leq$.
- En `OPTIMIZATION_Unconstrained_nopausesWithExample`, p. 45, el paso amortiguado aparece con signo positivo delante de la hessiana inversa por el gradiente. Se ha utilizado $x_{k+1}=x_k-t_kH_k^{-1}g_k$, coherente con la dirección de Newton de las demás diapositivas.
- En Armijo se utiliza el paso que está siendo evaluado, no el paso inicial fijo de la búsqueda. La fórmula inversa de BFGS se expresa en su forma estándar factorizada con ambos factores transpuestos entre sí; la tipografía de la p. 49 es ambigua.
- Las afirmaciones sobre convexidad diferencial, unicidad, existencia por compacidad, ejemplos añadidos, derivaciones algebraicas y detalles de implementación se identifican como complementos o precisiones cuando no están explícitamente desarrollados en las fuentes.
- La geometría de LP, la clasificación de puntos críticos y las fórmulas de los métodos se han unificado con notación consistente. No se han ejecutado los scripts de MATLAB ni reproducido los resultados experimentales de las diapositivas.
- El programa menciona restricciones de desigualdad generalizadas, condiciones KKT, métodos de puntos interiores y Newton restringido, pero los PDF proporcionados no desarrollan esos temas suficientemente para incluirlos como materia impartida. Se podrán incorporar cuando estén disponibles las siguientes clases.

### Bibliografía citada en las diapositivas

Boyd y Vandenberghe, *Convex Optimization*; Hansson y Andersen, *Optimization for Learning and Control*; Nocedal y Wright, textos sobre programación cuadrática y SQP; Ben-Tal y Nemirovski, *Lectures on Modern Convex Optimization*; Borwein y Lewis, *Convex Analysis*; Hansen, *Discrete Inverse Problems: Insight and Algorithms*; Quarteroni, Sacco y Saleri, *Numerical Mathematics*. Se enumeran como bibliografía del curso, no como fuentes consultadas para esta versión.
