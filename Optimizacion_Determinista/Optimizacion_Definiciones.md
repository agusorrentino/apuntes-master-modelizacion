# Optimización determinista — Definiciones

[Volver a los apuntes de teoría](Optimizacion_Teoria.md)

Glosario de consulta de los apuntes. Las definiciones se conservan también íntegramente en el documento de teoría. Cada entrada enlaza a su lugar de desarrollo. Se incluyen algunas fórmulas, condiciones y algoritmos que sirven como referencia conceptual.

**Notación:** $g_k=\nabla f(x_k)$ y $H_k=\nabla^2 f(x_k)$; $x^*$ representa un óptimo cuando existe.

## Índice

**Notación matemática básica**

- [D01 — Producto escalar y normas](#d01)
- [D02 — Bola y ortogonalidad](#d02)
- [D03 — Ínfimo y supremo](#d03)

**Formulación, optimalidad y mínimos cuadrados**

- [D04 — Problema de optimización](#d04)
- [D05 — Dominio, codominio e imagen](#d05)
- [D06 — Recta real extendida, dominio efectivo y función propia](#d06)
- [D07 — Forma estándar y tipos de restricciones](#d07)
- [D08 — Dominio común y conjunto factible](#d08)
- [D09 — Factibilidad e infactibilidad](#d09)
- [D10 — Subnivel, nivel y epígrafo](#d10)
- [D11 — Optimización discreta y continua](#d11)
- [D12 — Aplicación lineal y afín; programación no lineal](#d12)
- [D13 — Valor óptimo, argmin y conjunto óptimo](#d13)
- [D14 — Mínimo global, local y estricto](#d14)
- [D15 — Existencia de solución y problema no acotado](#d15)
- [D16 — Gradiente](#d16)
- [D17 — Punto estacionario](#d17)
- [D18 — Matriz hessiana](#d18)
- [D19 — Matrices definidas, semidefinidas e indefinidas](#d19)
- [D20 — Punto de silla de una función](#d20)
- [D21 — Mínimos cuadrados y residuo](#d21)
- [D22 — Ecuaciones normales](#d22)
- [D23 — Mínimos cuadrados ponderados](#d23)
- [D24 — Regularización cuadrática](#d24)
- [D25 — Problema inverso y sistema subdeterminado](#d25)

**Métodos iterativos sin restricciones**

- [D26 — Método iterativo, iterado y criterio de parada](#d26)
- [D27 — Descenso monótono](#d27)
- [D28 — Compacidad](#d28)
- [D29 — Orden y tipos de convergencia](#d29)
- [D30 — Dirección de búsqueda y tamaño de paso](#d30)
- [D31 — Dirección de descenso y derivada direccional](#d31)
- [D32 — Búsqueda lineal exacta](#d32)
- [D33 — Condición de Armijo](#d33)
- [D34 — Búsqueda lineal por backtracking](#d34)
- [D35 — Método de región de confianza](#d35)
- [D36 — Descenso del gradiente](#d36)
- [D37 — Paso Barzilai–Borwein BB2](#d37)
- [D38 — Newton escalar para raíces y optimización](#d38)
- [D39 — Método de la secante](#d39)
- [D40 — Matriz jacobiana](#d40)
- [D41 — Newton multidimensional](#d41)
- [D42 — Newton amortiguado](#d42)
- [D43 — Hessiana Lipschitz y norma matricial inducida](#d43)
- [D44 — Método quasi-Newton](#d44)
- [D45 — Ecuación secante multidimensional](#d45)
- [D46 — Actualización de Broyden](#d46)
- [D47 — BFGS y condición de curvatura](#d47)
- [D48 — Norma de Frobenius](#d48)
- [D49 — Actualización DFP](#d49)
- [D50 — L-BFGS](#d50)
- [D51 — Condiciones de Wolfe](#d51)

**Solvers y otros conceptos**

- [D52 — Solver y orden de los métodos](#d52)
- [D53 — Sección áurea e interpolación parabólica](#d53)
- [D54 — Nelder–Mead](#d54)
- [D55 — Simplex geométrico, envolvente convexa, independencia afín y centroide](#d55)
- [D56 — Función de Rosenbrock](#d56)
- [D57 — Coercividad](#d57)

**Convexidad y reformulación**

- [D58 — Conjunto convexo y combinación convexa](#d58)
- [D59 — Función convexa](#d59)
- [D60 — Convexidad estricta y concavidad](#d60)
- [D61 — Imagen y preimagen de un conjunto](#d61)
- [D62 — Hiperplano y semiespacio cerrado](#d62)
- [D63 — Función indicadora extendida](#d63)
- [D64 — Función soporte](#d64)
- [D65 — Norma dual](#d65)
- [D66 — Ínfimo parcial y convexidad conjunta](#d66)
- [D67 — Restricción activa, inactiva y redundante](#d67)
- [D68 — Problemas equivalentes](#d68)
- [D69 — Variable de holgura](#d69)
- [D70 — Problema de optimización convexa](#d70)

**Programación lineal y simplex**

- [D71 — Programación lineal y forma estándar del simplex](#d71)
- [D72 — Poliedro y politopo](#d72)
- [D73 — Vértice, punto extremo, cara y arista](#d73)
- [D74 — Base, solución básica factible y degeneración](#d74)
- [D75 — Costes reducidos](#d75)

**Dualidad lagrangiana y KKT**

- [D76 — Problema primal](#d76)
- [D77 — Lagrangiana y multiplicadores de Lagrange](#d77)
- [D78 — Función dual de Lagrange](#d78)
- [D79 — Problema dual y factibilidad dual](#d79)
- [D80 — Dualidad débil, fuerte y brecha de dualidad](#d80)
- [D81 — Interior relativo y envolvente afín](#d81)
- [D82 — Condición de Slater](#d82)
- [D83 — Punto de silla primal-dual](#d83)
- [D84 — Condiciones de Karush–Kuhn–Tucker (KKT)](#d84)
- [D85 — Precios sombra](#d85)

---

## Notación matemática básica

### D01

**Producto escalar y normas.**

Para $u,v\in\mathbb R^n$, $u^Tv=\sum_i u_iv_i$. Una **norma** $\|\cdot\|$ es una función no negativa, nula solo en el vector cero, absolutamente homogénea y subaditiva. Usaremos principalmente:

$$\|x\|_1=\sum_i|x_i|,\qquad \|x\|_2=\sqrt{x^Tx},\qquad \|x\|_\infty=\max_i|x_i|.$$

[Ver en teoría — Notación matemática básica](Optimizacion_Teoria.md#ref-d01) · [Índice](#índice)

### D02

**Bola y ortogonalidad.**

$B_r(x)=\{z:\|z-x\|_2<r\}$ es la bola abierta de centro $x$ y radio $r>0$; dos vectores son ortogonales cuando $u^Tv=0$. La desigualdad de Cauchy–Schwarz afirma $|u^Tv|\le\|u\|_2\|v\|_2$.

[Ver en teoría — Notación matemática básica](Optimizacion_Teoria.md#ref-d02) · [Índice](#índice)

### D03

**Ínfimo y supremo.**

El ínfimo de un conjunto de números es su mayor cota inferior y el supremo su menor cota superior. No tienen por qué pertenecer al conjunto. Usaremos $\inf\varnothing=+\infty$ y $\sup\varnothing=-\infty$.

[Ver en teoría — Notación matemática básica](Optimizacion_Teoria.md#ref-d03) · [Índice](#índice)

---

## Formulación, optimalidad y mínimos cuadrados

### D04

**Problema de optimización.**

Sean $M\subseteq\mathbb R^n$ y una función objetivo $f_0$ definida en $M$. Un problema de minimización consiste en elegir una **variable de decisión** $x\in M$ que minimice la **función objetivo** o de coste (*objective function*) $f_0$. El conjunto $M$ se denomina **conjunto factible** (*feasible set*):

$$\min_{x\in M} f_0(x).$$

[Ver en teoría — 2.1. Formulación, dominio efectivo y factibilidad](Optimizacion_Teoria.md#ref-d04) · [Índice](#índice)

### D05

**Dominio, codominio e imagen.**

Si $f:X\to Y$, $X$ es el dominio de partida y $Y$ el codominio; $f(X)=\{f(x):x\in X\}\subseteq Y$ es la imagen.

[Ver en teoría — 2.1. Formulación, dominio efectivo y factibilidad](Optimizacion_Teoria.md#ref-d05) · [Índice](#índice)

### D06

**Recta real extendida, dominio efectivo y función propia.**

La recta real extendida es $\overline{\mathbb R}=\mathbb R\cup\{-\infty,+\infty\}$. Para una función $f:X\to\overline{\mathbb R}$ se define

$$\operatorname{dom} f=\{x\in X:f(x)<+\infty\}.$$

Una función es **propia** (*proper*) si su dominio efectivo no es vacío y nunca vale $-\infty$. Si no cumple alguna de estas dos condiciones, se denomina impropia (*improper*).

[Ver en teoría — 2.1. Formulación, dominio efectivo y factibilidad](Optimizacion_Teoria.md#ref-d06) · [Índice](#índice)

### D07

**Forma estándar y tipos de restricciones.**

**[Forma estándar](Optimizacion_Teoria.md#75-problema-convexo-en-forma-estándar).** Una formulación con $m$ restricciones de desigualdad y $p$ restricciones de igualdad es

$$
\boxed{\begin{aligned}
\min_x\quad &f_0(x)\\
\text{s.a.}\quad &f_i(x)\leq 0,\qquad i=1,\ldots,m,\\
&h_j(x)=0,\qquad j=1,\ldots,p.
\end{aligned}}
$$

Cada función $f_i$ representa una restricción de desigualdad y cada $h_j$ una restricción de igualdad. La abreviatura «s.a.» significa «sujeto a». Si $m=p=0$, el problema no tiene restricciones explícitas.

[Ver en teoría — 2.1. Formulación, dominio efectivo y factibilidad](Optimizacion_Teoria.md#ref-d07) · [Índice](#índice)

### D08

**Dominio común y conjunto factible.**

Para el problema en forma estándar, se definen

$$D=\bigcap_{i=0}^m\operatorname{dom} f_i\ \cap\ \bigcap_{j=1}^p\operatorname{dom}h_j,$$

$$M=\{x\in D:f_i(x)\leq0\ \forall i,\ h_j(x)=0\ \forall j\}.$$

[Ver en teoría — 2.1. Formulación, dominio efectivo y factibilidad](Optimizacion_Teoria.md#ref-d08) · [Índice](#índice)

### D09

**Factibilidad e infactibilidad.**

El problema es **factible** si $M\neq\varnothing$; en caso contrario es infactible. En general $M\subseteq D\subseteq\mathbb R^n$.

[Ver en teoría — 2.1. Formulación, dominio efectivo y factibilidad](Optimizacion_Teoria.md#ref-d09) · [Índice](#índice)

### D10

**Subnivel, nivel y epígrafo.**

El conjunto de subnivel (*sublevel set*) de altura $\alpha$ y el epígrafo (*epigraph*) son, respectivamente,

$$S_\alpha(f)=\{x:f(x)\leq\alpha\},\qquad \operatorname{epi}f=\{(x,t)\in X\times\mathbb R:f(x)\leq t\}.$$

El conjunto de nivel de altura $\alpha$ es $L_\alpha(f)=\{x:f(x)=\alpha\}$. En dos dimensiones, se habla de curvas de nivel.

[Ver en teoría — 2.2. Subniveles y epígrafo](Optimizacion_Teoria.md#ref-d10) · [Índice](#índice)

### D11

**Optimización discreta y continua.**

En la **optimización discreta**, las elecciones pertenecen a un conjunto discreto (cada punto está aislado). El conjunto factible suele ser finito, aunque demasiado grande para enumerarlo. En la **optimización continua**, las variables pueden variar en regiones continuas y normalmente hay infinitos candidatos: [programación lineal](Optimizacion_Teoria.md#29-programación-lineal-primera-formulación), programación no lineal, convexa, cuadrática y semidefinida.

[Ver en teoría — 2.3. Familias de problemas y modelización](Optimizacion_Teoria.md#ref-d11) · [Índice](#índice)

### D12

**Aplicación lineal y afín; programación no lineal.**

Una aplicación es **lineal** si $f(\alpha x+\beta y)=\alpha f(x)+\beta f(y)$ para escalares arbitrarios $\alpha,\beta\in\mathbb R$. En dimensión finita tiene la forma $f(x)=Ax$. Es **afín** si tiene la forma $f(x)=Ax+b$; conserva las combinaciones cuyos coeficientes suman uno. Un problema de programación lineal tiene objetivo y restricciones afines: los términos constantes se pueden trasladar al miembro derecho de las restricciones o sumar al objetivo sin cambiar sus minimizadores. Si aparece alguna función no afín, la formulación es no lineal.

[Ver en teoría — 2.3. Familias de problemas y modelización](Optimizacion_Teoria.md#ref-d12) · [Índice](#índice)

### D13

**Valor óptimo, argmin y conjunto óptimo.**

El **valor óptimo** es $p^*=\inf_{x\in M} f_0(x)$. El operador $\arg\min$ devuelve el conjunto de puntos donde se alcanza el [ínfimo](Optimizacion_Teoria.md#notación-matemática-básica), no su valor:

$$X_{\mathrm{opt}}=\operatorname*{argmin}_{x\in M} f_0(x)=\{x\in M:f_0(x)=p^*\}.$$

[Ver en teoría — 2.4. Valor óptimo, solución y optimalidad local](Optimizacion_Teoria.md#ref-d13) · [Índice](#índice)

### D14

**Mínimo global, local y estricto.**

Un punto $x^*\in M$ es un mínimo global si $f_0(x^*)\leq f_0(x)$ para todo $x\in M$. Es un mínimo local si existe $\varepsilon>0$ tal que la desigualdad se cumple para todo $x\in M\cap B_\varepsilon(x^*)$. Es estricto si la desigualdad es estricta para todos los demás puntos del conjunto correspondiente. Los máximos se definen invirtiendo las desigualdades.

[Ver en teoría — 2.4. Valor óptimo, solución y optimalidad local](Optimizacion_Teoria.md#ref-d14) · [Índice](#índice)

### D15

**Existencia de solución y problema no acotado.**

| Situación | Consecuencia |
|---|---|
| Problema infactible | $M=\varnothing$, $p^*=+\infty$ por convenio |
| No acotado inferiormente | $p^*=-\infty$ |
| Ínfimo finito no alcanzado | No hay minimizador |
| Óptimo alcanzado (solvable) | Existe $x^*\in M$ con $f_0(x^*)=p^*$ |

[Ver en teoría — 2.4. Valor óptimo, solución y optimalidad local](Optimizacion_Teoria.md#ref-d15) · [Índice](#índice)

### D16

**Gradiente.**

Para $f:\mathbb R^n\to\mathbb R$ diferenciable, el gradiente es el vector de derivadas parciales de primer orden:

$$\nabla f(x)=\left(\frac{\partial f}{\partial x_1},\ldots,\frac{\partial f}{\partial x_n}\right)^T.$$

[Ver en teoría — 2.6.1. Herramientas de cálculo para estudiar la optimalidad](Optimizacion_Teoria.md#ref-d16) · [Índice](#índice)

**Véase también:** [Punto estacionario](#d17) · [Dirección de descenso y derivada direccional](#d31).

### D17

**Punto estacionario.**

Es un punto donde $\nabla f(x)=0$.

[Ver en teoría — 2.6.1. Herramientas de cálculo para estudiar la optimalidad](Optimizacion_Teoria.md#ref-d17) · [Índice](#índice)

**Véase también:** [Gradiente](#d16).

### D18

**Matriz hessiana.**

Para $f\in C^2$ (derivadas parciales hasta orden dos continuas), la hessiana es la matriz simétrica

$$H_f(x)=\nabla^2f(x)=\left(\frac{\partial^2f}{\partial x_i\partial x_j}\right)_{ij}.$$

[Ver en teoría — 2.6.1. Herramientas de cálculo para estudiar la optimalidad](Optimizacion_Teoria.md#ref-d18) · [Índice](#índice)

**Véase también:** [Matrices definidas, semidefinidas e indefinidas](#d19) · [Newton multidimensional](#d41).

### D19

**Matrices definidas, semidefinidas e indefinidas.**

Una matriz simétrica $H$ es definida positiva ($H\succ0$) si $v^THv>0$ para todo $v\ne0$; semidefinida positiva ($H\succeq0$) si $v^THv\ge0$ para todo $v$. Las propiedades negativas se definen invirtiendo el signo. Es indefinida si la forma cuadrática toma valores positivos y negativos. Equivalentemente, para una matriz simétrica, estas propiedades se leen de los signos de sus autovalores. Una matriz es singular si no es invertible.

[Ver en teoría — 2.6.1. Herramientas de cálculo para estudiar la optimalidad](Optimizacion_Teoria.md#ref-d19) · [Índice](#índice)

**Véase también:** [Matriz hessiana](#d18).

### D20

**Punto de silla de una función.**

Punto estacionario con valores de la función tanto mayores como menores en cualquier entorno.

[Ver en teoría — 2.6.1. Herramientas de cálculo para estudiar la optimalidad](Optimizacion_Teoria.md#ref-d20) · [Índice](#índice)

### D21

**Mínimos cuadrados y residuo.**

Dados $A\in\mathbb R^{k\times n}$ y $b\in\mathbb R^k$, buscamos $x\in\mathbb R^n$ tal que $Ax$ se aproxime a $b$:

$$\boxed{\min_x\|Ax-b\|_2^2.}$$

La formulación usual considera $k\geq n$; el método también está definido para $k<n$. El vector $r=Ax-b$ es el **residuo**. Se aplica a ajuste de datos, estimación de parámetros y regresión.

[Ver en teoría — 2.7. Mínimos cuadrados (least squares)](Optimizacion_Teoria.md#ref-d21) · [Índice](#índice)

### D22

**Ecuaciones normales.**

El sistema $A^TAx^*=A^Tb$ recibe el nombre de **ecuaciones normales**. También significa que el residuo $Ax^*-b$ es ortogonal a todas las columnas de $A$.

[Ver en teoría — 2.7.3. Ecuaciones normales y solución](Optimizacion_Teoria.md#ref-d22) · [Índice](#índice)

### D23

**Mínimos cuadrados ponderados.**

Los mínimos cuadrados ponderados (*weighted least squares*) permiten dar distinto peso a las observaciones, por ejemplo ante errores con diferentes varianzas:

$$\min_x\sum_{i=1}^{k}w_i(a_i^Tx-b_i)^2=\min_x(Ax-b)^TW(Ax-b),\qquad w_i>0,$$

con $W=\operatorname{diag}(w_1,\ldots,w_k)$ y $a_i^T$ la fila $i$ de $A$.

[Ver en teoría — 2.8. Mínimos cuadrados ponderados y regularización](Optimizacion_Teoria.md#ref-d23) · [Índice](#índice)

### D24

**Regularización cuadrática.**

Regularizar consiste en añadir un término de penalización que favorece determinadas soluciones. En la regularización cuadrática se añade:

$$\boxed{\min_x\|Ax-b\|_2^2+\lambda\|x\|_2^2,\qquad \lambda>0.}$$

[Ver en teoría — 2.8. Mínimos cuadrados ponderados y regularización](Optimizacion_Teoria.md#ref-d24) · [Índice](#índice)

### D25

**Problema inverso y sistema subdeterminado.**

Un problema inverso busca recuperar las causas o parámetros a partir de sus efectos observados; por ejemplo, reconstruir la actividad eléctrica cardíaca a partir de medidas en la superficie corporal. Un sistema con menos ecuaciones que incógnitas ($k<n$) se denomina subdeterminado. Las restricciones o la información a priori ayudan a seleccionar una solución.

[Ver en teoría — 2.8. Mínimos cuadrados ponderados y regularización](Optimizacion_Teoria.md#ref-d25) · [Índice](#índice)

---

## Métodos iterativos sin restricciones

### D26

**Método iterativo, iterado y criterio de parada.**

Un **método iterativo** genera una sucesión $x_0,x_1,\ldots$ con el objetivo de aproximar una solución. Cada $x_k$ es un iterado y $x_0$ es el punto inicial. Un [criterio de parada](Optimizacion_Teoria.md#45-criterios-de-parada-y-lectura-de-resultados) es una condición que determina cuándo finalizar las iteraciones.

[Ver en teoría — 3.1. Iteraciones y existencia de solución](Optimizacion_Teoria.md#ref-d26) · [Índice](#índice)

### D27

**Descenso monótono.**

Una sucesión de iterados es de descenso monótono si $f(x_{k+1})\le f(x_k)$ para todo $k$; es estricta si se cumple $<$.

[Ver en teoría — 3.1. Iteraciones y existencia de solución](Optimizacion_Teoria.md#ref-d27) · [Índice](#índice)

### D28

**Compacidad.**

En $\mathbb R^n$, un conjunto es compacto si y solo si es cerrado y acotado.

[Ver en teoría — 3.1. Iteraciones y existencia de solución](Optimizacion_Teoria.md#ref-d28) · [Índice](#índice)

### D29

**Orden y tipos de convergencia.**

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

[Ver en teoría — 3.2. Orden de convergencia](Optimizacion_Teoria.md#ref-d29) · [Índice](#índice)

### D30

**Dirección de búsqueda y tamaño de paso.**

En cada iteración elegimos un vector de búsqueda no nulo $d_k$ (que determina la dirección y el sentido del desplazamiento) y un tamaño de paso $t_k>0$ (que escala ese vector). El esquema general es

$$\boxed{x_{k+1}=x_k+t_kd_k,\qquad t_k>0.}$$

El desplazamiento efectivo es $t_kd_k$ y su longitud euclídea es $t_k\|d_k\|_2$. Solo cuando $d_k$ es unitario coincide esa longitud con $t_k$.

[Ver en teoría — 3.3. Dirección de descenso y esquema general](Optimizacion_Teoria.md#ref-d30) · [Índice](#índice)

### D31

**Dirección de descenso y derivada direccional.**

En sentido amplio, una **dirección de descenso** es un vector $d\neq0$ para el que existe algún $t>0$ tal que $f(x+td)<f(x)$. Si $f$ es diferenciable, la **[derivada direccional](Optimizacion_Teoria.md#261-herramientas-de-cálculo-para-estudiar-la-optimalidad)** es $D_df(x)=\lim_{t\to0^+}[f(x+td)-f(x)]/t=\nabla f(x)^Td$. Una condición suficiente de descenso local de primer orden es

$$\boxed{\nabla f(x)^Td<0.}$$

[Ver en teoría — 3.3. Dirección de descenso y esquema general](Optimizacion_Teoria.md#ref-d31) · [Índice](#índice)

**Véase también:** [Gradiente](#d16) · [Condición de Armijo](#d33).

### D32

**Búsqueda lineal exacta.**

$$\phi_k(t)=f(x_k+td_k),\qquad t\geq0.$$

En la **búsqueda lineal exacta** (*exact line search*), elegimos un tamaño de paso que minimice esta función escalar:

$$t_k\in\operatorname*{argmin}_{t\geq0} \phi_k(t)=\operatorname*{argmin}_{t\geq0} f(x_k+td_k).$$

[Ver en teoría — 3.4. Exact line search](Optimizacion_Teoria.md#ref-d32) · [Índice](#índice)

### D33

**Condición de Armijo.**

En lugar del paso óptimo, se exige una disminución suficiente de la función:

$$\boxed{f(x_k+t_kd_k)\leq f(x_k)+\alpha t_k g_k^Td_k},\qquad 0<\alpha<1.$$

[Ver en teoría — 3.5. Backtracking line search y Armijo](Optimizacion_Teoria.md#ref-d33) · [Índice](#índice)

**Véase también:** [Dirección de descenso y derivada direccional](#d31) · [Búsqueda lineal por backtracking](#d34) · [Newton amortiguado](#d42).

### D34

**Búsqueda lineal por backtracking.**

Se comienza con $t=1$ y se reduce multiplicativamente mediante $t\leftarrow\beta t$, con $0<\beta<1$, hasta satisfacer Armijo.

[Ver en teoría — 3.5. Backtracking line search y Armijo](Optimizacion_Teoria.md#ref-d34) · [Índice](#índice)

**Véase también:** [Condición de Armijo](#d33).

### D35

**Método de región de confianza.**

En vez de elegir primero una dirección y luego su longitud, construimos un modelo local $m_k$ (una función sencilla que aproxima $f$ en torno a $x_k$) y buscamos un paso dentro de una región de radio $\delta_k>0$:

$$\boxed{\min_{\|d\|\leq\delta_k}m_k(d)},\qquad m_k(d)=f(x_k)+g_k^Td+\tfrac12 d^TB_kd.$$

[Ver en teoría — 3.6. Métodos de región de confianza (trust region)](Optimizacion_Teoria.md#ref-d35) · [Índice](#índice)

### D36

**Descenso del gradiente.**

El método utiliza la dirección $d_k=-g_k$. Siempre que $g_k\neq0$,

$$g_k^Td_k=-\|g_k\|_2^2<0.$$

El método es

$$\boxed{x_{k+1}=x_k-t_k\nabla f(x_k).}$$

[Ver en teoría — 3.7. Gradient descent y steepest descent](Optimizacion_Teoria.md#ref-d36) · [Índice](#índice)

### D37

**Paso Barzilai–Borwein BB2.**

$$s_{k-1}=x_k-x_{k-1},\qquad y_{k-1}=g_k-g_{k-1}.$$

**Definición (paso Barzilai–Borwein BB2).** La variante BB2 elige

$$\boxed{t_k^{BB2}=\frac{s_{k-1}^Ty_{k-1}}{y_{k-1}^Ty_{k-1}}.}$$

Requiere $y_{k-1}\neq0$ y $s_{k-1}^Ty_{k-1}>0$ para obtener un paso positivo. Pueden imponerse cotas y recurrir a un paso alternativo si falla la condición. La dirección sigue siendo $-g_k$, pero el paso incorpora información de curvatura de las iteraciones previas. No garantiza descenso monótono.

[Ver en teoría — 3.8. Paso Barzilai–Borwein (BB2)](Optimizacion_Teoria.md#ref-d37) · [Índice](#índice)

### D38

**Newton escalar para raíces y optimización.**

Para resolver $F(x)=0$, Newton usa la aproximación lineal $F(x_k)+F'(x_k)(x-x_k)$ y obtiene

$$\boxed{x_{k+1}=x_k-\frac{F(x_k)}{F'(x_k)}.}$$

Para minimizar $f$, tomamos $F=f'$, con lo que

$$x_{k+1}=x_k-\frac{f'(x_k)}{f''(x_k)}.$$

[Ver en teoría — 3.9. Newton en una dimensión: búsqueda de raíces](Optimizacion_Teoria.md#ref-d38) · [Índice](#índice)

### D39

**Método de la secante.**

Si no se dispone de $F'$, se aproxima mediante

$$F'(x_k)\approx\frac{F(x_k)-F(x_{k-1})}{x_k-x_{k-1}}.$$

Al sustituir en Newton se obtiene

$$\boxed{x_{k+1}=x_k-F(x_k)\frac{x_k-x_{k-1}}{F(x_k)-F(x_{k-1})}.}$$

Requiere dos puntos iniciales y diferencias no nulas. Aplicado a $F=f'$, evita calcular explícitamente $f''$. Esta idea motiva las ecuaciones secantes de [quasi-Newton](Optimizacion_Teoria.md#313-quasi-newton-idea-general) en dimensión superior.

[Ver en teoría — 3.10. Método de la secante](Optimizacion_Teoria.md#ref-d39) · [Índice](#índice)

### D40

**Matriz jacobiana.**

Para una aplicación diferenciable $F:\mathbb R^n\to\mathbb R^m$, $J_F(x)_{ij}=\partial F_i(x)/\partial x_j$.

[Ver en teoría — 3.11. Newton multidimensional: dos interpretaciones](Optimizacion_Teoria.md#ref-d40) · [Índice](#índice)

### D41

**Newton multidimensional.**

Para resolver un sistema $F(x)=0$, Newton calcula $J_F(x_k)d_k=-F(x_k)$ y actualiza $x_{k+1}=x_k+d_k$. Para optimización, con $F=\nabla f$, $g_k=\nabla f(x_k)$ y $H_k=\nabla^2 f(x_k)$, Newton resuelve:

$$\boxed{H_kd_k=-g_k,\qquad x_{k+1}=x_k+d_k.}$$

Formalmente $d_k=-H_k^{-1}g_k$ si la matriz es invertible.

[Ver en teoría — 3.11. Newton multidimensional: dos interpretaciones](Optimizacion_Teoria.md#ref-d41) · [Índice](#índice)

**Véase también:** [Matriz hessiana](#d18) · [Newton amortiguado](#d42).

### D42

**Newton amortiguado.**

Newton amortiguado usa

$$\boxed{x_{k+1}=x_k+t_kd_k,\qquad H_kd_k=-g_k.}$$

[Armijo](Optimizacion_Teoria.md#35-backtracking-line-search-y-armijo) permite reducir el paso cuando el completo no produce suficiente descenso. En la variante protegida, si la dirección de Newton es no finita, el sistema no se puede resolver fiablemente o $g_k^Td_k\geq0$, se sustituye por $-g_k$. El gradiente debe comprobarse antes de ese test, pues en un punto estacionario no se necesita buscar [dirección de descenso](Optimizacion_Teoria.md#33-dirección-de-descenso-y-esquema-general).

[Ver en teoría — 3.12. Damped Newton y salvaguardas](Optimizacion_Teoria.md#ref-d42) · [Índice](#índice)

**Véase también:** [Newton multidimensional](#d41) · [Condición de Armijo](#d33).

### D43

**Hessiana Lipschitz y norma matricial inducida.**

La hessiana es Lipschitz en un conjunto si existe $L_2\ge0$ tal que $\|H(x)-H(y)\|_2\le L_2\|x-y\|_2$ para todos los puntos del conjunto; la norma matricial es la inducida por la euclídea, $\|A\|_2=\sup_{\|v\|_2=1}\|Av\|_2$.

[Ver en teoría — 3.12. Damped Newton y salvaguardas](Optimizacion_Teoria.md#ref-d43) · [Índice](#índice)

### D44

**Método quasi-Newton.**

En lugar de recalcular una matriz de derivadas en cada iteración se construye una aproximación y se actualiza con diferencias observadas. Para optimización, $B_k\approx H_k$ y

$$B_kd_k=-g_k,\qquad x_{k+1}=x_k+t_kd_k.$$

[Ver en teoría — 3.13. Quasi-Newton: idea general](Optimizacion_Teoria.md#ref-d44) · [Índice](#índice)

### D45

**Ecuación secante multidimensional.**

Dados $s_k=x_{k+1}-x_k$ e $y_k=g_{k+1}-g_k$, la condición $B_{k+1}s_k=y_k$ exige que la nueva aproximación de la hessiana reproduzca el cambio de gradiente observado. Para una aproximación de la jacobiana de un sistema $F(x)=0$, se usa la diferencia $F(x_{k+1})-F(x_k)$ en lugar de $y_k$. La actualización debe conservar, en lo posible, las propiedades deseadas de la matriz y no modificarla más de lo necesario.

[Ver en teoría — 3.13. Quasi-Newton: idea general](Optimizacion_Teoria.md#ref-d45) · [Índice](#índice)

**Véase también:** [BFGS y condición de curvatura](#d47).

### D46

**Actualización de Broyden.**

$$s_k=x_{k+1}-x_k,\qquad q_k=F(x_{k+1})-F(x_k).$$

**Definición (actualización de Broyden).** Una actualización de rango uno añade una matriz $uv^T$ (su rango es como máximo uno). La actualización de Broyden es

$$\boxed{B_{k+1}=B_k+\frac{(q_k-B_ks_k)s_k^T}{s_k^Ts_k}.}$$

[Ver en teoría — 3.14. Broyden: actualización de la jacobiana](Optimizacion_Teoria.md#ref-d46) · [Índice](#índice)

### D47

**BFGS y condición de curvatura.**

El método Broyden–Fletcher–Goldfarb–Shanno se especializa en optimización. Se busca una aproximación simétrica y, en condiciones adecuadas, definida positiva. Definimos

$$s_k=x_{k+1}-x_k=t_kd_k,\qquad y_k=g_{k+1}-g_k$$

La ecuación secante es

$$\boxed{B_{k+1}s_k=y_k.}$$

La actualización de la hessiana aproximada es

$$\boxed{B_{k+1}=B_k+\frac{y_ky_k^T}{y_k^Ts_k}-\frac{B_ks_ks_k^TB_k}{s_k^TB_ks_k}.}$$

La actualización es de rango dos. Si $B_k\succ0$ y se cumple la **condición de curvatura** $y_k^Ts_k>0$, la nueva matriz sigue siendo definida positiva. Esta condición es necesaria para que una matriz definida positiva satisfaga la ecuación secante, ya que $y_k^Ts_k=s_k^TB_{k+1}s_k>0$.

Para actualizar directamente la inversa aproximada $P_k=B_k^{-1}$, definimos $r_k=1/(y_k^Ts_k)$ y usamos

$$\boxed{P_{k+1}=(I-r_ks_ky_k^T)P_k(I-r_ky_ks_k^T)+r_ks_ks_k^T.}$$

[Ver en teoría — 3.15. BFGS: aproximación de la hessiana](Optimizacion_Teoria.md#ref-d47) · [Índice](#índice)

**Véase también:** [Ecuación secante multidimensional](#d45) · [Condiciones de Wolfe](#d51).

### D48

**Norma de Frobenius.**

Para una matriz $A$, $\|A\|_F=\sqrt{\sum_{ij}|a_{ij}|^2}$.

[Ver en teoría — 3.15. BFGS: aproximación de la hessiana](Optimizacion_Teoria.md#ref-d48) · [Índice](#índice)

### D49

**Actualización DFP.**

**DFP (Davidon–Fletcher–Powell)**:

$$B_+= (I-\rho ys^T)B(I-\rho sy^T)+\rho yy^T,\qquad \rho=1/(y^Ts).$$

Esta matriz es simétrica, satisface $B_+s=y$ y conserva la positividad si $B\succ0$ y $y^Ts>0$. Se distingue de la actualización BFGS de la hessiana.

[Ver en teoría — 3.15. BFGS: aproximación de la hessiana](Optimizacion_Teoria.md#ref-d49) · [Índice](#índice)

### D50

**L-BFGS.**

Esta variante conserva un número limitado $\ell$ de pares recientes $(s_i,y_i)$ en vez de una matriz densa, con almacenamiento $O(\ell n)$, útil en gran dimensión.

[Ver en teoría — 3.15. BFGS: aproximación de la hessiana](Optimizacion_Teoria.md#ref-d50) · [Índice](#índice)

### D51

**Condiciones de Wolfe.**

Para una [dirección de descenso](Optimizacion_Teoria.md#33-dirección-de-descenso-y-esquema-general) $d$, un paso $t>0$ satisface las condiciones de Wolfe si cumple Armijo con $0<c_1<1$ y $\nabla f(x+td)^Td\ge c_2\nabla f(x)^Td$, donde $c_1<c_2<1$. La segunda es la condición de curvatura.

[Ver en teoría — 3.15. BFGS: aproximación de la hessiana](Optimizacion_Teoria.md#ref-d51) · [Índice](#índice)

**Véase también:** [BFGS y condición de curvatura](#d47).

---

## Solvers y otros conceptos

### D52

**Solver y orden de los métodos.**

Un **solver** es una implementación de un algoritmo numérico para resolver una clase de problemas. Los métodos de orden cero utilizan solo valores de la función; los de primer orden utilizan también el [gradiente](Optimizacion_Teoria.md#261-herramientas-de-cálculo-para-estudiar-la-optimalidad) y los de segundo orden incorporan derivadas segundas. Un método [quasi-Newton](Optimizacion_Teoria.md#313-quasi-newton-idea-general) aproxima la información de segundo orden sin evaluarla directamente.

[Ver en teoría — 4.1. Clasificación de solvers](Optimizacion_Teoria.md#ref-d52) · [Índice](#índice)

### D53

**Sección áurea e interpolación parabólica.**

La sección áurea reduce un intervalo usando comparaciones de valores interiores; la interpolación parabólica ajusta una parábola a puntos evaluados para estimar su vértice.

[Ver en teoría — 4.1. Clasificación de solvers](Optimizacion_Teoria.md#ref-d53) · [Índice](#índice)

### D54

**Nelder–Mead.**

Método de orden cero que modifica un conjunto de $n+1$ puntos para buscar un mínimo local; se desarrolla en 4.2.

[Ver en teoría — 4.1. Clasificación de solvers](Optimizacion_Teoria.md#ref-d54) · [Índice](#índice)

### D55

**Simplex geométrico, envolvente convexa, independencia afín y centroide.**

Es la envolvente convexa de $n+1$ puntos afínmente independientes en dimensión $n$ (segmento, triángulo, tetraedro...). La envolvente convexa de un conjunto de puntos es el conjunto de todas sus combinaciones convexas; la independencia afín de $v_0,\ldots,v_n$ significa que $v_1-v_0,\ldots,v_n-v_0$ son linealmente independientes. El centroide de $r$ puntos es su media aritmética $c=\frac1r\sum_{i=1}^r x_i$.

[Ver en teoría — 4.2. Nelder–Mead](Optimizacion_Teoria.md#ref-d55) · [Índice](#índice)

### D56

**Función de Rosenbrock.**

La **función de Rosenbrock** es una función de prueba (*benchmark*) para comparar el comportamiento de algoritmos de optimización:

$$f(x,y)=100(y-x^2)^2+(1-x)^2.$$

[Ver en teoría — 4.4. Función de Rosenbrock como problema de prueba](Optimizacion_Teoria.md#ref-d56) · [Índice](#índice)

### D57

**Coercividad.**

Una función es coerciva si $f(x)\to+\infty$ cuando $\|x\|_2\to\infty$. Coercividad no implica convexidad.

[Ver en teoría — 5.3. Ejercicio 3: una función no convexa dependiente de parámetros](Optimizacion_Teoria.md#ref-d57) · [Índice](#índice)

---

## Convexidad y reformulación

### D58

**Conjunto convexo y combinación convexa.**

Una combinación convexa de dos puntos es $\theta x+(1-\theta)y$, con $\theta\in[0,1]$. Un conjunto $C\subseteq\mathbb R^n$ es convexo si

$$\forall x,y\in C,\quad\forall\theta\in[0,1],\quad \theta x+(1-\theta)y\in C.$$

Esto significa que el segmento entre dos puntos del conjunto queda contenido en él. Más generalmente, una combinación convexa finita es $\sum_{i=1}^N\alpha_i v_i$ con $\alpha_i\ge0$, $\sum_i\alpha_i=1$.

[Ver en teoría — 7.1. Conjuntos y funciones convexas](Optimizacion_Teoria.md#ref-d58) · [Índice](#índice)

**Véase también:** [Función convexa](#d59).

### D59

**Función convexa.**

Una función $f$ con dominio convexo es convexa si, para cualesquiera $x,y$ de su dominio y $\theta\in[0,1]$,

$$\boxed{f(\theta x+(1-\theta)y)\leq\theta f(x)+(1-\theta)f(y).}$$

[Ver en teoría — 7.1. Conjuntos y funciones convexas](Optimizacion_Teoria.md#ref-d59) · [Índice](#índice)

**Véase también:** [Conjunto convexo y combinación convexa](#d58) · [Convexidad estricta y concavidad](#d60) · [Problema de optimización convexa](#d70).

### D60

**Convexidad estricta y concavidad.**

Si la desigualdad es estricta para $x\neq y$ y $0<\theta<1$, la función es estrictamente convexa. Una función $f$ es cóncava si $-f$ es convexa, o equivalentemente si satisface la desigualdad inversa. Una función escalar afín satisface la igualdad y es a la vez convexa y cóncava.

[Ver en teoría — 7.1. Conjuntos y funciones convexas](Optimizacion_Teoria.md#ref-d60) · [Índice](#índice)

**Véase también:** [Función convexa](#d59).

### D61

**Imagen y preimagen de un conjunto.**

La imagen de $C\subseteq\mathbb R^n$ es $T(C)=\{T(x):x\in C\}$; la preimagen de $D\subseteq\mathbb R^m$ es $T^{-1}(D)=\{x\in\mathbb R^n:T(x)\in D\}$.

[Ver en teoría — 7.2.1. Intersección, cambios afines y subniveles](Optimizacion_Teoria.md#ref-d61) · [Índice](#índice)

### D62

**Hiperplano y semiespacio cerrado.**

Para $a\ne0$, la igualdad $a^Tx=b$ define un **hiperplano** y la desigualdad $a^Tx\le b$ un **semiespacio cerrado**.

[Ver en teoría — 7.2.1. Intersección, cambios afines y subniveles](Optimizacion_Teoria.md#ref-d62) · [Índice](#índice)

### D63

**Función indicadora extendida.**

$$I_C(x)=\begin{cases}0&x\in C,\\+\infty&x\notin C.\end{cases}$$

Se llama **función indicadora extendida**, y también se escribe $1_C$. No debe confundirse con la indicadora usual que toma valores 0 y 1.

[Ver en teoría — 7.2.3. Indicadora extendida, función soporte y norma dual](Optimizacion_Teoria.md#ref-d63) · [Índice](#índice)

**Véase también:** [Función soporte](#d64).

### D64

**Función soporte.**

Otra forma de representar un conjunto mediante una función consiste en medir hasta dónde se extiende en cada dirección. La **función soporte** de $C\subseteq\mathbb R^n$ es

$$S_C(y)=\sup_{x\in C}y^Tx=\sup_{x\in\mathbb R^n}\{y^Tx-I_C(x)\}.$$

[Ver en teoría — 7.2.3. Indicadora extendida, función soporte y norma dual](Optimizacion_Teoria.md#ref-d64) · [Índice](#índice)

**Véase también:** [Norma dual](#d65) · [Función indicadora extendida](#d63).

### D65

**Norma dual.**

Cuando el conjunto $C$ es la bola unidad $B$ de una norma, su función soporte recibe un nombre especial: **norma dual**. La identidad completa es

$$\boxed{\|y\|_* = \sup_{\|x\|\le1}y^Tx=\sup_{x\in\mathbb R^n}\{y^Tx-1_B(x)\}=S_B(y).}$$

[Ver en teoría — 7.2.3. Indicadora extendida, función soporte y norma dual](Optimizacion_Teoria.md#ref-d65) · [Índice](#índice)

**Véase también:** [Función soporte](#d64).

### D66

**Ínfimo parcial y convexidad conjunta.**

Otra operación útil es reducir la dimensión de un problema. Sea $f:\mathbb R^n\times\mathbb R^p\to(-\infty,+\infty]$ conjuntamente convexa (es decir, convexa respecto al vector concatenado $(x,y)$). Definimos el ínfimo parcial respecto de $y$:

$$g(x)=\inf_{y\in\mathbb R^p}f(x,y).$$

[Ver en teoría — 7.2.4. Eliminación de variables mediante el ínfimo parcial](Optimizacion_Teoria.md#ref-d66) · [Índice](#índice)

### D67

**Restricción activa, inactiva y redundante.**

En un punto factible $x$, la restricción $f_i(x)\leq0$ es **activa** si $f_i(x)=0$, e **inactiva** si $f_i(x)<0$. Las igualdades están activas en todos los puntos factibles. Una restricción es **redundante** si su eliminación no modifica $M$; no es lo mismo que ser inactiva en un punto concreto.

[Ver en teoría — 7.3. Restricciones activas, inactivas y redundantes](Optimizacion_Teoria.md#ref-d67) · [Índice](#índice)

**Véase también:** [Variable de holgura](#d69) · [Condiciones de Karush–Kuhn–Tucker (KKT)](#d84).

### D68

**Problemas equivalentes.**

Dos problemas son equivalentes cuando las soluciones de uno se pueden recuperar a partir de las del otro y viceversa. No tienen necesariamente el mismo [valor óptimo](Optimizacion_Teoria.md#24-valor-óptimo-solución-y-optimalidad-local).

[Ver en teoría — 7.4. Problemas equivalentes: transformaciones, holguras y epígrafo](Optimizacion_Teoria.md#ref-d68) · [Índice](#índice)

### D69

**Variable de holgura.**

$$f_i(x)\leq0\iff \exists s_i\geq0:\ f_i(x)+s_i=0.$$

Para una desigualdad $f_i(x)\le b_i$, la variable de holgura es la variable auxiliar no negativa $s_i=b_i-f_i(x)$: mide cuánto falta para alcanzar el límite. Su valor depende del punto $x$: dado un $x$ factible, su valor queda determinado de forma única. En el problema ampliado $(x,s)$ se trata como otra variable de decisión, ligada a $x$ por la igualdad. Si $s_i=0$ la restricción original es activa; si $s_i>0$, inactiva.

[Ver en teoría — 7.4. Problemas equivalentes: transformaciones, holguras y epígrafo](Optimizacion_Teoria.md#ref-d69) · [Índice](#índice)

**Véase también:** [Restricción activa, inactiva y redundante](#d67) · [Programación lineal y forma estándar del simplex](#d71).

### D70

**Problema de optimización convexa.**

Consiste en minimizar una función convexa sobre un conjunto factible convexo. Una [formulación estándar](Optimizacion_Teoria.md#21-formulación-dominio-efectivo-y-factibilidad) que garantiza estas propiedades es

$$\boxed{\begin{aligned}\min_x\quad &f_0(x)\\\text{s.a.}\quad &f_i(x)\leq0,\quad i=1,\ldots,m,\\&Ax=b.\end{aligned}}$$

Las funciones $f_0,f_1,\ldots,f_m$ deben ser convexas y las igualdades afines. El conjunto factible es convexo por ser la intersección del dominio común, los subniveles $S_0(f_i)$ y el conjunto afín $\{x:Ax=b\}$.

[Ver en teoría — 7.5. Problema convexo en forma estándar](Optimizacion_Teoria.md#ref-d70) · [Índice](#índice)

**Véase también:** [Función convexa](#d59).

---

## Programación lineal y simplex

### D71

**Programación lineal y forma estándar del simplex.**

La función objetivo y las restricciones son afines:

$$\begin{aligned}\min_x\quad &c^Tx+d\\\text{s.a.}\quad &Gx\leq g,\\&Ax=b.\end{aligned}$$

La constante $d$ puede eliminarse sin cambiar los minimizadores. Dos formas frecuentes son la forma de desigualdades ($Gx\leq g$) y la **[forma estándar](Optimizacion_Teoria.md#21-formulación-dominio-efectivo-y-factibilidad) del [simplex](Optimizacion_Teoria.md#710-método-simplex-ejemplo-paso-a-paso-tableau-y-algoritmo-general)**:

$$\boxed{\min_x c^Tx\quad\text{s.a. } Ax=b,\ x\geq0.}$$

[Ver en teoría — 7.7. Programación lineal (LP)](Optimizacion_Teoria.md#ref-d71) · [Índice](#índice)

**Véase también:** [Variable de holgura](#d69).

### D72

**Poliedro y politopo.**

Un poliedro es la intersección de un número finito de [semiespacios](Optimizacion_Teoria.md#721-intersección-cambios-afines-y-subniveles) cerrados y, eventualmente, hiperplanos. Un poliedro acotado no vacío es un politopo.

[Ver en teoría — 7.8. Geometría y teorema de los vértices](Optimizacion_Teoria.md#ref-d72) · [Índice](#índice)

### D73

**Vértice, punto extremo, cara y arista.**

Un punto $v$ de un conjunto convexo es extremo si no puede escribirse como combinación convexa estricta de dos puntos distintos del conjunto. Una cara es la intersección del poliedro con un hiperplano de soporte (uno que lo toca y deja el poliedro en uno de sus semiespacios); una arista es una cara de dimensión uno.

[Ver en teoría — 7.8. Geometría y teorema de los vértices](Optimizacion_Teoria.md#ref-d73) · [Índice](#índice)

**Véase también:** [Base, solución básica factible y degeneración](#d74).

### D74

**Base, solución básica factible y degeneración.**

**Definiciones y teorema.** Sea $A$ una matriz $m\times n$ de rango $m$.

- **Solución básica.** Se eligen $m$ columnas de $A$ que formen una matriz $B$ invertible, se anulan las otras $n-m$ variables y se toma $\mathbf{x}_B=B^{-1}b$.
- **Solución básica factible (SBF).** Es una solución básica que además cumple $\mathbf{x}_B\ge 0$.

Las variables no básicas se fijan en cero; las básicas se calculan y también pueden resultar nulas. Una SBF es **degenerada** si alguna de sus variables básicas vale cero.

[Ver en teoría — 7.9.2. Cómo identificar un vértice mediante dos variables nulas](Optimizacion_Teoria.md#ref-d74) · [Índice](#índice)

**Véase también:** [Vértice, punto extremo, cara y arista](#d73) · [Costes reducidos](#d75).

### D75

**Costes reducidos.**

En el problema $\min c^Tz$ sujeto a $Az=b$, $z\ge0$, con base $B$ y columnas no básicas $N$, los costes reducidos son:

$$\boxed{\bar c_N=c_N-N^TB^{-T}c_B.}$$

Cada coste reducido mide el cambio en el objetivo por unidad que aumenta la variable no básica correspondiente, mientras se mantienen en cero las demás y se ajustan las básicas para cumplir las ecuaciones.

[Ver en teoría — 7.10.10. Formulación matricial general: de dónde salen los costes reducidos](Optimizacion_Teoria.md#ref-d75) · [Índice](#índice)

**Véase también:** [Base, solución básica factible y degeneración](#d74).

---

## Dualidad lagrangiana y KKT

### D76

**Problema primal.**

Llamamos primal al [problema original](Optimizacion_Teoria.md#21-formulación-dominio-efectivo-y-factibilidad):

$$\begin{aligned}
\min_{x\in\mathbb R^n}\quad &f_0(x)\\
\text{s.a.}\quad &f_i(x)\leq0,\quad i=1,\ldots,m,\\
&h_j(x)=0,\quad j=1,\ldots,p.
\end{aligned}$$

Su dominio común y su conjunto factible son, respectivamente,

$$D=\bigcap_{i=0}^m\operatorname{dom} f_i\ \cap\ \bigcap_{j=1}^p\operatorname{dom} h_j,$$

$$M=\{x\in D:f_i(x)\leq0,\ h_j(x)=0\ \forall i,j\},\qquad p^*=\inf_{x\in M} f_0(x).$$

[Ver en teoría — 7.14. Del ejemplo a la formulación general](Optimizacion_Teoria.md#ref-d76) · [Índice](#índice)

**Véase también:** [Lagrangiana y multiplicadores de Lagrange](#d77).

### D77

**Lagrangiana y multiplicadores de Lagrange.**

Para cada desigualdad introducimos un peso $\lambda_i$ y para cada igualdad un peso $\nu_j$. Sumamos todas sus contribuciones al objetivo original:

$$\boxed{L(x,\lambda,\nu)=f_0(x)+\sum_{i=1}^{m}\lambda_i f_i(x)+\sum_{j=1}^{p}\nu_j h_j(x).}$$

La función $L:D\times\mathbb R^m\times\mathbb R^p\to\mathbb R$ se denomina **función lagrangiana**. Su dominio es $D\times\mathbb R^m\times\mathbb R^p$; todavía no hemos impuesto el signo de los multiplicadores. Los vectores $\lambda$ y $\nu$ se llaman variables duales o vectores de multiplicadores de Lagrange.

Si escribimos $f(x)=(f_1(x),\ldots,f_m(x))^T$ y $h(x)=(h_1(x),\ldots,h_p(x))^T$, la misma expresión es

$$L(x,\lambda,\nu)=f_0(x)+\lambda^Tf(x)+\nu^Th(x).$$

[Ver en teoría — 7.14.1. Incorporar todas las restricciones: la lagrangiana](Optimizacion_Teoria.md#ref-d77) · [Índice](#índice)

**Véase también:** [Problema primal](#d76) · [Función dual de Lagrange](#d78) · [Punto de silla primal-dual](#d83) · [Condiciones de Karush–Kuhn–Tucker (KKT)](#d84).

### D78

**Función dual de Lagrange.**

$$\boxed{g(\lambda,\nu)=\inf_{x\in D}L(x,\lambda,\nu)=\inf_{x\in D}\left(f_0(x)+\sum_{i=1}^{m}\lambda_i f_i(x)+\sum_{j=1}^{p}\nu_j h_j(x)\right).}$$

Su codominio es $\mathbb R\cup\{-\infty\}$ y se define para $(\lambda,\nu)\in\mathbb R^m\times\mathbb R^p$. El requisito $\lambda\geq0$ se necesita para obtener cotas, no para escribir la función.

[Ver en teoría — 7.14.2. Eliminar la variable primal: la función dual](Optimizacion_Teoria.md#ref-d78) · [Índice](#índice)

**Véase también:** [Lagrangiana y multiplicadores de Lagrange](#d77) · [Problema dual y factibilidad dual](#d79).

### D79

**Problema dual y factibilidad dual.**

$$\boxed{d^*=\sup_{\lambda\geq0,\ \nu\in\mathbb R^p}g(\lambda,\nu).}$$

Un punto es **dual factible** si $\lambda\geq0$ y $g(\lambda,\nu)>-\infty$. La segunda condición equivale a pertenecer a

$$\operatorname{dom}(-g)=\{(\lambda,\nu):g(\lambda,\nu)>-\infty\}.$$

[Ver en teoría — 7.16. Problema dual, brecha de dualidad y certificados de optimalidad](Optimizacion_Teoria.md#ref-d79) · [Índice](#índice)

**Véase también:** [Función dual de Lagrange](#d78) · [Dualidad débil, fuerte y brecha de dualidad](#d80).

### D80

**Dualidad débil, fuerte y brecha de dualidad.**

Como todas las cotas duales son menores o iguales que $p^*$, su [supremo](Optimizacion_Teoria.md#notación-matemática-básica) también lo es:

$$\boxed{d^*\leq p^*.}$$

Este resultado se llama **dualidad débil** y siempre se cumple. Si $d^*=p^*$, hablamos de **dualidad fuerte**. Para garantizar la igualdad hacen falta condiciones adicionales: la convexidad sola no basta en general. Tampoco se debe confundir igualdad de valores óptimos con existencia de multiplicadores óptimos que alcancen el supremo.

Si ambos valores son finitos, $p^*-d^*\geq0$ es la brecha de dualidad óptima. En la práctica, no necesitamos conocer ninguno de ellos para acotar la calidad de un candidato. Para cualquier $x\in M$ y cualquier punto dual factible,

$$\boxed{g(\lambda,\nu)\leq d^*\leq p^*\leq f_0(x).}$$

[Ver en teoría — 7.16. Problema dual, brecha de dualidad y certificados de optimalidad](Optimizacion_Teoria.md#ref-d80) · [Índice](#índice)

**Véase también:** [Problema dual y factibilidad dual](#d79) · [Condición de Slater](#d82).

### D81

**Interior relativo y envolvente afín.**

Denotamos por $\operatorname{aff}D$ la envolvente afín de $D$, es decir, el menor subespacio afín que contiene a $D$. El interior relativo es

$$\operatorname{relint}D=\{x\in D:\exists\varepsilon>0,\ B_\varepsilon(x)\cap\operatorname{aff}D\subseteq D\}.$$

[Ver en teoría — 7.16.2. Dualidad fuerte: la condición de Slater y el interior relativo](Optimizacion_Teoria.md#ref-d81) · [Índice](#índice)

**Véase también:** [Condición de Slater](#d82).

### D82

**Condición de Slater.**

Consideremos un [problema convexo en forma estándar](Optimizacion_Teoria.md#75-problema-convexo-en-forma-estándar), con objetivo y desigualdades convexas e igualdades afines $Ax=b$. Si existe un punto $\bar x\in\operatorname{relint}D$ tal que

$$\boxed{f_i(\bar x)<0\quad (i=1,\ldots,m),\qquad A\bar x=b,}$$

entonces hay dualidad fuerte: $d^*=p^*$. Si además $p^*$ es finito, el supremo dual se alcanza en algún par de multiplicadores $(\lambda^*,\nu^*)$.

[Ver en teoría — 7.16.2. Dualidad fuerte: la condición de Slater y el interior relativo](Optimizacion_Teoria.md#ref-d82) · [Índice](#índice)

**Véase también:** [Interior relativo y envolvente afín](#d81) · [Dualidad débil, fuerte y brecha de dualidad](#d80) · [Condiciones de Karush–Kuhn–Tucker (KKT)](#d84).

### D83

**Punto de silla primal-dual.**

**Punto de silla primal-dual.** Supongamos que los óptimos primal y dual se alcanzan y hay dualidad fuerte. Entonces, para todo $x\in D$ y todo $\lambda\geq0$,

$$\boxed{L(x^*,\lambda)\leq L(x^*,\lambda^*)\leq L(x,\lambda^*).}$$

[Ver en teoría — 7.16.3. Caracterización max-min y punto de silla de la lagrangiana](Optimizacion_Teoria.md#ref-d83) · [Índice](#índice)

**Véase también:** [Lagrangiana y multiplicadores de Lagrange](#d77).

### D84

**Condiciones de Karush–Kuhn–Tucker (KKT).**

Usaremos la misma convención de signos de todo este capítulo: minimizamos $f_0$, las desigualdades son $f_i\leq0$ y sumamos $\lambda_i f_i$ a $L$. Para funciones diferenciables y un punto $x^*$ interior al dominio común $D$, las condiciones se escriben:

| Condición | Expresión | Interpretación |
|---|---|---|
| Factibilidad primal | $f_i(x^*)\leq0,\ h_j(x^*)=0$ | La decisión satisface el problema original. |
| Factibilidad dual (signo) | $\lambda_i^*\geq0$, $\nu_j^*\in\mathbb R$ | Los multiplicadores de desigualdad no pueden ser negativos; los de igualdad son libres. |
| Holgura complementaria | $\lambda_i^* f_i(x^*)=0$ | Las restricciones que tienen margen no contribuyen a la estacionariedad. |
| Estacionariedad | $\nabla_x L(x^*,\lambda^*,\nu^*)=0$ | El objetivo y las restricciones ponderadas equilibran sus gradientes. |

Expandiendo la última ecuación, obtenemos

$$\boxed{\nabla f_0(x^*)+\sum_{i=1}^m\lambda_i^*\nabla f_i(x^*)+\sum_{j=1}^p\nu_j^*\nabla h_j(x^*)=0.}$$

[Ver en teoría — 7.16.4. Las cuatro condiciones de Karush-Kuhn-Tucker (KKT)](Optimizacion_Teoria.md#ref-d84) · [Índice](#índice)

**Véase también:** [Lagrangiana y multiplicadores de Lagrange](#d77) · [Condición de Slater](#d82) · [Restricción activa, inactiva y redundante](#d67).

### D85

**Precios sombra.**

**Precios sombra.** Los pesos óptimos miden la variación marginal del valor óptimo al aumentar el término independiente de una restricción. Mientras la misma base siga siendo óptima, el cambio del valor es el multiplicador por el cambio del término independiente.

[Ver en teoría — 7.17. Volver al simplex: el dual de un programa lineal, paso a paso](Optimizacion_Teoria.md#ref-d85) · [Índice](#índice)
