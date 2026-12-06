# Optimización determinista

**Master's Degree in Modelling for Science and Engineering — UAB, 2026–2027**
Manual autocontenido de teoría y métodos numéricos.

**Tercera edición — 65 figuras, definiciones formales, demostraciones y ejemplos reproducibles.** Las gráficas ilustran funciones y algoritmos matemáticos; los resultados de MATLAB que requieren ejecución se indican como tales.

## Índice

1. [Formulación de problemas de optimización](#1-formulación-de-problemas-de-optimización)
2. [Convexidad y condiciones de optimalidad](#2-convexidad-y-condiciones-de-optimalidad)
3. [Mínimos cuadrados y programación lineal](#3-mínimos-cuadrados-y-programación-lineal)
4. [Métodos iterativos y búsqueda de paso](#4-métodos-iterativos-y-búsqueda-de-paso)
5. [Métodos de optimización sin restricciones](#5-métodos-de-optimización-sin-restricciones)
6. [Dualidad lagrangiana](#6-dualidad-lagrangiana)
7. [Conexión con MATLAB](#7-conexión-con-matlab)
8. [Síntesis y ejercicios de referencia](#8-síntesis-y-ejercicios-de-referencia)

**Objetivo.** Aprender a formular problemas de optimización, reconocer su estructura, demostrar propiedades de las soluciones y escoger algoritmos adecuados.

**Cómo leer el manual.** Las definiciones introducen los conceptos fundamentales; los resultados incluyen sus hipótesis, y los ejemplos desarrollan los cálculos. Las secciones pueden consultarse mediante el índice.

### Notación matemática básica

**Definición (producto escalar y normas).** Para $u,v\in\mathbb R^n$, $u^Tv=\sum_i u_iv_i$. Una **norma** $\|\cdot\|$ es una función no negativa, nula solo en el vector cero, absolutamente homogénea y subaditiva. Usaremos principalmente:

$$\|x\|_1=\sum_i|x_i|,\qquad \|x\|_2=\sqrt{x^Tx},\qquad \|x\|_\infty=\max_i|x_i|.$$

**Definición (bola y ortogonalidad).** $B_r(x)=\{z:\|z-x\|_2<r\}$ es la bola abierta de centro $x$ y radio $r>0$; dos vectores son ortogonales cuando $u^Tv=0$. La desigualdad de Cauchy–Schwarz afirma $|u^Tv|\le\|u\|_2\|v\|_2$.

**Definición (ínfimo y supremo).** El ínfimo de un conjunto de números es su mayor cota inferior y el supremo su menor cota superior. No tienen por qué pertenecer al conjunto. Usaremos $\inf\varnothing=+\infty$ y $\sup\varnothing=-\infty$.

**Convención.** Los vectores son columnas, $I_n$ es la matriz identidad de tamaño $n$, y las desigualdades entre vectores se entienden componente a componente.

---

## 1. Formulación de problemas de optimización

### 1.1. Problema general y forma estándar

**Definición (problema de optimización).** Sean $M\subseteq\mathbb R^n$ y una función objetivo $f_0$ definida en $M$. Un problema de minimización consiste en elegir una **variable de decisión** $x\in M$ que minimice la **función objetivo** o de coste (*objective function*) $f_0$. El conjunto $M$ se denomina **conjunto factible** (*feasible set*):

$$\min_{x\in M} f_0(x).$$

**Definición (forma estándar de un problema de optimización).** Una formulación con $m$ restricciones de desigualdad y $p$ restricciones de igualdad es

$$
\boxed{\begin{aligned}
\min_x\quad &f_0(x)\\
\text{s.a.}\quad &f_i(x)\leq 0,\qquad i=1,\ldots,m,\\
&h_j(x)=0,\qquad j=1,\ldots,p.
\end{aligned}}
$$

Cada función $f_i$ representa una restricción de desigualdad y cada $h_j$ una restricción de igualdad. La abreviatura «s.a.» significa «sujeto a». Si $m=p=0$, el problema no tiene restricciones explícitas. Las restricciones $f_i(x)\leq b_i$ se llevan a la forma estándar restando $b_i$; una desigualdad de tipo $\geq$ se multiplica por $-1$. Maximizar $f$ equivale a minimizar $-f$.

**Definición (optimización discreta y continua).** En la optimización discreta, las elecciones pertenecen a un conjunto discreto (cada punto está aislado); en la continua, las variables pueden variar en regiones continuas.

**Definición (aplicación lineal y afín).** Una aplicación es lineal si $f(\alpha x+\beta y)=\alpha f(x)+\beta f(y)$ para escalares arbitrarios $\alpha,\beta\in\mathbb R$. En dimensión finita tiene la forma $f(x)=Ax$. Es afín si tiene la forma $f(x)=Ax+b$; conserva las combinaciones cuyos coeficientes suman uno. Un problema de programación lineal tiene objetivo y restricciones afines. Si aparece alguna función no afín, la formulación es no lineal.

**Interpretación y aplicaciones.** La decisión es $x$, las restricciones son las condiciones que limitan las alternativas y $-f_0(x)$ puede interpretarse como utilidad. En selección de carteras se eligen las cantidades invertidas; en dimensionamiento de dispositivos, sus dimensiones; en ajuste de datos, los parámetros del modelo; en reconstrucción de imágenes, una imagen que explique las mediciones según un modelo físico. En control y optimización en tiempo real importa no solo obtener una solución, sino hacerlo con requisitos predecibles de tiempo y memoria.

La dificultad depende de la forma de las funciones, del número de variables y restricciones, de la regularidad de las derivadas y de la estructura de las matrices (por ejemplo, cuántos elementos son nulos).

**Ejemplo de modelización.** Si $x$ e $y$ son dos cantidades de producción, el beneficio es $3x+2y$ y solo hay cuatro unidades de materia prima, además de límites individuales de tres unidades, escribimos $\min -3x-2y$ sujeto a $x+y-4\le0$, $x-3\le0$, $y-3\le0$, $-x\le0$, $-y\le0$. En el capítulo 3 veremos cómo resolverlo. El modelo y el algoritmo son dos cuestiones distintas.

### 1.2. Dominio efectivo y factibilidad

**Definición (dominio, codominio e imagen).** Si $f:X\to Y$, $X$ es el dominio de partida y $Y$ el codominio; $f(X)=\{f(x):x\in X\}\subseteq Y$ es la imagen.

**Definición (recta real extendida y dominio efectivo).** La recta real extendida es $\overline{\mathbb R}=\mathbb R\cup\{-\infty,+\infty\}$. Para una función $f:X\to\overline{\mathbb R}$ se define

$$\operatorname{dom} f=\{x\in X:f(x)<+\infty\}.$$

**Definición (función propia).** Una función es propia (*proper*) si su dominio efectivo no es vacío y nunca vale $-\infty$.

**Definición (dominio común y conjunto factible).** Para el problema en forma estándar, se definen

$$D=\bigcap_{i=0}^m\operatorname{dom} f_i\ \cap\ \bigcap_{j=1}^p\operatorname{dom}h_j,$$

$$M=\{x\in D:f_i(x)\leq0\ \forall i,\ h_j(x)=0\ \forall j\}.$$

**Definición (factibilidad).** El problema es factible si $M\neq\varnothing$; en caso contrario es infactible. En general $M\subseteq D\subseteq\mathbb R^n$. El valor $+\infty$ permite representar puntos excluidos mediante la función objetivo. Por ejemplo, extender $-\log x$ con $+\infty$ para $x\le0$ permite definirla en $\mathbb R$ con dominio efectivo $(0,\infty)$. Es propia; la función idénticamente $+\infty$ no lo es.

![Figura 1. dominio](figures/01_dominio.svg)

*Figura 1. Dominio y conjunto factible. Un punto puede pertenecer al dominio común y no satisfacer las restricciones.*

### 1.3. Subniveles y epígrafo

**Definición (conjunto de subnivel y epígrafo).** El conjunto de subnivel (*sublevel set*) de altura $\alpha$ y el epígrafo (*epigraph*) son, respectivamente,

$$S_\alpha(f)=\{x:f(x)\leq\alpha\},\qquad \operatorname{epi}f=\{(x,t)\in X\times\mathbb R:f(x)\leq t\}.$$

**Definición (conjunto de nivel).** El conjunto de nivel de altura $\alpha$ es $L_\alpha(f)=\{x:f(x)=\alpha\}$. En dos dimensiones, se habla de curvas de nivel.

El subnivel contiene los puntos cuyo coste no supera un umbral; el epígrafo contiene los puntos por encima de la gráfica, incluyendo la propia gráfica. Un subnivel puede estar formado por varios intervalos separados, como en la figura 2.

![Figura 2. subnivel](figures/02_subnivel.svg)

*Figura 2. Para $f(x)=(x^2-1)^2$, el subnivel de altura 0.6 es la unión de dos intervalos (verde).*

![Figura 3. epigrafo](figures/03_epigrafo.svg)

*Figura 3. Para la misma función, la región azul muestra los pares $(x,t)$ con $t\geq f(x)$. La parte superior de la figura está recortada; el epígrafo continúa hacia arriba.*

### 1.4. Valor óptimo, solución y optimalidad local

**Definición (valor óptimo y conjunto de soluciones).** El valor óptimo es $p^*=\inf_{x\in M} f_0(x)$. El operador $\arg\min$ devuelve el conjunto de puntos donde se alcanza el ínfimo, no su valor:

$$X_{\mathrm{opt}}=\operatorname*{argmin}_{x\in M} f_0(x)=\{x\in M:f_0(x)=p^*\}.$$

**Definición (mínimo global y mínimo local).** Un punto $x^*\in M$ es un mínimo global si $f_0(x^*)\leq f_0(x)$ para todo $x\in M$. Es un mínimo local si existe $\varepsilon>0$ tal que la desigualdad se cumple para todo $x\in M\cap B_\varepsilon(x^*)$. Es estricto si la desigualdad es estricta para todos los demás puntos del conjunto correspondiente. Los máximos se definen invirtiendo las desigualdades.

| Situación | Consecuencia |
|---|---|
| Problema infactible | $M=\varnothing$, $p^*=+\infty$ por convenio |
| No acotado inferiormente | $p^*=-\infty$ |
| Ínfimo finito no alcanzado | No hay minimizador |
| Óptimo alcanzado (solvable) | Existe $x^*\in M$ con $f_0(x^*)=p^*$ |

**Ejemplos.** $f(x)=e^x$ en $\mathbb R$ tiene ínfimo $0$ no alcanzado. $f(x)=x$ en $\mathbb R$ no está acotada inferiormente. Ser factible y tener un ínfimo finito no garantiza que exista un mínimo.

![Figura 4. minimos](figures/04_minimos.svg)

*Figura 4. Ejemplo con dos mínimos locales: $f(x)=(x^2-1)^2+0.35x$. Un mínimo local no es necesariamente global.*

![Figura 5. existencia](figures/05_existencia.svg)

*Figura 5. Tres situaciones distintas: $x^2$ alcanza su mínimo; $e^x$ tiene ínfimo cero sin alcanzarlo; $x$ no está acotada inferiormente en $\mathbb R$.*

### 1.5. Restricciones activas, inactivas y redundantes

**Definición (restricciones activas, inactivas y redundantes).** En un punto factible $x$, la restricción $f_i(x)\leq0$ es **activa** si $f_i(x)=0$, e **inactiva** si $f_i(x)<0$. Las igualdades están activas en todos los puntos factibles. Una restricción es **redundante** si su eliminación no modifica $M$; no es lo mismo que ser inactiva en un punto concreto.

![Figura 6. restricciones](figures/06_restricciones.svg)

*Figura 6. En $(3,1)$, las restricciones $x\leq3$ y $x+y\leq4$ son activas; $y\leq3$ es inactiva. Añadir $x\leq4$ no modifica el conjunto factible.*

### 1.6. Problemas equivalentes

**Definición (problemas equivalentes).** Dos problemas son equivalentes cuando las soluciones de uno se pueden recuperar a partir de las del otro y viceversa. No tienen necesariamente el mismo valor óptimo.

**Transformación del objetivo.** Una transformación estrictamente creciente conserva los minimizadores. Ejemplo: minimizar $\|Ax-b\|_2$ equivale a minimizar $\|Ax-b\|_2^2$.

**Definición (variable de holgura, slack variable).**

$$f_i(x)\leq0\iff \exists s_i\geq0:\ f_i(x)+s_i=0.$$

La variable $s_i$ mide la holgura respecto al límite. Si $f_i$ no es afín, la igualdad resultante tampoco lo es.

**Proposición (reformulación mediante el epígrafo).**

$$\min_{x\in M}f_0(x)\quad\longleftrightarrow\quad\begin{aligned}\min_{x,t}\ &t\\\text{s.a.}\ &f_0(x)\leq t,\quad x\in M.\end{aligned}$$

*Demostración.* Si $x^*$ minimiza el original, $(x^*,f_0(x^*))$ es factible para el nuevo problema y ningún $t$ menor puede ser factible. Recíprocamente, en un óptimo $(x^*,t^*)$ necesariamente $t^*=f_0(x^*)$, pues si la desigualdad fuera estricta se podría disminuir $t^*$. Por tanto $x^*$ minimiza el problema original. La reformulación tiene objetivo lineal.

![Figura 7. holgura](figures/07_holgura.svg)

*Figura 7. En $(1,1)$ la holgura de $x+y\leq4$ es $s=2$. La flecha vertical ilustra ese margen manteniendo $x$ fijo; no es una distancia perpendicular.*

![Figura 8. reformulacion](figures/08_reformulacion.svg)

*Figura 8. La reformulación epigráfica minimiza la altura $t$ entre los puntos de la región sombreada.*


**Contabilidad de variables.** Con $n$ variables, $m$ desigualdades y $p$ igualdades, la reformulación epigráfica tiene $n+1,m+1,p$, respectivamente. Introducir una holgura por desigualdad produce $n+m$ variables, $m$ restricciones de no negatividad y $p+m$ igualdades.

---

## 2. Convexidad y condiciones de optimalidad

### 2.1. Conjuntos y funciones convexas

**Definición (conjunto convexo).** Una combinación convexa de dos puntos es $\theta x+(1-\theta)y$, con $\theta\in[0,1]$. Un conjunto $C\subseteq\mathbb R^n$ es convexo si

$$\forall x,y\in C,\quad\forall\theta\in[0,1],\quad \theta x+(1-\theta)y\in C.$$

Esto significa que el segmento entre dos puntos del conjunto queda contenido en él. Más generalmente, una combinación convexa finita es $\sum_{i=1}^N\alpha_i v_i$ con $\alpha_i\ge0$, $\sum_i\alpha_i=1$.

**Definición (función convexa).** Una función $f$ con dominio convexo es convexa si, para cualesquiera $x,y$ de su dominio y $\theta\in[0,1]$,

$$\boxed{f(\theta x+(1-\theta)y)\leq\theta f(x)+(1-\theta)f(y).}$$

**Definición (convexidad estricta y concavidad).** Si la desigualdad es estricta para $x\neq y$ y $0<\theta<1$, la función es estrictamente convexa. Una función $f$ es cóncava si $-f$ es convexa, o equivalentemente si satisface la desigualdad inversa. Una función escalar afín satisface la igualdad y es a la vez convexa y cóncava.

![Figura 9. conjuntos convexos](figures/09_conjuntos_convexos.svg)

*Figura 9. El segmento entre dos puntos queda dentro del disco; en el conjunto en L, parte del segmento queda fuera.*

![Figura 10. funciones convexas](figures/10_funciones_convexas.svg)

*Figura 10. Comparación de la gráfica de $x^2$ y de $-x^2$ con la cuerda entre dos puntos.*

### 2.2. Operaciones que preservan convexidad

**Proposición (operaciones con conjuntos convexos).** La intersección de conjuntos convexos y las imágenes y preimágenes mediante aplicaciones afines son convexas. Para una aplicación $T$, su imagen de $C$ es $T(C)=\{T(x):x\in C\}$ y la preimagen de $D$ es $T^{-1}(D)=\{x:T(x)\in D\}$. Los subniveles de una función convexa son convexos: si $f(x),f(y)\leq\alpha$, entonces $f(\theta x+(1-\theta)y)\leq\alpha$.

**Definiciones (norma dual, ínfimo parcial e indicadora).** Para una norma $\|\cdot\|$, su norma dual es $\|y\|_*=\sup_{\|x\|\le1} y^Tx$. Para una función $f(x,y)$, su ínfimo parcial respecto a $y$ es $g(x)=\inf_y f(x,y)$. La función es conjuntamente convexa si es convexa en el vector concatenado $(x,y)$. La indicadora extendida de un conjunto $C$ es

$$I_C(x)=\begin{cases}0&x\in C,\\+\infty&x\notin C.\end{cases}$$

**Proposición (operaciones con funciones convexas).**

- El cuadrado de una función convexa no negativa es convexo.
- Toda norma es convexa, al igual que su norma dual $\|y\|_*=\sup_{\|x\|\leq1}y^Tx$.
- El ínfimo parcial $g(x)=\inf_y f(x,y)$ de una función conjuntamente convexa preserva convexidad si no toma $-\infty$.
- La función indicadora convexa $I_C(x)=0$ si $x\in C$ y $+\infty$ en caso contrario es convexa si y solo si $C$ lo es.

**Observación.** El epígrafo de una función es convexo si y solo si la función es convexa (con la definición usual de función convexa extendida). Una suma de funciones convexas con coeficientes no negativos también es convexa. Asimismo, si $f$ es convexa y $T$ es afín, $f\circ T$ es convexa: $f(T(\theta x+(1-\theta)y))=f(\theta T(x)+(1-\theta)T(y))\le\theta f(T(x))+(1-\theta)f(T(y))$. Si $\phi$ es convexa y no decreciente, $\phi\circ f$ es convexa, por monotonía y por la desigualdad de convexidad de $\phi$.

![Figura 11. bolas norma](figures/12_bolas_norma.svg)

*Figura 11. Bolas unitarias de las normas 1, 2 e infinito en $\mathbb R^2$: todas son conjuntos convexos.*

**Demostraciones cortas de las propiedades.** Si $C=\bigcap_i C_i$, para $x,y\in C$ tenemos $\theta x+(1-\theta)y\in C_i$ para todo $i$, luego pertenece a $C$. Si $T(x)=Ax+b$, entonces $T(\theta x+(1-\theta)y)=\theta T(x)+(1-\theta)T(y)$: esto prueba la convexidad de imágenes y preimágenes. Para una norma, homogeneidad y desigualdad triangular dan $\|\theta x+(1-\theta)y\|\le\theta\|x\|+(1-\theta)\|y\|$. Si $f\ge0$ es convexa, elevar la desigualdad de convexidad al cuadrado y aplicar convexidad de $t^2$ sobre $[0,\infty)$ demuestra la afirmación sobre el cuadrado.

**Definición (función soporte).** Para $C\subseteq\mathbb R^n$, $S_C(y)=\sup_{x\in C}y^Tx$. La norma dual es la función soporte de la bola unidad $C=\{x:\|x\|\le1\}$:

$$\|y\|_*=S_C(y)=\sup_x\big(y^Tx-I_C(x)\big).$$

Por ejemplo, $\|y\|_{2,*}=\|y\|_2$ (Cauchy–Schwarz, con igualdad en $x=y/\|y\|_2$ si $y\ne0$), y la dual de $\|\cdot\|_1$ es $\|\cdot\|_\infty$.

Para el ínfimo parcial, elegir $u,v$ con $f(x,u)\le g(x)+\epsilon$ y $f(y,v)\le g(y)+\epsilon$ cuando los ínfimos son finitos. Entonces

$$\begin{aligned}g(\theta x+(1-\theta)y)&\le f(\theta x+(1-\theta)y,\theta u+(1-\theta)v)\\&\le\theta f(x,u)+(1-\theta)f(y,v)\\&\le\theta g(x)+(1-\theta)g(y)+\epsilon.\end{aligned}$$

Haciendo $\epsilon\to0$ resulta la convexidad. No se necesita que los ínfimos se alcancen para esta demostración.

![Figura 12. convexidad_epigrafo](figures/47_convexidad_epigrafo.svg)

*Figura 12. La cuerda roja entre puntos del epígrafo de $x^2$ permanece dentro; para $(x^2-1)^2$ sale del epígrafo.*

**Definición (semiespacio e hiperplano).** Para $a\ne0$, un semiespacio cerrado es $\{x:a^Tx\le b\}$; el hiperplano que lo delimita es $\{x:a^Tx=b\}$.

### 2.3. Problema convexo en forma estándar

**Definición (problema de optimización convexa).** Consiste en minimizar una función convexa sobre un conjunto factible convexo. Una formulación estándar que garantiza estas propiedades es

$$\boxed{\begin{aligned}\min_x\quad &f_0(x)\\\text{s.a.}\quad &f_i(x)\leq0,\quad i=1,\ldots,m,\\&Ax=b.\end{aligned}}$$

Las funciones $f_0,f_1,\ldots,f_m$ deben ser convexas y las igualdades afines. El conjunto factible es convexo por ser la intersección del dominio común, los subniveles $S_0(f_i)$ y el conjunto afín $\{x:Ax=b\}$.

La forma estándar es suficiente para reconocer un problema convexo. La reformulación epigráfica del apartado 1.6 conserva convexidad porque el epígrafo de una función convexa es convexo; en cambio, introducir holguras en desigualdades no afines puede producir igualdades no afines. La programación lineal es una familia particular de problemas convexos. Muchos problemas no lineales también son convexos. Una igualdad no afín podría describir excepcionalmente un conjunto convexo, pero no cumple el requisito sintáctico de esa forma estándar.

![Figura 13. interseccion](figures/13_interseccion.svg)

*Figura 13. Ejemplo: intersección del disco $x^2+y^2\leq1$ y el semiespacio $x\geq0$. La región verde satisface ambas restricciones.*

**Reformulaciones equivalentes que preservan convexidad.**

- Eliminar igualdades afines: si $Ax=b$ es consistente, fijar una solución particular $x_p$ y una matriz $N$ cuyas columnas forman una base del núcleo $\ker A=\{v:Av=0\}$. Todo $x$ que satisface la igualdad se escribe como $x=x_p+Nz$. Sustituir en el objetivo y desigualdades conserva convexidad porque es composición con una aplicación afín.
- Introducir una igualdad afín: por ejemplo, sustituir $f(Ax+b)$ por $f(z)$ con $z=Ax+b$. La convexidad se conserva.
- Optimizar sobre algunas variables: $g(x)=\inf_y f(x,y)$, incluyendo las restricciones en la función indicadora del conjunto factible. Si la función resultante es conjuntamente convexa y $g$ no vale $-\infty$, $g$ es convexa; recuperar una solución en $y$ requiere que el ínfimo se alcance.
- Transformar funciones de las restricciones: $f_i\le0$ equivale a $\phi(f_i)\le\phi(0)$ para $\phi$ estrictamente creciente; para conservar convexidad se puede elegir $\phi$ convexa y no decreciente. La equivalencia por sí sola no asegura convexidad.

**Ejemplo de eliminación.** Minimizar $x^2+y^2$ con $x+y=2$, $x,y\ge0$. Sustituimos $y=2-x$ y obtenemos $\min_{0\le x\le2} 2x^2-4x+4$. Completando el cuadrado, $2x^2-4x+4=2(x-1)^2+2$. El cuadrado es no negativo y se anula en $x=1$, por lo que $x^*=1$ y $y^*=1$; el valor es $2$. En la figura se observa la tangencia de la curva de nivel mínima con la recta factible.

![Figura 14. eliminar_igualdad](figures/46_eliminar_igualdad.svg)

*Figura 14. La igualdad reduce el problema a una variable: el círculo de nivel mínimo toca el segmento en $(1,1)$.*

### 2.4. Teorema: todo mínimo local es global

**Teorema.** Sean $M$ convexo no vacío y $f:M\to\mathbb R$ convexa. Todo mínimo local de $f$ en $M$ es global.

*Demostración.* Supongamos que $x^*$ es mínimo local, pero existe $\bar x\in M$ con $f(\bar x)<f(x^*)$. Sea $x_t=(1-t)x^*+t\bar x$, con $0<t<1$. Por convexidad de $M$, $x_t\in M$, y por convexidad de $f$,

$$f(x_t)\leq (1-t)f(x^*)+tf(\bar x)<f(x^*).$$

Sin embargo, $\|x_t-x^*\|=t\|\bar x-x^*\|\to0$ cuando $t\to0^+$. Esto contradice que $x^*$ sea un mínimo local. $\square$

**Observación.** Si $f$ es estrictamente convexa, no puede haber dos minimizadores distintos: el punto medio tendría un valor estrictamente inferior al mínimo. Esto garantiza unicidad **si existe** solución, no su existencia.

![Figura 15. prueba convexa](figures/14_prueba_convexa.svg)

*Figura 15. Esquema de la demostración por contradicción: si un punto factible tiene menor coste, los puntos del segmento suficientemente cercanos al supuesto mínimo local también lo tienen.*

### 2.5. Gradiente, hessiana y clasificación de puntos críticos

**Definición (gradiente).** Para $f:\mathbb R^n\to\mathbb R$ diferenciable, el gradiente es el vector de derivadas parciales de primer orden:

$$\nabla f(x)=\left(\frac{\partial f}{\partial x_1},\ldots,\frac{\partial f}{\partial x_n}\right)^T.$$

**Definición (punto estacionario).** Es un punto donde $\nabla f(x)=0$.

**Teorema (condición necesaria de primer orden).** Si $f$ es diferenciable y $x^*$ es un mínimo local interior, entonces $\nabla f(x^*)=0$. En efecto, para cada dirección $v$, la función de una variable $t\mapsto f(x^*+tv)$ tiene derivada nula en $t=0$, es decir $\nabla f(x^*)^Tv=0$. Esto para todo $v$ obliga a que el gradiente sea cero.

**Definición (matriz hessiana).** Para $f\in C^2$ (derivadas parciales hasta orden dos continuas), la hessiana es la matriz simétrica

$$H_f(x)=\nabla^2f(x)=\left(\frac{\partial^2f}{\partial x_i\partial x_j}\right)_{ij}.$$

**Definición (matrices definidas positivas, negativas e indefinidas).** Una matriz simétrica $H$ es definida positiva ($H\succ0$) si $v^THv>0$ para todo $v\ne0$; semidefinida positiva ($H\succeq0$) si $v^THv\ge0$ para todo $v$. Las propiedades negativas se definen invirtiendo el signo. Es indefinida si la forma cuadrática toma valores positivos y negativos. Equivalentemente, para una matriz simétrica, estas propiedades se leen de los signos de sus autovalores. Una matriz es singular si no es invertible.

**Teorema (Taylor de segundo orden).** Para $f\in C^2$ en un entorno de $x$,

$$f(x+d)=f(x)+\nabla f(x)^Td+\tfrac12 d^TH_f(x)d+o(\|d\|_2^2),$$

donde $o(\|d\|_2^2)$ denota un resto cuyo cociente por $\|d\|_2^2$ tiende a cero al tender $d$ a cero. El término $d^TH_f(x)d$ es la **forma cuadrática** asociada a la hessiana.

**Definición (punto de silla).** Punto estacionario con valores de la función tanto mayores como menores en cualquier entorno.

**Teorema (criterio de segundo orden).** Para una función $C^2$, en un punto estacionario interior:

| Hessiana | Clasificación |
|---|---|
| Definida positiva ($H\succ0$) | Mínimo local estricto |
| Definida negativa ($H\prec0$) | Máximo local estricto |
| Indefinida | Punto de silla |
| Semidefinida singular | Criterio no concluyente |

La clasificación se deduce de Taylor: una hessiana definida positiva hace que el término cuadrático sea positivo en toda dirección no nula y domine al resto para desplazamientos suficientemente pequeños. Si es indefinida, existen direcciones de aumento y disminución.

En dos dimensiones, $\Delta=f_{xx}f_{yy}-f_{xy}^2$. Si $\Delta<0$, hay silla; si $\Delta>0$ y $f_{xx}>0$, mínimo; si $\Delta>0$ y $f_{xx}<0$, máximo; si $\Delta=0$, el test no decide.

**Teorema (caracterizaciones diferenciales de la convexidad).** Sobre un dominio abierto y convexo, una función diferenciable es convexa si y solo si

$$f(y)\geq f(x)+\nabla f(x)^T(y-x),\qquad\forall x,y.$$

Si además $f\in C^2$, es equivalente a $\nabla^2 f(x)\succeq0$ en todo el dominio. La condición $\nabla^2 f(x)\succ0$ en todo el dominio es suficiente para convexidad estricta, pero no necesaria. Para una función convexa diferenciable en $\mathbb R^n$, $\nabla f(x^*)=0$ es necesaria y suficiente para que $x^*$ sea un mínimo global. Con restricciones, un óptimo de frontera no tiene por qué tener gradiente nulo.

**Ejemplo resuelto.** Para $f(x,y)=x^3+y^3+3x^2-3y^2-8$,

$$\nabla f=(3x^2+6x,\ 3y^2-6y)^T,\qquad H=\begin{pmatrix}6x+6&0\\0&6y-6\end{pmatrix}.$$

| Punto crítico | Clasificación |
|---|---|
| $(0,0)$ | Silla |
| $(0,2)$ | Mínimo local estricto |
| $(-2,0)$ | Máximo local estricto |
| $(-2,2)$ | Silla |

La función no está acotada inferiormente ($x\to-\infty$, con $y$ fijo), por lo que su mínimo local no es global.

![Figura 16. tangente](figures/11_tangente.svg)

*Figura 16. Para $f(x)=x^2$, su tangente en $x=1$ queda por debajo de toda la gráfica. Ilustra la condición de primer orden de convexidad.*

![Figura 17. hessiana](figures/15_hessiana.svg)

*Figura 17. Superficies prototípicas $x^2+y^2$, $-x^2-y^2$ y $x^2-y^2$. En el origen, las hessianas son definida positiva, definida negativa e indefinida, respectivamente.*

![Figura 18. puntos criticos](figures/16_puntos_criticos.svg)

*Figura 18. Curvas de nivel del ejemplo de clasificación; las clasificaciones están determinadas por la hessiana, no solo por la apariencia gráfica.*


**Cuentas del ejercicio de clasificación.** Las ecuaciones $3x(x+2)=0$ y $3y(y-2)=0$ producen exactamente cuatro puntos. La hessiana diagonal permite leer directamente los autovalores:

| $(x,y)$ | $f(x,y)$ | $f_{xx}$ | $f_{yy}$ | $\det H$ |
|---|---:|---:|---:|---:|
| $(0,0)$ | -8 | 6 | -6 | -36 |
| $(0,2)$ | -12 | 6 | 6 | 36 |
| $(-2,0)$ | -4 | -6 | -6 | 36 |
| $(-2,2)$ | -8 | -6 | 6 | -36 |

**Teorema (condición necesaria de segundo orden).** Si $f\in C^2$ y $x^*$ es mínimo local interior, entonces $\nabla f(x^*)=0$ y $H_f(x^*)\succeq0$. La positividad estricta es suficiente para mínimo estricto, pero no necesaria. En $x=0$, $x^4$, $-x^4$ y $x^3$ tienen gradiente y hessiana nulos, con mínimo, máximo y punto de inflexión estacionario, respectivamente.

![Figura 19. hessiana_nula](figures/48_hessiana_nula.svg)

*Figura 19. La información de segundo orden es idéntica en el origen para tres funciones con comportamiento local diferente.*

**Teorema (condición de optimalidad con conjunto factible convexo).** Si $f$ es convexa diferenciable y $C$ es convexo, un punto factible $x^*$ es óptimo si y solo si $\nabla f(x^*)^T(y-x^*)\ge0$ para todo $y\in C$ (suponiendo diferenciabilidad en un entorno de $C$). Necesidad: derivar a lo largo del segmento factible desde $x^*$ hacia $y$ en $t=0^+$. Suficiencia: aplicar $f(y)\ge f(x^*)+\nabla f(x^*)^T(y-x^*)$. Ejemplo: minimizar $x^2$ en $[1,\infty)$ da $x^*=1$ aunque $f'(1)=2$.

---

## 3. Mínimos cuadrados y programación lineal

### 3.1. Mínimos cuadrados (least squares)

**Definición (problema de mínimos cuadrados).** Dados $A\in\mathbb R^{k\times n}$ y $b\in\mathbb R^k$, buscamos $x\in\mathbb R^n$ tal que $Ax$ se aproxime a $b$:

$$\boxed{\min_x\|Ax-b\|_2^2.}$$

La formulación usual considera $k\geq n$; el método también está definido para $k<n$. El vector $r=Ax-b$ es el **residuo**. Se aplica a ajuste de datos, estimación de parámetros y regresión.

**Desarrollo: derivación algebraica.**

$$\begin{aligned}f(x)&=x^TA^TAx-2b^TAx+b^Tb,\\\nabla f(x)&=2A^T(Ax-b),\\\nabla^2f(x)&=2A^TA\succeq0.\end{aligned}$$

La última afirmación se sigue de $v^TA^TAv=\|Av\|_2^2\geq0$. Por tanto el problema es convexo. Igualando el gradiente a cero se obtienen las ecuaciones normales

$$A^TAx^*=A^Tb.$$

Si $A$ tiene rango columna completo (sus columnas son linealmente independientes), la solución es única y $x^*=(A^TA)^{-1}A^Tb$. En caso contrario, el problema puede tener infinitos minimizadores. Numéricamente no conviene formar la inversa; para mínimos cuadrados suelen preferirse la factorización QR ($A=QR$, con columnas ortonormales en $Q$ y $R$ triangular) o la descomposición en valores singulares (SVD: $A=U\Sigma V^T$, con bases ortogonales y valores singulares no negativos).

![Figura 20. proyeccion](figures/17_proyeccion.svg)

*Figura 20. El vector $Ax^*$ es la proyección ortogonal de $b$ sobre el espacio columna de $A$. El residuo satisface $A^T(b-Ax^*)=0$.*

![Figura 21. ajuste](figures/18_ajuste.svg)

*Figura 21. Ejemplo de regresión lineal con datos sintéticos reproducibles. Los segmentos verticales son los residuos del ajuste por mínimos cuadrados.*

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

### 3.2. Mínimos cuadrados ponderados y regularización

**Definición (mínimos cuadrados ponderados).** Los mínimos cuadrados ponderados (*weighted least squares*) permiten dar distinto peso a las observaciones, por ejemplo ante errores con diferentes varianzas:

$$\min_x\sum_{i=1}^{k}w_i(a_i^Tx-b_i)^2=\min_x(Ax-b)^TW(Ax-b),\qquad w_i>0,$$

con $W=\operatorname{diag}(w_1,\ldots,w_k)$ y $a_i^T$ la fila $i$ de $A$.

**Definición (regularización cuadrática).** Regularizar consiste en añadir un término de penalización que favorece determinadas soluciones. En la regularización cuadrática se añade:

$$\boxed{\min_x\|Ax-b\|_2^2+\lambda\|x\|_2^2,\qquad \lambda>0.}$$

$\lambda$ controla el compromiso entre ajuste y magnitud de la solución. **Definición (problema inverso y sistema subdeterminado).** Un problema inverso busca recuperar las causas o parámetros a partir de sus efectos observados; por ejemplo, reconstruir la actividad eléctrica cardíaca a partir de medidas en la superficie corporal. Un sistema con menos ecuaciones que incógnitas ($k<n$) se denomina subdeterminado. Las restricciones o la información a priori ayudan a seleccionar una solución.

**Observación.** La regularización anterior conduce a $(A^TA+\lambda I)x^*=A^Tb$. Para $\lambda>0$, la matriz es definida positiva, por lo que existe una única solución.

![Figura 22. ponderacion](figures/19_ponderacion.svg)

*Figura 22. Con los mismos datos, se añade una observación extrema y se le asigna peso 0.05; el ajuste ponderado reduce su influencia.*

![Figura 23. regularizacion](figures/20_regularizacion.svg)

*Figura 23. Para $A=(1,1)$ y $b=2$, los mínimos cuadrados admiten toda la recta $x_1+x_2=2$. La solución de norma mínima es $(1,1)$; con regularización $\lambda=1$ resulta $(2/3,2/3)$.*

**Cálculo de mínimos cuadrados ponderados.** Derivando, $\nabla f(x)=2A^TW(Ax-b)$ y $H=2A^TWA$. Por tanto, $A^TWAx=A^TWb$. Si se usa el modelo estadístico de errores independientes con varianzas $\sigma_i^2$, pesos naturales son $w_i=1/\sigma_i^2$. En MATLAB se puede resolver el sistema de mínimos cuadrados transformado, sin formar $W$ densa:

```matlab
w = [1;1;0.1];
Aw = sqrt(w).*A; bw = sqrt(w).*b;
xw = Aw\bw;
lambda = 1;
xr = [A; sqrt(lambda)*eye(size(A,2))]\[b; zeros(size(A,2),1)];
```

**Cuentas del caso subdeterminado de la figura 23.** Con $A=(1,1)$, $b=2$, para $\lambda=0$ cualquier $x_1+x_2=2$ minimiza el residuo. Para $\lambda>0$,

$$\begin{pmatrix}1+\lambda&1\\1&1+\lambda\end{pmatrix}\begin{pmatrix}x_1\\x_2\end{pmatrix}=\begin{pmatrix}2\\2\end{pmatrix}\implies x_1=x_2=\frac{2}{2+\lambda}.$$

La diferencia entre las ecuaciones impone $x_1=x_2$. Así $\lambda\to0^+$ selecciona $(1,1)$, el punto de mínima norma sobre la recta, y $\lambda\to\infty$ lleva a $(0,0)$. Con $\lambda=1$ el residuo cuadrático vale $4/9$ y la penalización $8/9$, por lo que el objetivo regularizado vale $4/3$.

![Figura 24. trayectoria_ridge](figures/49_trayectoria_ridge.svg)

*Figura 24. La regularización desplaza la solución desde el punto de mínima norma de los mínimos cuadrados hacia el origen.*

### 3.3. Programación lineal (LP)

**Definición (programación lineal, LP).** La función objetivo y las restricciones son afines:

$$\begin{aligned}\min_x\quad &c^Tx+d\\\text{s.a.}\quad &Gx\leq g,\\&Ax=b.\end{aligned}$$

La constante $d$ puede eliminarse sin cambiar los minimizadores. Dos formas frecuentes son la forma de desigualdades ($Gx\leq g$) y la **forma estándar del simplex**:

$$\boxed{\min_x c^Tx\quad\text{s.a. } Ax=b,\ x\geq0.}$$

Para obtener la forma estándar se introducen holguras $Gx+s=g$, $s\geq0$ y se descompone cada variable libre como $x_j=x_j^+-x_j^-$ con $x_j^+,x_j^-\geq0$. Es diferente de la forma estándar general del capítulo 1.

![Figura 25. poliedro](figures/21_poliedro.svg)

*Figura 25. Región factible del ejemplo de producción del apartado 1.1. Las desigualdades definen semiespacios y su intersección forma la región verde.*

**Conversión matricial completa.** Para $G\in\mathbb R^{m\times n}$ y $A\in\mathbb R^{p\times n}$, la variable nueva $z=(x^+,x^-,s)^T$ cumple

$$\begin{aligned}\min_{z\ge0}\quad &(c^T,-c^T,0)z+d\\\text{s.a.}\quad &\begin{pmatrix}G&-G&I_m\\A&-A&0\end{pmatrix}z=\begin{pmatrix}g\\b\end{pmatrix}.\end{aligned}$$

Tiene $2n+m$ componentes no negativas. Se recupera $x=x^+-x^-$. El caso de desigualdades puras se escribe $\min c^Tx$ sujeto a $Ax\le b$. Por ejemplo, $\min(2x+5)$ y $\min 2x$ con $x\ge1$ tienen ambos $x^*=1$, pero valores 7 y 2.

### 3.4. Geometría y teorema de los vértices

**Definición (poliedro y politopo).** Un poliedro es la intersección de un número finito de semiespacios cerrados y, eventualmente, hiperplanos. Un poliedro acotado no vacío es un politopo.

**Definición (vértice o punto extremo).** Un punto $v$ de un conjunto convexo es extremo si no puede escribirse como combinación convexa estricta de dos puntos distintos del conjunto. Una cara es la intersección del poliedro con un hiperplano de soporte (uno que lo toca y deja el poliedro en uno de sus semiespacios); una arista es una cara de dimensión uno.

**Teorema (representación por vértices).** Todo punto de un politopo se escribe como combinación convexa de sus vértices $v_i$:

$$x=\sum_{i=1}^N\alpha_i v_i,\qquad \alpha_i\geq0,\quad \sum_i\alpha_i=1.$$

**Teorema.** Sobre un poliedro no vacío y acotado, una función lineal alcanza su mínimo (y máximo) en al menos un vértice.

*Demostración.* Por linealidad, $c^Tx=\sum_i\alpha_i c^Tv_i$. Una media ponderada nunca es inferior al menor de los valores ni superior al mayor. Por tanto,

$$\min_i c^Tv_i\leq c^Tx\leq\max_i c^Tv_i.$$

Como los vértices son factibles, ambas cotas se alcanzan. $\square$

El óptimo puede ser una cara o arista completa. Para poliedros no acotados, este enunciado requiere condiciones adicionales: no debe aplicarse automáticamente.

![Figura 26. vertices](figures/22_vertices.svg)

*Figura 26. Un punto interior es combinación convexa de los vértices. Su valor objetivo lineal es una media ponderada de los costes de estos.*

### 3.5. Método simplex: bases, costes reducidos y pivotes

Sea $Az=b$, $z\ge0$, con $A$ de rango fila completo $m$.

**Definición (base y variables básicas).** Una base $B$ es una submatriz cuadrada formada por $m$ columnas linealmente independientes de $A$. Las otras columnas forman $N$. Las componentes correspondientes de $z$ son las variables básicas $z_B$ y no básicas $z_N$, respectivamente. Se escribe $z_B=B^{-1}b-B^{-1}Nz_N$.

**Definición (solución básica factible).** Fijando $z_N=0$ se obtiene la solución básica $z_B=B^{-1}b$. Es factible si $B^{-1}b\ge0$. Es degenerada si alguna variable básica vale cero.

**Definición (costes reducidos).** Al sustituir $z_B$ en $c_B^Tz_B+c_N^Tz_N$, el objetivo queda $c_B^TB^{-1}b+\bar c_N^Tz_N$. El vector de costes reducidos es

$$\bar c_N=c_N-N^TB^{-T}c_B.$$

**Criterio de optimalidad del simplex.** Si todos los costes reducidos son no negativos, una base factible es óptima, porque $z_N\ge0$ para todo punto factible. Si $\bar c_j<0$, se puede probar introducir $z_j$; al aumentar esta componente en $t$, las básicas cambian a $z_B-tB^{-1}a_j$. **Definición (test de cocientes).** El máximo paso factible es

$$t=\min_{i:(B^{-1}a_j)_i>0}\frac{(z_B)_i}{(B^{-1}a_j)_i}.$$

**Definición (pivote).** Es el intercambio de una variable no básica entrante y una básica saliente. El índice que alcanza el mínimo del test identifica una variable saliente. Un **tableau** es una tabla de coeficientes que representa el sistema de ecuaciones y el objetivo en las coordenadas de la base actual. Se actualiza mediante operaciones elementales de filas.

Si no hay componentes positivas, el rayo es factible para todo $t\ge0$ y un coste reducido estrictamente negativo certifica no acotación. Si el paso máximo es cero, el pivote es degenerado; un empate en el test puede producir una nueva solución básica degenerada. En una maximización se usa la regla de signos opuesta para los costes reducidos. En el tableau de la sección siguiente la fila del objetivo contiene sus opuestos. La región factible nunca cambia; solo cambia la descripción en coordenadas básicas y no básicas.

### 3.6. Ejemplo geométrico y ejecución del simplex

**Ejemplo resuelto.**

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

Añadiendo las holguras $s_1,s_2,s_3\ge0$, se obtiene $x+y+s_1=4$, $x+s_2=3$, $y+s_3=3$. El tableau inicial (convención de maximización $Z-3x-2y=0$) representa estas tres ecuaciones y la del objetivo. RHS significa *right-hand side*, el lado derecho:

| Base | $x$ | $y$ | $s_1$ | $s_2$ | $s_3$ | RHS |
|---|---:|---:|---:|---:|---:|---:|
| $s_1$ | 1 | 1 | 1 | 0 | 0 | 4 |
| $s_2$ | 1 | 0 | 0 | 1 | 0 | 3 |
| $s_3$ | 0 | 1 | 0 | 0 | 1 | 3 |
| $Z$ | -3 | -2 | 0 | 0 | 0 | 0 |

Entra $x$ (coeficiente más negativo en la fila $Z$); sale $s_2$ por $\min\{4/1,3/1\}=3$. El primer pivote aplica $R_1\gets R_1-R_2$ y $R_Z\gets R_Z+3R_2$ (las filas se numeran sin contar la del objetivo). Da $(3,0)$, $Z=9$:

| Base | $x$ | $y$ | $s_1$ | $s_2$ | $s_3$ | RHS |
|---|---:|---:|---:|---:|---:|---:|
| $s_1$ | 0 | 1 | 1 | -1 | 0 | 1 |
| $x$ | 1 | 0 | 0 | 1 | 0 | 3 |
| $s_3$ | 0 | 1 | 0 | 0 | 1 | 3 |
| $Z$ | 0 | -2 | 0 | 3 | 0 | 9 |

Entra $y$ y sale $s_1$ (cociente mínimo $1$). Completando el segundo pivote mediante $R_3\gets R_3-R_1$ y $R_Z\gets R_Z+2R_1$:

| Base | $x$ | $y$ | $s_1$ | $s_2$ | $s_3$ | RHS |
|---|---:|---:|---:|---:|---:|---:|
| $y$ | 0 | 1 | 1 | -1 | 0 | 1 |
| $x$ | 1 | 0 | 0 | 1 | 0 | 3 |
| $s_3$ | 0 | 0 | -1 | 1 | 1 | 2 |
| $Z$ | 0 | 0 | 2 | 1 | 0 | 11 |

Ya no hay coeficientes negativos en la fila del objetivo: se obtiene $(x,y)=(3,1)$, $Z=11$. El método parte aquí de una base factible evidente; no siempre es así.

![Figura 27. caras optimas](figures/23_caras_optimas.svg)

*Figura 27. A la izquierda, las rectas de nivel de $3x+2y$ alcanzan un solo vértice óptimo. A la derecha, para $x+y$ toda la arista roja es óptima.*

![Figura 28. simplex](figures/24_simplex.svg)

*Figura 28. Trayectoria de los dos pivotes del ejemplo: $(0,0)\to(3,0)\to(3,1)$, con $Z=0,9,11$.*


### 3.7. Ejemplo resuelto: programación lineal en dos dimensiones

$$\max 5x_1+4x_2\quad\text{s.a.}\quad x_1+x_2\le5,\quad 10x_1+6x_2\le45,\quad x_1,x_2\ge0.$$

Las dos fronteras oblicuas se cortan en $x_2=5-x_1$, $10x_1+6(5-x_1)=45$, de donde $x_1=15/4$, $x_2=5/4$. Los demás vértices están en los ejes.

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

![Figura 29. lp_ejercicio](figures/50_lp_ejercicio.svg)

*Figura 29. La recta de nivel de valor 23.75 soporta el polígono en la intersección de las dos restricciones oblicuas.*

### 3.8. Ejemplo resuelto: problema de transporte

Se desea abastecer cinco destinos desde tres depósitos al menor coste. Los costes unitarios $C$, las capacidades de los depósitos $a$ y las demandas de los destinos $b$ son:

$$C=\begin{pmatrix}3&5&4&7&8\\8&7&9&1&2\\3&1&2&6&5\end{pmatrix},\quad a=(600,50,100)^T,\quad b=(30,50,40,30,40)^T.$$

Sea $X_{ij}$ la cantidad que se envía desde $D_i$ a $B_j$. El modelo es

$$\begin{aligned}\min_X\quad &\sum_{i=1}^3\sum_{j=1}^5 C_{ij}X_{ij}\\\text{s.a.}\quad &\sum_jX_{ij}\le a_i,\ i=1,2,3,\\&\sum_iX_{ij}=b_j,\ j=1,\dots,5,\\&X_{ij}\ge0.\end{aligned}$$

No se obliga a utilizar toda la oferta (750 unidades) cuando solo se requieren 190. Una solución óptima es

$$X^*=\begin{pmatrix}30&0&10&0&0\\0&0&0&30&20\\0&50&30&0&20\end{pmatrix}.$$

Satisface las capacidades (40,50,100) y demandas (30,50,40,30,40). Coste: $90+40+30+40+50+60+100=410$. Puede certificarse sin depender del solver: tomemos $u=(0,-5,-2)$ y $v=(3,3,4,6,7)$, con $u_i\le0$ y $u_i+v_j\le C_{ij}$. Para todo $X$ factible,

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

![Figura 30. transporte](figures/51_transporte.svg)

*Figura 30. Las aristas muestran una asignación óptima de coste 410; el grosor representa unidades transportadas.*

Los ejemplos están disponibles como script en [matlab/01_modelos.m](matlab/01_modelos.m). Los resultados de LP se han calculado algebraicamente; la solución de transporte se ha contrastado además con SciPy/HiGHS, no con MATLAB.

---

## 4. Métodos iterativos y búsqueda de paso

### 4.1. Iteraciones y existencia de solución

**Definición (método iterativo e iterado).** Un método iterativo genera una sucesión $x_0,x_1,\ldots$ con el objetivo de aproximar una solución. Cada $x_k$ es un iterado y $x_0$ es el punto inicial. Un criterio de parada es una condición que determina cuándo finalizar las iteraciones.

**Notación de los métodos numéricos.** En lo sucesivo $g_k=\nabla f(x_k)$ y $H_k=\nabla^2 f(x_k)$. Si se omite el subíndice, $g=\nabla f(x)$ y $H=\nabla^2f(x)$.

 La convergencia no está garantizada simplemente por ejecutar el algoritmo. Se necesita un punto inicial, una regla de actualización, criterios de parada y un presupuesto máximo de iteraciones.

**Definición (descenso monótono).** Una sucesión de iterados es de descenso monótono si $f(x_{k+1})\le f(x_k)$ para todo $k$; es estricta si se cumple $<$. En ese caso todos los iterados pertenecen al subnivel $S_{f(x_0)}$. Si es cerrado y $x_k\to\hat x$, el límite pertenece a ese subnivel. Si $f:\mathbb R^n\to\mathbb R$ es continua, los subniveles son cerrados por ser preimágenes de cerrados.

**Definición (conjunto compacto).** En $\mathbb R^n$, un conjunto es compacto si y solo si es cerrado y acotado.

**Teorema (existencia de mínimo por compacidad).** Una función continua alcanza un mínimo en todo conjunto compacto no vacío (teorema de Weierstrass). Si el subnivel inicial es compacto, la continuidad garantiza la existencia de un minimizador en él y, por tanto, un mínimo global de $f$. Esto no garantiza por sí solo convergencia de todos los iterados a dicho mínimo.

![Figura 31. iterados](figures/25_iterados.svg)

*Figura 31. Ejemplo de sucesión de descenso sobre $f(x,y)=\tfrac12(x^2+4y^2)$ desde $(2.5,1.5)$, con actualización $x_{k+1}=x_k-0.36\nabla f(x_k)$ (método que se desarrolla en 5.1). Los iterados permanecen en el subnivel inicial.*

### 4.2. Orden de convergencia

**Definición (error y orden de convergencia).** Si $x_k\to\hat x$, el error es $e_k=\|x_k-\hat x\|\to0$. Se dice que la convergencia tiene orden exacto $q\ge1$ si el siguiente límite existe y $0<C<\infty$ (para $q=1$, convergencia lineal si además $C<1$):

$$\lim_{k\to\infty}\frac{e_{k+1}}{e_k^q}=C.$$

| Tipo de convergencia | Comportamiento asintótico |
|---|---|
| Sublineal típica | $e_{k+1}/e_k\to1$ |
| Lineal | $e_{k+1}/e_k\to C\in(0,1)$ |
| Superlineal | $e_{k+1}/e_k\to0$ |
| Cuadrática | $e_{k+1}/e_k^2\to C\in(0,\infty)$ |
| Cúbica | $e_{k+1}/e_k^3\to C\in(0,\infty)$ |

Con error inicial $10^{-1}$, una relación lineal exacta $e_{k+1}=0.1e_k$ produce $10^{-2},10^{-3},10^{-4},\ldots$; una cuadrática $e_{k+1}=e_k^2$ produce $10^{-2},10^{-4},10^{-8},\ldots$. Las tasas son locales/asintóticas, no estimaciones universales del tiempo de ejecución.

![Figura 32. convergencia](figures/26_convergencia.svg)

*Figura 32. Comparación teórica de sucesiones de error con $e_0=0.1$, no de tiempos de ejecución. La escala vertical es logarítmica.*

**Observación.** Con una sucesión de error $e_k=1/(k+1)$, el cociente tiende a 1; para $e_k=0.7^k$ es 0.7; para $e_k=e_0^{2^k}$ es cuadrático. También se denomina cuártica la convergencia de orden $q=4$. Si $f$ es continua en $\mathbb R^n$ y algún subnivel inicial no vacío es compacto, el teorema de Weierstrass garantiza un mínimo allí; fuera del subnivel el coste es mayor que $f(x_0)$, por lo que también es un mínimo global. Una sucesión de descenso permanece en ese compacto, pero esto no prueba por sí solo que todos sus puntos de acumulación sean óptimos.

### 4.3. Dirección de descenso y esquema general

En cada iteración elegimos un vector de búsqueda $d_k$ y un tamaño de paso $t_k>0$. El esquema general es

$$\boxed{x_{k+1}=x_k+t_kd_k,\qquad t_k>0.}$$

**Definición (dirección de descenso).** En sentido amplio, es un vector $d\neq0$ para el que existe algún $t>0$ tal que $f(x+td)<f(x)$. Si $f$ es diferenciable, la **derivada direccional** es $D_df(x)=\lim_{t\to0^+}[f(x+td)-f(x)]/t=\nabla f(x)^Td$. Una condición suficiente de descenso local de primer orden es

$$\boxed{\nabla f(x)^Td<0.}$$

En efecto, por Taylor de primer orden, $f(x+td)=f(x)+t\nabla f(x)^Td+o(t)$. Si el término lineal es negativo, hay descenso para todo $t>0$ suficientemente pequeño. La condición es suficiente, no necesaria para la definición amplia: en $f(x)=-x^2$, $x=0$, hay descenso aunque el gradiente sea cero.

Los métodos de descenso separan dos decisiones: dirección $d_k$ y longitud $t_k$. No encontrar una dirección mediante un algoritmo particular no demuestra optimalidad global.

![Figura 33. direcciones](figures/27_direcciones.svg)

*Figura 33. En la cuadrática $f(x,y)=\tfrac12(x^2+2y^2)$, el gradiente apunta en dirección de crecimiento; su opuesto y la flecha violeta tienen producto escalar negativo con el gradiente.*

### 4.4. Exact line search

**Definición (búsqueda lineal exacta, exact line search).** Dada $d_k$, se resuelve el problema unidimensional

$$t_k\in\operatorname*{argmin}_{t\geq0} f(x_k+td_k).$$

Si el mínimo existe, se elige el mejor paso a lo largo del rayo. Puede ser costoso resolverlo exactamente en cada iteración.

![Figura 34. exact line search](figures/28_exact_line_search.svg)

*Figura 34. Se minimiza $\phi(t)=f(x_k+td_k)$ sobre $t\geq0$. En la función ilustrativa $\phi(t)=(t-0.7)^2+1$ el paso óptimo es 0.7.*

### 4.5. Backtracking line search y Armijo

**Definición (condición de Armijo).** En lugar del paso óptimo, se exige una disminución suficiente de la función:

$$\boxed{f(x_k+t_kd_k)\leq f(x_k)+\alpha t_k g_k^Td_k},\qquad 0<\alpha<1.$$

**Algoritmo (backtracking line search).** Se comienza con $t=1$ y se reduce multiplicativamente mediante $t\leftarrow\beta t$, con $0<\beta<1$, hasta satisfacer Armijo.

```text
Calcular g y una dirección d tal que gᵀd < 0
 t = 1
 mientras f(x + t*d) > f(x) + alpha*t*gᵀd:
     t = beta*t
 x = x + t*d
```

$\alpha$ regula la disminución exigida respecto a la predicción lineal y $\beta$ el factor de reducción. En los ejemplos usaremos $\alpha=0.25$, $\beta=0.5$.

*Justificación de terminación.* Para $g^Td<0$, la expansión de Taylor implica que la desigualdad se cumple para $t$ suficientemente pequeño, pues $1-\alpha>0$. Como $\beta^j\to0$, el procedimiento termina en un número finito de reducciones en aritmética exacta. La condición no garantiza por sí sola que toda la sucesión converja a un óptimo. En código se añade un límite de intentos y se rechazan valores no finitos o fuera del dominio.

![Figura 35. armijo](figures/29_armijo.svg)

*Figura 35. Para $\phi(t)=(1-2t)^2$, $\alpha=0.25$ y $\beta=0.5$, la recta de Armijo es $1-t$. Se rechaza $t=1$ y se acepta $t=0.5$.*

**Geometría y cuentas de Armijo.** Para $\phi(t)=f(x+td)$, $\phi'(0)=g^Td<0$. La recta $\ell_\alpha(t)=\phi(0)+\alpha t\phi'(0)$ es menos inclinada que la tangente para $0<\alpha<1$. En concreto, $\phi(t)-\ell_\alpha(t)=(1-\alpha)t\phi'(0)+o(t)<0$ para $t>0$ pequeño. Con $\alpha=1$ esta garantía desaparece; por ejemplo, $\phi(t)=1-4t+4t^2$ siempre está por encima de su tangente inicial para $t>0$.

Para esa función, $\phi(0)=1$ y $\phi'(0)=-4$. Armijo equivale a $4t^2-4(1-\alpha)t\le0$, es decir, $0<t\le1-\alpha$. Si $\alpha=0.25$, $\beta=0.5$, se rechaza $t=1$ (valor 1 frente a cota 0) y se acepta $t=0.5$ (valor 0 frente a cota 0.5). Con $\beta$ muy pequeño se pueden saltar pasos intermedios que hubieran sido buenos; con $\beta$ próximo a 1 pueden ser necesarias muchas evaluaciones. Con $\alpha$ pequeño la disminución exigida es menor.

![Figura 36. armijo_alpha](figures/52_armijo_alpha.svg)

*Figura 36. Las rectas de descenso suficiente dependen de $\alpha$; para $\alpha$ mayor, la desigualdad es más exigente.*

### 4.6. Métodos de región de confianza (trust region)

**Definición (método de región de confianza, trust region).** En vez de elegir primero una dirección y luego su longitud, construimos un modelo local $m_k$ (una función sencilla que aproxima $f$ en torno a $x_k$) y buscamos un paso dentro de una región de radio $\delta_k>0$:

$$\boxed{\min_{\|d\|\leq\delta_k}m_k(d)},\qquad m_k(d)=f(x_k)+g_k^Td+\tfrac12 d^TB_kd.$$

$B_k$ puede ser la hessiana exacta o una aproximación. Tras obtener un candidato $d_k$, se compara la reducción real con la predicha:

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

![Figura 37. trust modelo](figures/30_trust_modelo.svg)

*Figura 37. Ejemplo: comparación de $f(1+d)=(1+d)^4$ con $m_0(d)=1+4d+6d^2$ dentro del intervalo de confianza. En $d=-1/3$, la reducción real supera a la predicha.*

![Figura 38. trust region](figures/31_trust_region.svg)

*Figura 38. En dos dimensiones, el disco delimita los pasos admisibles. La flecha muestra un candidato sobre la frontera en dirección opuesta al gradiente, no necesariamente el minimizador exacto del subproblema.*


**Desarrollo: efecto del radio y cálculo adicional.** En el ejemplo $f(x)=x^4$, si $\delta_0=0.15$ en lugar de 1, el mínimo cuadrático sin restricciones $d=-1/3$ está fuera de la región. El mínimo del modelo en $[-0.15,0.15]$ es $d=-0.15$. La reducción predicha es $1-(1-0.6+0.135)=0.465$; la real es $1-0.85^4=0.47799375$. Así $\rho\approx1.028$, y dado que el paso está en la frontera, puede aumentarse el radio. No se debe aumentar el radio automáticamente cuando el paso está en el interior. Un modelo lineal es otra posibilidad: si $m(d)=f(x)+g^Td$ y $g\ne0$, el óptimo sobre la bola euclídea es $d=-\delta g/\|g\|$.

![Figura 39. trust_radio](figures/53_trust_radio.svg)

*Figura 39. Comparación de los radios 0.15 y 1: el menor obliga a recortar el paso óptimo del modelo.*

**MATLAB: trust region escalar didáctico.** Este fragmento resuelve exactamente el subproblema de $x^4$, que es escalar y convexo; no es un solucionador trust-region general.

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

---

## 5. Métodos de optimización sin restricciones

### 5.1. Gradient descent y steepest descent

**Definición (descenso del gradiente, gradient descent).** El método utiliza la dirección $d_k=-g_k$. Siempre que $g_k\neq0$,

$$g_k^Td_k=-\|g_k\|_2^2<0.$$

El método es

$$\boxed{x_{k+1}=x_k-t_k\nabla f(x_k).}$$

¿Por qué se denomina descenso más pronunciado? Por Cauchy–Schwarz, para todo vector unitario $v$,

$$g_k^Tv\geq-\|g_k\|_2,$$

con igualdad cuando $v=-g_k/\|g_k\|_2$. Es, por tanto, la dirección de máxima disminución instantánea respecto a la norma euclídea.

El paso puede ser constante o variable. Un paso constante demasiado grande puede sobrepasar un mínimo y causar oscilaciones o divergencia; uno demasiado pequeño puede ralentizar el método. La búsqueda lineal adapta el paso a la geometría local.

**Desarrollo: ejemplo cuadrático.** Si $f(x)=\tfrac12 ax^2$, $a>0$, entonces $x_{k+1}=(1-ta)x_k$. Converge a cero desde cualquier punto inicial si $0<t<2/a$. Este ejemplo muestra por qué la curvatura condiciona la elección del paso.

![Figura 40. paso gradiente](figures/32_paso_gradiente.svg)

*Figura 40. Para $f(x)=x^2/2$, el iterado es $x_{k+1}=(1-t)x_k$. Se comparan un paso pequeño, uno convergente rápido y otro divergente.*

![Figura 41. zigzag](figures/33_zigzag.svg)

*Figura 41. Sobre $f(x,y)=\tfrac12(x^2+12y^2)$, el descenso euclídeo con búsqueda exacta alterna direcciones por la diferente curvatura de los ejes.*

**Desarrollo: cuadrática multidimensional y búsqueda exacta.** Para $f(x)=\tfrac12x^TQx-b^Tx$, $Q\succ0$, tenemos $g=Qx-b$ y $\phi(t)=f(x-tg)=f(x)-t\|g\|^2+t^2g^TQg/2$. Derivando respecto a $t$:

$$t^*=\frac{g^Tg}{g^TQg}.$$

Con $Q=\operatorname{diag}(1,12)$, $b=0$ y $x_0=(2,1)$, $g_0=(2,12)$; $t_0=148/1732\approx0.0854503$. El siguiente punto es $(1.8291,-0.0254)$, y $g_1^Tg_0=0$ salvo redondeo. La búsqueda exacta interior impone $\phi'(t_k)=0$, por lo que dos gradientes consecutivos son ortogonales. La ortogonalidad no elimina necesariamente el zigzag; el método todavía puede zigzaguear en valles alargados.

![Figura 42. gradientes_ortogonales](figures/54_gradientes_ortogonales.svg)

*Figura 42. La dirección siguiente de gradiente es perpendicular a la anterior en la cuadrática con búsqueda exacta.*

Con paso constante, el error satisface $e_{k+1}=(I-tQ)e_k$. En la base de autovectores de $Q$, cada componente se multiplica por $1-t\lambda_i(Q)$. Se obtiene convergencia para $0<t<2/\lambda_{\max}(Q)$; si $Q$ tiene autovalores muy distintos, el paso seguro para los grandes puede ser demasiado pequeño para las direcciones planas.

### 5.2. Paso Barzilai–Borwein (BB2)

Se utilizan las diferencias de iterados y gradientes:

$$s_{k-1}=x_k-x_{k-1},\qquad y_{k-1}=g_k-g_{k-1}.$$

**Definición (paso Barzilai–Borwein BB2).** La variante BB2 elige

$$\boxed{t_k^{BB2}=\frac{s_{k-1}^Ty_{k-1}}{y_{k-1}^Ty_{k-1}}.}$$

Requiere $y_{k-1}\neq0$ y $s_{k-1}^Ty_{k-1}>0$ para obtener un paso positivo. Pueden imponerse cotas y recurrir a un paso alternativo si falla la condición. La dirección sigue siendo $-g_k$, pero el paso incorpora información de curvatura de las iteraciones previas. No garantiza descenso monótono.

![Figura 43. bb2](figures/34_bb2.svg)

*Figura 43. Trayectorias calculadas sobre la misma cuadrática y desde el mismo punto con búsqueda exacta y BB2. Es un ejemplo, no una garantía de que BB2 siempre sea superior.*

**Desarrollo: de dónde sale BB2.** Aproximamos la inversa de la hessiana por una matriz escalar $tI$. Se desea que la aproximación $tI$ transforme el cambio de gradiente $y$ en el desplazamiento $s$, es decir $ty\approx s$. Ajustamos esa relación por mínimos cuadrados:

$$\min_t\|ty-s\|^2 \Longrightarrow 2t\,y^Ty-2y^Ts=0 \Longrightarrow t=\frac{s^Ty}{y^Ty}.$$

No necesita calcular $H$. Con $Q=\operatorname{diag}(1,12)$, $s=(-0.2,-0.6)^T$, $y=Qs=(-0.2,-7.2)^T$, resulta $t=4.36/51.88\approx0.08404$. El paso se parece a $1/12$, porque la variación del gradiente está dominada por la segunda componente. En un problema no convexo el numerador puede ser negativo. El script [matlab/02_descenso.m](matlab/02_descenso.m) compara paso constante, búsqueda exacta, Armijo y BB2.

### 5.3. Newton en una dimensión: búsqueda de raíces

**Algoritmo (Newton escalar para raíces).** Para resolver $F(x)=0$, Newton usa la aproximación lineal $F(x_k)+F'(x_k)(x-x_k)$ y obtiene

$$\boxed{x_{k+1}=x_k-\frac{F(x_k)}{F'(x_k)}.}$$

Para minimizar $f$, tomamos $F=f'$, con lo que

$$x_{k+1}=x_k-\frac{f'(x_k)}{f''(x_k)}.$$

Si la raíz es simple ($F'(x^*)\neq0$), $F$ tiene derivadas continuas hasta segundo orden cerca de la raíz y $x_0$ está suficientemente próximo, Newton converge al menos cuadráticamente. Si además $f''(x^*)>0$, la raíz del gradiente es un mínimo local estricto. Una raíz de $F$ no es necesariamente un mínimo.

Un paso puede fallar por denominador cercano a cero, valores no finitos o inicialización inadecuada. Rechazar iterados fuera de un intervalo es una salvaguarda limitada. Un Newton realmente protegido por intervalo mantiene un cambio de signo y puede usar bisección cuando el paso de Newton no es aceptable.

![Figura 44. newton raiz](figures/35_newton_raiz.svg)

*Figura 44. Newton aproxima $F$ mediante la tangente en el iterado y toma como nuevo punto la raíz de la recta. Ejemplo: $F(x)=x^2-2$.*

**Ejemplo resuelto: Newton escalar con dos puntos iniciales.** Para $f(x)=(x-1)^2+0.1(x-1)^4$ escribimos $u=x-1$. Se tiene $F=2u+0.4u^3$ y $F'=2+1.2u^2>0$, de manera que el mínimo global es único: $x^*=1$. La iteración en $u$ se simplifica:

$$u_{k+1}=u_k-\frac{2u_k+0.4u_k^3}{2+1.2u_k^2}=\frac{0.8u_k^3}{2+1.2u_k^2}.$$

Desde $u_0=0.5$, $u_1=0.1/2.3=0.04347826$ y $u_2\approx3.28386\cdot10^{-5}$. Desde $u_0=3$, $u_1=21.6/12.8=1.6875$. Obsérvese que, para esta función particular, $u_{k+1}/u_k^3\to0.4$: la convergencia local es cúbica, aunque el teorema general de Newton garantiza al menos orden cuadrático con hipótesis adecuadas.

| Inicio | Pasos hasta $|F|<10^{-8}$ | Solución aproximada | Residuo |
|---|---:|---|---:|
| 1.5 | 3 | 1.000000000000014 | $2.84\cdot10^{-14}$ |
| 4 | 5 | 1.000000000058033 | $1.16\cdot10^{-10}$ |

Resultados de la iteración explícita calculados con Python en doble precisión, no de una ejecución MATLAB. El criterio de paso pequeño es distinto del criterio de residuo: se debe informar del motivo de parada.

![Figura 45. newton_modelo](figures/55_newton_modelo.svg)

*Figura 45. El mínimo de la parábola de Taylor aproxima el mínimo de la función; no se minimiza la función original exactamente en cada paso.*

![Figura 46. newton_escalar_entrega](figures/56_newton_escalar_entrega.svg)

*Figura 46. Las dos inicializaciones del ejemplo escalar llegan al mismo mínimo, pero requieren distinto número de actualizaciones.*

### 5.4. Método de la secante

**Definición (método de la secante).** Si no se dispone de $F'$, se aproxima mediante

$$F'(x_k)\approx\frac{F(x_k)-F(x_{k-1})}{x_k-x_{k-1}}.$$

Al sustituir en Newton se obtiene

$$\boxed{x_{k+1}=x_k-F(x_k)\frac{x_k-x_{k-1}}{F(x_k)-F(x_{k-1})}.}$$

Requiere dos puntos iniciales y diferencias no nulas. Aplicado a $F=f'$, evita calcular explícitamente $f''$. Esta idea motiva las ecuaciones secantes de quasi-Newton en dimensión superior.

![Figura 47. secante](figures/36_secante.svg)

*Figura 47. La recta que une dos evaluaciones consecutivas sustituye a la tangente; su intersección con el eje horizontal define el siguiente iterado.*

**Ejemplo de la secante.** Para $F(x)=x^2-2$, $x_0=1$, $x_1=2$, tenemos $F(x_0)=-1$, $F(x_1)=2$ y

$$x_2=2-2\frac{2-1}{2-(-1)}=\frac43,\qquad x_3=\frac43-\frac{-2/9}{-2/9-2}\left(\frac43-2\right)=1.4.$$

Con una raíz simple y regularidad apropiada, la secante tiene orden superlineal aproximadamente $(1+\sqrt5)/2$ en condiciones no degeneradas; Newton normalmente necesita menos iteraciones, pero la secante evita evaluar la derivada. La aproximación de derivada de una iteración a otra es distinta de una diferencia finita con incremento elegido externamente.

### 5.5. Newton multidimensional: dos interpretaciones

**Algoritmo (Newton multidimensional).** Se puede deducir de dos maneras equivalentes.

**A. Minimizar el modelo cuadrático.** Para $f\in C^2$,

$$f(x_k+d)\approx m_k(d)=f(x_k)+g_k^Td+\tfrac12d^TH_kd.$$

La condición de estacionariedad del modelo es

$$\nabla_d m_k(d)=g_k+H_kd=0.$$

Si $H_k$ es definida positiva, este punto es su único mínimo. Si es invertible pero indefinida, es solo un punto estacionario del modelo.

**Definición (matriz jacobiana).** Para una aplicación diferenciable $F:\mathbb R^n\to\mathbb R^m$, $J_F(x)_{ij}=\partial F_i(x)/\partial x_j$.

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

**Convergencia.** Bajo hipótesis locales adecuadas (hessiana no singular en la solución y suficientemente regular, por ejemplo, con variación acotada por una constante multiplicada por la distancia entre puntos (regularidad Lipschitz, definida en 5.6)), el Newton de paso completo converge al menos cuadráticamente si parte suficientemente cerca. No se garantiza convergencia global ni que una raíz encontrada sea un mínimo.

**Notación de complejidad.** $O(n^q)$ representa una cota superior asintótica proporcional a $n^q$, donde $n$ es la dimensión del problema. Una matriz densa es una matriz sin una estructura de ceros que pueda explotarse de forma significativa.

Una hessiana densa necesita almacenamiento $O(n^2)$ y un sistema denso genérico cuesta típicamente $O(n^3)$ para resolverse por factorización. La información de curvatura puede reducir las iteraciones, pero incrementa el coste por iteración.

![Figura 48. newton 2d](figures/37_newton_2d.svg)

*Figura 48. En la cuadrática estrictamente convexa de la figura, Newton completo llega al óptimo en un paso; el gradiente requiere varias iteraciones.*

**Proposición (modelo de Newton con hessiana semidefinida o indefinida).** Si $f$ es convexa $C^2$ sobre dominio abierto y admite un óptimo, el modelo cuadrático es convexo en cada iteración. Si $H_k\succeq0$ y el sistema $H_kd=-g_k$ es consistente, cualquier solución minimiza ese modelo, aunque no necesariamente sea única. Si no es consistente, existe una componente del gradiente en el núcleo de $H_k$ y el modelo es no acotado inferiormente. Si $H_k$ tiene un autovalor negativo, tomar $d=t v$ en esa dirección hace que el término cuadrático tienda a $-\infty$; resolver la ecuación estacionaria no minimiza el modelo. Esto explica el uso de trust region o regularización cúbica en problemas no convexos.

**Ejemplo polinómico: cálculo de la dirección de Newton.** Para

$$f(x,y)=y^4+x^3+3x^2+4y^2-4xy-5y+8,$$

$$g=\begin{pmatrix}3x^2+6x-4y\\4y^3+8y-4x-5\end{pmatrix},\quad H=\begin{pmatrix}6x+6&-4\\-4&12y^2+8\end{pmatrix}.$$

En $(0,0)$, $g=(0,-5)^T$, $H=\left(\begin{smallmatrix}6&-4\\-4&8\end{smallmatrix}\right)$. El sistema $6d_x-4d_y=0$, $-4d_x+8d_y=5$ da $d=(5/8,15/16)^T$. La dirección es de descenso ($g^Td=-75/16$). Esto no garantiza el mínimo global: la función contiene $x^3$ y no está acotada inferiormente.

**Ejemplo resuelto: Newton en dos dimensiones desde dos inicios.** Sea $u=x-1,v=y+1$ y $f=u^2+2v^2+0.1u^4+0.1v^4$. Entonces

$$g=\begin{pmatrix}2u+0.4u^3\\4v+0.4v^3\end{pmatrix},\quad H=\begin{pmatrix}2+1.2u^2&0\\0&4+1.2v^2\end{pmatrix}\succ0.$$

Las dos componentes se actualizan independientemente: $u_{k+1}=0.8u_k^3/(2+1.2u_k^2)$, $v_{k+1}=0.8v_k^3/(4+1.2v_k^2)$. Para $(1.5,-0.5)$, el primer paso da $(1.04347826,-0.97674419)$; desde $(4,2)$ da $(2.6875,0.45945946)$. Con el criterio $\|g\|_2<10^{-8}$ y máximo 50 pasos:

| Inicio | Pasos | Solución (redondeada) | Norma final de gradiente |
|---|---:|---|---:|
| $(1.5,-0.5)$ | 3 | $(1,-1)$ | $2.84\cdot10^{-14}$ |
| $(4,2)$ | 5 | $(1,-1)$ | $1.16\cdot10^{-10}$ |

El mínimo exacto vale cero; los valores calculados son de orden $10^{-28}$ y $10^{-21}$. La hessiana definida positiva en todo el espacio demuestra convexidad estricta. La figura muestra trayectorias obtenidas mediante las fórmulas, no capturas de MATLAB.

![Figura 49. newton_vectorial_entrega](figures/57_newton_vectorial_entrega.svg)

*Figura 49. Las dos trayectorias convergen al mismo mínimo global único.*

### 5.6. Damped Newton y salvaguardas

**Definición (Newton amortiguado, damped Newton).** Newton amortiguado usa

$$\boxed{x_{k+1}=x_k+t_kd_k,\qquad H_kd_k=-g_k.}$$

Armijo permite reducir el paso cuando el completo no produce suficiente descenso. En la variante protegida, si la dirección de Newton es no finita, el sistema no se puede resolver fiablemente o $g_k^Td_k\geq0$, se sustituye por $-g_k$. El gradiente debe comprobarse antes de ese test, pues en un punto estacionario no se necesita buscar dirección de descenso.

```text
Mientras no se alcance la tolerancia de gradiente ni el máximo de iteraciones:
    Resolver H*d = -g
    Si el sistema falla o d no es finita o gᵀd >= 0:
        d = -g
    Buscar t mediante Armijo (con máximo de intentos)
    Si la búsqueda falla, terminar informando del motivo
    x = x + t*d
```

**Definición (hessiana Lipschitz).** La hessiana es Lipschitz en un conjunto si existe $L_2\ge0$ tal que $\|H(x)-H(y)\|_2\le L_2\|x-y\|_2$ para todos los puntos del conjunto; la norma matricial es la inducida por la euclídea, $\|A\|_2=\sup_{\|v\|_2=1}\|Av\|_2$.

**Proposición (regularización cúbica).** Si la hessiana es Lipschitz con constante $L_2$ a lo largo del segmento entre $x$ y $x+d$, el error del modelo de Taylor de segundo orden puede acotarse:

$$f(x+d)\leq f(x)+\nabla f(x)^Td+\tfrac12d^T\nabla^2f(x)d+\tfrac{L_2}{6}\|d\|_2^3.$$

El término cúbico permite construir un modelo superior que penaliza pasos grandes incluso cuando la hessiana no es definida positiva. Es una alternativa a trust region para funciones no convexas: se minimiza el modelo con el término cúbico, en vez de imponer una cota explícita al tamaño del paso.

**Ejemplo resuelto.** Para $f(x)=e^x-x$, $f'(x)=e^x-1$ y $f''(x)=e^x$, el minimizador único es $0$. Desde $x_0=-3$, el paso de Newton es $d=e^3-1\approx19.09$, de modo que un paso completo salta muy lejos del mínimo. Una búsqueda Armijo reduce ese paso antes de aceptarlo. El ejemplo muestra que una dirección de descenso no garantiza que cualquier longitud de paso produzca descenso.

![Figura 50. damped newton](figures/38_damped_newton.svg)

*Figura 50. Ejemplo: desde $x_0=-3$, el Newton completo para $e^x-x$ se aleja mucho del mínimo. Armijo acepta un paso reducido $t=0.125$ (calculado en Python).*

![Figura 51. regularizacion cubica](figures/39_regularizacion_cubica.svg)

*Figura 51. Ejemplo de modelo cuadrático con curvatura negativa, $-d^2/2$. Añadir $|d|^3/3$ produce un modelo acotado inferiormente y penaliza pasos grandes.*

**Desarrollo del backtracking para $f(x)=e^x-x$.** Con $x_0=-3$, $f(x_0)=3.049787$, $g=-0.950213$, $H=0.049787$ y $d=19.085537$. El producto $gd\approx-18.1353$. Con $\alpha=0.25$, la cota de Armijo es $3.049787-4.5338t$. Los pasos candidatos son $1,1/2,1/4,1/8$; los tres primeros se rechazan (el coste de la exponencial crece demasiado) y el último se acepta, dando $x_1=-0.6143079$.

| $k$ | $x_k$ | $t_k$ | $f(x_k)-1$ |
|---:|---:|---:|---:|
| 0 | -3.000000 | 0.125 | 2.049787 |
| 1 | -0.614308 | 1 | 0.155323 |
| 2 | 0.234069 | 1 | 0.029663 |
| 3 | 0.025376 | 1 | $3.2472\cdot10^{-4}$ |
| 4 | 0.00031927 | 1 | $5.0972\cdot10^{-8}$ |
| 5 | $5.0961\cdot10^{-8}$ | 1 | $\approx1.3\cdot10^{-15}$ |

La iteración final tiene residuo menor que $10^{-8}$. Cerca del óptimo el modelo es preciso y Armijo admite pasos completos; Newton recupera su comportamiento local rápido. En la escala logarítmica se omiten errores exactamente cero y los últimos valores pueden estar dominados por redondeo.

![Figura 52. damped_entrega](figures/58_damped_entrega.svg)

*Figura 52. El primer paso se amortigua; las iteraciones posteriores aceptan paso completo. Datos calculados mediante el algoritmo explícito en Python.*

**Código MATLAB para Newton.** [matlab/03_newton_entrega.m](matlab/03_newton_entrega.m) contiene cuatro experimentos (Newton escalar, vectorial, amortiguado y protegido) y las funciones [Newton.m](matlab/Newton.m), [CALCfun.m](matlab/CALCfun.m) y [my_newton.m](matlab/my_newton.m). Son implementaciones didácticas pendientes de ejecución en MATLAB. El código registra los residuos y pasos, estados y recuentos de evaluaciones, utiliza el operador `\` y rechaza valores no finitos. El ejemplo de Newton protegido se compara con `fminsearch` (un método que solo usa evaluaciones de la función) sobre la función de prueba que se introduce en 7.5, desde $(-1,0)$.

**Desarrollo: por qué el término cúbico tiene factor $1/6$.** En el segmento $x+td$, Taylor integral da $f(x+d)=f(x)+g^Td+\int_0^1(1-t)d^TH(x+td)d\,dt$. Restando el término $\tfrac12d^TH(x)d$, el valor absoluto del resto es a lo sumo $L_2\|d\|^3\int_0^1t(1-t)dt=L_2\|d\|^3/6$ cuando $H$ es Lipschitz en el segmento.

### 5.7. Quasi-Newton: idea general

**Definición (método quasi-Newton).** En lugar de recalcular una matriz de derivadas en cada iteración se construye una aproximación y se actualiza con diferencias observadas. Para optimización, $B_k\approx H_k$ y

$$B_kd_k=-g_k,\qquad x_{k+1}=x_k+t_kd_k.$$

**Definición (ecuación secante multidimensional).** Dados $s_k=x_{k+1}-x_k$ e $y_k=g_{k+1}-g_k$, la condición $B_{k+1}s_k=y_k$ exige que la nueva aproximación de la hessiana reproduzca el cambio de gradiente observado. Para una aproximación de la jacobiana de un sistema $F(x)=0$, se usa la diferencia $F(x_{k+1})-F(x_k)$ en lugar de $y_k$. La actualización debe conservar, en lo posible, las propiedades deseadas de la matriz y no modificarla más de lo necesario.

**Motivación computacional.** Para un sistema $F(x)=0$, Newton evalúa $J_F(x_k)$ y resuelve $J_F(x_k)d=-F(x_k)$ en cada paso. Una alternativa es aproximar cada columna mediante diferencias finitas $[F(x_k+h e_i)-F(x_k)]/h$, donde $e_i$ es el vector canónico con un uno en la componente $i$ y ceros en las demás, y $h\ne0$ es un incremento pequeño. Eso evita derivadas analíticas, pero sigue requiriendo evaluar columnas y resolver el sistema. Si los iterados convergen y la jacobiana es continua, las matrices sucesivas se parecen: actualizar la aproximación e incluso su inversa permite reutilizar información y reducir coste. No se debe confundir un método quasi-Newton con un Newton que simplemente calcula derivadas por diferencias finitas cada vez.

### 5.8. Broyden: actualización de la jacobiana

Para resolver $F:\mathbb R^n\to\mathbb R^n$, $F(x)=0$, se aproxima su jacobiana $J_F$ mediante $B_k$. Sean

$$s_k=x_{k+1}-x_k,\qquad q_k=F(x_{k+1})-F(x_k).$$

Se impone $B_{k+1}s_k=q_k$.

**Definición (actualización de Broyden).** Una actualización de rango uno añade una matriz $uv^T$ (su rango es como máximo uno). La actualización de Broyden es

$$\boxed{B_{k+1}=B_k+\frac{(q_k-B_ks_k)s_k^T}{s_k^Ts_k}.}$$

Multiplicando por $s_k$ se comprueba directamente que satisface la ecuación secante. No exige calcular una nueva jacobiana exacta; tampoco conserva necesariamente la simetría.

**Teorema (Sherman–Morrison).** Si $B$ es invertible, $P=B^{-1}$ y $1+v^TPu\ne0$, entonces

$$(B+uv^T)^{-1}=P-\frac{Puv^TP}{1+v^TPu}.$$

Si $P_k=B_k^{-1}$, este teorema proporciona la actualización inversa de Broyden

$$P_{k+1}=P_k+\frac{(s_k-P_kq_k)s_k^TP_k}{s_k^TP_kq_k},$$

si el denominador no es cero. Así se evita invertir explícitamente la nueva aproximación.

**Ejemplo resuelto de Broyden.** Para $F(x,y)=(x^2+y-3,x+y^2-3)^T$, con $x_0=(1,1)^T$, $B_0=2I$, se obtiene $x_1=(1.5,1.5)^T$, $s_0=(0.5,0.5)^T$, $q_0=(1.75,1.75)^T$, y

$$B_1=\begin{pmatrix}2.75&0.75\\0.75&2.75\end{pmatrix},\qquad P_1=\begin{pmatrix}11/28&-3/28\\-3/28&11/28\end{pmatrix}.$$

![Figura 53. broyden](figures/40_broyden.svg)

*Figura 53. Curvas de las dos ecuaciones del ejemplo de Broyden y primer paso. A la derecha se ve la diferencia real entre las evaluaciones y el nuevo modelo secante corregido.*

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

### 5.9. BFGS: aproximación de la hessiana

**Definición (método BFGS).** El método Broyden–Fletcher–Goldfarb–Shanno se especializa en optimización. Se busca una aproximación simétrica y, en condiciones adecuadas, definida positiva. Definimos

$$s_k=x_{k+1}-x_k=t_kd_k,\qquad y_k=g_{k+1}-g_k$$

La ecuación secante es

$$\boxed{B_{k+1}s_k=y_k.}$$

La actualización de la hessiana aproximada es

$$\boxed{B_{k+1}=B_k+\frac{y_ky_k^T}{y_k^Ts_k}-\frac{B_ks_ks_k^TB_k}{s_k^TB_ks_k}.}$$

La actualización es de rango dos. Si $B_k\succ0$ y se cumple la **condición de curvatura** $y_k^Ts_k>0$, la nueva matriz sigue siendo definida positiva. Esta condición es necesaria para que una matriz definida positiva satisfaga la ecuación secante, ya que $y_k^Ts_k=s_k^TB_{k+1}s_k>0$.

Para actualizar directamente la inversa aproximada $P_k=B_k^{-1}$, definimos $r_k=1/(y_k^Ts_k)$ y usamos

$$\boxed{P_{k+1}=(I-r_ks_ky_k^T)P_k(I-r_ky_ks_k^T)+r_ks_ks_k^T.}$$

El método calcula $d_k=-P_kg_k$, realiza una búsqueda lineal, calcula el nuevo gradiente y actualiza $P_k$. Armijo por sí sola no garantiza la condición de curvatura en problemas generales; se debe comprobar o emplear una estrategia que la asegure.

**Definición (norma de Frobenius).** Para una matriz $A$, $\|A\|_F=\sqrt{\sum_{ij}|a_{ij}|^2}$.

**Interpretación variacional.** Se puede buscar una matriz cercana a $B_k$, simétrica y que satisfaga la secante. Un problema de mínima modificación en norma de Frobenius ponderada es

$$\min_{\widehat B}\|W^{-1}(\widehat B-B_k)W^{-T}\|_F\quad\text{s.a. }\widehat B=\widehat B^T,\ \widehat Bs_k=y_k,$$

con $W$ invertible y $WW^Ts_k=y_k$. La elección de la métrica determina la fórmula de actualización; no todas las soluciones de un problema de mínima modificación corresponden a BFGS. En particular, esta formulación ponderada para la matriz directa conduce a otra actualización, **DFP (Davidon–Fletcher–Powell)**:

$$B_+= (I-\rho ys^T)B(I-\rho sy^T)+\rho yy^T,\qquad \rho=1/(y^Ts).$$

Esta matriz es simétrica, satisface $B_+s=y$ y conserva la positividad si $B\succ0$ y $y^Ts>0$. Se distingue de la actualización BFGS de la hessiana.

Bajo hipótesis adecuadas, BFGS puede alcanzar convergencia superlineal. **Definición (L-BFGS, limited-memory BFGS).** Esta variante conserva un número limitado $\ell$ de pares recientes $(s_i,y_i)$ en vez de una matriz densa, con almacenamiento $O(\ell n)$, útil en gran dimensión.

![Figura 54. bfgs](figures/41_bfgs.svg)

*Figura 54. Para una cuadrática con $H=\left(\begin{smallmatrix}4&1\\1&2\end{smallmatrix}\right)$, la actualización BFGS desde $B_0=I$ incorpora la curvatura observada en la dirección verde; no recupera necesariamente toda la hessiana en un paso.*

**Comprobaciones de BFGS.** Si $B=B^T\succ0$, $y^Ts>0$, $s\ne0$, la actualización es simétrica. Multiplicando por $s$:

$$B_+s=Bs+y\frac{y^Ts}{y^Ts}-Bs\frac{s^TBs}{s^TBs}=y.$$

Para $v\ne0$, $v^TB_+v=v^TBv-(v^TBs)^2/(s^TBs)+(v^Ty)^2/(y^Ts)$. Los dos primeros términos juntos son no negativos por Cauchy–Schwarz con el producto escalar inducido por $B$. Si son cero, $v$ es múltiplo de $s$, por lo que $v^Ty\ne0$ y el último término es positivo. Se demuestra así que $B_+\succ0$. También prueba un resultado de existencia: dados $s,y$ con $y^Ts>0$, basta aplicar la actualización a $B=I$.

**Ejemplo numérico.** Con $B_0=I$, $s=(1,1)^T$, hessiana real $Q=\left(\begin{smallmatrix}4&1\\1&2\end{smallmatrix}\right)$, resulta $y=Qs=(5,3)^T$, $y^Ts=8$ y $s^Ts=2$.

$$B_1=I+\frac18\begin{pmatrix}25&15\\15&9\end{pmatrix}-\frac12\begin{pmatrix}1&1\\1&1\end{pmatrix}=\frac18\begin{pmatrix}29&11\\11&13\end{pmatrix}.$$

Se verifica $B_1s=(5,3)^T$. $\det B_1=4$, $B_{11}>0$, luego es definida positiva. No coincide con $Q$; una única ecuación secante no fija toda la matriz.

![Figura 55. bfgs_secante](figures/59_bfgs_secante.svg)

*Figura 55. Tras actualizar $B_0$, la forma cuadrática cambia y la matriz reproduce la curvatura observada en la dirección $s$.*

**Definición (condiciones de Wolfe).** Para una dirección de descenso $d$, un paso $t>0$ satisface las condiciones de Wolfe si cumple Armijo con $0<c_1<1$ y $\nabla f(x+td)^Td\ge c_2\nabla f(x)^Td$, donde $c_1<c_2<1$. La segunda es la condición de curvatura. Si $s=td$ e $y=\nabla f(x+td)-\nabla f(x)$, entonces $y^Ts\ge t(c_2-1)\nabla f(x)^Td>0$. Así se garantiza la condición de curvatura de BFGS. Con Armijo sola debe comprobarse y omitir o modificar la actualización si falla.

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

[matlab/04_quasinewton.m](matlab/04_quasinewton.m) desarrolla Broyden y BFGS, con búsqueda de Armijo y comprobación de curvatura. En una implementación BFGS densa, las operaciones de rango dos pueden realizarse en $O(n^2)$; L-BFGS evita almacenar matrices densas.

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

### 6.1. Motivación: cotas y certificados

En el ejemplo lineal de la sección 3, $x+y\leq4$ y $x\leq3$ implican

$$3x+2y=2(x+y)+x\leq2\cdot4+3=11.$$

El punto factible $(3,1)$ alcanza 11, por lo que es óptimo. Una combinación ponderada de las restricciones permite certificar el valor óptimo sin enumerar los vértices. Para minimización, la dualidad lagrangiana construye cotas inferiores de manera sistemática.

### 6.2. Problema primal y función lagrangiana

**Definición (problema primal).** Es el problema original de optimización. Consideremos $\min f_0(x)$ sujeto a $f_i(x)\le0$ y $h_j(x)=0$, no necesariamente convexo, con valor óptimo $p^*$ y dominio común $D$.

**Definición (función lagrangiana y multiplicadores de Lagrange).** Para cada desigualdad se introduce un multiplicador $\lambda_i$ y para cada igualdad uno $\nu_j$. La lagrangiana es

$$\boxed{L(x,\lambda,\nu)=f_0(x)+\sum_{i=1}^{m}\lambda_i f_i(x)+\sum_{j=1}^{p}\nu_j h_j(x).}$$

La lagrangiana está definida sobre $D\times\mathbb R^m\times\mathbb R^p$ (antes de imponer la factibilidad dual). En notación vectorial $L=f_0+\lambda^Tf+\nu^Th$. Los multiplicadores son $\lambda\in\mathbb R^m$ (desigualdades) y $\nu\in\mathbb R^p$ (igualdades); al construir cotas inferiores se exige $\lambda\geq0$, mientras que $\nu$ no está restringido en signo.

### 6.3. Función dual de Lagrange

**Definición (función dual de Lagrange).** Es el ínfimo de la lagrangiana respecto a la variable primal, manteniendo fijos los multiplicadores:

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

![Figura 56. lagrangiana](figures/42_lagrangiana.svg)

*Figura 56. Ejemplo del apartado 6.5: para cada multiplicador $\lambda\geq0$, el mínimo de $L(x,\lambda)$ sobre todo el dominio es una cota inferior del óptimo primal.*

### 6.4. Problema dual, factibilidad y brecha

**Definición (problema dual).** Buscamos la mejor cota inferior posible:

$$\boxed{d^*=\sup_{\lambda\geq0,\nu\in\mathbb R^p}g(\lambda,\nu).}$$

**Definición (factibilidad dual).** Un punto dual factible tiene $\lambda\geq0$ y $g(\lambda,\nu)>-\infty$; es decir, pertenece a $\operatorname{dom}(-g)$ y satisface el signo exigido. El problema dual es convexo en el sentido de maximizar una función cóncava sobre un conjunto convexo.

**Teorema (dualidad débil).** $d^*\leq p^*$ siempre.

**Definición (dualidad fuerte).** Se dice que hay dualidad fuerte cuando $d^*=p^*$. La convexidad por sí sola no basta en general.

**Definición (brecha de dualidad).** Si ambos valores son finitos, la brecha de dualidad es $p^*-d^*\geq0$. Para cualquier punto primal factible y cualquier punto dual factible,

$$g(\lambda,\nu)\leq d^*\leq p^*\leq f_0(x).$$

**Certificado práctico.** Si $f_0(x)=g(\lambda,\nu)$, ambos puntos son óptimos. Si la diferencia es pequeña, acota el error de suboptimalidad primal $f_0(x)-p^*$.

### 6.5. Ejemplo algebraico adicional

**Ejemplo resuelto.** Consideremos el problema:

$$\min_x x^2\quad\text{s.a. }1-x\leq0.$$

El primal tiene $x^*=1$, $p^*=1$. La lagrangiana es $L(x,\lambda)=x^2+\lambda(1-x)$, $\lambda\geq0$. Minimizando en todo $\mathbb R$, obtenemos $x=\lambda/2$ y

$$g(\lambda)=\lambda-\frac{\lambda^2}{4}.$$

El máximo de esta parábola cóncava en $\lambda\geq0$ se alcanza en $\lambda^*=2$ y vale $1$. Por tanto $d^*=p^*=1$ en este ejemplo.

Este cálculo demuestra dualidad fuerte para el ejemplo concreto, pero no constituye un teorema general.

![Figura 57. dual](figures/43_dual.svg)

*Figura 57. La función dual cóncava $g(\lambda)=\lambda-\lambda^2/4$ alcanza el mismo valor que el primal cuando $\lambda=2$. La flecha ilustra la diferencia entre una cota dual subóptima y el óptimo primal.*


### 6.6. Interpretación geométrica adicional y restricciones duales

Para $\min x^2$ con $x\ge1$, cada $\lambda\ge0$ determina la parábola $L(x,\lambda)=x^2+\lambda(1-x)$. En $x\ge1$ queda por debajo de $f(x)$; el mínimo global de esa parábola sobre todo el dominio es $g(\lambda)$. Las curvas para $\lambda=0,1,2$ proporcionan cotas $0,0.75,1$, respectivamente. En $\lambda=2$ se alcanza el certificado exacto.

![Figura 58. lagrangianas](figures/60_lagrangianas.svg)

*Figura 58. Para cada multiplicador se minimiza la lagrangiana sobre todo el dominio, incluso puntos no factibles del primal.*

![Figura 59. dual_envolvente](figures/61_dual_envolvente.svg)

*Figura 59. El ínfimo puntual de las rectas $L(x,\lambda)$ genera la curva cóncava $g(\lambda)$; las rectas mostradas son una selección.*

**Demostración explícita de concavidad.** Con $z=(\lambda,\nu)$, $L(x,z)$ es afín respecto a $z$. Para $\theta\in[0,1]$,

$$\begin{aligned}g(\theta z_1+(1-\theta)z_2)&=\inf_x[\theta L(x,z_1)+(1-\theta)L(x,z_2)]\\&\ge\theta\inf_x L(x,z_1)+(1-\theta)\inf_x L(x,z_2)\\&=\theta g(z_1)+(1-\theta)g(z_2).\end{aligned}$$

Esto vale incluso si $f_0$ no es convexa. El dominio efectivo de $-g$ es $\{z:g(z)>-\infty\}$; la factibilidad dual requiere además $\lambda\ge0$. Una $\lambda\ge0$ con $g=-\infty$ solo proporciona una cota trivial.

**Ejemplo LP general.** Para el primal $\min c^Tx$ con $Ax=b$, $x\ge0$, dejamos la no negatividad como dominio y dualizamos solo la igualdad con signo $L=c^Tx+y^T(b-Ax)$. El ínfimo en $x\ge0$ vale $b^Ty$ cuando $c-A^Ty\ge0$ (tomar $x=0$), y $-\infty$ en caso contrario (una coordenada de coeficiente negativo puede crecer sin límite). Así se obtiene $\max b^Ty$ sujeto a $A^Ty\le c$. Esta construcción da un ejemplo concreto de por qué las restricciones duales surgen al exigir que el ínfimo sea finito; no presupone dualidad fuerte.

---

## 7. Conexión con MATLAB

### 7.1. Clasificación de solvers

**Definición (solver).** Es una implementación de un algoritmo numérico para resolver una clase de problemas. Los métodos de orden cero utilizan solo valores de la función; los de primer orden utilizan también el gradiente y los de segundo orden incorporan derivadas segundas. Un método quasi-Newton aproxima la información de segundo orden sin evaluarla directamente.

**Definición (sección áurea e interpolación parabólica).** La sección áurea reduce un intervalo usando comparaciones de valores interiores; la interpolación parabólica ajusta una parábola a puntos evaluados para estimar su vértice.

**Definición (Nelder–Mead).** Método de orden cero que modifica un conjunto de $n+1$ puntos para buscar un mínimo local; se desarrolla en 7.2.

| Solver | Tipo de problema | Método | Toolbox |
|---|---|---|---|
| `fminbnd` | Escalar en intervalo acotado | Sección áurea e interpolación parabólica | MATLAB base |
| `fminsearch` | Sin restricciones | Nelder–Mead (orden cero) | MATLAB base |
| `fminunc` | Sin restricciones | Quasi-Newton o trust region | Optimization Toolbox |
| `linprog` | Programación lineal | Solver especializado de LP | Optimization Toolbox |
| `fmincon` | No lineal con restricciones | Solver de optimización restringida | Optimization Toolbox |

`fminbnd` busca un mínimo local dentro del intervalo, no garantiza el óptimo global si hay varios mínimos. Si interesa el mínimo en un intervalo cerrado, conviene comparar también los extremos. `fminsearch` solo utiliza evaluaciones de la función y puede depender del punto inicial. `fminunc` aproxima gradientes numéricamente si no se suministran, o utiliza los facilitados por el usuario; quasi-Newton utiliza BFGS en la configuración BFGS y una búsqueda lineal con interpolación cúbica. No debe identificarse automáticamente esa búsqueda con el algoritmo de Armijo del apartado 4.5.

**Métodos escalares sin derivadas.** `fminbnd` combina sección áurea (reducción del intervalo a partir de comparaciones) e interpolación parabólica (estimar un vértice de parábola mediante valores evaluados). Si la función es continua pero multimodal, puede devolver un mínimo local, no necesariamente el global. Si el mínimo está en una frontera puede aproximarse lentamente a ella; para un intervalo cerrado conviene evaluar también los extremos. No confundir la búsqueda acotada escalar con la minimización sin restricciones.

**Desarrollo: sección áurea.** Con $r=(\sqrt5-1)/2\approx0.618$, los puntos interiores $c=b-r(b-a)$ y $d=a+r(b-a)$ permiten, bajo unimodalidad (la función decrece hasta su mínimo y luego crece), descartar un tramo: si $f(c)<f(d)$, conservar $[a,d]$; si $f(c)>f(d)$, conservar $[c,b]$. Una evaluación interior se reutiliza en el siguiente intervalo. La interpolación parabólica puede ser más rápida cerca del mínimo, pero no siempre produce un candidato fiable.

### 7.2. Nelder–Mead

**Definición (simplex geométrico).** Es la envolvente convexa de $n+1$ puntos afínmente independientes en dimensión $n$ (segmento, triángulo, tetraedro...). La envolvente convexa de un conjunto de puntos es el conjunto de todas sus combinaciones convexas; la independencia afín de $v_0,\ldots,v_n$ significa que $v_1-v_0,\ldots,v_n-v_0$ son linealmente independientes. El centroide de $r$ puntos es su media aritmética $c=\frac1r\sum_{i=1}^r x_i$.

**Algoritmo (Nelder–Mead).** Mantiene un simplex geométrico y compara sus vértices. Ordena los vértices por coste y modifica el peor mediante reflexión respecto al centroide de los restantes, expansión si la reflexión funciona especialmente bien, contracción cuando es insuficiente o reducción de todo el simplex hacia el mejor vértice.

No es el método simplex de programación lineal: aquí el simplex se desplaza y deforma explorando una función no lineal; en LP se pivota entre bases de un conjunto factible fijo.

![Figura 60. nelder mead](figures/44_nelder_mead.svg)

*Figura 60. Operaciones geométricas de Nelder–Mead en dos dimensiones. El triángulo gris es el inicial y el azul el candidato; las operaciones son alternativas, no cuatro pasos obligatorios de una iteración.*

**Cuentas de Nelder–Mead.** En dimensión dos, ordenamos tres puntos por sus costes y calculamos el centroide $c$ de los dos mejores (excluyendo el peor $w$). Con coeficientes típicos, la reflexión es $r=c+(c-w)$; la expansión $e=c+2(r-c)$; la contracción exterior $c+0.5(r-c)$ o interior $c+0.5(w-c)$; reducción $x_i\gets x_{best}+0.5(x_i-x_{best})$. Se decide qué operación usar comparando costes, no ejecutando las cuatro en secuencia.

Por ejemplo, para $f=x^2+y^2$, los puntos $(0,1),(1,0),(2,2)$ tienen valores $1,1,8$. Centroide $c=(0.5,0.5)$, reflexión $r=(-1,-1)$ con coste 2; no supera a los dos mejores, pero mejora al peor. La contracción exterior $(-0.25,-0.25)$ tiene coste 0.125 y resulta aceptable. El método usa únicamente valores de $f$, no requiere suavidad diferenciable pero la continuidad local favorece su comportamiento. Puede estancarse o converger a un punto no estacionario incluso en ciertos problemas suaves; la dimensionalidad y la escala influyen. Si hay variables complejas se descomponen en partes real e imaginaria, pues estos solvers usan variables y objetivos reales.

### 7.3. Sintaxis básica y gradientes analíticos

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

**Opciones de `fminunc`.** BFGS es la configuración por defecto descrita aquí, con búsqueda lineal basada en aproximación cúbica (ajustar un polinomio de grado tres para estimar un paso); el algoritmo trust-region descrito es un método híbrido de región de confianza bidimensional con gradientes conjugados. Este detalle depende de la implementación/versión; no equivale al pequeño trust-region escalar del apartado 4.6. Ejecutar `optimoptions('fminunc')` para ver opciones. Si no se proporciona el gradiente, BFGS lo estima mediante diferencias finitas, aumentando `funcCount`; `SpecifyObjectiveGradient=true` informa de que `fun` devuelve `[f,g]`. BFGS requiere memoria $O(n^2)$; L-BFGS requiere memoria lineal para número fijo de pares; trust region requiere suministrar el gradiente.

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

El segundo problema tiene solución $(1/\sqrt2,1/\sqrt2)$. `fmincon` intenta encontrar un mínimo local; su éxito global debe justificarse por convexidad u otro argumento. La sintaxis corta `linprog(c,G,g)` y `fmincon(fun,x0,G,g)` representa problemas con desigualdades lineales únicamente.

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

### 7.5. Función de Rosenbrock como problema de prueba

**Definición (función de Rosenbrock).** Es una función de prueba (*benchmark*) para comparar el comportamiento de algoritmos de optimización:

$$f(x,y)=100(y-x^2)^2+(1-x)^2.$$

Tiene mínimo global único en $(1,1)$ con coste cero, porque ambos sumandos son no negativos y solo se anulan simultáneamente allí. No es globalmente convexa. Su valle curvo y estrecho hace que sea útil para comparar métodos.

Como referencia ilustrativa de rendimiento, se han reportado ejecuciones de trust region (31 iteraciones, 32 evaluaciones), BFGS (25–46 iteraciones, unas 106 evaluaciones) y un algoritmo genético (84 iteraciones, 1096 evaluaciones). Un algoritmo genético es una heurística poblacional que combina y modifica candidatos a partir de su calidad; no equivale a Nelder–Mead. Estos recuentos no se han reproducido y no establecen una comparación universal: dependen de los puntos iniciales, tolerancias y configuración.

![Figura 61. rosenbrock](figures/45_rosenbrock.svg)

*Figura 61. Curvas de nivel de Rosenbrock. El valle curvo dificulta la búsqueda del mínimo global $(1,1)$ a partir del punto inicial elegido.*


**Derivadas de Rosenbrock.** Sea $r=y-x^2$. Se obtiene

$$g=\begin{pmatrix}-400xr+2(x-1)\\200r\end{pmatrix},\qquad H=\begin{pmatrix}1200x^2-400y+2&-400x\\-400x&200\end{pmatrix}.$$

$\det H=400+80000(x^2-y)$ es negativo, por ejemplo, en $(0,1)$; por tanto $f$ no es convexa en todo $\mathbb R^2$. En el mínimo $(1,1)$, la hessiana $\left(\begin{smallmatrix}802&-400\\-400&200\end{smallmatrix}\right)$ es definida positiva con autovalores muy diferentes (aproximadamente 1001.60 y 0.399), lo que explica el valle estrecho. Para explorar la función podemos representarla en $[-2.5,2.5]^2$ y comparar BFGS desde $(-1,2.5)$ con Newton protegido desde $(-1,0)$. Los métodos `fminunc`/`fminsearch` no quedan restringidos al dominio gráfico salvo que se impongan cotas con otro solver.

![Figura 62. rosenbrock_trayectoria](figures/64_rosenbrock_trayectoria.svg)

*Figura 62. Trayectoria de Newton protegido con Armijo desde $(-1,0)$; generada con Python para ilustrar el método protegido, no con el código MATLAB.*

![Figura 63. rosenbrock_superficie](figures/65_rosenbrock_superficie.svg)

*Figura 63. Superficie con altura logarítmica para distinguir el valle de las paredes de gran coste.*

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

El script [matlab/05_solvers.m](matlab/05_solvers.m) compara opciones, incluyendo BFGS con/sin gradiente, trust region y Nelder–Mead, y ejecuta las tres prácticas. Los recuentos ilustrativos anteriores no deben confundirse con los que produzca este script.

### 7.6. Prácticas MATLAB desarrolladas

**Práctica 1: función escalar.** $f(x)=10-5e^{-(x-0.5)^2}+x^2$; $f'(x)=10(x-0.5)e^{-(x-0.5)^2}+2x$. El mínimo en el intervalo $[-2,2]$ es aproximadamente $x=0.41617693$, $f=5.20821164$ (referencia numérica calculada con SciPy). Además, para $x<0$ la derivada es negativa, para $x>0.5$ positiva y en $[0,0.5]$ la segunda derivada es positiva: $f''=2+10e^{-(x-0.5)^2}[1-2(x-0.5)^2]>0$. Por tanto existe una única raíz y es el mínimo global, no solo un mínimo obtenido por un solver. Los métodos pueden requerir distintos recuentos y terminar por razones distintas.

![Figura 64. practica_1](figures/62_practica_1.svg)

*Figura 64. Objetivo de el ejemplo de comparación de solvers, mostrando el punto inicial y el mínimo.*

```matlab
f = @(x) 10-5*exp(-(x-0.5).^2)+x.^2;
[xB,fB,flagB,oB] = fminbnd(f,-2,2);
[xS,fS,flagS,oS] = fminsearch(f,-2);
opts = optimoptions('fminunc','Algorithm','quasi-newton');
[xQ,fQ,flagQ,oQ] = fminunc(f,-2,opts);
xx = linspace(-2,2,500); plot(xx,f(xx)); hold on
plot([xB,xS,xQ],[fB,fS,fQ],'o'); grid on
```

**Práctica 2: clasificación.** El cálculo analítico está en 2.5. En Symbolic Math Toolbox se puede obtener mediante `syms x y real`, `g=gradient(f,[x,y])`, `H=hessian(f,[x,y])`, `S=solve(g==0,[x,y],'Real',true)`. Evaluar $H$ en las soluciones con `subs`, aplicar el criterio del determinante y representar la superficie con `surf` y curvas de nivel con `contour`. Las figuras no sustituyen a la clasificación matemática.

**Práctica 3: función parametrizada.** $f(x,y)=(x-a)^2+(y-b)^2+P\cos x\sin y$. Para $a=b=P=10$,

$$g=\begin{pmatrix}2(x-10)-10\sin x\sin y\\2(y-10)+10\cos x\cos y\end{pmatrix},\quad H=\begin{pmatrix}2-10\cos x\sin y&-10\sin x\cos y\\-10\sin x\cos y&2-10\cos x\sin y\end{pmatrix}.$$

En $(0,\pi/2)$, $H=-8I$, así que la función no es convexa. Desde $(20,50)$, BFGS de SciPy con gradiente analítico ha obtenido aproximadamente $(9.52639195,8.21995195)$, $f=-5.89672738$. La hessiana en ese punto es definida positiva (autovalores aproximadamente 10.927 y 11.653), lo que justifica que sea mínimo local; no se declara global. Para mostrar el efecto de la inicialización, se ha repetido BFGS de SciPy con gradiente analítico y tolerancia de gradiente $10^{-9}$:

| Inicio | Punto obtenido | $f$ | Autovalores de $H$ (aprox.) |
|---|---|---:|---|
| $(20,50)$ | $(9.526392,8.219952)$ | -5.896727 | 10.927, 11.653 |
| $(12,12)$ | $(12.120558,10.814118)$ | -3.714918 | 10.096, 11.653 |
| $(8,11)$ | $(6.954438,10.791906)$ | 2.233977 | 8.411, 10.927 |
| $(10,14)$ | $(9.548605,13.386072)$ | 4.415787 | 8.411, 10.096 |

Los cuatro puntos tienen gradiente numéricamente próximo a cero y hessiana definida positiva. Son mínimos locales distintos; los valores de las iteraciones no son resultados de MATLAB. El script permite comprobar qué sucede con `fminunc` desde los mismos inicios.

**Definición (coercividad).** Una función es coerciva si $f(x)\to+\infty$ cuando $\|x\|_2\to\infty$. Esta función es coerciva porque el término oscilatorio es acotado y el término cuadrático tiende a infinito; por tanto existe al menos un mínimo global. Coercividad no implica convexidad.

![Figura 65. practica_3](figures/63_practica_3.svg)

*Figura 65. Curvas de nivel de la función parametrizada, con cuatro mínimos locales encontrados desde distintas inicializaciones.*

```matlab
fun = @(XY) (XY(1)-10)^2+(XY(2)-10)^2+10*cos(XY(1))*sin(XY(2));
opts = optimoptions('fminunc','Algorithm','quasi-newton','Display','iter');
for x0 = [20 12 8 10;50 12 11 14]
    [z,fval,flag,out] = fminunc(fun,x0,opts);
    disp([z(:)' fval flag out.iterations out.funcCount]);
end
```

Los scripts incluidos permiten repetir los experimentos y verificar los resultados por cuenta propia.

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

### 8.3. Ejercicios de repaso

| Ejercicio | Qué practicar |
|---|---|
| LP en dos dimensiones (§3.7) | Región factible, vértices, rectas de nivel y verificación con `linprog` |
| Transporte (§3.8) | Modelar transporte con variables $x_{ij}\geq0$, costes $\sum_{ij}c_{ij}x_{ij}$, capacidades de depósitos y demandas de destinos |
| Comparación de solvers (§7.6) | Comparar `fminbnd`, `fminsearch` y `fminunc` para $10-5e^{-(x-0.5)^2}+x^2$ |
| Clasificación de estacionarios (§2.5) | Resolver $\nabla f=0$, clasificar con hessiana y verificar gráficamente (cap. 2) |
| Función parametrizada (§7.6) | Explorar inicialización y no convexidad en $(x-a)^2+(y-b)^2+P\cos(x)\sin(y)$ |
| Newton escalar (§5.3) | Newton escalar para $(x-1)^2+0.1(x-1)^4$, desde $1.5$ y $4$ |
| Newton multidimensional (§5.5) | Newton vectorial para $(x-1)^2+2(y+1)^2+0.1(x-1)^4+0.1(y+1)^4$ |
| Newton amortiguado (§5.6) | Newton amortiguado para $e^x-x$ |
| Newton protegido (§7.5) | Newton protegido con Armijo frente a `fminsearch` en Rosenbrock |

Para los ejercicios de Newton escalar y multidimensional, usa 50 iteraciones como máximo y tolerancias de $10^{-8}$ para el residuo y el paso. Para Newton protegido en Rosenbrock usa $\|g_k\|_2<10^{-6}$, máximo 1000 iteraciones, Armijo con $\alpha=0.25$, $\beta=0.5$ y hasta 30 intentos por iteración. Compara con `fminsearch` desde $(-1,0)$. Registra iteraciones, evaluaciones, coste final, norma del gradiente y motivo de parada.

---
