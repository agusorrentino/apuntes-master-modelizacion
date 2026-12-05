# DVM — Block 3: Resampling methods

**Apuntes de estudio · Máster en Modelling for Science and Engineering (UAB)**

Basados en `Bootstrap1-eng-ho.pdf`, `PermutationTests.pdf`, `Permutation_exercises.pdf`, `bootparexample.pdf`, `Bangkok_HIV.pdf` y `patch.R` del bloque 3. Se unifica la notación y se condensan las diapositivas repetidas. Los resultados numéricos de los ejemplos con simulaciones son los publicados en los materiales, no nuevas ejecuciones de R. Las aclaraciones o discrepancias detectadas se indican explícitamente.

## 0. Mapa del bloque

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

---

# Parte I. Bootstrap

## 1. El problema estadístico

Sea $X_1,\ldots,X_n\overset{iid}{\sim}F$, y sea $\theta=T(F)$ el parámetro que queremos estimar. Una vez elegido $\hat\theta=T(F_n)$, interesa conocer su precisión: sesgo, varianza, distribución del error $\hat\theta-\theta$ e intervalos de confianza.

Por ejemplo, para la media:

$$\hat\mu=\bar X,\qquad \operatorname{Var}(\bar X)=\frac{\sigma^2}{n},\qquad \widehat{\operatorname{Var}}(\bar X)=\frac{s^2}{n}.$$

Para otros estadísticos no disponemos necesariamente de una fórmula analítica. Para estimadores de máxima verosimilitud, bajo condiciones de regularidad, se puede aproximar la varianza mediante $[nI(\theta)]^{-1}$, con información de Fisher $I(\theta)=E_\theta[(\partial_\theta\log f(X;\theta))^2]$. El bootstrap es otra estrategia: aproximar numéricamente la distribución muestral.

## 2. Bootstrap paramétrico

Supongamos que $F=F_\eta$ pertenece a una familia conocida, con parámetro desconocido $\eta$. Queremos estudiar $\theta=T(F_\eta)$.

1. Ajustar el modelo a la muestra original y obtener $\hat\eta$.
2. Generar $X_1^*,\ldots,X_n^*\overset{iid}{\sim}F_{\hat\eta}$ (o simular el diseño completo si hay estructura).
3. Reajustar el modelo a la nueva muestra y calcular $\hat\theta^*$.
4. Repetir $B$ veces y estudiar la distribución de $\hat\theta_1^*,\ldots,\hat\theta_B^*$.

**Ejemplo de prevalencia.** Se observan 3 éxitos entre 20 sujetos. $\hat p=0.15$. Simulamos $K_b^*\sim\operatorname{Bin}(20,0.15)$ y calculamos $p_b^*=K_b^*/20$. Los apuntes obtienen un IC percentil del 95% de $(0,0.35)$ con 1000 réplicas, frente al Wald sin truncar $(-0.0065,0.3065)$. La cobertura del percentil no está garantizada por el mero hecho de simular; la discreción y la cercanía a los límites del parámetro importan.

```r
p_hat <- 3/20
p_star <- rbinom(1000, size = 20, prob = p_hat)/20
quantile(p_star, c(.025, .975))
```

### 2.1. Captura-recaptura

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

### 2.2. Supervivencia con censura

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

## 3. Distribución empírica (EDF)

### 3.1. Definición y propiedades

$$F_n(x)=\frac1n\sum_{i=1}^n\mathbf1_{\{X_i\le x\}}.$$

Es la CDF de la medida $P_n=\frac1n\sum_i\delta_{X_i}$. Coloca masa $1/n$ en cada observación; si hay repeticiones, las masas se acumulan. Es escalonada y continua por la derecha.

Para $x$ fijo, los indicadores son i.i.d. Bernoulli$(F(x))$. Por tanto:

$$nF_n(x)\sim\operatorname{Bin}(n,F(x)),$$
$$E[F_n(x)]=F(x),\qquad \operatorname{Var}(F_n(x))=\frac{F(x)(1-F(x))}{n}.$$

Por el TCL:

$$\sqrt n(F_n(x)-F(x))\xrightarrow{d}\mathcal N(0,F(x)(1-F(x))).$$

Para $s\le t$, el producto de indicadores es $\mathbf1_{\{X_i\le s\}}$, luego

$$\operatorname{Cov}(F_n(s),F_n(t))=\frac{F(s)(1-F(t))}{n}.$$

### 3.2. Estimador no paramétrico de máxima verosimilitud

Si las observaciones son distintas, asignarles masas $p_1,\ldots,p_n$ da una verosimilitud proporcional a $\prod_i p_i$ (el factor $n!$ de la presentación corresponde a la muestra no ordenada). Con $\sum_i p_i\le1$, la desigualdad media aritmética–geométrica implica

$$\prod_i p_i\le\left(\frac{\sum_i p_i}{n}\right)^n\le (1/n)^n.$$

La igualdad se alcanza para $p_i=1/n$. Si hay empates, la masa de cada valor es su frecuencia relativa. Así se obtiene $F_n$.

### 3.3. Convergencia uniforme: Glivenko–Cantelli

La convergencia puntual es insuficiente para controlar toda la función simultáneamente. El teorema de Glivenko–Cantelli afirma que, para cualquier CDF $F$,

$$D_n=\sup_{x\in\mathbb R}|F_n(x)-F(x)|\xrightarrow{a.s.}0.$$

Es decir, la EDF converge uniformemente casi seguramente a $F$.

**Desigualdad DKW (Dvoretzky–Kiefer–Wolfowitz, constante de Massart):**

$$P(D_n>\varepsilon)\le 2e^{-2n\varepsilon^2}.$$

Igualando el lado derecho a $\alpha$, obtenemos una banda simultánea de confianza de nivel al menos $1-\alpha$:

$$F_n(x)\pm\sqrt{\frac{\log(2/\alpha)}{2n}}.$$

Se pueden truncar los extremos a $[0,1]$. Para $\alpha=.05$: semiancho 0.192 si $n=50$ y 0.136 si $n=100$. No depende de la forma de $F$.

**Donsker:** $\sqrt n(F_n-F)$ converge en distribución a un proceso gaussiano centrado, $B(F(x))$, donde $B$ es un puente browniano, con covarianza $F(s\wedge t)-F(s)F(t)$. Si $F$ es continua, $\sqrt nD_n$ tiene como límite la distribución de Kolmogorov. Para $F$ discontinua, esta última afirmación requiere matizarse (aclaración matemática a las diapositivas).

### 3.4. Principio plug-in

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

## 4. Bootstrap no paramétrico

### 4.1. El principio: plug-in un nivel más arriba

El sesgo, la varianza y la distribución de un estimador también son funcionales de $F$. Por ejemplo,

$$\operatorname{Bias}_F(\hat\theta)=E_F[T(F_n)]-T(F).$$

Sustituimos la distribución desconocida $F$ por $F_n$ también en estas cantidades.

```text
Mundo real:       F ── muestreo ──> F_n   ── T ──> θ̂
                  θ = T(F)                        error θ̂ − θ

Mundo bootstrap: F_n ─ remuestreo > F_n*  ── T ──> θ̂*
                  θ̂ = T(F_n)                      error θ̂* − θ̂
```

La aproximación fundamental es

$$\mathcal L_F(\hat\theta-\theta)\approx\mathcal L_*(\hat\theta^*-\hat\theta\mid X_1,\ldots,X_n).$$

El asterisco indica que la muestra original se considera fija. La variabilidad procede exclusivamente del remuestreo. No estamos creando información nueva sobre la población; estamos aproximando cómo variaría el estimador si volviéramos a muestrear.

### 4.2. Bootstrap ideal y Monte Carlo

Si $\hat\theta=T_n(X_1,\ldots,X_n)$, su varianza verdadera puede escribirse

$$\operatorname{Var}_F(\hat\theta)=\int\cdots\int[T_n(x_1,\ldots,x_n)-E_F(\hat\theta)]^2\prod_{i=1}^n dF(x_i).$$

El bootstrap ideal sustituye $F$ por $F_n$ en la integral y en la esperanza. Hay $n^n$ secuencias de índices equiprobables. Para estadísticos simétricos hay $\binom{2n-1}{n}$ vectores de multiplicidades posibles, que no son equiprobables en general.

El bootstrap habitual aproxima la integral por Monte Carlo: tomar $B$ muestras de tamaño $n$, con reemplazo, de las observaciones originales. Para cada muestra, calcular $\hat\theta_b^*=T(F_{n,b}^*)$.

Por la ley de los grandes números, con $n$ fijo y $B\to\infty$, las medias Monte Carlo convergen a sus valores bootstrap ideales si son integrables. Esto **no implica** que el bootstrap ideal coincida con la verdadera distribución muestral para ese $n$.

### 4.3. Fórmulas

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

### 4.4. Intervalos de confianza

**Percentil:** si $q^*_u$ es el cuantil $u$ de las réplicas,
$$IC_{1-\alpha}=[q^*_{\alpha/2},q^*_{1-\alpha/2}].$$

**Normal:**
$$IC_{1-\alpha}=\hat\theta\pm z_{1-\alpha/2}SE_{boot}.$$

Los materiales presentan principalmente estos dos intervalos. El percentil es razonable cuando la distribución del estimador está aproximadamente centrada, es simétrica y tiene colas que decrecen rápidamente. No tiene cobertura exacta universal. El intervalo normal requiere una aproximación normal adecuada y puede ser inadecuado ante asimetría o sesgo.

Cobertura: probabilidad de que el procedimiento incluya el parámetro verdadero en muestras repetidas. Eficiencia: no producir intervalos innecesariamente amplios. Aumentar $B$ no asegura ninguna de las dos.

### 4.5. Ejemplo bioequivalencia (patch)

Ocho sujetos reciben tres parches: placebo, antiguo y nuevo. La condición de bioequivalencia de las diapositivas es

$$\theta=\frac{|E(\text{new})-E(\text{old})|}{E(\text{old})-E(\text{placebo})}\le0.2.$$

Definimos $Y_i=\text{new}_i-\text{old}_i$, $Z_i=\text{old}_i-\text{placebo}_i$, y se estima $|\bar Y|/\bar Z$ (suponiendo $\bar Z>0$). Se remuestrean los sujetos completos, no los tres tratamientos de manera independiente. El IC percentil publicado en las diapositivas es $(0.1821,0.3852)$; no queda completamente por debajo del umbral 0.2, por lo que no demuestra bioequivalencia.

**Discrepancia en las fuentes:** `patch.R` calcula tanto $\bar Y/\bar Z$ como $\overline{|Y|}/\bar Z$. El segundo no es $|\bar Y|/\bar Z$ en general; el primero es la versión sin valor absoluto. No confundir estos tres estimandos. El script también incluye jackknife-after-bootstrap para estudiar el error estándar del error estándar; es material complementario, no desarrollado en la teoría principal. Para cada sujeto excluye las réplicas donde aparece, obtiene $s_{(-i)}^*$ y calcula $\sqrt{(n-1)n^{-1}\sum_i(s_{(-i)}^*-\bar s^*)^2}$.

### 4.6. Implementación en R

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

## 5. Convergencia, errores y limitaciones

Hay dos fuentes de error distintas:

- **Error estadístico:** diferencia entre $F$ y la distribución ajustada $\hat F$. Depende de $n$, del modelo y del funcional.
- **Error de simulación:** diferencia entre el bootstrap ideal y su aproximación con $B$ réplicas. Disminuye al aumentar $B$.

Para justificar el bootstrap no paramétrico ordinario se necesita consistencia de $F_n$, un estimador compatible con el principio plug-in y regularidad del funcional. Las diapositivas mencionan diferenciabilidad de Hadamard, que permite resultados de tipo método delta funcional bajo las hipótesis apropiadas. La mera consistencia del estimador no garantiza consistencia bootstrap.

**Ejemplo de fallo (aclaración del caso extremo citado en las slides):** si $M_n=\max_i X_i$ y el máximo observado es único, $M_n^*\le M_n$ y

$$P_*(M_n^*=M_n)=1-(1-1/n)^n\longrightarrow 1-e^{-1}\approx0.632.$$

Esta masa puntual persiste en el bootstrap aunque la población continua no tenga esa masa. El bootstrap ordinario puede fallar para extremos.

Otros contextos que requieren modificaciones: censura, datos faltantes, modelos lineales y generalizados, series temporales, datos dependientes y outliers. No se debe destruir la estructura del diseño. El material no desarrolla block bootstrap, BCa ni bootstrap-t; no se incluyen como temario.

Cuántas réplicas: los apuntes mencionan 1000 como habitual y 50–100 para estadísticas muy costosas; sesgos y errores estándar suelen requerir menos que cuantiles de cola o tests. Inspeccionar siempre el histograma de las réplicas. El coste crece linealmente con $B$ si se fija el coste por réplica.

---

# Parte II. Permutation tests

## 6. Fundamento: intercambiabilidad

Un test de permutaciones genera la distribución de un estadístico **bajo $H_0$**, aprovechando que la distribución de los datos es invariante ante ciertas transformaciones.

Una colección $Z_1,\ldots,Z_N$ es intercambiable si, para cualquier permutación $\pi$,

$$ (Z_1,\ldots,Z_N)\overset d=(Z_{\pi(1)},\ldots,Z_{\pi(N)}).$$

Ser i.i.d. implica intercambiabilidad, pero no es necesario que siempre sean independientes. En un diseño pareado, por ejemplo, solo se autorizan intercambios dentro de las parejas.

Dos justificaciones de los apuntes:

- **No paramétrica:** bajo $H_0$ los datos son intercambiables; condicionamos a los valores observados.
- **Paramétrica condicional:** condicionamos a un estadístico suficiente para los parámetros de molestia bajo $H_0$; la distribución condicional no depende de ellos.

En experimentos aleatorizados, la intercambiabilidad de las asignaciones bajo la hipótesis nula de ausencia de efecto viene dada por el diseño (argumento de Fisher). En estudios observacionales es una hipótesis que hay que justificar. Para generalizar a una población se necesitan condiciones adicionales de muestreo; la aleatorización por sí sola no vuelve representativas las unidades.

## 7. Dos muestras independientes

$$X_1,\ldots,X_m\overset{iid}{\sim}F,\qquad Y_1,\ldots,Y_n\overset{iid}{\sim}G.$$

Las dos muestras son independientes. Queremos contrastar $H_0:F=G$ contra una alternativa especificada.

Concatenamos $Z=(X_1,\ldots,X_m,Y_1,\ldots,Y_n)$ y conservamos los tamaños de grupo. Bajo $H_0$ cada asignación de $m$ etiquetas X y $n$ etiquetas Y es igualmente probable. Hay

$$M=\binom{m+n}{m}=\frac{(m+n)!}{m!n!}$$

asignaciones, cada una de probabilidad $1/M$ condicional a los valores observados (contando por índices, incluso con empates).

**Por qué no $N!$:** los estadísticos habituales son simétricos dentro de cada grupo. Cada partición aparece $m!n!$ veces entre todas las permutaciones.

### 7.1. Distribución y p-valor exactos

Sea $T_0=T(X,Y)$ el valor observado. Para cada asignación $a$, calcular $T_a^*$. La CDF condicional es

$$F_{T^*}(t)=\frac1M\sum_a\mathbf1_{\{T_a^*\le t\}}.$$

Si valores grandes de $T$ favorecen $H_1$, el p-valor exacto es

$$p=\frac{\#\{a:T_a^*\ge T_0\}}{M}.$$

Si valores pequeños favorecen $H_1$, sustituir $\ge$ por $\le$. Se incluyen empates y la asignación original. Rechazamos si $p\le\alpha$. Por discreción, el nivel es como máximo $\alpha$ (no necesariamente exactamente $\alpha$).

La validez se obtiene porque, bajo $H_0$, la asignación observada tiene la misma distribución que las asignaciones que generan la referencia. No depende de normalidad ni del TCL.

### 7.2. Monte Carlo

Cuando $M$ es grande, simular $B$ asignaciones aleatorias y usar la corrección +1:

$$\hat p=\frac{1+\sum_{b=1}^B\mathbf1_{\{T_b^*\ge T_0\}}}{B+1}.$$

El mínimo es $1/(B+1)$; el mínimo exacto posible es al menos $1/M$ y puede ser superior por simetrías o empates. Con $B=999$, el mínimo es 0.001. No reportar $p=0$.

Si $K$ es el número de réplicas al menos tan extremas como la observada y las asignaciones se eligen independientemente, $K\mid\text{datos}\sim\operatorname{Bin}(B,p)$. La incertidumbre Monte Carlo es aproximadamente

$$SE(\hat p)\approx\sqrt{p(1-p)/B}.$$

Con $p\approx0.05$, $B=99,999,9999$ producen errores estándar de aproximadamente 0.022, 0.007 y 0.002. Si el p-valor está cerca de $\alpha$, aumentar $B$. Un intervalo binomial para $p$ cuantifica el error de simulación, no la incertidumbre de un efecto poblacional.

### 7.3. Tests bilaterales

Alternativas propuestas en las slides:

$$p_{abs}=P_*(|T^*|\ge|T_0|),$$
$$p_{cent}=P_*(|T^*-E_*T^*|\ge|T_0-E_*T^*|),$$
$$p_{2colas}=\min(1,2\min(p_{izq},p_{der})).$$

En Monte Carlo se usa la fórmula +1 para cada probabilidad de cola y se puede sustituir la esperanza por la media de réplicas. En distribuciones simétricas centradas en cero las definiciones coinciden idealmente (con posibles diferencias por discreción y simulación). Si la distribución es asimétrica pueden diferir. Elegir la regla antes de mirar los datos.

## 8. Elección del estadístico y qué se está contrastando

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

### 8.1. Igualdad de distribuciones no es igualdad de medias

$$H_0:F=G\implies \mu_X=\mu_Y$$

si las medias existen, pero la implicación recíproca es falsa. Si las varianzas difieren, las observaciones no son intercambiables aunque las medias coincidan.

Varianza real de la diferencia de medias:
$$V_{real}=\sigma_X^2/m+\sigma_Y^2/n.$$

Varianza condicional de la diferencia permutada, con $s_Z^2$ la varianza combinada con divisor $N-1$:
$$V_{perm}=s_Z^2(1/m+1/n).$$

Para medias iguales y tamaños suficientemente grandes, $s_Z^2\approx(m\sigma_X^2+n\sigma_Y^2)/N$. Con $m=10,\sigma_X=3,n=40,\sigma_Y=1$, $V_{real}=0.925$ y $V_{perm}\approx0.325$: referencia demasiado estrecha, exceso de falsos positivos. Al invertir tamaños ocurre lo contrario.

**Studentization:** usar

$$T_W=\frac{\bar X-\bar Y}{\sqrt{S_X^2/m+S_Y^2/n}}.$$

Hay que recalcular tanto el numerador como el denominador en cada permutación. Sigue siendo exacto bajo $F=G$ y es asintóticamente válido para igualdad de medias con varianzas distintas bajo condiciones de regularidad; no se vuelve un test exacto finito para esa hipótesis más débil.

Resultados de simulación del material, nivel nominal 0.05:

| $(m,\sigma_X;n,\sigma_Y)$ | Diferencia de medias | Welch permutado |
|---|---:|---:|
| (10,3;40,1) | 0.269 | 0.052 |
| (40,3;10,1) | 0.001 | 0.042 |
| (25,3;25,1) | 0.044 | 0.044 |

## 9. Tests condicionales

### 9.1. Bernoulli: mensaje del buzo

Bajo $H_0$, los bits son i.i.d. Bernoulli$(p)$ con $p$ desconocido. Condicionando en $S=\sum_iY_i=s$, estadístico suficiente para $p$, cualquier secuencia con $s$ unos tiene probabilidad

$$P(Y=y\mid S=s)=\frac{p^s(1-p)^{N-s}}{\binom Ns p^s(1-p)^{N-s}}=\frac1{\binom Ns}.$$

El parámetro de molestia desaparece. El test detecta una señal alternante $I_1=0101\cdots$, $I_2=1010\cdots$. Con distancia de Hamming $d$:

$$T(y)=\max(d(y,I_1),d(y,I_2)).$$

Como los patrones son complementarios, $d(y,I_1)+d(y,I_2)=N$; $T=N-\min(d(y,I_1),d(y,I_2))$. Así, valores **grandes** indican cercanía a uno de los patrones.

En el mensaje de 24 bits hay 10 unos, $T_0=20$ y $\binom{24}{10}=1\,961\,256$ asignaciones. Si $a$ unos caen en las 12 posiciones donde $I_1$ vale uno, hay $\binom{12}{a}\binom{12}{10-a}$ configuraciones y $d(y,I_1)=22-2a$. Para $T\ge20$ basta $a\le1$ o $a\ge9$. Por simetría:

$$p=\frac{2[\binom{12}{0}\binom{12}{10}+\binom{12}{1}\binom{12}{9}]}{\binom{24}{10}}=\frac{5412}{1961256}\approx0.00276.$$

Este conteo es una derivación a partir del ejemplo de las slides. Evidencia contra la hipótesis de ruido i.i.d.

### 9.2. Regresión logística condicional

Modelo $\operatorname{logit}(p_i)=\alpha+\beta x_i$, con $x_i$ fijos y respuestas Bernoulli independientes. La verosimilitud es proporcional a

$$\frac{\exp(\alpha\sum_i y_i+\beta\sum_i x_i y_i)}{\prod_i(1+e^{\alpha+\beta x_i})}.$$

Bajo $H_0:\beta=0$, condicionar en $\sum y_i=s$ elimina $\alpha$ y permite permutar las etiquetas 0/1. $\sum_i x_i y_i$ es un estadístico natural para la pendiente (cola según el signo de la alternativa). También se puede permutar y reajustar calculando el estadístico $z$ de Wald. Las diapositivas usan el ejemplo de daños en juntas y temperatura de lanzamiento: 7 respuestas positivas de 23 observaciones, $\binom{23}{7}=245157$ asignaciones, $p$ exacto unilateral 0.0045. Permutar las etiquetas no contrasta el intercepto, porque conserva el número de positivos.

## 10. Diseños pareados, correlación y regresión

### 10.1. Datos pareados

Datos $(X_i,Y_i)$, $i=1,\ldots,n$. Bajo $H_0$ las dos condiciones son intercambiables dentro de cada pareja. Si las parejas son independientes (o el diseño permite cambios independientes), existen $2^n$ asignaciones equiprobables.

Definimos $d_i=X_i-Y_i$. Intercambiar la pareja equivale a cambiar el signo de $d_i$:

$$d_i^*=\varepsilon_i d_i,\qquad \varepsilon_i\in\{-1,+1\},\qquad T^*=\frac1n\sum_i\varepsilon_i d_i.$$

Se contrasta con $\bar d$, usando $2^n$ cambios de signo o una simulación. No mezclar todos los valores de ambos grupos. Para una diferencia de una sola muestra, esta regla requiere simetría bajo la nula, no solo media cero.

### 10.2. Asociación / correlación

Datos pareados $(X_i,Y_i)$ i.i.d. Bajo $H_0:X\perp Y$, fijamos los $X_i$ y permutamos los $Y_i$ (hay $n!$ asignaciones por índices). Se recalcula Pearson, Spearman o Kendall según la alternativa de interés.

$$T_0=r(X,Y),\qquad T^*=r(X,Y_\pi).$$

**Aclaración importante:** algunas slides dicen «no correlación», pero la intercambiabilidad de los $Y_i$ respecto de los $X_i$ se justifica por independencia, no únicamente por $\rho=0$. Puede existir dependencia no lineal con correlación cero.

El ejemplo de `airquality` da $r=0.3483$ y p-valor permutado bilateral 0.0003. El texto de la slide dice que ninguna permutación lo alcanza; eso es incompatible con 0.0003 y $B=9999$ usando +1 (implicaría dos réplicas extremas). Conservar el procedimiento, no la frase contradictoria.

### 10.3. ANOVA con $k$ muestras

Se mantienen los tamaños de cada grupo y se permutan las etiquetas, bajo igualdad de distribuciones. Número de asignaciones $N!/(n_1!\cdots n_k!)$. Estadístico:

$$F=\frac{SS_{between}/(k-1)}{SS_{within}/(N-k)}.$$

Cola derecha. En `chickwts`, $F_0=15.3648$, ninguna de las 9999 permutaciones lo alcanza: $p=0.0001$. No es necesario asumir residuos normales si la intercambiabilidad está justificada.

### 10.4. Modelo lineal: Freedman–Lane

Para contrastar todos los efectos (salvo intercepto), puede ser admisible permutar $Y$ bajo la nula global si las respuestas son intercambiables. Para un solo coeficiente con otros efectos presentes, no: se destruirían asociaciones que deben mantenerse bajo $H_0$.

Ejemplo: $Y=\beta_0+\beta_1X_1+\beta_2X_2+\epsilon$, $H_0:\beta_2=0$.

1. Ajustar modelo completo y guardar $t_0$ del coeficiente $\beta_2$.
2. Ajustar modelo reducido $Y\sim X_1$; guardar $\hat Y_R$ y residuos $e_R$.
3. Permutar residuos y formar $Y^*=\hat Y_R+\pi(e_R)$.
4. Reajustar modelo completo a $Y^*$ y obtener $t_b^*$.
5. Calcular el p-valor de $|t_b^*|\ge|t_0|$ con +1.

En `mtcars`, para `hp` controlando `wt`, $t_0=-3.52$, $p_{FL}=0.0023$. Es un procedimiento habitualmente aproximado: los residuos ajustados no tienen por qué ser exactamente intercambiables incluso con errores i.i.d. (matización de las diapositivas). El diseño y la estructura de errores importan.

## 11. Series temporales y datos circulares

### 11.1. Series temporales

Las slides consideran $H_0:X_i=\mu+Z_i$, con $Z_i$ i.i.d. y $E Z_i=0$. Bajo esta nula fuerte, el orden no aporta información y se puede permutar la serie. Ruido blanco en el sentido de mera incorrelación no basta necesariamente.

Estadísticos: autocorrelación en un lag prefijado, máximo de autocorrelaciones en varios lags, Ljung–Box, Durbin–Watson. Por ejemplo,

$$Q(h)=N(N+2)\sum_{j=1}^h\frac{r_j^2}{N-j}.$$

Se recalculan tras cada reordenación. Si miramos primero el correlograma y elegimos el lag más significativo, el nivel se altera. Alternativa: prefijar una estadística global, como $\max_{j\le h}r_j$.

Producción semanal: $r_1=0.112,p=0.23$; $r_4=0.235,p=0.069$; máximo de los primeros cinco lags, $p=0.33$; Ljung–Box $Q(5)=2.61,p=0.77$. No hay evidencia de dependencia. Hormona luteinizante: $r_1=0.576$, $p=0.0001$.

### 11.2. Datos circulares

Para horas $h_i$, usar $\theta_i=2\pi h_i/24$. Sean $A=\sum_i\sin\theta_i$, $C=\sum_i\cos\theta_i$.

$$\bar\theta=\operatorname{atan2}(A,C),\qquad V=1-\frac{\sqrt{A^2+C^2}}{n}.$$

La dirección media solo está definida si la resultante no es nula. $V=0$ cuando todos coinciden y se acerca a 1 cuando la resultante se anula. Volver a horas mediante $m=24\bar\theta/(2\pi)\pmod{24}$.

Dos muestras: permutar las etiquetas bajo igualdad de distribuciones. Estadísticos $\min(|m_1-m_2|,24-|m_1-m_2|)$ y $|V_1-V_2|$. Ejemplo de llegadas a urgencias en dos días: diferencia circular 4.66 h, diferencia de varianzas 0.166, p-valores 0.11 y 0.48.

## 12. Datos multivariantes: Schilling

Dos muestras independientes de vectores $X_i,Y_j\in\mathbb R^d$, con $H_0:F=G$. No existe un orden natural total que generalice directamente los rangos univariantes. Schilling emplea vecinos próximos.

Juntamos $N=m+n$ puntos. $I_i(r)=1$ si el punto $i$ y su $r$-ésimo vecino más próximo pertenecen al mismo grupo (distancia euclídea; excluir el propio punto y desempatar aleatoriamente). Entonces

$$T_{N,k}=\frac{1}{Nk}\sum_{i=1}^N\sum_{r=1}^k I_i(r).$$

Es la proporción de conexiones dirigidas entre vecinos que tienen la misma etiqueta. Valores grandes favorecen la alternativa.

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

## 13. Datos funcionales

Las observaciones son curvas $X_i(t)$ sobre un intervalo $J$; en la práctica se observan sobre una malla $t_1,\ldots,t_L$, con coordenadas correlacionadas. Se contrasta igualdad de leyes de procesos:

$$H_0:\mathcal L(X)=\mathcal L(Y).$$

Se permutan **curvas completas**, no instantes dentro de ellas.

Dos alternativas estudiadas:

**Schilling funcional:** calcular vecinos mediante $d(X,Y)=\|X-Y\|_{L^2(J)}=(\int_J|X(t)-Y(t)|^2dt)^{1/2}$. En una malla común equiespaciada la distancia euclídea de los vectores produce el mismo orden de vecinos.

**Wilcoxon sobre profundidad:** asignar una profundidad a cada curva del conjunto combinado; ordenar las curvas y comparar suma de rangos. Para $U_i=U_{(j)}$ sin empates, profundidad univariante de Fraiman–Muñiz tal como figura en las slides:

$$D_N(U_i)=\frac12-\left|\frac12-\left(\frac jN-\frac1{2N}\right)\right|.$$

Profundidad funcional:
$$I(X_i)=\int_J D_N(X_i(t))\,dt,$$

aproximada por suma sobre la malla. Mayor profundidad significa mayor centralidad. Las profundidades se calculan sobre la muestra combinada; la permutación cambia etiquetas. El método es especialmente sensible a diferencias de centralidad/profundidad; no necesariamente a todas las diferencias de ley.

Aplicación: curvas horarias de NO₂ en Barcelona, 2014 frente a 2015, separando días laborables y no laborables. En Sants se detecta cambio en laborables, no claramente en no laborables. Las slides comparan también con Horváth–Kokoszka basado en componentes principales funcionales, sin desarrollar su teoría.

## 14. Intervalos de confianza por inversión de tests

Supongamos un modelo de desplazamiento $Y\overset d=X+\delta$. Para cada candidato $\delta_0$,

$$H_0:\delta=\delta_0\quad\iff\quad X\overset d=Y-\delta_0.$$

Aplicamos un test de dos muestras a $X$ y $Y-\delta_0$. El conjunto de valores no rechazados al nivel $\alpha$ es el conjunto de confianza de nivel al menos $1-\alpha$ si los tests son válidos. En el modelo de desplazamiento con diferencia de medias y colas adecuadas, obtenemos un intervalo.

Usar la misma colección de permutaciones para cada valor de la malla reduce el ruido Monte Carlo al comparar valores vecinos. La malla introduce una aproximación adicional de los extremos.

Ejemplo lluvia: en escala logarítmica el desplazamiento implica efecto multiplicativo. $\delta\in(0.14,1.93)$ y $e^\delta\in(1.15,6.89)$. Ejemplo PlantGrowth (control vs tratamiento 2): diferencia de medias $0.494$, $p=0.045$, IC permutado $(0.01,0.99)$ y clásico $(0.008,0.980)$.

---

# Parte III. Ejercicios del curso

`Permutation_exercises.pdf` (2026–2027) especifica: ejercicios **1–3 a mano**, ejercicios **4–9 con R**, $B=9999$ salvo indicación distinta o cálculo exacto. Los siguientes desarrollos conservan las preguntas centrales y condensan las soluciones oficiales.

## 15. Ejercicio 1 — Catalizadores (exacto a mano)

Datos: A = (72.4,75.1,78.3), B = (68.2,70.5,71.9,74.0). La asignación fue aleatoria; bajo ausencia de efecto las etiquetas son intercambiables por diseño.

Número de asignaciones: $\binom73=35$. Para la alternativa A superior, $T=\bar A-\bar B$, con $T_0=4.1167$.

Sea $S_A$ la suma del grupo A y $S=510.4$ la suma total. Entonces

$$T=\frac{S_A}{3}-\frac{S-S_A}{4}=\frac7{12}S_A-\frac S4.$$

Es creciente en $S_A$, así que basta contar las ternas con $S_A\ge225.8$. Ordenar todos los datos; las dos sumas mayores son $78.3+75.1+74.0=227.4$ y $78.3+75.1+72.4=225.8$. La siguiente es 225.3. Por tanto $p=2/35=0.0571$ y no se rechaza al 5%.

Mínimo posible: $1/35=0.0286$. Solo se puede rechazar al 5% si A contiene las tres observaciones mayores.

Suma de rangos de A: $4+6+7=17$. Solo $(4,6,7)$ y $(5,6,7)$ dan suma al menos 17. El mismo p-valor. Welch unilateral: $p=0.061$ según la hoja.

## 16. Ejercicio 2 — Consumo de combustible (pareado a mano)

Diferencias sin menos con aditivo: $d=(0.4,0.7,-0.1,0.5,0.3,0.6)$. Bajo ausencia de efecto, intercambiar condiciones dentro de cada coche. $2^6=64$ configuraciones. $T_0=\bar d=0.4$; suma 2.4.

Partimos de todos los signos positivos: suma $S_{max}=2.6$. Si cambiamos a negativo un subconjunto de magnitudes cuya suma es $s$, la nueva suma es $2.6-2s$. Para superar o igualar 2.4:

$$2.6-2s\ge2.4\iff s\le0.1.$$

Solo el subconjunto vacío y el formado por 0.1. Así $p_{der}=2/64=0.03125$. Por simetría $p_{bil}=4/64=0.0625$. El contraste unilateral rechaza al 5%; el bilateral no. Mínimo unilateral 1/64. El t pareado unilateral da aproximadamente 0.009, con hipótesis adicionales de normalidad para la referencia exacta.

## 17. Ejercicio 3 — Defectos agrupados (runs)

Secuencia `GGGDDDDGGGGGGD`, 14 posiciones, 5 defectos, 9 no defectos. Bajo i.i.d. Bernoulli con probabilidad de defecto desconocida, se condiciona en el total de defectos. Todas las $\binom{14}{5}=2002$ secuencias son equiprobables.

$R$ = número de bloques máximos de símbolos iguales (runs). Observado $R=4$. Agrupamiento implica pocos runs, cola izquierda.

- $R=2$: dos posibilidades, todos los D juntos seguidos de G, o al revés.
- $R=3$: G–D–G permite 8 particiones positivas de los 9 G; D–G–D permite 4 de los 5 D. Total 12.
- $R=4$: necesariamente G–D–G–D o D–G–D–G. Cada patrón divide los 9 G en dos bloques no vacíos (8 opciones) y los 5 D en dos (4 opciones). Total $2\cdot8\cdot4=64$.

Por tanto
$$p=P_*(R\le4)=\frac{2+12+64}{2002}=0.03896.$$

La hoja pide enumerar el último apartado en R, pero el conteo anterior permite resolverlo íntegramente a mano (ampliación derivada del enunciado). Regla general útil: dividir $a$ símbolos iguales en $b$ bloques no vacíos da $\binom{a-1}{b-1}$ composiciones.

## 18. Ejercicios 4–9 — Qué saber hacer y qué interpretan

| Nº | Tema y método | Resultado de la hoja |
|---|---|---|
| 4 | PlantGrowth control vs trt1: permutar etiquetas; comparar medias, medianas, medias recortadas y KS con las mismas permutaciones | p = 0.240, 0.108, 0.192, 0.416. Escoger el menor tras mirar datos eleva rechazo simulado de 5.9% a 8.6%. |
| 5 | Simular medias iguales y varianzas distintas; comparar diferencia bruta y Welch permutado | Ver tabla §8.1. Explicar mediante varianzas real y permutada. |
| 6 | Anscombe: Pearson y Kendall, permutar Y | Pearson similar en los cuatro conjuntos, pero p permutados distintos. Caso 4: p exacto 1/11 ≈ 0.091. |
| 7 | InsectSprays C, D, E: permutar etiquetas y recalcular F | F = 5.487; p = 0.0073; clásico 0.0088; Kruskal–Wallis 0.0064. |
| 8 | Schilling en iris: calcular vecinos una vez, permutar etiquetas, comparar k y escalado | Sépalos k=1 no significativo; k≥3 detecta diferencia. Cuatro variables p≈0.001 con B=999 en el ejemplo. Simulación del nivel: 4.75%. |
| 9 | Invertir test en PlantGrowth control vs trt2, desplazamiento | IC 95% (0.01,0.99), excluye cero. |

**Anscombe, caso 4:** diez puntos tienen $x=8$ y uno $x=19$. Con los $Y$ permutados, Pearson depende únicamente de cuál se empareja con $x=19$. Solo el mayor $Y$ produce un $|r|$ tan extremo como el observado. Hay 11 posibilidades equiprobables: $p=1/11$. Ilustra que compartir un coeficiente de correlación no implica compartir la distribución nula condicional.

## 19. Plantillas mínimas de R

No son transcripciones completas de los scripts oficiales, sino versiones condensadas de su lógica.

### Dos muestras (simulación)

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

La regla bilateral implementada es la de valor absoluto respecto de cero. Para otras definiciones usar las fórmulas de §7.3.

### Dos muestras (enumeración exacta)

```r
z <- c(72.4, 75.1, 78.3, 68.2, 70.5, 71.9, 74.0)
t0 <- mean(z[1:3]) - mean(z[4:7])
tp <- combn(seq_along(z), 3,
            FUN = function(i) mean(z[i]) - mean(z[-i]))
mean(tp >= t0 - 1e-10) # tolerancia numérica para empates
```

### Pareado y asociación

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

---

# Parte IV. Repaso antes del examen

## 20. Esquema de decisión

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

## 21. Preguntas de autoevaluación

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
