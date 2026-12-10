# Parallel Programming — Apuntes de teoría

Máster en Modelling for Science and Engineering · UAB · Curso 2026–2027

**Base documental:** `ppall.zip`. Síntesis en español de los materiales docentes, conservando la terminología técnica inglesa y la notación de las interfaces de programación. Se integran las repeticiones entre diapositivas, guías y enunciados. Los ejemplos de código son esquemas explicativos, no soluciones completas de las prácticas. Las páginas citadas corresponden al orden físico de las páginas de cada PDF.

**Criterio:** se incluyen fundamentos, modelos de programación, dependencias, métricas, herramientas y algoritmos utilizados en las prácticas. Se omiten las instrucciones de evaluación, historia comercial, bibliografía repetida, resultados personales de entregas y detalles administrativos que no aportan teoría. Las aclaraciones técnicas sobre posibles ambigüedades del material aparecen identificadas como tales.

## Índice

Los enlaces azules llevan a otros apartados del mismo archivo. Cada sección tiene un bloque **Conecta con** con referencias a prerrequisitos y aplicaciones, y un enlace de regreso al índice. En los esquemas, las flechas y cajas son didácticas: no son dibujos a escala del hardware. Para ver los enlaces y diagramas correctamente, abre la vista previa de Markdown (por ejemplo, `Ctrl+Shift+V` en VS Code).

### Mapa conceptual de la asignatura

```text
Fundamentos + C + rendimiento
            │
            ▼
Diseño de algoritmos + dependencias
            │
   ┌────────┼───────────────┐
   ▼        ▼               ▼
 OpenMP     MPI       Arquitectura GPU
   │        │          ┌─────┴──────┐
   │        │       OpenACC       CUDA
   └────────┴──────────┴────────────┘
                    │
       Laplace / Fire Simulator
                    │
     Medición → profiling → optimización
```

**Rutas rápidas:** [core / thread / proceso](#12-recursos-físicos-y-unidades-de-ejecución) · [dependencias](#51-dependencias-dentro-y-entre-iteraciones) · [reducción](#44-reducción-y-prefijos-paralelos) · [halos](#77-descomposición-de-dominio-y-halos) · [warp / block / grid](#93-thread-warp-block-y-grid) · [shared / global](#94-jerarquía-de-memoria-de-gpu) · [transferencias](#103-gestión-de-datos) · [índices CUDA](#112-identificar-el-trabajo-de-cada-thread) · [Jacobi](#133-jacobi-error-y-dependencias) · [Roofline](#121-modelo-roofline)

### Índice detallado

- **[1. Fundamentos de computación paralela](#1-fundamentos-de-computación-paralela)**
  - [1.1. Motivación](#11-motivación)
  - [1.2. Recursos físicos y unidades de ejecución](#12-recursos-físicos-y-unidades-de-ejecución)
  - [1.3. Modelos de memoria](#13-modelos-de-memoria)
- **[2. Programación en C](#2-programación-en-c)**
  - [2.1. Estructura, compilación y tipos](#21-estructura-compilación-y-tipos)
  - [2.2. Operadores y control de flujo](#22-operadores-y-control-de-flujo)
  - [2.3. Punteros y paso de parámetros](#23-punteros-y-paso-de-parámetros)
  - [2.4. Arrays, matrices y strings](#24-arrays-matrices-y-strings)
  - [2.5. Entrada/salida, argumentos y estructuras](#25-entradasalida-argumentos-y-estructuras)
  - [2.6. Optimización secuencial y localidad](#26-optimización-secuencial-y-localidad)
- **[3. Rendimiento y escalabilidad](#3-rendimiento-y-escalabilidad)**
  - [3.1. ¿De qué depende el rendimiento?](#31-de-qué-depende-el-rendimiento)
  - [3.2. Speedup y eficiencia](#32-speedup-y-eficiencia)
  - [3.3. Fracción secuencial y overhead](#33-fracción-secuencial-y-overhead)
  - [3.4. Escalabilidad](#34-escalabilidad)
  - [3.5. Medición experimental](#35-medición-experimental)
- **[4. Diseño de algoritmos paralelos](#4-diseño-de-algoritmos-paralelos)**
  - [4.1. Metodología de Foster (PCAM)](#41-metodología-de-foster-pcam)
  - [4.2. Granularidad, balance y comunicación](#42-granularidad-balance-y-comunicación)
  - [4.3. Paradigmas](#43-paradigmas)
  - [4.4. Reducción y prefijos paralelos](#44-reducción-y-prefijos-paralelos)
  - [4.5. Multiplicación de matrices](#45-multiplicación-de-matrices)
- **[5. Dependencias de datos](#5-dependencias-de-datos)**
  - [5.1. Dependencias dentro y entre iteraciones](#51-dependencias-dentro-y-entre-iteraciones)
  - [5.2. Reducción](#52-reducción)
  - [5.3. Loop skewing e inducción](#53-loop-skewing-e-inducción)
  - [5.4. Arrays auxiliares y última iteración](#54-arrays-auxiliares-y-última-iteración)
- **[6. OpenMP](#6-openmp)**
  - [6.1. Modelo fork–join](#61-modelo-forkjoin)
  - [6.2. Data scoping](#62-data-scoping)
  - [6.3. Work-sharing](#63-work-sharing)
  - [6.4. Sincronización](#64-sincronización)
  - [6.5. Reducciones y Map–Reduce](#65-reducciones-y-mapreduce)
  - [6.6. Scheduling](#66-scheduling)
  - [6.7. Runtime y regiones persistentes](#67-runtime-y-regiones-persistentes)
- **[7. MPI](#7-mpi)**
  - [7.1. Message Passing Interface](#71-message-passing-interface)
  - [7.2. Estructura de un mensaje](#72-estructura-de-un-mensaje)
  - [7.3. Comunicación punto a punto bloqueante](#73-comunicación-punto-a-punto-bloqueante)
  - [7.4. Deadlock](#74-deadlock)
  - [7.5. Comunicación no bloqueante](#75-comunicación-no-bloqueante)
  - [7.6. Comunicaciones colectivas](#76-comunicaciones-colectivas)
  - [7.7. Descomposición de dominio y halos](#77-descomposición-de-dominio-y-halos)
  - [7.8. Timers y rendimiento MPI](#78-timers-y-rendimiento-mpi)
- **[8. Análisis de rendimiento](#8-análisis-de-rendimiento)**
  - [8.1. Ciclo de optimización](#81-ciclo-de-optimización)
  - [8.2. Eventos y técnicas de medida](#82-eventos-y-técnicas-de-medida)
  - [8.3. Profiling vs tracing](#83-profiling-vs-tracing)
  - [8.4. Contadores hardware, PAPI y perf](#84-contadores-hardware-papi-y-perf)
  - [8.5. TAU — Tuning and Analysis Utilities](#85-tau--tuning-and-analysis-utilities)
  - [8.6. Herramientas de visualización, análisis y autotuning](#86-herramientas-de-visualización-análisis-y-autotuning)
- **[9. Arquitectura GPU](#9-arquitectura-gpu)**
  - [9.1. CPU vs GPU](#91-cpu-vs-gpu)
  - [9.2. Host y device](#92-host-y-device)
  - [9.3. Thread, warp, block y grid](#93-thread-warp-block-y-grid)
  - [9.4. Jerarquía de memoria de GPU](#94-jerarquía-de-memoria-de-gpu)
- **[10. OpenACC](#10-openacc)**
  - [10.1. Modelo de programación](#101-modelo-de-programación)
  - [10.2. Compute constructs: parallel y kernels](#102-compute-constructs-parallel-y-kernels)
  - [10.3. Gestión de datos](#103-gestión-de-datos)
  - [10.4. Atomic, reduction y async](#104-atomic-reduction-y-async)
  - [10.5. Compilación y verificación](#105-compilación-y-verificación)
- **[11. CUDA](#11-cuda)**
  - [11.1. Modelo](#111-modelo)
  - [11.2. Identificar el trabajo de cada thread](#112-identificar-el-trabajo-de-cada-thread)
  - [11.3. Reserva y transferencia de memoria](#113-reserva-y-transferencia-de-memoria)
  - [11.4. Cooperación y sincronización](#114-cooperación-y-sincronización)
  - [11.5. Reducción en CUDA](#115-reducción-en-cuda)
  - [11.6. El algoritmo importa](#116-el-algoritmo-importa)
- **[12. Análisis de rendimiento en GPU](#12-análisis-de-rendimiento-en-gpu)**
  - [12.1. Modelo Roofline](#121-modelo-roofline)
  - [12.2. Métricas que conviene examinar](#122-métricas-que-conviene-examinar)
  - [12.3. Nsight](#123-nsight)
- **[13. Aplicaciones numéricas de las prácticas](#13-aplicaciones-numéricas-de-las-prácticas)**
  - [13.1. Diferencias finitas de la ecuación de ondas](#131-diferencias-finitas-de-la-ecuación-de-ondas)
  - [13.2. Ecuación de Laplace bidimensional](#132-ecuación-de-laplace-bidimensional)
  - [13.3. Jacobi, error y dependencias](#133-jacobi-error-y-dependencias)
  - [13.4. Paralelizar Laplace](#134-paralelizar-laplace)
  - [13.5. Fire Simulator: modelo y fases](#135-fire-simulator-modelo-y-fases)
  - [13.6. Dependencias y estrategias en Fire Simulator](#136-dependencias-y-estrategias-en-fire-simulator)
  - [13.7. Fire Simulator con MPI y GPU](#137-fire-simulator-con-mpi-y-gpu)
- **[14. Entorno HPC y SLURM](#14-entorno-hpc-y-slurm)**
  - [14.1. Acceso remoto y recursos](#141-acceso-remoto-y-recursos)
  - [14.2. Comandos principales](#142-comandos-principales)
  - [14.3. Tasks, CPUs y nodos](#143-tasks-cpus-y-nodos)
  - [14.4. Ejemplo CPU/OpenMP](#144-ejemplo-cpuopenmp)
  - [14.5. Ejemplo MPI](#145-ejemplo-mpi)
  - [14.6. Ejemplo GPU](#146-ejemplo-gpu)
- **[15. Comparación de modelos y formulario](#15-comparación-de-modelos-y-formulario)**
  - [15.1. Elegir la estrategia según la arquitectura](#151-elegir-la-estrategia-según-la-arquitectura)
  - [15.2. Fórmulas principales](#152-fórmulas-principales)
  - [15.3. Método general para paralelizar correctamente](#153-método-general-para-paralelizar-correctamente)
- **[16. Correspondencia con las fuentes](#16-correspondencia-con-las-fuentes)**

---

## 1. Fundamentos de computación paralela

[↑ Índice](#índice) · [1.1 Motivación](#11-motivación) · [1.2 Recursos físicos y unidades de ejecución](#12-recursos-físicos-y-unidades-de-ejecución) · [1.3 Modelos de memoria](#13-modelos-de-memoria)


*Fuentes: `01information/PP26-27_Presentation.pdf`, pp. 3–16; `04paralellism/Parallelism.pdf`, pp. 2–7, 21–26; `05mpi/MPI-Intro-26_27_Part1.pdf`, pp. 3–11.*

### 1.1. Motivación

> **Conecta con:** [3.2 speedup y eficiencia](#32-speedup-y-eficiencia) · [4.1 descomposición del problema](#41-metodología-de-foster-pcam) · [9.1 CPU frente a GPU](#91-cpu-vs-gpu) · [↑ Índice](#índice)

**Esquema visual — Concurrencia y paralelismo: no son sinónimos.**

```text
Tiempo →
1 core (concurrencia):  [ A ][ B ][ A ][ B ]
2 cores (paralelismo):  core 0  [ A A A A ]
                        core 1  [ B B B B ]
                         ↑ mismas ventanas temporales ↑
```


La computación paralela permite distribuir una computación entre varios recursos para reducir el tiempo de ejecución, abordar problemas mayores o aumentar el número de resultados obtenidos por unidad de tiempo. El hecho de tener $p$ procesadores no garantiza una aceleración de $p$: hay operaciones secuenciales, intercambios de información, sincronizaciones, accesos a memoria y desequilibrios de carga.

La concurrencia (*concurrency*) significa que varias tareas progresan en intervalos temporales solapados; incluso pueden alternarse en un único core. El paralelismo (*parallelism*) implica ejecución simultánea. Un algoritmo paralelo descompone un problema en partes que pueden ejecutarse simultáneamente y que, conjuntamente, producen el resultado requerido.

Tres ideas recurrentes:

- **Parallelism:** identificar trabajo que puede ejecutarse simultáneamente.
- **Locality:** favorecer que los datos estén cerca del recurso que los utiliza y reutilizarlos.
- **Hierarchy:** explotar los distintos niveles del sistema, desde threads y cores hasta sockets, nodos y redes.

HPC (*High Performance Computing*) se orienta a resolver cálculos exigentes, frecuentemente con procesos interdependientes que necesitan comunicarse. HTC (*High Throughput Computing*) busca obtener muchos resultados a lo largo del tiempo; cuando los trabajos son independientes, la coordinación necesaria es mucho menor.

### 1.2. Recursos físicos y unidades de ejecución

> **Conecta con:** [14.3 nodos, tasks y CPUs en SLURM](#143-tasks-cpus-y-nodos) · [6.1 threads de OpenMP](#61-modelo-forkjoin) · [7.1 procesos MPI](#71-message-passing-interface) · [9.3 threads GPU](#93-thread-warp-block-y-grid) · [↑ Índice](#índice)

**Definiciones (hardware).**

| Concepto | Definición |
|---|---|
| Nodo | Ordenador del clúster, con procesadores y memoria principal propios. |
| Socket | Conexión física de un procesador a la placa; por extensión, el procesador instalado en ella. |
| Core | Unidad física de procesamiento capaz de ejecutar instrucciones. Contiene unidades de cálculo y control. |
| Registro | Pequeña ubicación de almacenamiento dentro del procesador, utilizada directamente por las instrucciones. |
| Hardware thread | Contexto de ejecución que el procesador puede mantener de forma independiente, con su propio estado arquitectónico (registros, contador de programa, etc.). |

**Definiciones (software).**

- **Proceso:** instancia de un programa en ejecución, con su propio espacio de direcciones y al menos un thread.
- **Thread de software:** secuencia de instrucciones dentro de un proceso, con estado de ejecución propio (registros, contador de programa y pila). Comparte con los otros threads del proceso, entre otros recursos, el código y los datos del espacio de direcciones.

El contador de programa identifica la próxima instrucción; la pila almacena, entre otras cosas, información de las llamadas a funciones. El sistema operativo asigna los threads de software a los recursos hardware disponibles. Si desaloja un thread, guarda su contexto para poder restaurarlo más tarde.

**Core ≠ hardware thread ≠ software thread.** Ejemplo: un core con dos hardware threads mediante SMT (*simultaneous multithreading*):

```text
                 CORE FÍSICO
        ┌─────────────────────────────┐
        │ Contexto H0    Contexto H1  │
        │ [PC0, regs0]   [PC1, regs1] │ ← estado independiente
        │       │              │      │
        │       └──────┬───────┘      │
        │              ▼              │
        │ Unidades de cálculo/control│ ← recursos en parte compartidos
        └─────────────────────────────┘
             ↑                   ↑
        Thread de software A    Thread B
```

Por tanto, **sí: cada thread tiene su propio estado de registros**. Eso no implica que tenga un core completo ni un banco de registros físico exclusivamente suyo. Dos hardware threads del mismo core pueden compartir unidades de cálculo. Un tercer thread de software puede esperar su turno y reutilizar esos recursos posteriormente.

**Definición — Caché (*cache*).** Memoria pequeña y rápida que mantiene automáticamente copias de datos o instrucciones de niveles de memoria más lentos. Si el dato solicitado está en ella, hay un *cache hit*; si no, un *cache miss* y se busca en otro nivel. L1, L2 y L3 designan niveles de caché, generalmente de capacidad creciente y acceso más lento. La distribución exacta depende del procesador.

**Jerarquía física — Ejemplo de dos nodos, dos sockets por nodo, dos cores por socket y dos hardware threads por core.**

```text
 CLÚSTER
 ┌──────────────────────────────────────────────────────────────┐
 │ NODO 0                              NODO 1                   │
 │ ┌────────────────────────────┐      ┌──────────────────────┐ │
 │ │ CPU 0 (socket 0)           │      │ CPU 0 (socket 0)     │ │
 │ │ ├─ Core 0 → H0, H1         │      │ ├─ Core 0 → H0, H1   │ │
 │ │ └─ Core 1 → H0, H1         │      │ └─ Core 1 → H0, H1   │ │
 │ │ CPU 1 (socket 1)           │      │ CPU 1 (socket 1)     │ │
 │ │ ├─ Core 0 → H0, H1         │      │ ├─ Core 0 → H0, H1   │ │
 │ │ └─ Core 1 → H0, H1         │      │ └─ Core 1 → H0, H1   │ │
 │ │            ↕               │      │            ↕         │ │
 │ │ RAM del nodo 0             │      │ RAM del nodo 1       │ │
 │ └────────────┬───────────────┘      └────────────┬─────────┘ │
 │              └──── red de interconexión ─────────┘           │
 └──────────────────────────────────────────────────────────────┘
```

Número de cores físicos: $2\cdot2\cdot2=8$. Número de hardware threads: $8\cdot2=16$. El número de threads de software puede ser mayor, menor o igual a 16. La memoria de cada nodo puede estar físicamente distribuida entre sockets (véase [NUMA](#13-modelos-de-memoria)).

### 1.3. Modelos de memoria

> **Conecta con:** [6.1 OpenMP y memoria compartida](#61-modelo-forkjoin) · [7.1 MPI y memoria distribuida](#71-message-passing-interface) · [9.4 memorias de GPU](#94-jerarquía-de-memoria-de-gpu) · [↑ Índice](#índice)

**Esquema visual — UMA y NUMA: la memoria sigue siendo compartida en ambos casos.**

```text
UMA                                  NUMA
CPU 0 ─┐                             Socket 0 ←→ Socket 1
       ├── RAM común                    │             │
CPU 1 ─┘                             RAM local 0   RAM local 1
                                      ↑ acceso local   ↑
                                     acceso remoto: vía interconexión
```


**Memoria compartida:** los threads acceden a una memoria común. No se necesitan mensajes explícitos para leer datos compartidos, pero sí controlar accesos concurrentes y dependencias. OpenMP utiliza este modelo.

**UMA (Uniform Memory Access):** la memoria principal es compartida y se accede a ella de forma uniforme desde los procesadores. Cada procesador puede tener cachés privadas. En un multiprocesador simétrico los procesadores tienen acceso equivalente a los recursos; en el asimétrico existen roles diferenciados.

**NUMA (Non-Uniform Memory Access):** la memoria es lógicamente compartida, pero físicamente distribuida. Acceder a memoria local de un socket es más rápido que acceder a memoria remota. Por ello interesa que las tareas se ejecuten cerca de sus datos.

**Memoria distribuida:** cada proceso dispone de memoria privada y el intercambio se efectúa mediante mensajes. MPI permite programar tanto en un solo nodo como entre nodos distintos.

```text
Memoria compartida                 Memoria distribuida
 T0   T1   T2                         P0      P1      P2
  \    |   /                          |       |       |
   Memoria común                     M0      M1      M2
                                      └── interconexión ──┘
```

**Computación heterogénea:** un programa combina CPU (host) y acelerador GPU (device). La GPU tiene su propia jerarquía de memoria y un modelo de paralelismo masivo. OpenACC y CUDA son los dos modelos estudiados para ella.

---

## 2. Programación en C

[↑ Índice](#índice) · [2.1 Estructura, compilación y tipos](#21-estructura-compilación-y-tipos) · [2.2 Operadores y control de flujo](#22-operadores-y-control-de-flujo) · [2.3 Punteros y paso de parámetros](#23-punteros-y-paso-de-parámetros) · [2.4 Arrays, matrices y strings](#24-arrays-matrices-y-strings) · [2.5 Entrada/salida, argumentos y estructuras](#25-entradasalida-argumentos-y-estructuras) · [2.6 Optimización secuencial y localidad](#26-optimización-secuencial-y-localidad)


*Fuentes: `02c/Introduction to C programming.pdf`, pp. 2–76; `02c/Program Examples (1).pdf`, pp. 2–4; prácticas de C y códigos base de Laplace/Fire Simulator.*

### 2.1. Estructura, compilación y tipos

> **Conecta con:** [14.4 compilación OpenMP](#144-ejemplo-cpuopenmp) · [14.5 compilación MPI](#145-ejemplo-mpi) · [10.5 compilación OpenACC](#105-compilación-y-verificación) · [↑ Índice](#índice)

**Esquema visual — De código fuente a proceso en ejecución.**

```text
main.c ── preprocesador ── compilación ── ensamblado ── enlace
                                                         │
                                                     ejecutable
                                                         │ ./main
                                                      proceso
```


C permite expresar de manera directa operaciones sobre memoria y estructuras de datos, con un coste de ejecución bajo. Un programa comienza en `main`, contiene declaraciones y funciones y se compila a un ejecutable.

```c
#include <stdio.h>
#define N 100

int main(void) {
    printf("N = %d\n", N);
    return 0;
}
```

`#include` incorpora cabeceras; `#define` define macros; los comentarios `/* ... */` y `// ...` documentan el código. Ejemplo: `gcc -O2 main.c -o main -lm`, donde `-lm` enlaza la biblioteca matemática y `-O2` aplica optimizaciones.

| Tipo | Significado | Tamaño habitual en el laboratorio |
|---|---|---:|
| `char` | carácter/entero pequeño | 1 byte |
| `short` | entero corto | 2 bytes |
| `int` | entero | 4 bytes |
| `long` | entero largo | depende de la plataforma |
| `float` | real de precisión simple | 4 bytes |
| `double` | real de precisión doble | 8 bytes |

`unsigned` indica un entero sin signo, `signed` con signo. Los tamaños deben comprobarse con `sizeof` si son relevantes para el programa. Una variable es un nombre asociado a una ubicación de memoria; su tipo determina la interpretación y espacio necesario.

### 2.2. Operadores y control de flujo

> **Conecta con:** [5.1 dependencias de bucles](#51-dependencias-dentro-y-entre-iteraciones) · [6.3 reparto de iteraciones](#63-work-sharing) · [11.2 índices CUDA](#112-identificar-el-trabajo-de-cada-thread) · [↑ Índice](#índice)


Asignación `=`, aritmética `+ - * / %`, actualización `+=`, `-=`, `++`, `--`. Comparaciones `==`, `!=`, `<`, `<=`, `>`, `>=`; operadores lógicos `&&`, `||`, `!`. No confundir asignación con igualdad.

`if/else` selecciona ramas; `switch/case` selecciona casos de una expresión entera (`break` evita continuar en el siguiente caso). `for` resulta natural cuando conocemos los límites del bucle; `while` comprueba la condición antes del cuerpo; `do...while` ejecuta el cuerpo al menos una vez. `break` sale del bucle y `continue` pasa a la siguiente iteración.

```c
for (int i = 0; i < n; ++i) {
    if (a[i] < 0) continue;
    sum += a[i];
}
```

### 2.3. Punteros y paso de parámetros

> **Conecta con:** [2.4 arrays y malloc](#24-arrays-matrices-y-strings) · [6.2 punteros privados](#62-data-scoping) · [11.3 punteros host/device](#113-reserva-y-transferencia-de-memoria) · [13.3 intercambio de punteros](#133-jacobi-error-y-dependencias) · [↑ Índice](#índice)

**Esquema visual — El puntero y el objeto son entidades diferentes.**

```text
Variable p                 Variable x
┌──────────────┐           ┌──────────┐
│ dirección A  │ ────────→ │    10    │  ← dirección A
└──────────────┘           └──────────┘
     p                         *p = x
*p = 20  ─────────────────→ cambia x, no la dirección guardada en p
```


Un puntero almacena una dirección. `&x` obtiene la dirección de `x`; `*p` accede al objeto apuntado por `p`.

```c
int x = 10;
int *p = &x;
*p = 20; // x vale 20
```

Declarar un puntero no reserva automáticamente un objeto al que apuntar. Desreferenciar un puntero no inicializado es incorrecto. En C los parámetros se pasan por valor; pasando la dirección de una variable se puede modificar el objeto original (lo que las diapositivas denominan *pass by reference*).

```c
void increment(int *x) { (*x)++; }
// increment(&a);
```

El prototipo especifica tipo de retorno y parámetros; la definición contiene el cuerpo. Variables locales pertenecen al ámbito donde se declaran; las globales se declaran fuera de las funciones. Su ámbito y su carácter compartido al paralelizar son cuestiones distintas.

### 2.4. Arrays, matrices y strings

> **Conecta con:** [2.3 punteros](#23-punteros-y-paso-de-parámetros) · [7.7 filas contiguas y halos](#77-descomposición-de-dominio-y-halos) · [11.2 matrices CUDA](#112-identificar-el-trabajo-de-cada-thread) · [12.2 coalescencia](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Esquema visual — Matriz 3 × 4: traducción de dos índices a un índice lineal.**

```text
          j=0  j=1  j=2  j=3
 i=0       0    1    2    3
 i=1       4    5    6    7
 i=2       8    9   10   11

RAM: [0][1][2][3][4][5][6][7][8][9][10][11]
      └─ fila 0 ┘└─ fila 1 ┘└── fila 2 ──┘
A[2][1] ↔ B[2*4+1] = B[9]
Avanzar j: salto 1. Avanzar i: salto 4.
```


Los arrays contienen elementos del mismo tipo. Los índices empiezan en 0. Un array de longitud $n$ tiene índices $0,\ldots,n-1$. En una matriz C almacenada por filas (*row-major order*), los elementos de una misma fila son contiguos.

$$\operatorname{index}(i,j)=i\,m+j,$$

con $m$ columnas. Para una matriz $4\times 4$, el elemento $(2,1)$ está en la posición lineal 9. Esto es importante tanto para locality como para enviar filas mediante MPI y para coalescencia en GPU.

```c
float A[4][4];
float *B = malloc((size_t)n * m * sizeof *B);
if (B == NULL) return 1;
B[i*m+j] = 2.0f;
free(B);
```

La memoria dinámica permite elegir dimensiones en tiempo de ejecución. `malloc` reserva bytes, `calloc` reserva e inicializa a cero y `free` libera la memoria. Un array pasado a una función permite acceder a sus elementos a través de su dirección, y debe acompañarse de las dimensiones necesarias. Un `float **` no garantiza que toda la matriz forme un único bloque contiguo.

Una cadena C es un array de caracteres terminado en `\0`. Puede inicializarse con un literal. Para copiar/comparar cadenas usar funciones de `<string.h>` como `strcpy`, `strcmp`, `strlen`, respetando la capacidad del destino; no se copian cadenas mediante `=` entre arrays.

### 2.5. Entrada/salida, argumentos y estructuras

> **Conecta con:** [2.3 direcciones y punteros](#23-punteros-y-paso-de-parámetros) · [14.2 ejecución de jobs](#142-comandos-principales) · [13.5 estructuras de Fire Simulator](#135-fire-simulator-modelo-y-fases) · [↑ Índice](#índice)

**Esquema visual — Una estructura por equipo de Fire Simulator (conceptual).**

```text
teams[] ──┬─ team 0: { posición, tipo, objetivo }
          ├─ team 1: { posición, tipo, objetivo }
          └─ team 2: { posición, tipo, objetivo }

focal[] ──┬─ foco 0: { posición, inicio, calor, estado }
          └─ foco 1: { posición, inicio, calor, estado }
```


`printf` muestra datos con formato (`%d`, `%f`, `%e`, `%s`, etc.). `scanf` necesita las direcciones de las variables de salida; en lectura de `float` se usa `%f` y de `double` `%lf`. Los archivos pueden leerse con `fopen`, `fscanf`, `fclose`, comprobando errores.

```c
int main(int argc, char **argv) {
    if (argc != 3) return 1;
    int n = atoi(argv[1]);
    int m = atoi(argv[2]);
    /* ... */
}
```

`argc` incluye el nombre del programa; `argv` contiene cadenas. `struct` agrupa campos de tipos potencialmente diferentes; `obj.campo` accede a un campo y `ptr->campo` a través de un puntero. En Fire Simulator se utilizan estructuras para los equipos y focos.

### 2.6. Optimización secuencial y localidad

> **Conecta con:** [2.4 orden row-major](#24-arrays-matrices-y-strings) · [5.4 arrays auxiliares](#54-arrays-auxiliares-y-última-iteración) · [8.4 cache misses](#84-contadores-hardware-papi-y-perf) · [13.3 Jacobi](#133-jacobi-error-y-dependencias) · [↑ Índice](#índice)

**Esquema visual — Localidad espacial: recorrido de la matriz.**

```text
Filas consecutivas (row-major):     Por columnas:
 1 →  2 →  3 →  4                  1    4    7   10
 5 →  6 →  7 →  8                  ↓    ↓    ↓    ↓
 9 → 10 → 11 → 12                  2    5    8   11
                                    ↓    ↓    ↓    ↓
                                    3    6    9   12
Los números indican orden de visita, no valores de la matriz.
```


Antes de paralelizar se busca una implementación secuencial eficiente: evitar copias innecesarias, recorrer la matriz siguiendo el almacenamiento contiguo, reutilizar buffers y medir. En Jacobi se puede sustituir la copia completa `Anew → A` por intercambio de punteros cuando ambas matrices conservan las fronteras necesarias. En diferencias finitas temporales sólo es necesario conservar los niveles temporales que utiliza el esquema si no se requiere toda la trayectoria.

---

## 3. Rendimiento y escalabilidad

[↑ Índice](#índice) · [3.1 ¿De qué depende el rendimiento?](#31-de-qué-depende-el-rendimiento) · [3.2 Speedup y eficiencia](#32-speedup-y-eficiencia) · [3.3 Fracción secuencial y overhead](#33-fracción-secuencial-y-overhead) · [3.4 Escalabilidad](#34-escalabilidad) · [3.5 Medición experimental](#35-medición-experimental)


*Fuente principal: `04paralellism/Parallelism.pdf`, pp. 8–18; complementos: `03omp/OpenMP-PP-2026-2027.pdf`, pp. 26–28; `05mpi/MPI-Intro-26_27_Part1.pdf`, pp. 7–11.*

### 3.1. ¿De qué depende el rendimiento?

> **Conecta con:** [1.1 objetivo del paralelismo](#11-motivación) · [8.3 wall-clock y CPU time](#83-profiling-vs-tracing) · [12.1 Roofline](#121-modelo-roofline) · [↑ Índice](#índice)


El algoritmo determina el número de operaciones; lenguaje, compilador y arquitectura determinan cuántas instrucciones de máquina se necesitan; el procesador y memoria condicionan su velocidad; el sistema de E/S determina el coste de las operaciones de entrada/salida. También importan capacidad, coste, consumo, tamaño físico y fiabilidad.

La métrica básica para un trabajo fijo es

$$P=\frac{1}{T}.$$

Si dos sistemas A y B tardan 10 y 15 segundos respectivamente, $P_A/P_B=T_B/T_A=1.5$. A es 1.5 veces más rápido. El tiempo de respuesta interesa al usuario; el throughput mide resultados por unidad de tiempo.

### 3.2. Speedup y eficiencia

> **Conecta con:** [3.1 tiempo y rendimiento](#31-de-qué-depende-el-rendimiento) · [3.3 fracción secuencial](#33-fracción-secuencial-y-overhead) · [3.5 medir correctamente](#35-medición-experimental) · [↑ Índice](#índice)

**Esquema visual — Speedup ideal frente al observado (T₁ = 100, T₈ = 20).**

```text
Tiempo secuencial     |████████████████████| 100
Paralelo ideal (8)    |██▌                 |  12.5
Paralelo observado    |████                |  20
Speedup ideal: 8       Speedup real: 5      Eficiencia: 5/8
```


Sea $T_1$ el tiempo de la mejor versión secuencial elegida como referencia y $T_p$ el tiempo con $p$ recursos.

$$S(p)=\frac{T_1}{T_p},\qquad E(p)=\frac{S(p)}{p}=\frac{T_1}{pT_p}.$$

El ideal es $S(p)=p$, $E(p)=1$ y $T_p=T_1/p$. La eficiencia expresa qué fracción de la aceleración ideal se obtiene; no es una medición directa de utilización física de CPU. Si $T_1=100$ s y $T_8=20$ s, entonces $S=5$ y $E=0.625$ (62.5%).

**Aclaración técnica:** las diapositivas presentan $1\le S(p)\le p$ como el intervalo usual. No es una cota universal experimental: se puede obtener $S<1$ por overhead y $S>p$ en ciertos casos, por ejemplo si mejora la utilización de caché.

### 3.3. Fracción secuencial y overhead

> **Conecta con:** [3.2 speedup](#32-speedup-y-eficiencia) · [4.2 granularidad y overhead](#42-granularidad-balance-y-comunicación) · [7.8 costes de MPI](#78-timers-y-rendimiento-mpi) · [10.3 costes de transferencias](#103-gestión-de-datos) · [↑ Índice](#índice)

**Esquema visual — La parte secuencial no se divide al añadir recursos.**

```text
Tiempo → (cada carácter = 5 unidades; f = 0.2)
p = 1  |SSSS|PPPPPPPPPPPPPPPP| 100
p = 2  |SSSS|PPPPPPPP|          60
p = 4  |SSSS|PPPP|              40
p = 8  |SSSS|PP|                30
p → ∞  |SSSS|                   20
        S: secuencial; P: paralelizable; overhead omitido.
```


Si $f$ es la fracción del tiempo secuencial que no puede paralelizarse y $1-f$ se distribuye idealmente, resulta

$$T_p=fT_1+\frac{(1-f)T_1}{p}+T_{\mathrm{overhead}}(p).$$

El overhead incluye comunicación, sincronización y otros costes adicionales. Ignorándolo se obtiene el modelo de Amdahl (deducción del modelo de las diapositivas):

$$S(p)=\frac{1}{f+(1-f)/p},\qquad \lim_{p\to\infty}S(p)=\frac1f\quad(f>0).$$

Ejemplo de clase: 100 unidades de tiempo, 80% perfectamente paralelizable.

| $p$ | $T_p$ | $S(p)$ | $E(p)$ |
|---:|---:|---:|---:|
| 1 | 100 | 1 | 100% |
| 2 | 60 | 1.667 | 83.3% |
| 4 | 40 | 2.5 | 62.5% |
| 8 | 30 | 3.333 | 41.7% |
| 16 | 25 | 4 | 25% |

El límite ideal es 5 aunque dispongamos de infinitos recursos. Otro ejemplo del PDF: 10% del trabajo usa 32 procesadores, 70% usa 16 y 20% usa 4. Con reparto perfecto:

$$\frac{T_{32}}{T_1}=\frac{0.1}{32}+\frac{0.7}{16}+\frac{0.2}{4}=\frac{3.1}{32},\quad S(32)\simeq10.32,\quad E(32)\simeq0.323.$$

### 3.4. Escalabilidad

> **Conecta con:** [3.2 eficiencia](#32-speedup-y-eficiencia) · [3.3 ley de Amdahl](#33-fracción-secuencial-y-overhead) · [7.7 tamaño del subdominio](#77-descomposición-de-dominio-y-halos) · [↑ Índice](#índice)

**Esquema visual — Strong vs weak scaling. Cada cuadrado representa una unidad de trabajo.**

```text
                    1 recurso                 4 recursos
Strong: W fijo      [■■■■]                   [■][■][■][■]
                    W=4                      W=4   (W/p=1)

Weak: W/p fijo      [■■■■]             [■■■■][■■■■][■■■■][■■■■]
                    W=4                      W=16  (W/p=4)
```


No debe confundirse *extensibility* (poder añadir recursos) con *scalability* (obtener rendimiento útil al añadirlos). La definición de las diapositivas busca mantener la eficiencia al aumentar los recursos y eventualmente el problema: $E(p,W)=E(kp,xW)$.

- **Strong scaling:** mismo problema $W$, se incrementa $p$. Se desea disminuir el tiempo.
- **Weak scaling:** el problema crece proporcionalmente al número de recursos, $W/p$ constante. Se desea mantener el tiempo aproximadamente constante.

En una malla cuadrada duplicar cada dimensión cuadruplica el número de celdas; para weak scaling importa el trabajo, no sólo una dimensión.

### 3.5. Medición experimental

> **Conecta con:** [3.2 baseline y speedup](#32-speedup-y-eficiencia) · [8.3 wall-clock](#83-profiling-vs-tracing) · [7.8 medir entre ranks](#78-timers-y-rendimiento-mpi) · [14.3 reservar recursos](#143-tasks-cpus-y-nodos) · [↑ Índice](#índice)


Usar wall-clock time, no tiempo CPU acumulado. Compilar versiones comparables con las mismas opciones de optimización; conservar las mismas entradas y criterios de parada. Repetir al menos tres veces, registrar media o mediana y no medir trabajos largos en el login node. Indicar recursos físicos y threads/procesos utilizados, tamaño del problema y baseline. Una versión paralela con un thread no es necesariamente idéntica en tiempo a la versión secuencial.

---

## 4. Diseño de algoritmos paralelos

[↑ Índice](#índice) · [4.1 Metodología de Foster (PCAM)](#41-metodología-de-foster-pcam) · [4.2 Granularidad, balance y comunicación](#42-granularidad-balance-y-comunicación) · [4.3 Paradigmas](#43-paradigmas) · [4.4 Reducción y prefijos paralelos](#44-reducción-y-prefijos-paralelos) · [4.5 Multiplicación de matrices](#45-multiplicación-de-matrices)


*Fuente: `04paralellism/Parallelism.pdf`, pp. 21–60; `05mpi/MPI-Intro-26_27_Part1.pdf`, pp. 7–12.*

### 4.1. Metodología de Foster (PCAM)

> **Conecta con:** [1.3 modelos de memoria](#13-modelos-de-memoria) · [4.2 granularidad y balance](#42-granularidad-balance-y-comunicación) · [5.1 dependencias](#51-dependencias-dentro-y-entre-iteraciones) · [7.7 descomposición de dominio](#77-descomposición-de-dominio-y-halos) · [↑ Índice](#índice)

**Esquema visual — Foster: de tareas conceptuales a recursos físicos.**

```text
Problema       Partitioning    Communication    Agglomeration    Mapping
[ dominio ] →  a b c d e f  →  a─b─c─d─e─f  →  [abc]─[def]  →  P0   P1
                     ↓               ↓                ↓          │    │
                 qué hacer      qué necesitan      agrupar     dónde ejecutar
```


La elección del algoritmo depende de aplicación, arquitectura y modelo de programación.

| Etapa | Pregunta | Objetivo |
|---|---|---|
| Partitioning | ¿Qué tareas/datos se pueden separar? | Descubrir oportunidades de paralelismo sin limitar inicialmente el número de recursos. |
| Communication | ¿Qué información necesitan intercambiar? | Definir datos, dependencias y sincronización; reducir volumen/frecuencia. |
| Agglomeration | ¿Qué tareas conviene agrupar? | Aumentar granularidad, disminuir overhead y simplificar implementación. |
| Mapping | ¿Dónde se ejecuta cada tarea? | Balancear carga, mejorar localidad y minimizar comunicaciones. |

**Descomposición funcional:** distintas tareas ejecutan funciones distintas. **Descomposición de dominio:** distintos recursos ejecutan operaciones similares sobre diferentes partes de los datos. Es común combinarlas.

### 4.2. Granularidad, balance y comunicación

> **Conecta con:** [3.3 overhead](#33-fracción-secuencial-y-overhead) · [6.6 scheduling](#66-scheduling) · [7.5 solapar comunicaciones](#75-comunicación-no-bloqueante) · [12.2 métricas de GPU](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Esquema visual — Desequilibrio de carga y espera en una barrera.**

```text
Tiempo →
T0  [ cálculo ]..............│ continúa
T1  [ cálculo largo        ]│ continúa
T2  [ cálculo corto ].......│ continúa
                             ↑
                       llega el último
. = tiempo ocioso; repartir mejor puede reducirlo.
```


La granularidad mide la cantidad de trabajo entre comunicaciones/sincronizaciones. Un grano fino facilita repartir cargas pero aumenta la proporción de overhead. Un grano grueso reduce comunicación y favorece localidad, aunque puede dificultar equilibrar el trabajo. El óptimo depende de hardware y algoritmo.

El balance de carga busca que todos los recursos tengan una cantidad comparable de trabajo efectivo. Si una tarea tarda más, las demás pueden quedar ociosas esperando en una barrera. En memoria distribuida se considera

$$T\approx T_{\mathrm{computation}}+T_{\mathrm{idle}}+T_{\mathrm{communication}}.$$

La latencia es el coste de iniciar un intercambio; el ancho de banda es la cantidad de datos transferidos por unidad de tiempo. Una aproximación derivada de estos conceptos para un mensaje de $B$ bytes es $T_{\rm msg}\approx \alpha+B/\beta$, con latencia $\alpha$ y ancho de banda $\beta$. Agrupar mensajes pequeños reduce el coste de inicio. Solapar cálculo y comunicación permite ocultar parte de la latencia.

### 4.3. Paradigmas

> **Conecta con:** [4.1 descomposición funcional o espacial](#41-metodología-de-foster-pcam) · [7.1 SPMD en MPI](#71-message-passing-interface) · [6.3 sections de OpenMP](#63-work-sharing) · [↑ Índice](#índice)

**Esquema visual — Distintos patrones de organización.**

```text
Master/worker         SPMD                   Divide and conquer
      M               P0   P1   P2                   W
    / | \             │    │    │                  /   \
   W  W  W           mismo código                 W/2   W/2
                     datos distintos             /  \   /  \
                                                W/4 ... ...
```


- **Master/Worker:** un proceso coordinador reparte trabajo y recoge resultados; puede generar nuevas tareas a partir de las respuestas. Hay esquemas por iteraciones y por distribución inicial de datos. El coordinador puede convertirse en cuello de botella.
- **SPMD (Single Program, Multiple Data):** todos los procesos ejecutan el mismo programa, pero operan sobre datos diferentes y pueden tomar ramas según su rank.
- **Divide and Conquer:** el problema se subdivide recursivamente, se calculan soluciones parciales y se combinan. La estructura de árbol permite distribuir subtareas.

### 4.4. Reducción y prefijos paralelos

> **Conecta con:** [5.2 dependencia de acumulación](#52-reducción) · [6.5 reducción OpenMP](#65-reducciones-y-mapreduce) · [7.6 reducción MPI](#76-comunicaciones-colectivas) · [11.5 reducción CUDA](#115-reducción-en-cuda) · [↑ Índice](#índice)

**Esquema visual — Reduce vs scan sobre la misma entrada.**

```text
Datos:                 [3, 1, 7, 0]
Reduce (suma global):             11
Scan inclusivo (sumas): [3, 4,11,11]
Scan inclusivo (max):   [3, 3, 7, 7]
                        └─ cada posición incluye el prefijo hasta ella
```


Una reducción combina múltiples valores mediante una operación asociativa, por ejemplo suma, máximo o mínimo. Con recursos suficientes un árbol binario reduce $n$ elementos en profundidad $O(\log n)$, aunque el trabajo total sigue siendo $O(n)$.

```text
3   1   7   0   4   1   6   3
 \ /     \ /     \ /     \ /
  4       7       5       9
   \     /         \     /
      11              14
        \            /
              25
```

El ejemplo de visibilidad de las diapositivas considera puntos $(x_i,y_i)$ ordenados por distancia horizontal, con ángulos $\alpha_i=\arctan(y_i/x_i)$. Un punto es visible si $\alpha_i\ge\alpha_k$ para todo $k<i$, es decir, si $\max_{0\le k\le i}\alpha_k=\alpha_i$.

El máximo acumulado es una operación de **prefijo** (*parallel prefix/scan*). Puede calcularse mediante un árbol de reducciones y propagación de los prefijos; la profundidad baja de lineal a logarítmica con suficientes recursos. Una sola reducción global no proporciona todos los máximos parciales. El PDF destaca la estructura regular/sistólica de los intercambios.

### 4.5. Multiplicación de matrices

> **Conecta con:** [2.4 almacenamiento de matrices](#24-arrays-matrices-y-strings) · [4.4 reducciones](#44-reducción-y-prefijos-paralelos) · [5.1 independencia de iteraciones](#51-dependencias-dentro-y-entre-iteraciones) · [12.2 coalescencia](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Esquema visual — Cada elemento de C es un producto escalar.**

```text
A (n × k)             B (k × m)
[ · · · · ]           [ · b · ]
[ a a a a ] ─────┐    [ · b · ]
[ · · · · ]      │    [ · b · ]
  fila i         │    [ · b · ]
                 │      columna j
                 └────→ sum(a_l * b_l) → C[i,j]
                     Una salida independiente por (i,j).
```


Para $A\in\mathbb R^{n\times k}$, $B\in\mathbb R^{k\times m}$,

$$C_{ij}=\sum_{\ell=0}^{k-1}A_{i\ell}B_{\ell j}.$$

Los elementos de $C$ pueden calcularse independientemente. Es posible repartir por filas, columnas o bloques, o descomponer cada producto escalar en multiplicaciones y reducciones. En memoria distribuida, el agrupamiento determina qué bloques de $A,B$ deben transferirse. En GPU, conviene considerar la continuidad de accesos y evitar actualizaciones concurrentes sobre la misma salida.

---

## 5. Dependencias de datos

[↑ Índice](#índice) · [5.1 Dependencias dentro y entre iteraciones](#51-dependencias-dentro-y-entre-iteraciones) · [5.2 Reducción](#52-reducción) · [5.3 Loop skewing e inducción](#53-loop-skewing-e-inducción) · [5.4 Arrays auxiliares y última iteración](#54-arrays-auxiliares-y-última-iteración)


*Fuente: `07gpu/Dependencies.pdf`, pp. 2–20; `03omp/OpenMP-PP-2026-2027.pdf`, pp. 29–32.*

### 5.1. Dependencias dentro y entre iteraciones

> **Conecta con:** [2.2 bucles en C](#22-operadores-y-control-de-flujo) · [4.1 partición](#41-metodología-de-foster-pcam) · [5.2 reducción](#52-reducción) · [5.4 race condition y buffers](#54-arrays-auxiliares-y-última-iteración) · [↑ Índice](#índice)

**Esquema visual — Leer y escribir una dirección: RAW, WAR y WAW.**

```text
Iteración i           Iteración i+1
    W(x) ── RAW ───────→ R(x)    necesita el valor nuevo
    R(x) ── WAR ───────→ W(x)    debe conservarse el valor viejo
    W(x) ── WAW ───────→ W(x)    importa quién escribe al final

Sin dependencia:  W(a[i])      W(a[i+1])  (posiciones distintas)
```


Antes de aplicar una directiva hay que identificar si una iteración necesita valores escritos por otra. Una variable de sólo lectura no crea por sí misma una dependencia entre iteraciones; una variable temporal usada únicamente dentro de cada iteración puede privatizarse. Si el mismo dato se lee y escribe desde varias iteraciones, hay que estudiar el orden.

Una dependencia *loop-carried* atraviesa iteraciones. No toda dependencia impide paralelizar: algunas pueden eliminarse transformando el algoritmo.

| Tipo | Relación | Ejemplo | Transformación posible |
|---|---|---|---|
| Flow / true dependence (RAW) | lectura después de escritura | `x[i] = x[i-1]+1` | reformulación, reducción, skewing, eliminación de inducción cuando procede |
| Anti-dependence (WAR) | escritura después de lectura | `x[i] = (y[i]+x[i+1])/2` | array auxiliar con valores previos |
| Output dependence (WAW) | dos escrituras al mismo dato | variable cuyo valor final depende de la última iteración | privatización y `lastprivate` cuando corresponde |

### 5.2. Reducción

> **Conecta con:** [4.4 árbol de reducción](#44-reducción-y-prefijos-paralelos) · [5.1 dependencias](#51-dependencias-dentro-y-entre-iteraciones) · [6.5 reduction](#65-reducciones-y-mapreduce) · [11.5 árbol en CUDA](#115-reducción-en-cuda) · [↑ Índice](#índice)

**Esquema visual — Acumulación secuencial vs parciales independientes.**

```text
Secuencial: s0 → +a0 → +a1 → +a2 → +a3 → total
Paralelo:   T0: a0+a1 ─┐
            T1: a2+a3 ─┴─→ suma final
El total compartido sólo se combina después de los cálculos locales.
```


```c
// Forma secuencial: dependencia de acumulación
for (int i=0; i<n; i++) sum += a[i];
// Forma paralela: acumuladores parciales independientes
#pragma omp parallel for reduction(+:sum)
for (int i=0; i<n; i++) sum += a[i];
```

Cada recurso calcula una contribución parcial y se combinan al final. Para números en coma flotante, el cambio de orden puede producir diferencias pequeñas de redondeo.

### 5.3. Loop skewing e inducción

> **Conecta con:** [5.1 RAW y WAR](#51-dependencias-dentro-y-entre-iteraciones) · [2.2 índices de bucles](#22-operadores-y-control-de-flujo) · [10.2 independent en OpenACC](#102-compute-constructs-parallel-y-kernels) · [↑ Índice](#índice)

**Esquema visual — Una dependencia de inducción se elimina expresando el valor en función de i.**

```text
Antes:       factor0 → factor1 → factor2 → factor3
                 1        1/2       1/4      1/8
Después:     i=0         i=1       i=2      i=3
             2^0         2^-1      2^-2     2^-3
             todos calculables directamente
```


En casos específicos se pueden reagrupar instrucciones de iteraciones adyacentes para convertir una dependencia entre iteraciones en una dependencia dentro de la misma iteración. El ejemplo del PDF calcula `X[i]` a partir de `Y[i-1]` y actualiza `Y[i]`; se tratan los extremos aparte y se agrupa la actualización de `Y[i]` con el cálculo de `X[i+1]`.

Una variable de inducción puede eliminarse si su valor se expresa como función del índice. Por ejemplo, si `factor` empieza en 1 y se divide por 2 en cada iteración, al comienzo de la iteración $i$ (desde 0) vale $2^{-i}$. Se puede calcular directamente si compensa su coste. Esta expresión sigue el significado de la recurrencia; el exponente mostrado en la diapositiva 16 parece desplazado.

### 5.4. Arrays auxiliares y última iteración

> **Conecta con:** [5.1 WAR y WAW](#51-dependencias-dentro-y-entre-iteraciones) · [6.2 private y lastprivate](#62-data-scoping) · [6.4 atomic y critical](#64-sincronización) · [13.3 doble buffer en Jacobi](#133-jacobi-error-y-dependencias) · [↑ Índice](#índice)

**Esquema visual — Carrera de datos: dos incrementos, uno perdido.**

```text
Inicial: sum = 10
T0 lee 10 → calcula 11 ───────→ escribe 11
T1      lee 10 → calcula 11 ──→ escribe 11
Ilustración de actualización perdida: 11 en vez de 12.
En C/OpenMP una carrera sin sincronización no garantiza ningún resultado.

Con atomic:   10 → 11 → 12
Con reduction: T0=1 + T1=1 + inicial=10 → 12
```


Para eliminar anti-dependencias se conserva una copia del estado anterior y se escribe en otro array. Es el principio de Jacobi. Para una salida que debe corresponder a la última iteración del orden secuencial, OpenMP ofrece `lastprivate`: no se elige el thread que termine último en tiempo real.

**Race condition:** aparece cuando el resultado depende del intercalado de operaciones concurrentes no coordinadas. Ejemplo clásico: dos threads ejecutan `sum += x` y ambos leen el mismo valor antiguo; una actualización puede perderse. Se resuelve mediante privatización/reducción, atomic, critical o una reorganización de la propiedad de los datos.

---

## 6. OpenMP

[↑ Índice](#índice) · [6.1 Modelo fork–join](#61-modelo-forkjoin) · [6.2 Data scoping](#62-data-scoping) · [6.3 Work-sharing](#63-work-sharing) · [6.4 Sincronización](#64-sincronización) · [6.5 Reducciones y Map–Reduce](#65-reducciones-y-mapreduce) · [6.6 Scheduling](#66-scheduling) · [6.7 Runtime y regiones persistentes](#67-runtime-y-regiones-persistentes)


*Fuentes: `03omp/OpenMP-PP-2026-2027.pdf`, pp. 2–32; `03omp/OpenMP Basics.pdf`, pp. 1–8.*

### 6.1. Modelo fork–join

> **Conecta con:** [1.2 core frente a thread](#12-recursos-físicos-y-unidades-de-ejecución) · [1.3 memoria compartida](#13-modelos-de-memoria) · [6.3 reparto del trabajo](#63-work-sharing) · [14.4 script de OpenMP](#144-ejemplo-cpuopenmp) · [↑ Índice](#índice)


OpenMP (Open Multi-Processing) es una API para memoria compartida, no un lenguaje ni una herramienta que paralelice automáticamente cualquier código. Combina directivas de compilador, funciones de runtime y variables de entorno. El programador indica qué bloques/iteraciones se ejecutan paralelamente y con qué atributos.

```text
Thread principal (0)
        |
       fork
     /  |  \
   T0  T1  T2   ...
     \  |  /
       join (barrera implícita)
        |
Thread principal
```

```c
#include <omp.h>
#pragma omp parallel num_threads(4)
{
    int id = omp_get_thread_num();
    printf("Hello %d\n", id);
}
```

Todos los threads ejecutan el bloque de `parallel` salvo que se añada una directiva de reparto. Compilación: `gcc -O2 -fopenmp main.c -o main -lm`. Sin `-fopenmp` los pragmas no activan el paralelismo. `OMP_NUM_THREADS=4 ./main` configura el número solicitado de threads.

### 6.2. Data scoping

> **Conecta con:** [2.3 puntero frente a objeto](#23-punteros-y-paso-de-parámetros) · [1.3 memoria compartida](#13-modelos-de-memoria) · [5.4 race condition](#54-arrays-auxiliares-y-última-iteración) · [6.5 reducciones](#65-reducciones-y-mapreduce) · [↑ Índice](#índice)

**Esquema visual — Shared y private no son lo mismo.**

```text
       T0         T1         T2
       x0         x1         x2     ← private(x): tres copias
        \          |         /
         └─────── [ y ] ─────┘      ← shared(y): un solo objeto

private(p): p0 → [array A] ← p1    si ambos punteros apuntan a A,
                                  los datos siguen compartidos.
```


| Cláusula | Significado |
|---|---|
| `shared(x)` | una misma variable accesible por todos los threads |
| `private(x)` | una copia por thread, sin inicializar con el valor exterior |
| `firstprivate(x)` | copia privada inicializada con el valor anterior |
| `lastprivate(x)` | valor de la última iteración lógica copiado al exterior |
| `default(none)` | obliga a especificar atributos no predeterminados |
| `default(shared)` | usa el ámbito compartido por defecto cuando corresponda |

El índice del `omp for` es privado por defecto; un índice de un bucle interno declarado fuera puede no serlo. Declarar temporales dentro del cuerpo evita compartirlos accidentalmente. La privatización de un puntero no implica copiar el array al que apunta.

**Aclaración de las slides:** `default(private)` no es una opción válida general de las versiones clásicas de OpenMP para C empleadas en estas prácticas; no utilizarla sin comprobar la versión soportada. Además `default(none)` no obliga a redeclarar los atributos predeterminados por el estándar.

### 6.3. Work-sharing

> **Conecta con:** [5.1 independencia de iteraciones](#51-dependencias-dentro-y-entre-iteraciones) · [6.1 equipo de threads](#61-modelo-forkjoin) · [6.6 scheduling](#66-scheduling) · [4.1 partición funcional y de dominio](#41-metodología-de-foster-pcam) · [↑ Índice](#índice)

**Esquema visual — parallel no reparte por sí solo las iteraciones.**

```text
parallel:                 parallel for:
T0: [0 1 2 3 4 5]         T0: [0 1]
T1: [0 1 2 3 4 5]         T1: [2 3]
T2: [0 1 2 3 4 5]         T2: [4 5]
     mismo bucle               cada i una vez (reparto ilustrativo)
```


`omp for` reparte iteraciones entre los threads de un equipo existente; `omp parallel for` combina creación del equipo y reparto. El bucle debe tener una forma canónica y las iteraciones deben poder ejecutarse en el orden permitido por el modelo.

```c
#pragma omp parallel for
for (int i=0; i<n; ++i) c[i]=a[i]+b[i];
```

`omp sections` reparte bloques funcionales independientes, uno por `omp section`. Es útil para paralelismo de tareas cuando hay un número discreto de funciones. No implica que cada sección tenga exactamente un thread dedicado si hay más secciones que threads.

### 6.4. Sincronización

> **Conecta con:** [5.4 race condition](#54-arrays-auxiliares-y-última-iteración) · [6.2 shared/private](#62-data-scoping) · [4.2 esperas y balance](#42-granularidad-balance-y-comunicación) · [6.5 reducción como alternativa](#65-reducciones-y-mapreduce) · [↑ Índice](#índice)

**Esquema visual — Barrera, single y master: dónde se espera.**

```text
single (sin nowait)                  master
T0 [trabajo] [single] │ sigue         T0 [trabajo][master] sigue
T1 [trabajo].........│ sigue         T1 [trabajo] sigue ───────→
T2 [trabajo largo]...│ sigue         T2 [trabajo] sigue ───────→
                     ↑
              barrera al final       no hay barrera implícita
El thread que ejecuta single no tiene por qué ser T0.
```


| Directiva | Función |
|---|---|
| `barrier` | todos los threads del equipo esperan hasta que llegue el último |
| `single` | un thread ejecuta el bloque; normalmente barrera al final |
| `master` | sólo el thread principal ejecuta el bloque |
| `critical` | exclusión mutua para un bloque; puede llevar nombre |
| `atomic` | protege una operación de memoria admitida por la directiva |
| `nowait` | elimina la barrera implícita final en constructos que lo permiten |

**Aclaración por discrepancia entre fuentes:** las pp. 12–13 de `OpenMP-PP-2026-2027.pdf` representan sincronización antes y después de `single`/`master`. En la práctica, `single` tiene una barrera implícita al final salvo `nowait`, pero no una de entrada; `master` no introduce barrera implícita ni a la entrada ni a la salida. El propio documento `OpenMP Basics.pdf` desarrolla la diferencia. Si se necesita una barrera, debe explicitarse fuera del bloque `master`.

Atomic protege una operación particular y suele ser más ligera que una sección crítica. Critical permite proteger varias operaciones relacionadas. Ninguna de las dos distribuye por sí misma la actualización en acumuladores privados.

```c
#pragma omp atomic
sum += a[i];
// O bien:
#pragma omp critical
{
    sum += a[i];
    if (a[i] > maximum) maximum = a[i];
}
```

### 6.5. Reducciones y Map–Reduce

> **Conecta con:** [4.4 operadores y árbol de reducción](#44-reducción-y-prefijos-paralelos) · [5.2 acumuladores](#52-reducción) · [6.4 atomic y critical](#64-sincronización) · [13.3 error máximo de Jacobi](#133-jacobi-error-y-dependencias) · [↑ Índice](#índice)

**Esquema visual — Reducción del error máximo.**

```text
T0: max(0.1, 0.4) = 0.4 ─┐
T1: max(0.2, 0.8) = 0.8 ─┼─ max → 0.8  (error global)
T2: max(0.3, 0.2) = 0.3 ─┘
Cada thread escribe su parcial; la combinación no necesita actualizar
una única variable compartida en cada iteración.
```


La cláusula `reduction(op:lista)` crea valores privados inicializados con la identidad del operador y combina los resultados. Operadores habituales: `+`, `*`, `max`, `min`, operaciones lógicas y bit a bit. Para una suma, la identidad es 0; para el producto, 1.

```c
float error=0;
#pragma omp parallel for reduction(max:error)
for (int i=0;i<n;i++)
    error=fmaxf(error,fabsf(new[i]-old[i]));
```

El patrón Map–Reduce primero calcula una contribución por elemento y luego la combina. En el ejemplo Monte Carlo de `OpenMP Basics`, se generan puntos en el cuadrado unidad y se cuenta cuántos están dentro del cuarto de círculo: $\pi\approx 4N_{\mathrm{inside}}/N$. La generación aleatoria debe manejar estados independientes por thread y evitar una fuente no thread-safe. Otro ejemplo de las fuentes acumula energía y centro de masa de iones 3D con una [reducción](#44-reducción-y-prefijos-paralelos) definida por el usuario (`declare reduction`), permitiendo combinar estructuras.

### 6.6. Scheduling

> **Conecta con:** [4.2 balance y granularidad](#42-granularidad-balance-y-comunicación) · [6.3 work-sharing](#63-work-sharing) · [3.3 overhead](#33-fracción-secuencial-y-overhead) · [8.3 trazas de desequilibrio](#83-profiling-vs-tracing) · [↑ Índice](#índice)

**Esquema visual — Scheduling para 12 iteraciones y 3 threads (ejemplo).**

```text
static (bloque)     static,2 (cíclico)      dynamic,2 (posible)
T0: 0 1 2 3         T0: 0 1 6 7            T0: 0 1 → 8 9
T1: 4 5 6 7         T1: 2 3 8 9            T1: 2 3 → 6 7 → 10 11
T2: 8 9 10 11       T2: 4 5 10 11          T2: 4 5
                                            ↑ petición al quedar libre
```


`schedule(tipo[,chunk])` determina cómo se reparten las iteraciones.

| Tipo | Reparto | Uso orientativo |
|---|---|---|
| `static` | bloques preasignados; con chunk, reparto cíclico de bloques | carga regular, bajo overhead |
| `dynamic` | cada thread solicita un chunk al terminar el anterior | carga irregular, mayor coste de asignación |
| `guided` | chunks grandes al comienzo y progresivamente menores | irregularidad, reducir asignaciones |
| `runtime` | selección por `OMP_SCHEDULE` | experimentación sin recompilar |
| `auto` | decisión del compilador/runtime | delegar la política |

Ejemplo de 80 iteraciones con cuatro threads: static sin chunk asigna 0–19, 20–39, 40–59, 60–79. Static con chunk 10 asigna a T0 0–9 y 40–49, a T1 10–19 y 50–59, etc. Dynamic no garantiza qué thread recibe cada bloque. Guided disminuye los tamaños conforme se agota el trabajo. El schedule por defecto depende de la implementación (static en el GCC usado como ejemplo).

### 6.7. Runtime y regiones persistentes

> **Conecta con:** [6.1 fork–join](#61-modelo-forkjoin) · [6.4 barreras de for y single](#64-sincronización) · [6.5 reducción max](#65-reducciones-y-mapreduce) · [13.3 orden de pasos de Jacobi](#133-jacobi-error-y-dependencias) · [↑ Índice](#índice)

**Esquema visual — Equipo persistente: una sola región para varias iteraciones.**

```text
fork ────────────────────────────────────────────────────── join
T0  stencil 0 │ single: swap │ stencil 1 │ single: swap │ ...
T1  stencil 0 │    espera    │ stencil 1 │    espera    │ ...
T2  stencil 0 │    espera    │ stencil 1 │    espera    │ ...
              ↑              ↑           ↑              ↑
             for           single       for            single
                     (barreras implícitas)
```


`omp_get_thread_num`, `omp_get_num_threads`, `omp_get_max_threads`, `omp_set_num_threads`, `omp_get_wtime`, rutinas de scheduling, ajustes dinámicos, niveles de paralelismo anidado y locks. El número de threads puede configurarse también mediante `OMP_NUM_THREADS`.

Abrir una región paralela en cada iteración de Jacobi introduce repetidamente coste de gestión y [barreras](#64-sincronización). Una región exterior permite reutilizar el equipo. Todos deben observar la misma condición de parada y completar cada etapa antes de usar los resultados de la anterior.

```c
#pragma omp parallel
{
    while (error > tol && iter < iter_max) {
        #pragma omp for reduction(max:maxdiff)
        for (int i=1;i<n-1;i++) {
            /* actualizar la fila en Anew y maxdiff */
        }
        // Barrera implícita del omp for
        #pragma omp single
        {
            error = maxdiff;
            maxdiff = 0;
            /* intercambiar A y Anew */
            iter++;
        }
        // Barrera implícita de single
    }
}
```

El fragmento es un esquema: los arrays, índices, error inicial y maxdiff deben declararse e inicializarse adecuadamente. Quitar barreras sólo cuando no haya [dependencias](#51-dependencias-dentro-y-entre-iteraciones) entre las fases.

---
## 7. MPI

[↑ Índice](#índice) · [7.1 Message Passing Interface](#71-message-passing-interface) · [7.2 Estructura de un mensaje](#72-estructura-de-un-mensaje) · [7.3 Comunicación punto a punto bloqueante](#73-comunicación-punto-a-punto-bloqueante) · [7.4 Deadlock](#74-deadlock) · [7.5 Comunicación no bloqueante](#75-comunicación-no-bloqueante) · [7.6 Comunicaciones colectivas](#76-comunicaciones-colectivas) · [7.7 Descomposición de dominio y halos](#77-descomposición-de-dominio-y-halos) · [7.8 Timers y rendimiento MPI](#78-timers-y-rendimiento-mpi)


*Fuentes: `05mpi/MPI-Intro-26_27_Part1.pdf`, pp. 3–43; `05mpi/MPI-Intro-25_26_Part2.pdf`, pp. 3–27; `05mpi/MPI-Exercises-Solutions-Part1.pdf`; guías MPI de Laplace y Fire Simulator.*

### 7.1. Message Passing Interface

> **Conecta con:** [1.2 procesos y threads](#12-recursos-físicos-y-unidades-de-ejecución) · [1.3 memoria distribuida](#13-modelos-de-memoria) · [4.3 SPMD](#43-paradigmas) · [14.5 lanzar ranks con SLURM](#145-ejemplo-mpi) · [↑ Índice](#índice)

**Esquema visual — Un ejecutable, varios procesos, memorias independientes.**

```text
mpirun -np 3 ./main
          │
   ┌──────┼──────┐
Rank 0   Rank 1  Rank 2     ← mismo binario, distinto rank
[A0]     [A1]    [A2]       ← buffers independientes
   └──── mensajes ────┘
MPI_COMM_WORLD = {0, 1, 2}
```


MPI es una interfaz estandarizada para comunicación entre procesos. Cada proceso ejecuta su código y opera sobre su memoria privada; una dirección de memoria de un proceso no sirve para acceder a la memoria de otro. Los procesos cooperan mediante mensajes. El modelo no requiere que cada proceso esté en un nodo distinto: también funciona dentro de un único nodo.

El patrón más habitual en las prácticas es SPMD. Se ejecuta el mismo binario varias veces y se distribuye el dominio según el identificador de cada proceso (*rank*). El rank es relativo a un *communicator*, que define el grupo y contexto de comunicación. `MPI_COMM_WORLD` incluye los procesos iniciales.

```c
#include <mpi.h>
#include <stdio.h>
int main(int argc, char **argv) {
    int rank, size;
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    printf("Rank %d of %d\n", rank, size);
    MPI_Finalize();
    return 0;
}
```

Compilación y ejecución: `mpicc -O2 main.c -o main -lm`, `mpirun -np 4 ./main`. MPI no crea automáticamente cuatro copias de una función dentro de un proceso: el launcher inicia cuatro procesos. Todos deben inicializar/finalizar el entorno MPI.

### 7.2. Estructura de un mensaje

> **Conecta con:** [2.3 direcciones y buffers](#23-punteros-y-paso-de-parámetros) · [2.4 arrays contiguos](#24-arrays-matrices-y-strings) · [7.1 rank y communicator](#71-message-passing-interface) · [7.3 Send/Recv](#73-comunicación-punto-a-punto-bloqueante) · [↑ Índice](#índice)

**Esquema visual — Qué tiene que coincidir entre envío y recepción.**

```text
Rank 0                                      Rank 1
Send(buffer, 3, INT, 1, 42, COMM) ────────→ Recv(buf, 3, INT, 0, 42, COMM)
             │  │   │   │   │                           │   │   │
          count tipo dest tag grupo                    src tag grupo
Datos: [10,20,30]                           Datos recibidos: [10,20,30]
El buffer receptor tiene capacidad para los 3 elementos.
```


Un mensaje tiene un **envelope** (origen, destino, [comunicador](#71-message-passing-interface), tag) y un **body** (buffer, tipo MPI y número de elementos). El tag permite distinguir clases de mensajes. Los tipos MPI describen el contenido del buffer: `MPI_INT`, `MPI_FLOAT`, `MPI_DOUBLE`, `MPI_CHAR`, etc. Count es número de elementos, no número de bytes salvo que el tipo sea de un byte.

```text
P0: buffer [1,2,3]  -- communicator, tag, 3 MPI_INT -->  P1: buffer [1,2,3]
```

Un receive debe poder alojar el contenido y coincidir con el origen, tag y contexto del envío. `MPI_ANY_SOURCE`, `MPI_ANY_TAG` permiten aceptar diferentes orígenes/tags. El estado (`MPI_Status`) contiene el origen y tag efectivos; `MPI_Get_count` recupera el número de elementos recibidos. `MPI_STATUS_IGNORE` permite ignorar el estado.

### 7.3. Comunicación punto a punto bloqueante

> **Conecta con:** [7.2 envelope, count y tag](#72-estructura-de-un-mensaje) · [4.2 latencia y ancho de banda](#42-granularidad-balance-y-comunicación) · [7.4 deadlock](#74-deadlock) · [7.5 non-blocking](#75-comunicación-no-bloqueante) · [↑ Índice](#índice)

**Esquema visual — Bloqueante significa que el buffer puede reutilizarse tras completar la llamada.**

```text
Tiempo →
P0    [ MPI_Send ] ── continúa ── ...
              \       (puede haber buffering)
               \____________________
P1    ...          [ MPI_Recv      ] ── usa datos
                                      ↑ recepción terminada
Send puede retornar antes que Recv; no equivale a una barrera.
```


```c
MPI_Send(buf, count, datatype, dest, tag, comm);
MPI_Recv(buf, count, datatype, source, tag, comm, &status);
```

`MPI_Send` envía desde un buffer local y no retorna hasta que puede reutilizarse dicho buffer con seguridad. No significa necesariamente que el receptor ya haya terminado de recibir: MPI puede usar buffers internos. `MPI_Recv` bloquea hasta que se completa la recepción y los datos están disponibles. El count de receive indica capacidad máxima; puede ser mayor que el número efectivamente enviado.

```c
if (rank == 0) {
    int x = 5;
    MPI_Send(&x, 1, MPI_INT, 1, 0, MPI_COMM_WORLD);
} else if (rank == 1) {
    int x;
    MPI_Recv(&x, 1, MPI_INT, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
}
```

### 7.4. Deadlock

> **Conecta con:** [7.3 semántica bloqueante](#73-comunicación-punto-a-punto-bloqueante) · [7.2 emparejar mensajes](#72-estructura-de-un-mensaje) · [7.5 solución no bloqueante](#75-comunicación-no-bloqueante) · [7.7 intercambiar halos](#77-descomposición-de-dominio-y-halos) · [↑ Índice](#índice)

**Esquema visual — Espera circular y solución con operaciones complementarias.**

```text
MAL: posible deadlock                BIEN: un rank recibe primero
P0 Send a P1 ── espera ─┐             P0 Send ─────→ P1 Recv
P1 Send a P0 ── espera ─┘             P0 Recv ←───── P1 Send
   nunca llegan a Recv

Otra opción: P0 Sendrecv ↔ P1 Sendrecv (peers y tags compatibles).
```


Se produce cuando los procesos quedan bloqueados esperando operaciones cuya ejecución depende mutuamente de ellos. El ejemplo de las slides: ambos ranks intentan enviar bloqueantemente al otro antes de recibir. Puede funcionar con mensajes pequeños gracias al buffering, pero no es una solución segura. Otros errores son tags o comunicadores incompatibles, ausencia de un participante o colectivas invocadas en distinto orden.

Tres soluciones habituales: ordenar envío/recepción de manera complementaria (uno recibe primero), usar operaciones no bloqueantes o `MPI_Sendrecv`.

```c
MPI_Sendrecv(sendbuf, n, MPI_FLOAT, dest, sendtag,
             recvbuf, n, MPI_FLOAT, source, recvtag,
             MPI_COMM_WORLD, MPI_STATUS_IGNORE);
```

La llamada combina envío y recepción en una operación, evitando tener que ordenar manualmente dos llamadas bloqueantes. Los buffers deben ser adecuados y no solaparse en esta variante. No garantiza por sí sola que cualquier combinación errónea de peers y tags sea correcta. `MPI_PROC_NULL` permite representar vecinos inexistentes (por ejemplo, en los extremos de una malla).

### 7.5. Comunicación no bloqueante

> **Conecta con:** [7.3 qué significa bloqueante](#73-comunicación-punto-a-punto-bloqueante) · [7.4 deadlock](#74-deadlock) · [4.2 solapamiento y latencia](#42-granularidad-balance-y-comunicación) · [7.7 cálculo interior independiente](#77-descomposición-de-dominio-y-halos) · [↑ Índice](#índice)

**Esquema visual — Solapar cálculo independiente y comunicación.**

```text
Bloqueante:    [ comunicación ][ cálculo interior ][ borde ]
No bloqueante: Irecv/Isend ────────────────┐
                [ cálculo interior ]      │ comunicación en curso*
                                      Waitall → [ borde ]
* Solapamiento posible, no garantizado: depende del progreso MPI.
No modificar los buffers en tránsito antes de completar.
```


Se divide el intercambio en tres fases:

1. Iniciar una comunicación (`MPI_Isend`, `MPI_Irecv`), que devuelve un `MPI_Request`.
2. Ejecutar trabajo independiente de los buffers en tránsito.
3. Confirmar la finalización con `MPI_Wait` o `MPI_Test` antes de reutilizar datos.

```c
MPI_Request req[2];
MPI_Irecv(recvbuf,n,MPI_FLOAT,neighbor,0,MPI_COMM_WORLD,&req[0]);
MPI_Isend(sendbuf,n,MPI_FLOAT,neighbor,0,MPI_COMM_WORLD,&req[1]);
/* cálculo local que no accede a los buffers en tránsito */
MPI_Waitall(2,req,MPI_STATUSES_IGNORE);
```

No se debe modificar el send buffer ni acceder al receive buffer hasta la finalización correspondiente. `MPI_Wait` bloquea; `MPI_Test` retorna un flag y permite seguir trabajando. `MPI_Waitany/Testany` comprueban una solicitud; `Waitall/Testall`, todas; `Waitsome/Testsome`, las que se hayan completado. Se pueden emparejar sends bloqueantes con receives no bloqueantes y viceversa. Los modos standard, synchronous y buffered se distinguen de la propiedad bloqueante/no bloqueante.

El objetivo de las operaciones no bloqueantes no es que las transferencias sean gratuitas, sino ocultar su [latencia](#42-granularidad-balance-y-comunicación) mediante trabajo independiente. Si no hay trabajo independiente, el beneficio puede ser pequeño y aumenta la complejidad de depuración.

### 7.6. Comunicaciones colectivas

> **Conecta con:** [7.1 comunicador y rank](#71-message-passing-interface) · [4.4 reducción global](#44-reducción-y-prefijos-paralelos) · [7.2 count y datatype](#72-estructura-de-un-mensaje) · [13.3 criterio de parada común](#133-jacobi-error-y-dependencias) · [↑ Índice](#índice)

**Esquema visual — Allgather y Alltoall: no confundir sus resultados.**

```text
Antes:         P0:[A]      P1:[B]      P2:[C]
Allgather:     P0:[ABC]    P1:[ABC]    P2:[ABC]

Alltoall:      P0:[a0 a1 a2] P1:[b0 b1 b2] P2:[c0 c1 c2]
                    ↓ distribución por destinatario ↓
               P0:[a0 b0 c0] P1:[a1 b1 c1] P2:[a2 b2 c2]

Reduce(MAX):      [2] [7] [3] → root [7]
Allreduce(MAX):   [2] [7] [3] → todos [7] [7] [7]
```


Todos los miembros del [comunicador](#71-message-passing-interface) participan, en un orden compatible, incluso aquellos sin datos locales de interés. No debe confundirse una colectiva con una barrera: la finalización local de una colectiva no implica que todos hayan terminado.

| Operación | Resultado | Root |
|---|---|---|
| `MPI_Barrier` | todos esperan a que lleguen los demás | no |
| `MPI_Bcast` | todos reciben los mismos datos | sí |
| `MPI_Scatter` | cada rank recibe su bloque de datos del root | sí |
| `MPI_Gather` | root recibe los bloques en orden de rank | sí |
| `MPI_Allgather` | todos reciben todos los bloques | no |
| `MPI_Alltoall` | cada rank intercambia bloques distintos con todos | no |
| `MPI_Reduce` | el root obtiene la combinación de valores | sí |
| `MPI_Allreduce` | todos obtienen la combinación global | no |

```text
Broadcast             Scatter             Gather
[A B C]              [A B C]              [A B C]
  / | \               / | \               / | \
ABC ABC ABC           A  B  C             A  B  C

Reduce                       Allreduce
        suma = 6            6       6       6
       /   |   \             \      |      /
      1    2    3              1    2    3
```

`MPI_Bcast(buffer,count,datatype,root,comm)` usa la misma definición de root, count y tipo compatible en todos. En Scatter/Gather los counts indican el tamaño por proceso, no el tamaño total. Los argumentos exclusivos del root no necesitan datos significativos en otros ranks.

```c
MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);
MPI_Scatter(A, local_n, MPI_FLOAT, localA, local_n, MPI_FLOAT,
            0, MPI_COMM_WORLD);
MPI_Gather(localA, local_n, MPI_FLOAT, A, local_n, MPI_FLOAT,
           0, MPI_COMM_WORLD);
```

Para bloques no uniformes existen variantes `MPI_Scatterv`/`MPI_Gatherv` con counts y desplazamientos por rank; las guías de prácticas abordan distribuciones de tamaño desigual. Los desplazamientos de estas llamadas se expresan en unidades del tipo correspondiente.

[Reducción](#44-reducción-y-prefijos-paralelos):

```c
MPI_Reduce(&local, &global, 1, MPI_FLOAT, MPI_SUM, 0, MPI_COMM_WORLD);
MPI_Allreduce(&local_error, &error, 1, MPI_FLOAT, MPI_MAX, MPI_COMM_WORLD);
```

Los operadores MPI (`MPI_SUM`, `MPI_PROD`, `MPI_MAX`, `MPI_MIN`, etc.) combinan contribuciones de todos los ranks. El operador de reducción debe cumplir las condiciones algebraicas requeridas; al sumar flotantes puede cambiar el redondeo por el orden de evaluación. `MPI_Allreduce` es esencial si todos los procesos necesitan evaluar la misma condición de convergencia.

### 7.7. Descomposición de dominio y halos

> **Conecta con:** [4.1 descomposición de dominio](#41-metodología-de-foster-pcam) · [2.4 row-major e índices](#24-arrays-matrices-y-strings) · [7.4 Sendrecv y PROC_NULL](#74-deadlock) · [7.5 non-blocking](#75-comunicación-no-bloqueante) · [7.6 Allreduce y Scatterv](#76-comunicaciones-colectivas) · [13.2 stencil de Laplace](#132-ecuación-de-laplace-bidimensional) · [↑ Índice](#índice)

**Esquema visual — Ejemplo de 8 filas interiores repartidas entre 3 ranks.**

```text
N=8, p=3 → q=2, r=2
Global:      1 2 3 | 4 5 6 | 7 8
Dueño:       P0    | P1    | P2

P0: [borde] [1 2 3] [halo 4]
                    ↑↓ intercambio 3 ↔ 4
P1: [halo 3] [4 5 6] [halo 7]
                     ↑↓ intercambio 6 ↔ 7
P2: [halo 6] [7 8] [borde]

P1 recibe copias de filas 3 y 7; sólo actualiza sus filas 4,5,6.
Al siguiente paso debe renovar halos del nuevo estado.
```


En una malla repartida por filas, cada rank almacena sus filas reales y, si el stencil necesita datos de los vecinos, dos filas adicionales llamadas halos o *ghost rows*. Las filas de frontera global no se actualizan cuando las condiciones son fijas.

```text
Rank 0                   Rank 1                  Rank 2
frontera superior        halo desde rank 0       halo desde rank 1
fila real 0              fila real 0             fila real 0
...                      ...                     ...
última fila real         última fila real        última fila real
halo desde rank 1        halo desde rank 2       frontera inferior
```

Si hay $N$ filas interiores y $p$ procesos, una distribución equilibrada es

$$q=\lfloor N/p\rfloor,\quad r=N\bmod p,$$
$$n_k=q+\mathbf{1}_{k<r},\qquad s_k=kq+\min(k,r).$$

$s_k$ es el desplazamiento respecto al comienzo del dominio interior. Hay que transformar adecuadamente índices locales a globales, y tratar el caso de ranks sin filas o restringir el número de procesos. Para una matriz contigua, una fila de longitud $m$ se envía con count $m$ de su tipo MPI. Con distribución en bloques 2D también pueden ser necesarios intercambios de columnas; éstos no son contiguos en almacenamiento [row-major](#24-arrays-matrices-y-strings).

En cada paso de Jacobi se intercambian los halos del estado anterior, se calculan los nuevos valores locales, se reduce el error y se intercambian buffers. Con non-blocking se puede calcular primero la región local que no depende de halos y, tras `Waitall`, las filas adyacentes a vecinos.

### 7.8. Timers y rendimiento MPI

> **Conecta con:** [3.2 speedup y eficiencia](#32-speedup-y-eficiencia) · [3.4 scaling](#34-escalabilidad) · [4.2 balance y comunicación](#42-granularidad-balance-y-comunicación) · [7.6 Reduce con MPI_MAX](#76-comunicaciones-colectivas) · [8.3 trazas de espera](#83-profiling-vs-tracing) · [↑ Índice](#índice)

**Esquema visual — El máximo de tiempos, no el promedio, determina la duración de la fase.**

```text
Inicio coordinado                       Fin de la fase global
P0 │██████████████  14 ms               │
P1 │████████████████████  20 ms          │
P2 │████████████  12 ms                  │
   └────────────────────────────────────┘
MPI_Reduce(MAX) → 20 ms; media = 15.33 ms (otra estadística).
```


`MPI_Wtime()` retorna tiempo en segundos; medir la diferencia de lecturas. Una barrera antes del intervalo permite coordinar el inicio. Para medir el tiempo de una fase paralela interesa el máximo de los tiempos por rank, no la suma ni sólo el promedio, porque el resultado global depende del último en terminar.

```c
MPI_Barrier(MPI_COMM_WORLD);
double t0=MPI_Wtime();
/* trabajo */
double local_t=MPI_Wtime()-t0, max_t;
MPI_Reduce(&local_t,&max_t,1,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
```

Aumentar ranks disminuye las filas de cálculo por rank, pero no elimina los [halos](#77-descomposición-de-dominio-y-halos), sincronizaciones ni [reducciones](#44-reducción-y-prefijos-paralelos) globales. La proporción comunicación/cálculo puede crecer considerablemente en strong scaling. El mapping de ranks en cores y nodos y la topología de la red influyen en la [latencia](#42-granularidad-balance-y-comunicación) y ancho de banda efectivos.

---

## 8. Análisis de rendimiento

[↑ Índice](#índice) · [8.1 Ciclo de optimización](#81-ciclo-de-optimización) · [8.2 Eventos y técnicas de medida](#82-eventos-y-técnicas-de-medida) · [8.3 Profiling vs tracing](#83-profiling-vs-tracing) · [8.4 Contadores hardware, PAPI y perf](#84-contadores-hardware-papi-y-perf) · [8.5 TAU — Tuning and Analysis Utilities](#85-tau--tuning-and-analysis-utilities) · [8.6 Herramientas de visualización, análisis y autotuning](#86-herramientas-de-visualización-análisis-y-autotuning)


*Fuentes: `06tools/Tools.pdf`, pp. 2–44; `06tools/TAU_in_Lab-25_26.pdf`, pp. 1–4.*

### 8.1. Ciclo de optimización

> **Conecta con:** [3.5 medidas comparables](#35-medición-experimental) · [4.2 cuellos de botella](#42-granularidad-balance-y-comunicación) · [8.3 profiling y tracing](#83-profiling-vs-tracing) · [12.1 Roofline GPU](#121-modelo-roofline) · [↑ Índice](#índice)


```text
Aplicación → ejecución y medición → datos de rendimiento
    ↑                                      ↓
  tuning ← identificar la causa ← análisis de problemas
```

No basta con detectar que un programa es lento: interesa saber dónde pierde tiempo y por qué (cálculo, memoria, comunicación, desequilibrio, sincronización). Tras modificar el código o configuración, repetir las medidas y verificar resultados. Los objetivos incluyen menor tiempo, mayor throughput y mejor utilización de los recursos invertidos.

### 8.2. Eventos y técnicas de medida

> **Conecta con:** [2.6 localidad](#26-optimización-secuencial-y-localidad) · [3.1 tiempo de ejecución](#31-de-qué-depende-el-rendimiento) · [8.4 contadores hardware](#84-contadores-hardware-papi-y-perf) · [↑ Índice](#índice)

**Esquema visual — Sampling e instrumentación observan el mismo programa de forma diferente.**

```text
Tiempo →    [ función A ][ B ][    función C    ]
Sampling        ↑     ↑        ↑       ↑       ↑    muestras periódicas
Instrument. ↑ entrada A ↑salida ↑ ... ↑salida C     eventos explícitos
Una función muy corta puede quedar entre dos muestras.
```


Un evento se caracteriza por tipo, instante y recurso donde ocurre. Ejemplos: fallo de caché, acceso a memoria, inicio de comunicación, entrada/salida de función. Los eventos pueden medirse mediante contadores hardware o instrumentación.

**Sampling:** toma muestras periódicas del estado de ejecución (program counter, contadores, etc.), atribuyendo estadísticamente el coste a regiones de código. Suele tener poco overhead, pero puede perder eventos cortos.

**Instrumentation:** introduce sondas para registrar eventos o valores de contadores al entrar/salir de funciones, bucles u otras regiones. Puede ser manual, mediante transformación del código fuente, compilador o interposición dinámica de bibliotecas. Permite asociar costes al código, pero puede requerir recompilación, afectar el tiempo observado y generar mucho volumen de datos.

### 8.3. Profiling vs tracing

> **Conecta con:** [3.5 wall-clock](#35-medición-experimental) · [4.2 tiempo ocioso](#42-granularidad-balance-y-comunicación) · [7.5 solapar comunicación](#75-comunicación-no-bloqueante) · [8.5 TAU y Jumpshot](#85-tau--tuning-and-analysis-utilities) · [↑ Índice](#índice)

**Esquema visual — Un perfil agrega; una traza conserva el orden.**

```text
Traza (tiempo →)
P0   [cálculo][ espera MPI ][cálculo]
P1   [ cálculo largo      ][mensaje][cálculo]
                 └── P0 espera a P1 ──┘

Perfil (totales):
P0    cálculo = X ms; MPI = Y ms
P1    cálculo = Z ms; MPI = W ms
La traza permite relacionar la espera de P0 con la actividad de P1.
```


| | Profiling | Tracing |
|---|---|---|
| Pregunta | ¿Cuánto tiempo/cuantos eventos en cada región? | ¿Cuándo, dónde y en qué orden ocurrieron? |
| Datos | agregados: contadores, totales, frecuencia | secuencia temporal de eventos |
| Ventaja | menor volumen, identifica regiones costosas | muestra esperas, comunicaciones y desequilibrios temporales |
| Limitación | pierde el orden temporal | mayor almacenamiento y posible overhead |

Un perfil puede señalar que MPI consume 40% del tiempo, pero no explicar si un rank estaba esperando por desequilibrio de carga. Una traza permite relacionar ese intervalo con los demás ranks. Se puede combinar ambos enfoques.

El **[wall-clock](#35-medición-experimental) time** es tiempo real transcurrido. El **CPU time** suma tiempo de ejecución de CPU y puede superar el tiempo real en una aplicación multithread; no incluye del mismo modo las esperas. Para aceleración se usa wall-clock.

### 8.4. Contadores hardware, PAPI y perf

> **Conecta con:** [2.6 localidad de datos](#26-optimización-secuencial-y-localidad) · [1.2 recursos físicos](#12-recursos-físicos-y-unidades-de-ejecución) · [8.2 eventos](#82-eventos-y-técnicas-de-medida) · [12.1 intensidad aritmética](#121-modelo-roofline) · [↑ Índice](#índice)

**Esquema visual — Contadores y jerarquía de memoria CPU.**

```text
Core → consulta L1 → hit → dato
              └── miss → L2 → ... → RAM

Contadores hardware: ciclos, instrucciones, cache misses, ...
                          ↓
                   PAPI / perf stat
                          ↓
                 IPC, eventos, tasas
```


PAPI (*Performance API*) proporciona una interfaz para acceder a contadores de rendimiento de procesadores. Permite obtener instrucciones, ciclos, fallos de caché (L1/L2), operaciones de coma flotante, etc. Los eventos disponibles dependen del hardware. Las slides presentan funciones como `PAPI_num_counters`, `PAPI_start_counters`, `PAPI_read_counters`, `PAPI_accum_counters`, `PAPI_stop_counters`, `PAPI_flops`, `PAPI_flips`, `PAPI_ipc` (nombres de las interfaces descritas en el material, dependientes de versión).

Conceptos derivados:

$$IPC=\frac{\text{instrucciones}}{\text{ciclos}},\qquad \text{FLOP/s}=\frac{\text{operaciones de coma flotante}}{T}.$$

Una instrucción de coma flotante no equivale necesariamente a una sola operación (vectorización/FMA). Los fallos de caché pueden indicar mala [localidad](#26-optimización-secuencial-y-localidad), aunque requieren interpretación con otros contadores.

En Linux, `perf stat ./programa` da estadísticas como ciclos, instrucciones, branch misses y cache misses según disponibilidad; `perf record`/`perf report` permiten muestreo y análisis de puntos calientes. No confundir número de fallos con porcentaje sin conocer el denominador.

### 8.5. TAU — Tuning and Analysis Utilities

> **Conecta con:** [8.2 instrumentación](#82-eventos-y-técnicas-de-medida) · [8.3 perfil frente a traza](#83-profiling-vs-tracing) · [7.8 medir MPI](#78-timers-y-rendimiento-mpi) · [14.5 ejecución en clúster](#145-ejemplo-mpi) · [↑ Índice](#índice)

**Esquema visual — Flujo de artefactos de TAU.**

```text
Código → instrumentación (wrapper o tau_exec) → ejecución
                                                    │
                      ┌─────────────────────────────┴────────────┐
                    profile.*                             trazas por rank
                       │                                        │
                pprof / ParaProf                       tau_treemerge.pl
                                                                │
                                                         tau2slog2
                                                                │
                                                            Jumpshot
```


TAU es un toolkit de [instrumentación](#82-eventos-y-técnicas-de-medida), medición y análisis para aplicaciones paralelas. Soporta perfiles y [trazas](#83-profiling-vs-tracing) y puede instrumentar C, C++, Fortran y otros lenguajes. Puede instalarse con soporte MPI, OpenMP, PAPI, CUDA, etc. PDT permite instrumentar rutinas, bucles, fases y otras regiones. Hay dos estrategias descritas:

- Instrumentación del compilador/código mediante wrappers `tau_cc.sh`, `tau_cxx.sh`, `tau_f90.sh` y un `TAU_MAKEFILE` apropiado.
- Instrumentación dinámica mediante `tau_exec` e interposición de bibliotecas para interceptar llamadas, como MPI.

El material del laboratorio ofrece este procedimiento para MPI (versiones/rutas tal como están en el PDF, no verificadas en un clúster activo):

```bash
module load openmpi/4.1.1
module load tau/2.32.1
export TAU_MAKEFILE=/soft/tau-2.32.1/x86_64/lib/Makefile.tau-mpi
export TAU_OPTIONS=-optCompInst
export TAU_PROFILE=1
export TAU_TRACE=1

tau_cc.sh laplace_mpi.c -o laplace_mpi_tau -lm -lstdc++
mpirun -np 48 tau_exec -T mpi ./laplace_mpi_tau 1200 1200 100

pprof -s
tau_treemerge.pl
tau2slog2 tau.trc tau.edf -o tau.slog2
```

`pprof` da información textual agregada; ParaProf visualiza perfiles; Jumpshot visualiza trazas SLOG2. En la traza, cada línea temporal corresponde a un proceso/thread y se observan las regiones de ejecución y relaciones entre mensajes. Puede copiarse el `.slog2` a la máquina local para abrirlo con Jumpshot (Java) si no se dispone de entorno gráfico remoto.

### 8.6. Herramientas de visualización, análisis y autotuning

> **Conecta con:** [8.3 trazas](#83-profiling-vs-tracing) · [8.5 TAU](#85-tau--tuning-and-analysis-utilities) · [4.2 balance de carga](#42-granularidad-balance-y-comunicación) · [8.1 ciclo de optimización](#81-ciclo-de-optimización) · [↑ Índice](#índice)

**Esquema visual — Análisis postmortem frente a análisis online.**

```text
Postmortem: [ ejecución completa ] → archivo → análisis → ajuste
Online:     [ ejecución ────────── ]
                  ↓        ↑
                medida → análisis/ajuste
Autotuning: probar configuraciones → medir → seleccionar → validar.
```


| Herramienta | Función destacada en las slides |
|---|---|
| Vampir | visualización y análisis de trazas paralelas |
| Paraver (BSC) | visualización potente basada en trazas |
| Scalasca | análisis postmortem de cuellos de botella de comunicación/sincronización en MPI/OpenMP |
| Dimemas (BSC) | simular configuraciones alternativas de una plataforma MPI a partir de una ejecución; trazas para Paraver/Vampir |
| Periscope | análisis automático durante ejecución, agentes distribuidos jerárquicamente, medición y evaluación on the fly |
| PTF (Periscope Tuning Framework) | autotuning online, evaluación de configuraciones y recomendaciones sobre código/entorno |

La visualización clásica obliga a relacionar gráficas de bajo nivel con causas y código fuente. El análisis automático busca patrones de ineficiencia y recomienda dónde investigar. El análisis postmortem requiere que la aplicación termine y puede necesitar repetir [instrumentación](#82-eventos-y-técnicas-de-medida) y ejecución. El online analiza mientras se ejecuta. Autotuning explora alternativas de código o parámetros para recomendar ajustes. En todos los casos hay que comprobar corrección y rendimiento de la versión final.

---

## 9. Arquitectura GPU

[↑ Índice](#índice) · [9.1 CPU vs GPU](#91-cpu-vs-gpu) · [9.2 Host y device](#92-host-y-device) · [9.3 Thread, warp, block y grid](#93-thread-warp-block-y-grid) · [9.4 Jerarquía de memoria de GPU](#94-jerarquía-de-memoria-de-gpu)

*Fuentes: `07gpu/GPU-OpenACC.pdf`, pp. 4–5, 14–36, 40, 54–59; `07gpu/CUDA.pdf`, pp. 2–19. Las formalizaciones y ejemplos numéricos son elaboraciones didácticas.*

### 9.1. CPU vs GPU

> **Conecta con:** [1.2 core, thread, registro y caché](#12-recursos-físicos-y-unidades-de-ejecución) · [3.1 rendimiento](#31-de-qué-depende-el-rendimiento) · [4.2 latencia y ancho de banda](#42-granularidad-balance-y-comunicación) · [5.1 dependencias](#51-dependencias-dentro-y-entre-iteraciones) · [↑ Índice](#índice)

**Definiciones.**

- **CPU** (*Central Processing Unit*): procesador de propósito general.
- **GPU** (*Graphics Processing Unit*): procesador diseñado para realizar gran cantidad de operaciones en paralelo.
- **Unidad de control (U):** hardware que organiza la ejecución de instrucciones.
- **Unidad de cálculo (C):** hardware que realiza operaciones aritméticas o lógicas.
- **Caché (L1, L2, L3):** memoria rápida que almacena automáticamente copias de datos o instrucciones de otros niveles de memoria (véase [1.2](#12-recursos-físicos-y-unidades-de-ejecución)).
- **DRAM** (*Dynamic Random Access Memory*): tecnología de memoria de gran capacidad que requiere refresco periódico. Se utiliza en la memoria principal de la CPU (RAM) y en la memoria de una GPU discreta (VRAM).

```text
             CPU                                  GPU
  ┌──────────────────────────┐     ┌─────────────────────────────────┐
  │ Core 0       Core 1      │     │ U │ C C C C C C C C C C C C C │
  │ ┌────┬────┐  ┌────┬────┐ │     │ L1│ C C C C C C C C C C C C C │
  │ │ U  │ C  │  │ U  │ C  │ │     ├───┼─────────────────────────────┤
  │ ├────┴────┤  ├────┴────┤ │     │ U │ C C C C C C C C C C C C C │
  │ │   L1    │  │   L1    │ │     │ L1│ C C C C C C C C C C C C C │
  │ └─────────┘  └─────────┘ │     ├───┼─────────────────────────────┤
  │ Core 2       Core 3      │     │ U │ C C C C C C C C C C C C C │
  │ ┌────┬────┐  ┌────┬────┐ │     │ L1│ C C C C C C C C C C C C C │
  │ │ U  │ C  │  │ U  │ C  │ │     ├───┼─────────────────────────────┤
  │ ├────┴────┤  ├────┴────┤ │     │ U │ C C C C C C C C C C C C C │
  │ │   L1    │  │   L1    │ │     │ L1│ C C C C C C C C C C C C C │
  │ └─────────┘  └─────────┘ │     ├───┴─────────────────────────────┤
  │       Cachés L2          │     │             Caché L2            │
  │       Caché L3           │     └────────────────┬────────────────┘
  └─────────────┬────────────┘                      ↕
                ↕                    ┌──────────────────────────────┐
  ┌──────────────────────────┐       │       DRAM GPU (VRAM)        │
  │      DRAM CPU (RAM)      │       └──────────────────────────────┘
  └──────────────────────────┘
```

Esquema cualitativo: no representa cantidades, áreas ni una arquitectura comercial concreta. La CPU dedica una mayor proporción de recursos a control y cachés; la GPU, a cálculo paralelo.

**Definiciones — Métricas.** Sean $t_0$ y $t_1$ los instantes de inicio y finalización de una operación; $N$ el número de operaciones completadas en un intervalo de duración $T>0$ y $D$ la cantidad de bytes transferidos en un tiempo $T_{\rm transf}>0$.

| Magnitud | Definición | Unidad |
|---|---|---|
| Latencia $L$ | $L=t_1-t_0$ | s |
| Throughput $Q$ | $Q=N/T$ | operaciones/s |
| Ancho de banda efectivo $B$ | $B=D/T_{\rm transf}$ | bytes/s |

El ancho de banda máximo es la capacidad límite de transferencia del sistema. Para una transferencia de $D$ bytes, un modelo aproximado del coste es $T_{\rm transf}\approx\alpha+D/B$, donde $\alpha$ es el coste fijo de inicio y $B$ la tasa de transferencia del modelo (véase [4.2](#42-granularidad-balance-y-comunicación)).

**Ejemplo:** ocho operaciones independientes; tiempos hipotéticos.

```text
CPU: 2 operaciones simultáneas, cada una tarda 1 ms
 t (ms)  0       1       2       3       4
         | A B   | C D   | E F   | G H   |

GPU: 8 operaciones simultáneas, cada una tarda 2 ms
 t (ms)  0               2
         | A B C D E F G H |
```

| | CPU | GPU |
|---|---:|---:|
| Latencia individual | 1 ms | 2 ms |
| Tiempo total | 4 ms | 2 ms |
| Throughput | 2 op/ms | 4 op/ms |

La GPU puede tener mayor throughput aunque la latencia individual sea mayor.

**Definición — Independencia de operaciones.** Sean $R_i$ y $W_i$ los conjuntos de direcciones de memoria leídas y escritas por la operación $i$. Una condición suficiente para ejecutar las operaciones en cualquier orden o simultáneamente (sin otros efectos compartidos) es que, para todo $i\ne j$,

$$W_i\cap R_j=\varnothing,\qquad W_i\cap W_j=\varnothing.$$

Los conjuntos de lectura sí pueden intersectarse. Véase [5.1 RAW, WAR y WAW](#51-dependencias-dentro-y-entre-iteraciones).

**Ejemplo:** $a,b\in\mathbb R^n$, $c_i=a_i+b_i$ para $i=0,\ldots,n-1$, con tres arrays distintos.

```text
 a:       [ 2 ][ 3 ][ 1 ][ 4 ]
            +    +    +    +
 b:       [ 5 ][ 1 ][ 6 ][ 2 ]
            ↓    ↓    ↓    ↓
 thread:   T0   T1   T2   T3
            ↓    ↓    ↓    ↓
 c:       [ 7 ][ 4 ][ 7 ][ 6 ]
```

Cada operación escribe una posición distinta de $c$. Contraejemplo: $a_i=a_{i-1}+1$ para $i\ge1$; la operación $i$ depende de la anterior. No se puede paralelizar directamente sin reformularla.

```text
Suma de vectores:  T0     T1     T2     T3    (independientes)
Recurrencia:       a0 ──→ a1 ──→ a2 ──→ a3    (dependientes)
```

**Criterio de aceleración:** en una ejecución sin solapamiento, la GPU compensa si

$$T_{\rm GPU,total}=T_{\rm H\to D}+T_{\rm cálculo}+T_{\rm D\to H}+T_{\rm overhead}<T_{\rm CPU}.$$

### 9.2. Host y device

> **Conecta con:** [1.2 core, thread y registros](#12-recursos-físicos-y-unidades-de-ejecución) · [1.3 computación heterogénea](#13-modelos-de-memoria) · [2.3 punteros](#23-punteros-y-paso-de-parámetros) · [10.1 primer programa OpenACC](#101-modelo-de-programación) · [10.3 gestión de datos](#103-gestión-de-datos) · [11.2 índices CUDA](#112-identificar-el-trabajo-de-cada-thread) · [11.3 reserva y copia](#113-reserva-y-transferencia-de-memoria) · [↑ Índice](#índice)

#### 9.2.1. Un programa, dos procesadores

- **Host:** CPU y su memoria principal (RAM).
- **Device:** GPU y su memoria propia (VRAM, en una GPU discreta).
- **Acelerador:** procesador adicional que se utiliza para ejecutar ciertos cálculos más eficientemente que en la CPU. Aquí, la GPU.
- **Computación heterogénea:** utilización de procesadores de distinta naturaleza en un mismo programa.

Un programa comienza ejecutando `main()` en la CPU. Podemos elegir una parte del cálculo y ordenar que se ejecute en la GPU. A esa operación de delegar el cálculo se la llama **offloading**.

```text
           PROGRAMA
              │
 HOST     main()                  DEVICE
 CPU      inicializar a, b        GPU
 RAM      reservar/copiar ─────→  VRAM: a, b, c
          ordenar cálculo ─────→  calcular c = a+b
          esperar y copiar ←────  resultado c
          printf(c)
```

#### 9.2.2. Qué significa reservar y copiar memoria

Sean `float a[4] = {2,3,1,4}` y `float c[4]` dos arrays declarados en `main()`. Inicialmente ambos están en la RAM de la CPU. Suponiendo `sizeof(float) = 4`, cada uno ocupa 16 bytes.

**Reservar:** conseguir un espacio de memoria de un tamaño determinado. Reservar no significa escribir valores iniciales. Es el mismo concepto que [malloc en C](#24-arrays-matrices-y-strings), aplicado aquí a la memoria de GPU.

**Copiar:** leer los bytes de una región de memoria y escribirlos en otra región. El original no desaparece.

```text
              RAM (CPU)                  VRAM (GPU)
              a = [2,3,1,4]              sin reserva
              c = [?,?,?,?]

  RESERVAR                               a_D = [?,?,?,?]  16 bytes
                                         c_D = [?,?,?,?]  16 bytes

  COPIAR      a = [2,3,1,4] ──────────→  a_D = [2,3,1,4]
              c = [?,?,?,?]              c_D = [?,?,?,?]

  CALCULAR                               c_D = 2*a_D
                                         c_D = [4,6,2,8]

  COPIAR      c = [4,6,2,8] ←──────────  c_D = [4,6,2,8]

  LIBERAR     a y c siguen en RAM        se devuelven las dos reservas
                                         a la memoria disponible de GPU
```

`?` significa valor no inicializado. Los nombres $a_H,a_D$ distinguen la copia de host y la de device; son dos regiones físicas distintas. Cambiar una no cambia automáticamente la otra. La reserva y la copia se explicitan mediante funciones en CUDA; OpenACC puede generarlas a partir de directivas.

#### 9.2.3. CUDA: qué son un kernel y un thread

Queremos sumar $a,b\in\mathbb R^4$: $c_i=a_i+b_i$ para $i\in\{0,1,2,3\}$.

En C secuencial escribiríamos:

```c
for (int i = 0; i < 4; i++) c[i] = a[i] + b[i];
```

En CUDA vamos a escribir una función que calcula **una sola componente**, sin `for`. CUDA amplía C++ con sintaxis específica de GPU. Guardamos el código en un archivo `.cu`, no en un `.c` ordinario.

```cuda
// Fragmento de suma.cu: fuera de main()
__global__ void sumar(const float *a, const float *b, float *c) {
    int i = threadIdx.x;
    float x = a[i];
    float y = b[i];
    c[i] = x + y;
}
```

**Kernel:** función que podemos lanzar para que varios threads de GPU ejecuten su código. `__global__` identifica esa función en CUDA. Definirla no ejecuta nada.

**Lanzamiento:** dentro de `main()`, que está ejecutándose en la CPU, escribimos la siguiente orden (los punteros `d_a`, `d_b`, `d_c` apuntan a reservas en la GPU):

```cuda
sumar<<<1, 4>>>(d_a, d_b, d_c);
```

`<<<1,4>>>` significa: lanzar 1 grupo de threads (*block*) con 4 threads. La GPU asigna a cada uno un índice distinto dentro del grupo: `threadIdx.x` vale 0, 1, 2 o 3 según quién ejecute la función.

**Thread GPU:** cada una de esas ejecuciones individuales del código del kernel. No son cuatro funciones escritas por nosotros: son cuatro ejecuciones de la misma función, cada una con sus propias variables privadas.

```text
       CPU: sumar<<<1,4>>>(d_a,d_b,d_c)
                           │
             ┌─────────────┼─────────────┐
             │             │             │
 GPU:       T0            T1            T2            T3
           i=0           i=1           i=2           i=3
           x=2           x=3           x=1           x=4
           y=5           y=1           y=6           y=2
             ↓             ↓             ↓             ↓
           c[0]=7        c[1]=4        c[2]=7        c[3]=6

 VRAM:    a = [2,3,1,4]     b = [5,1,6,2]
          c = [7,4,7,6]  ← los cuatro threads escriben aquí
```

| Concepto | Qué es en este ejemplo |
|---|---|
| Instrucciones | Leer `a[i]`, leer `b[i]`, sumar y escribir `c[i]` (el compilador las traduce a instrucciones de máquina). |
| Índice | Número de identificación dentro del block: `threadIdx.x`. Permite elegir la componente. |
| Estado del thread | Valores privados de `i`, `x`, `y` y su posición en el flujo de instrucciones. Por ejemplo, T1 tiene `i=1`, `x=3`, `y=1`. |
| Instancia de ejecución | T1 ejecutando las instrucciones anteriores con sus propios valores; T2 ejecuta el mismo código con otros valores. |

El código es común a todos los threads, pero `i`, `x`, `y` son privados de cada uno. El compilador puede guardarlos en registros, optimizarlos o eliminarlos. Los arrays de entrada y salida están en memoria accesible por los cuatro threads. No hay cuatro copias del vector ni cuatro procesos MPI. Tampoco estamos solicitando cuatro cores físicos dedicados.
#### 9.2.4. ¿Y si el vector tiene más de cuatro elementos?

Sean $n$ el número de elementos del vector, $G$ el número de blocks y $B$ el número de threads por block. El número total de threads lanzados es

$$p=G\cdot B.$$

**No es necesario que $p\geq n$.** Depende de cómo programemos el kernel. Podemos distinguir dos estrategias.

##### Estrategia A — Un elemento por thread

Cada thread calcula, como máximo, un elemento del vector.

Para $n=10$, podemos lanzar 3 blocks de 4 threads ($p=12$).

```cuda
__global__ void sumar(int n, const float *a,
                      const float *b, float *c) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if (i < n)
        c[i] = a[i] + b[i];
}

// Dentro de main():
sumar<<<3,4>>>(10, d_a, d_b, d_c);
```

| Variable CUDA | Significado | Valor para T2 del block 1 |
|---|---|---:|
| `blockIdx.x` | Índice del block | 1 |
| `blockDim.x` | Número de threads por block | 4 |
| `threadIdx.x` | Índice del thread dentro del block | 2 |
| `gridDim.x` | Número de blocks del grid | 3 |
| `i` | Índice global del thread | 6 |

El índice global se obtiene mediante

$$i=bB+t,$$

donde $b$ es el índice del block y $t$ el índice local del thread.

```text
                  sumar<<<3,4>>>(10,...)
                            │
       Block 0          Block 1          Block 2

local:  0  1  2  3      0  1  2  3      0  1  2  3
global: 0  1  2  3      4  5  6  7      8  9 10 11
        ↓  ↓  ↓  ↓      ↓  ↓  ↓  ↓      ↓  ↓  ×  ×
    c: [0][1][2][3]    [4][5][6][7]    [8][9]
```

Los threads de índices globales 10 y 11 no realizan ninguna suma, ya que `i < n` es falso.

En esta estrategia sí necesitamos que

$$p\geq n.$$

Para garantizarlo, dado $B$, podemos elegir

$$G=\left\lceil\frac{n}{B}\right\rceil.$$

Si lanzáramos únicamente cuatro threads con este kernel, sólo calcularíamos los primeros cuatro elementos.

##### Estrategia B — Varios elementos por thread (grid-stride loop)

También podemos lanzar menos threads que elementos y hacer que cada thread calcule varios elementos mediante un bucle `for`.

Por ejemplo, para $n=10$, lanzamos un único block de cuatro threads ($p=4$).

```cuda
__global__ void sumar(int n, const float *a,
                      const float *b, float *c) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    int p = gridDim.x * blockDim.x;

    for (int j = i; j < n; j += p)
        c[j] = a[j] + b[j];
}

// Dentro de main():
sumar<<<1,4>>>(10, d_a, d_b, d_c);
```

Cada thread comienza en su propio índice global y avanza de $p$ en $p$ posiciones.

```text
                         Iteraciones del for
                       1ª        2ª        3ª

Thread 0 (i=0) ────→ c[0] ───→ c[4] ───→ c[8]
Thread 1 (i=1) ────→ c[1] ───→ c[5] ───→ c[9]
Thread 2 (i=2) ────→ c[2] ───→ c[6]
Thread 3 (i=3) ────→ c[3] ───→ c[7]
```

Cada fila representa un thread que ejecuta secuencialmente su propio `for`. Las cuatro filas pueden ejecutarse en paralelo.

Formalmente, al thread de índice global $i$ le corresponde el conjunto de índices

$$I_i=\{i+kp:k\in\mathbb N_0,\ i+kp<n\}.$$

Estos conjuntos constituyen una partición de los índices del vector:

$$\bigcup_{i=0}^{p-1}I_i=\{0,\ldots,n-1\},$$

$$I_i\cap I_j=\varnothing\qquad\forall i\neq j.$$

Por tanto, todos los elementos se calculan exactamente una vez.

##### Comparación de las estrategias

| | Estrategia A | Estrategia B |
|---|---|---|
| Nombre | Un elemento por thread | Grid-stride loop |
| Elementos del vector | 10 | 10 |
| Blocks lanzados | 3 | 1 |
| Threads por block | 4 | 4 |
| Threads totales | 12 | 4 |
| Elementos calculados por thread | 0 o 1 | 2 o 3 |
| Bucle dentro del kernel | No | Sí |
| Requiere $p\geq n$ | Sí | No |

##### Relación con OpenMP y OpenACC

Consideremos el mismo cálculo en los tres modelos:

**OpenMP:**

```c
#pragma omp parallel for num_threads(4)
for (int i = 0; i < 10; i++)
    c[i] = a[i] + b[i];
```

**OpenACC:**

```c
#pragma acc parallel loop
for (int i = 0; i < 10; i++)
    c[i] = a[i] + b[i];
```

**CUDA:**

```cuda
sumar<<<1,4>>>(10, d_a, d_b, d_c);
```

En OpenMP y OpenACC, el compilador y el runtime se encargan del reparto de las iteraciones entre las unidades de ejecución. En CUDA, debemos programar explícitamente dicho reparto dentro del kernel.

**Importante:** tampoco debemos confundir el número de threads lanzados con el número de unidades físicas de cálculo de la GPU. Es posible lanzar más threads de los que el hardware puede ejecutar simultáneamente, como veremos en [9.3](#93-thread-warp-block-y-grid).

**Programa completo `suma.cu`**, ahora con el kernel general y $n=4$:

```cuda
#include <stdio.h>
#include <cuda_runtime.h>

__global__ void sumar(int n, const float *a, const float *b, float *c) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) c[i] = a[i] + b[i];
}

int main(void) {
    int n = 4;
    float a[4] = {2,3,1,4}, b[4] = {5,1,6,2}, c[4];
    float *d_a, *d_b, *d_c;
    size_t bytes = n * sizeof(float);

    // CPU: solicitar tres reservas en VRAM
    cudaMalloc((void**)&d_a, bytes);
    cudaMalloc((void**)&d_b, bytes);
    cudaMalloc((void**)&d_c, bytes);

    // CPU: copiar los valores de a y b desde RAM a VRAM
    cudaMemcpy(d_a, a, bytes, cudaMemcpyHostToDevice);
    cudaMemcpy(d_b, b, bytes, cudaMemcpyHostToDevice);

    // CPU: ordenar a la GPU que ejecute el kernel
    int B = 4, G = (n+B-1)/B;
    sumar<<<G,B>>>(n, d_a, d_b, d_c);

    // CPU: esperar al resultado mediante la copia de VRAM a RAM
    cudaMemcpy(c, d_c, bytes, cudaMemcpyDeviceToHost);
    for (int i=0; i<n; i++) printf("%g ", c[i]);
    printf("\n");

    cudaFree(d_a); cudaFree(d_b); cudaFree(d_c);
    return 0;
}
```

Desde Bash, en un ordenador con CUDA Toolkit, driver y GPU NVIDIA compatible:

```bash
nvcc suma.cu -o suma_cuda
./suma_cuda
```

Resultado esperado: `7 4 7 6`. El lanzamiento CUDA normalmente devuelve el control a la CPU antes de terminar el kernel; aquí la copia bloqueante del resultado espera lo necesario antes de `printf`. Por claridad se omiten comprobaciones de errores CUDA; se amplían los conceptos en [11.1](#111-modelo), [11.2](#112-identificar-el-trabajo-de-cada-thread) y [11.3](#113-reserva-y-transferencia-de-memoria).

#### 9.2.5. OpenACC: el mismo problema sin escribir el kernel

Guardamos este otro programa como `suma.c`. Es C ordinario con una directiva `#pragma acc`:

```c
#include <stdio.h>
int main(void) {
    int n = 4;
    float a[4] = {2,3,1,4}, b[4] = {5,1,6,2}, c[4];

    #pragma acc parallel loop copyin(a[0:n], b[0:n]) copyout(c[0:n])
    for (int i=0; i<n; i++) c[i] = a[i] + b[i];

    for (int i=0; i<n; i++) printf("%g ", c[i]);
    printf("\n");
    return 0;
}
```

En Bash, con NVIDIA HPC SDK y GPU compatible:

```bash
nvc -acc=gpu -Minfo=all suma.c -o suma_acc
./suma_acc
```

Resultado esperado: `7 4 7 6`. `nvc` es el compilador de C utilizado aquí. `-acc=gpu` activa OpenACC para GPU. Si no tenemos GPU NVIDIA, podemos practicar en CPU con GCC (véase [10.1](#101-modelo-de-programación)).

```text
 CUDA (.cu)                         OpenACC (.c)
 escribo __global__ sumar           escribo for + #pragma acc
 escribo sumar<<<G,B>>>(...)        el compilador genera código GPU
 escribo cudaMalloc/cudaMemcpy      el compilador/runtime gestiona copias
             │                                  │
             └────────── GPU: kernel ────────────┘
```

Al ejecutar `./suma_acc`, `main()` comienza en CPU. Al llegar al primer `for`, el código generado por el compilador envía el cálculo a GPU y reparte las iteraciones entre threads. Al terminar recupera `c` en RAM. El segundo `for`, sin directiva, imprime desde CPU. No es obligatorio que las cuatro iteraciones correspondan exactamente a cuatro threads. En [10.2](#102-compute-constructs-parallel-y-kernels) veremos cómo controlar el reparto.

#### 9.2.6. Dos bucles OpenACC: seguir el código línea por línea

Problema: calcular $c=a+b$ y después $c\leftarrow 2c$. La CPU sólo necesita el resultado final.

```c
#include <stdio.h>
int main(void) {
    int n = 4;
    float a[4] = {2,3,1,4}, b[4] = {5,1,6,2}, c[4]; // (1)

    #pragma acc data copyin(a[0:n], b[0:n]) copyout(c[0:n]) // (2)
    {                                                     // (3)
        #pragma acc parallel loop                         // (4)
        for (int i=0; i<n; i++) c[i] = a[i] + b[i];

        #pragma acc parallel loop                         // (5)
        for (int i=0; i<n; i++) c[i] *= 2.0f;
    }                                                     // (6)
    printf("%g %g %g %g\n", c[0], c[1], c[2], c[3]);       // (7)
    return 0;
}
```

Guardar como `dos_bucles.c`; compilar con `nvc -acc=gpu dos_bucles.c -o dos_bucles` y ejecutar `./dos_bucles` en el entorno GPU.

**(1) Declaraciones.** La CPU crea `a`, `b` y `c` en RAM. Todavía no ha reservado los arrays en VRAM.

**(2–3) Llegamos a la directiva `data` y a la llave `{`.** Una *región de datos* es el bloque de código comprendido entre esas llaves. Entrar significa que el flujo de ejecución de `main()` alcanza el comienzo de ese bloque; no significa que todo el programa se traslade a GPU.

- `a[0:n]` significa los $n$ elementos empezando en `a[0]`; para $n=4$, son `a[0]` a `a[3]`.
- `copyin(a[0:n],b[0:n])`: reservar 16 bytes para `a` y 16 para `b` en VRAM, y copiar los valores de RAM a VRAM.
- `copyout(c[0:n])`: reservar 16 bytes para `c` en VRAM **sin** copiar su contenido inicial desde RAM. Los valores se copiarán de VRAM a RAM al finalizar el bloque.

```text
  RAM (CPU)                              VRAM (GPU)
  a_H=[2,3,1,4] ──── 16 bytes ─────────→ a_D=[2,3,1,4]
  b_H=[5,1,6,2] ──── 16 bytes ─────────→ b_D=[5,1,6,2]
  c_H=[?,?,?,?]     no hay copia         c_D=[?,?,?,?] ← reserva 16 bytes
```

El código sigue escribiendo `a`, `b`, `c`, pero el código GPU utiliza las copias de GPU. La biblioteca de OpenACC mantiene esa asociación automáticamente. **`data` no ejecuta el cálculo:** prepara la memoria y establece cuándo se devolverán los resultados.

**(4) Primer `parallel loop`.** El host lanza un kernel que lee `a_D` y `b_D` y escribe `c_D`. Las cuatro iteraciones son independie

```text
  VRAM       i=0   i=1   i=2   i=3
  a_D          2     3     1     4
               +     +     +     +
  b_D          5     1     6     2
               ↓     ↓     ↓     ↓
  c_D          7     4     7     6

  RAM: c_H sigue [?,?,?,?] (no se ha copiado la salida).
```

La directiva contiene dos componentes:

- `parallel`: indica que el cálculo debe ejecutarse en una región paralela del dispositivo (GPU).
- `loop`: indica que las iteraciones del `for` deben distribuirse entre las unidades de ejecución de esa región.

El programador garantiza que las iteraciones pueden ejecutarse en paralelo. El compilador genera el kernel y, junto con el runtime de OpenACC, determina cómo distribuir las iteraciones.

**Caso A — Cuatro iteraciones y cuatro threads.**

Un posible reparto es:

```text
CPU
 │
 │ #pragma acc parallel loop
 ▼
GPU
 ├── Thread 0 → i=0 → c[0] = a[0] + b[0]
 ├── Thread 1 → i=1 → c[1] = a[1] + b[1]
 ├── Thread 2 → i=2 → c[2] = a[2] + b[2]
 └── Thread 3 → i=3 → c[3] = a[3] + b[3]
```

Cada thread calcula un elemento del vector.

**Caso B — Diez iteraciones y cuatro threads.**

Un posible reparto sería:

```text
                    Tiempo →
Thread 0       c[0] → c[4] → c[8]
Thread 1       c[1] → c[5] → c[9]
Thread 2       c[2] → c[6]
Thread 3       c[3] → c[7]
```

Cada thread ejecuta varias iteraciones secuencialmente, mientras que los distintos threads pueden trabajar en paralelo.

Este reparto es ilustrativo: OpenACC no garantiza exactamente esta distribución.

**Caso C — Más threads lanzados que recursos físicos disponibles.**

La GPU no necesita disponer de una unidad física de cálculo por cada thread lanzado. Puede ejecutar unos grupos de threads y, posteriormente, otros, reutilizando los recursos físicos.

Por tanto, debemos distinguir tres cantidades:

| Magnitud | Significado |
|---|---|
| $n$ | Número de iteraciones del `for`. |
| $p$ | Número de threads GPU lanzados. |
| $q$ | Número de unidades físicas de cálculo disponibles. |

No es necesario que estas tres cantidades sean iguales.

**Comparación con OpenMP y CUDA:**

```c
// OpenMP: reparto automático entre threads CPU
#pragma omp parallel for
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];

// OpenACC: reparto automático en el dispositivo
#pragma acc parallel loop
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];
```

En CUDA, en cambio, debemos programar explícitamente ese reparto mediante los índices de los threads y, si es necesario, un bucle interno al kernel (véase [9.2.4](#924-y-si-el-vector-tiene-más-de-cuatro-elementos)).

En OpenACC podemos influir sobre el número y la organización de las unidades de ejecución mediante las cláusulas `num_gangs`, `num_workers` y `vector_length`, que estudiaremos en [10.2](#102-compute-constructs-parallel-y-kernels).

Si no especificamos estas cláusulas, dejamos que la implementación elija la configuración.


**(5) Segundo `parallel loop`.** El primero ya terminó (no usamos `async`). Lanzamos otro kernel que utiliza el mismo `c_D`, sin volver a reservarlo ni copiarlo desde RAM. Multiplica cada componente por dos.

```text
  VRAM: c_D = [ 7,  4,  7,  6]
                ×2  ×2  ×2  ×2
                ↓   ↓   ↓   ↓
        c_D = [14,  8, 14, 12]
  RAM:  c_H = [ ?,  ?,  ?,  ?]
```

**(6) Llegamos a la llave `}`.** Salir de la región `data` significa que la CPU ha llegado al final del bloque. Aquí se ejecuta la parte pendiente de `copyout`: se leen los 16 bytes de `c_D` en VRAM y se escriben en `c_H` en RAM. Después se liberan las tres reservas de VRAM (en este ejemplo no existían reservas exteriores). `a` y `b` no necesitan copiarse de vuelta.

```text
  RAM                                     VRAM
  c_H = [14,8,14,12] ←── 16 bytes ─────── c_D = [14,8,14,12]
                                          X a_D, b_D, c_D liberados
```

**(7) `printf`.** Ahora la CPU lee `c_H` de RAM e imprime `14 8 14 12`.

En resumen, la región `data` evita que se copie el resultado intermedio a CPU para devolverlo inmediatamente a GPU:

```text
 SIN región data exterior (con copias por bucle):
 RAM → a,b → GPU: suma → c → RAM → c → GPU: ×2 → c → RAM

 CON región data exterior:
 RAM → a,b → GPU: suma ── c en VRAM ──→ GPU: ×2 → c → RAM
```

Con floats de 4 bytes y $n$ elementos, eliminamos $2\cdot4n=8n$ bytes de transferencias intermedias. Para $n=4$, son 32 bytes: el tráfico de arrays pasa de 80 a 48 bytes. Esta estrategia es especialmente útil cuando repetimos muchos kernels, como en [Laplace](#134-paralelizar-laplace). Las demás cláusulas se desarrollan en [10.3](#103-gestión-de-datos).

### 9.3. Thread, warp, block y grid

> **Conecta con:** [1.2 thread frente a core](#12-recursos-físicos-y-unidades-de-ejecución) · [9.2 kernel y lanzamiento](#92-host-y-device) · [9.4 memoria](#94-jerarquía-de-memoria-de-gpu) · [11.2 índices CUDA](#112-identificar-el-trabajo-de-cada-thread) · [12.2 divergencia](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Definiciones (modelo NVIDIA).**

| Concepto | Definición |
|---|---|
| Thread | Cada ejecución individual del código del kernel. Por ejemplo, T2 calcula `c[2]` con su propio índice `i=2` y sus variables privadas (véase [9.2](#92-host-y-device)). |
| Warp | Grupo de 32 posiciones de threads de un mismo block, utilizado por el hardware para emitir instrucciones. |
| Block | Conjunto de threads que pueden compartir una región de memoria y sincronizarse mediante barreras de bloque. |
| Grid | Conjunto de blocks correspondientes a un lanzamiento de kernel. |

Sean $G$ el número de blocks del grid y $B$ el número de threads por block. En una configuración unidimensional:

$$N_{\rm threads}=GB,\qquad W_{\rm block}=\left\lceil\frac{B}{32}\right\rceil.$$

**Ejemplo:** `kernel<<<3,64>>>(...)` implica $G=3$, $B=64$, $N=192$ threads y 2 warps por block.

```text
                            GRID
 ┌────────────────────┬────────────────────┬────────────────────┐
 │ Block 0            │ Block 1            │ Block 2            │
 │ ┌────────────────┐ │ ┌────────────────┐ │ ┌────────────────┐ │
 │ │ Warp 0: T0–31  │ │ │ Warp 0: T0–31  │ │ │ Warp 0: T0–31  │ │
 │ ├────────────────┤ │ ├────────────────┤ │ ├────────────────┤ │
 │ │ Warp 1: T32–63 │ │ │ Warp 1: T32–63 │ │ │ Warp 1: T32–63 │ │
 │ └────────────────┘ │ └────────────────┘ │ └────────────────┘ │
 └────────────────────┴────────────────────┴────────────────────┘
 i global: 0–63          64–127               128–191
```

Para identificar un thread de manera única: $i=bB+t$, con $b\in\{0,\ldots,G-1\}$ y $t\in\{0,\ldots,B-1\}$. Blocks y grids también admiten geometrías 2D y 3D ([11.2](#112-identificar-el-trabajo-de-cada-thread)). El límite habitual de NVIDIA es 1024 threads por block; depende del dispositivo. No es obligatorio que $B$ sea múltiplo de 32: para $B=48$, el último warp tiene 16 posiciones sin thread asignado.

**Definición complementaria — SIMT** (*Single Instruction, Multiple Threads*): modelo en el que el hardware emite instrucciones para grupos de threads (warps), manteniendo estado individual por thread.

**Definición — Divergencia de control.** Sea $P(i)$ el predicado de una instrucción `if` evaluado por el thread $i$ de un mismo warp $W$. Existe divergencia en esa bifurcación si

$$\exists i,j\in W:\quad P(i)\ne P(j).$$

Es decir, no todos los threads siguen la misma rama del flujo de instrucciones.

**Ejemplo:** transformar un vector de 32 elementos mediante

$$f_i(x)=\begin{cases}x+1 & i\text{ par},\\2x & i\text{ impar}.\end{cases}$$

```cuda
__global__ void transformar(float *a) {
    int i = threadIdx.x;
    if (i % 2 == 0) a[i] += 1;
    else            a[i] *= 2;
}
// Dentro de main, con d_a ya reservado y copiado:
transformar<<<1, 32>>>(d_a);
```

No es un `for`: hay 32 threads, uno por índice. Todos evalúan el mismo `if`; 16 toman cada rama. Si las ramas se ejecutan por separado:

```text
                   T0 T1 T2 T3 T4 T5 ... T30 T31
 i par?            sí no sí no sí no ...  sí  no
 Rama +1           ●  ·  ●  ·  ●  ·  ...  ●   ·
 Rama ×2           ·  ●  ·  ●  ·  ●  ...  ·   ●
 Código común      ●  ●  ●  ●  ●  ●  ...  ●   ●
```

Si inicialmente todos los elementos valen 3, el resultado es `[4,6,4,6,...]`. Es correcto, pero el warp debe realizar trabajo correspondiente a ambas ramas; en cada una se utilizan sólo 16 de sus 32 posiciones. En este modelo simplificado, el aprovechamiento de posiciones durante las dos instrucciones es $32/(2\cdot32)=50\%$. No implica que el tiempo total se duplique: el compilador puede emplear otras estrategias para ramas cortas.

**Contraejemplo sin divergencia:** si el predicado fuera `i < 32` con el mismo lanzamiento, sería verdadero para los 32 threads. No hay divergencia dentro del warp, aunque otro warp de un lanzamiento mayor pudiera tomar la rama contraria. Véase [12.2](#122-métricas-que-conviene-examinar).

**Definiciones — Threads lanzados, residentes y en ejecución.**

| Estado | Significado |
|---|---|
| Lanzados | Todos los threads que se ha pedido ejecutar con `kernel<<<G,B>>>(...)`: $GB$. |
| Residentes en un instante $t$ | Threads de blocks que tienen asignados los recursos necesarios para ejecutarse en ese instante. Pueden estar esperando datos. |
| Ejecutando una instrucción en $t$ | Threads residentes que participan en instrucciones que se están ejecutando en ese instante. |

Sean $L$ el conjunto de threads lanzados, $R(t)$ el conjunto de residentes y $E(t)$ el conjunto de los que ejecutan instrucciones en un instante. Entonces $E(t)\subseteq R(t)\subseteq L$.

**Ejemplo hipotético:** `kernel<<<6,64>>>(...)` solicita 384 threads. La GPU del ejemplo admite dos blocks residentes a la vez.

```text
                fase 1             fase 2             fase 3
 Block 0,1    [ residentes ]        terminados
 Block 2,3      pendientes        [ residentes ]       terminados
 Block 4,5      pendientes          pendientes       [ residentes ]
                 128                  128                128
```

$|L|=384$, $\max_t|R(t)|=128$ en este ejemplo. No necesariamente los 128 realizan una instrucción en el mismo instante. El orden real de blocks no está garantizado. El valor de 294 912 threads concurrentes asociado a H100 es una cifra ilustrativa de capacidad teórica, no un límite general del tamaño del grid ni una capacidad garantizada para cualquier H100 o kernel. La residencia depende de los recursos físicos disponibles y de los que requiere cada block.

### 9.4. Jerarquía de memoria de GPU

> **Conecta con:** [1.2 registro y caché](#12-recursos-físicos-y-unidades-de-ejecución) · [9.2 host/device](#92-host-y-device) · [9.3 blocks y threads](#93-thread-warp-block-y-grid) · [11.3 reserva](#113-reserva-y-transferencia-de-memoria) · [11.4 sincronización](#114-cooperación-y-sincronización) · [11.5 reducción](#115-reducción-en-cuda) · [↑ Índice](#índice)

**Definiciones.** Sea $x$ una variable de GPU.

- **Alcance lógico:** conjunto de threads autorizados a acceder a $x$, según el espacio de memoria al que pertenece.
- **Ubicación física:** componente del hardware donde se almacena $x$ (o que respalda su almacenamiento).
- **SRAM** (*Static Random Access Memory*): tecnología de memoria rápida que no requiere refresco periódico mientras recibe alimentación; se emplea en cachés y shared memory.

**Espacios de memoria.**

| Espacio | Definición / acceso | Ubicación física | Ejemplo de uso |
|---|---|---|---|
| Registers | Almacenamiento privado de un thread, usado directamente por instrucciones | Banco de registros en chip GPU | índice `i`, acumulador temporal |
| Shared memory | Memoria de lectura/escritura compartida sólo por los threads del mismo block, durante su ejecución | SRAM en chip GPU | array de parciales de un block |
| Global memory | Memoria de lectura/escritura accesible por threads de todos los blocks, persistente entre kernels mientras esté reservada | DRAM de GPU, con cachés | vectores `a`, `b`, `c` |
| Local memory | Espacio de memoria privado de un thread, distinto de los registros | Respaldado por DRAM de GPU, con cachés | arrays privados o valores desplazados de registros por falta de espacio |
| Constant memory | Espacio de memoria que los threads pueden leer, pero no escribir desde el kernel | Memoria del device con caché especializada | parámetros constantes del cálculo |

Local y constant son espacios definidos por alcance y permisos, no dos escalones adicionales de velocidad. Una variable privada puede almacenarse en registros o local memory, según el compilador y los recursos. La caché no es shared memory: la primera almacena copias automáticamente; la segunda permite al código del block gestionar sus datos compartidos.

**Organización lógica — Quién puede acceder a qué.** Ejemplo: dos blocks de 64 threads.

```text
 BLOCK 0                              BLOCK 1
 ┌─────────────────────────────┐     ┌─────────────────────────────┐
 │ Warp 0                      │     │ Warp 0                      │
 │ T0     T1    ...     T31    │     │ T0     T1    ...     T31    │
 │ ↕      ↕              ↕     │     │ ↕      ↕              ↕     │
 │ R0     R1    ...     R31    │     │ R0     R1    ...     R31    │
 │                             │     │                             │
 │ Warp 1                      │     │ Warp 1                      │
 │ T32    T33   ...     T63    │     │ T32    T33   ...     T63    │
 │ ↕      ↕              ↕     │     │ ↕      ↕              ↕     │
 │ R32    R33   ...     R63    │     │ R32    R33   ...     R63    │
 │                             │     │                             │
 │ Todos los 64 threads ↕      │     │ Todos los 64 threads ↕      │
 │ ┌─────────────────────────┐ │     │ ┌─────────────────────────┐ │
 │ │ Shared memory: S0       │ │     │ │ Shared memory: S1       │ │
 │ └─────────────────────────┘ │     │ └─────────────────────────┘ │
 └─────────────┬───────────────┘     └─────────────┬───────────────┘
               ↕                                   ↕
 ┌─────────────────────────────────────────────────────────────────┐
 │ GLOBAL MEMORY: accesible desde todos los threads                │
 │ a[0:n], b[0:n], c[0:n], ...                                     │
 └─────────────────────────────────────────────────────────────────┘
```

`Ri` representa los registros privados del thread `Ti` de su block; `S0` y `S1` son regiones disjuntas. Las flechas son relaciones de acceso, no una ruta física: un thread puede leer global memory sin copiar primero a shared memory.

**Organización física — Dónde están las memorias.**

```text
 HOST                                    DEVICE (GPU discreta)
 ┌──────────────────────────┐           ┌──────────────────────────────┐
 │ CHIP CPU                 │           │ CHIP GPU (cálculo)           │
 │ ┌────────┐ ┌────────┐    │           │ ┌──────────┐ ┌──────────┐    │
 │ │ core 0 │ │ core 1 │    │           │ │ unidades │ │ unidades │    │
 │ │ regs,L1│ │ regs,L1│    │           │ │ cálculo  │ │ cálculo  │    │
 │ └────────┘ └────────┘    │           │ │ registros│ │ registros│    │
 │ cachés L2/L3             │           │ │ shared   │ │ shared   │    │
 └────────────┬─────────────┘           │ │ caché L1 │ │ caché L1 │    │
              ↕                          │ └──────────┘ └──────────┘    │
 ┌──────────────────────────┐           │         caché L2             │
 │ RAM principal (DRAM)     │           └─────────────┬────────────────┘
 │ a, b, c                  │                         ↕
 └────────────┬─────────────┘           ┌──────────────────────────────┐
              │  interconexión          │ VRAM (DRAM de GPU)           │
              └───────────────────────↔│ global: d_a, d_b, d_c         │
                                        │ respaldo de local/constant   │
                                        └──────────────────────────────┘
```

DRAM de GPU está fuera del chip de cálculo (puede estar en su mismo encapsulado); registros, shared y cachés están en el chip. Aproximadamente: registros y shared ofrecen baja latencia y capacidad limitada; DRAM ofrece mayor capacidad y latencia. No hay una razón universal de velocidades.

**Ejemplo — Reducción usando shared memory.** Un block con cuatro threads calcula $\sum_{i=0}^3 a_i$, con $a=(3,1,7,0)$.

```text
 GLOBAL       a=[3, 1, 7, 0]
                 ↓  ↓  ↓  ↓
 THREADS         T0 T1 T2 T3
                 ↓  ↓  ↓  ↓
 SHARED       s=[3, 1, 7, 0]      cada thread carga un dato
              ─── barrera ───
              s[0]+=s[2] (T0)     s[1]+=s[3] (T1)
              s=[10,1, 7, 0]
              ─── barrera ───
              s[0]+=s[1] (T0)
                 ↓
 GLOBAL       parcial=11
```

Una barrera de block obliga a sus threads a esperar hasta que todos hayan alcanzado ese punto; así se completan las escrituras antes de leerlas en la siguiente etapa. Otros blocks no pueden acceder a `s`. Véanse [4.4 reducción](#44-reducción-y-prefijos-paralelos) y [11.5 implementación CUDA](#115-reducción-en-cuda).

**Asignación de shared memory.** El programador o compilador determina cuántos bytes necesita cada block; el hardware asigna esa región cuando admite el block para ejecución y la reutiliza al finalizarlo. Por ello, si un conjunto de recursos físicos dispone de $M$ bytes y cada block requiere $s>0$, el número de blocks que pueden residir allí simultáneamente queda acotado por $\lfloor M/s\rfloor$ (pueden existir otras restricciones). La shared memory pertenece lógicamente al block, no al warp ni al host.

**Sincronización entre blocks.** Una barrera de block no sincroniza el grid entero. Para usar resultados de varios blocks se puede escribir en global memory y lanzar una siguiente etapa después de completar el kernel anterior ([11.4](#114-cooperación-y-sincronización)). Las [operaciones atómicas](#64-sincronización) permiten ciertas actualizaciones concurrentes, pero no constituyen una barrera global.

---

## 10. OpenACC

[↑ Índice](#índice) · [10.1 Modelo de programación](#101-modelo-de-programación) · [10.2 Compute constructs: parallel y kernels](#102-compute-constructs-parallel-y-kernels) · [10.3 Gestión de datos](#103-gestión-de-datos) · [10.4 Atomic, reduction y async](#104-atomic-reduction-y-async) · [10.5 Compilación y verificación](#105-compilación-y-verificación)

*Fuentes: `07gpu/GPU-OpenACC.pdf`, pp. 37–66; `07gpu/laplace-gpu/run.sh`; `07gpu/laplace-gpu/IMPORTANT To connect to.txt`; `07gpu/Laplace - recommendations.pdf`, pp. 2–5; `01information/SLURM Advanced.pdf`. Los programas mínimos y los cálculos de coste de este capítulo son ejemplos didácticos propios; la ejecución local con GCC es una ampliación práctica.*

### 10.1. Modelo de programación

> **Conecta con:** [1.2 procesos, cores y threads](#12-recursos-físicos-y-unidades-de-ejecución) · [6.1 OpenMP](#61-modelo-forkjoin) · [7.1 MPI](#71-message-passing-interface) · [9.2 host, device y kernel](#92-host-y-device) · [9.3 grid, block y warp](#93-thread-warp-block-y-grid) · [10.5 ejecutar en Aolin](#105-compilación-y-verificación) · [↑ Índice](#índice)

#### Qué es OpenACC y dónde se ejecuta

**Definición (acelerador).** Procesador adicional al que la CPU delega determinados cálculos para mejorar su rendimiento. Aquí se trata de la GPU (véase [9.2](#92-host-y-device)).

**Definición (offloading).** Delegar la ejecución de un cálculo de la CPU a ese acelerador.

**Definición (OpenACC).** Interfaz de programación que permite expresar ese offloading mediante directivas al compilador. En C escribimos `#pragma acc ...` delante del código que queremos ejecutar en la GPU. El compilador genera el código GPU y las órdenes necesarias para lanzarlo desde la CPU.

Por ejemplo, para calcular $c_i=a_i+b_i$, la CPU puede ejecutar el `for` entero o delegar ese bucle a la GPU mediante `#pragma acc parallel loop`. En el segundo caso, las iteraciones se reparten entre threads GPU. La pregunta siguiente es cómo se compara este reparto con los que ya conocemos.

**¿Estamos creando threads o procesos?** En los programas de este capítulo, un único proceso de CPU ejecuta `main()` y, al llegar a la directiva de cálculo, lanza un kernel en GPU. Los threads GPU ejecutan el código de ese kernel sobre distintas partes de los datos. No son procesos MPI ni threads de CPU de OpenMP. En [9.2](#92-host-y-device) se muestra exactamente qué hace cada thread en la suma de cuatro componentes.

```text
OpenMP                         MPI                         OpenACC (GPU)
1 proceso CPU                  p procesos CPU              1 proceso CPU (main)
┌──────────────────┐           ┌─────┐  ┌─────┐              │
│ T0  T1  T2  T3   │           │ P0  │  │ P1  │              │ lanza kernel
│  ↘   ↓   ↓  ↙    │           │ RAM │  │ RAM │              ▼
│   RAM compartida │           └──┬──┘  └──┬──┘           ┌────────────────┐
└──────────────────┘              └─mensajes┘              │ GPU: blocks    │
                                                          │ T0 T1 T2 ...   │
                                                          │ memoria GPU    │
                                                          └────────────────┘
```

| | OpenMP (CPU) | MPI | OpenACC (GPU) |
|---|---|---|---|
| Unidad de ejecución | thread CPU | proceso/rank | thread GPU, agrupado jerárquicamente |
| Código inicial | `main` | `main` en cada rank | `main` en CPU |
| Reparto de iteraciones | `omp parallel for` | explícito por rank | `acc parallel loop` |
| Memoria | RAM compartida | espacio privado por proceso | RAM host + memoria device |
| Lanzamiento desde Bash | `./main` | `mpirun -np 4 ./main` | `./main` |
| Número de threads GPU | — | — | elegido por el compilador/runtime o condicionado por las cláusulas |

OpenACC no requiere lanzar miles de procesos desde Bash. Un kernel es [código ejecutable en GPU](#92-host-y-device); el compilador genera ese código y las instrucciones de CPU que lo lanzan. El paralelismo GPU se produce cuando el proceso llega a una región acelerada.

**Una diferencia importante con OpenMP: los niveles de paralelismo.** En OpenACC los threads se organizan en grupos llamados *gangs* (habitualmente blocks en GPU NVIDIA). Cada gang puede contener varios *workers*, y cada worker varias posiciones de ejecución llamadas *vector lanes* (habitualmente threads CUDA). Véase [9.3](#93-thread-warp-block-y-grid) y la descripción detallada en [10.2](#102-compute-constructs-parallel-y-kernels).

Al comienzo de una región `acc parallel`, cada gang ejecuta el código mediante una sola de esas posiciones (un worker y una vector lane). Los demás threads del gang no ejecutan por separado todo el código. Para repartir las iteraciones de un `for` entre gangs y threads utilizamos `acc loop` dentro de la región, o directamente `acc parallel loop`.

```text
OMP parallel:   T0 ejecuta el bloque completo
                T1 ejecuta el bloque completo
                ...

ACC parallel:  Gang 0: una lane ejecuta el bloque
                Gang 1: una lane ejecuta el bloque
                ...

ACC parallel loop: se reparten las iteraciones del for
                   entre los niveles de paralelismo seleccionados.
```

Por eso, `omp parallel` y `acc parallel` no son equivalentes thread por thread. Que un gang contenga muchos threads no implica que todos ejecuten el bucle. En [10.2: cómo se reparten las iteraciones](#cómo-se-reparten-las-iteraciones-entre-gangs-workers-y-vector-lanes) veremos cuatro repartos del mismo bucle de 16 iteraciones, utilizando cada nivel por separado o en combinación.

#### Primer programa completo: sumar dos vectores

Dados $a,b\in\mathbb{R}^4$, queremos obtener $c_i=a_i+b_i$.

Guardar este archivo como `suma.c`:

```c
#include <stdio.h>

int main(void) {
    int n = 4;
    float a[4] = {2, 3, 1, 4};
    float b[4] = {5, 1, 6, 2};
    float c[4];

    #pragma acc parallel loop copyin(a[0:n], b[0:n]) copyout(c[0:n])
    for (int i = 0; i < n; i++) {
        c[i] = a[i] + b[i];
    }

    for (int i = 0; i < n; i++) printf("%g ", c[i]);
    printf("\n");
    return 0;
}
```

Resultado esperado: `7 4 7 6`.

| Instrucción | Qué hace |
|---|---|
| Declaraciones de `a`, `b`, `c` | La CPU crea tres arrays en su memoria. |
| `#pragma acc parallel loop` | Genera una región GPU y reparte las iteraciones del `for` entre unidades de ejecución del device. |
| `copyin(a[0:n], b[0:n])` | Reserva las entradas en GPU y copia los $n$ elementos de cada array. |
| `copyout(c[0:n])` | Reserva la salida en GPU sin copiar su contenido inicial; copia el resultado a CPU al terminar. |
| `c[i] = a[i] + b[i]` | Calcula una componente. Las cuatro iteraciones son independientes. |
| Segundo `for` | No tiene directiva: se ejecuta en CPU, una vez que `c` está disponible en RAM. |

```text
                      CPU                           GPU
                  a = [2 3 1 4]        copyin        a = [2 3 1 4]
                  b = [5 1 6 2]  ─────────────────→  b = [5 1 6 2]
                  c = [ ? ? ? ? ]                    c = [ ? ? ? ? ]
                                                        ↓ ↓ ↓ ↓
                      launch  ────────────────────→    + + + +
                                                        ↓ ↓ ↓ ↓
                  c = [7 4 7 6]  ←─────────────────  c = [7 4 7 6]
                                       copyout
                  printf(...)                         liberar arrays
```

El dibujo representa cuatro **iteraciones**, no garantiza cuatro threads físicos. El compilador puede utilizar más threads (algunos sin trabajo), o asignar varias iteraciones a un mismo thread. Las cláusulas de memoria se desarrollan en [10.3](#103-gestión-de-datos).

#### Qué ordenador necesito y cómo lo ejecuto desde Bash

**Definición (compilador).** Programa que transforma el archivo fuente `.c` en un ejecutable. En el laboratorio se utiliza `nvc`, compilador C de NVIDIA HPC SDK. `nvcc` es el compilador CUDA, no el que necesitamos para este programa OpenACC.

| Entorno | Qué se necesita | Qué se puede comprobar |
|---|---|---|
| Tu ordenador con GPU NVIDIA compatible | Driver NVIDIA operativo, NVIDIA HPC SDK (`nvc`) y compatibilidad entre GPU, driver y compilador | Ejecución real en GPU local |
| Tu ordenador sin GPU NVIDIA | GCC con soporte OpenACC para ejecución en host | Sintaxis, resultados y dependencias; no rendimiento GPU |
| Aolin (UAB) | VPN XPV, acceso SSH y recursos GPU reservados mediante SLURM | Ejecución real en GPU del clúster |

OpenACC no está restringido por definición a NVIDIA, pero este curso utiliza su compilador y sus GPUs. Una GPU integrada Intel o AMD no se convierte en una GPU NVIDIA por instalar `nvc`. Otros destinos necesitan un compilador/backend compatible.

**Caso A — GPU NVIDIA local.** Desde una terminal de tu ordenador Linux:

```bash
lspci | grep -Ei 'vga|3d|display'  # qué dispositivos gráficos existen
nvidia-smi                        # GPU NVIDIA visible y driver operativo
command -v nvc                    # ¿está el compilador en PATH?
nvc --version
```

Si hay GPU NVIDIA y `nvc` está instalado/configurado (HPC SDK), desde la carpeta que contiene `suma.c`:

```bash
nvc -acc=gpu -Minfo=all suma.c -o suma
./suma
```

`-acc=gpu` activa OpenACC con destino GPU; `-Minfo=all` imprime el informe del compilador; `-o suma` da nombre al ejecutable. `./suma` inicia **un proceso CPU** que lanza el kernel cuando alcanza el bucle. No es necesario SLURM en un ordenador propio.

**Caso B — Sin GPU NVIDIA (práctica local en CPU).** En Ubuntu, si no tienes GCC:

```bash
sudo apt install gcc
```

Desde la carpeta del programa:

```bash
gcc -O2 suma.c -o suma_serial
./suma_serial

gcc -O2 -fopenacc suma.c -o suma_acc
ACC_DEVICE_TYPE=host ./suma_acc
```

El primer comando compila C ordinario: las directivas OpenACC se ignoran. El segundo activa OpenACC y selecciona explícitamente el dispositivo host al ejecutar. Ambos deben imprimir lo mismo. El modo host de GCC no garantiza paralelismo multicore; sirve para practicar y validar, no para medir speedup GPU. GCC también puede tener backends para aceleradores según cómo esté instalado, pero no se necesitan para este ejercicio.

**Caso C — GPU del clúster.** No necesitas una GPU propia: tu ordenador es el terminal desde el que controlas una máquina remota. Con la VPN conectada, `ssh -p 54022 "$USER"@aolin-login.uab.es` abre sesión en el login node (sustituye `$USER` por tu usuario UAB si es distinto). El código se guarda en el clúster y se ejecuta mediante `sbatch run.sh`. El procedimiento completo con el script de la práctica está en [10.5](#105-compilación-y-verificación).

```text
Tu portátil            Login node Aolin           Nodo de cálculo
[ Bash / VS Code ] ─SSH→ [ archivos + sbatch ] ───→ [ CPU + GPU NVIDIA ]
                                 │                        │
                                 └─ SLURM reserva ───────┘
                                                         └→ ejecuta ./suma
```

### 10.2. Compute constructs: parallel y kernels

> **Conecta con:** [5.1 dependencias](#51-dependencias-dentro-y-entre-iteraciones) · [5.3 inducción](#53-loop-skewing-e-inducción) · [6.3 work-sharing OpenMP](#63-work-sharing) · [9.3 jerarquía GPU](#93-thread-warp-block-y-grid) · [2.4 matrices](#24-arrays-matrices-y-strings) · [↑ Índice](#índice)

#### Directiva, constructo y cláusula

**Definición (directiva).** Instrucción al compilador, no una función de C. Ejemplo: `#pragma acc parallel loop`.

**Definición (constructo).** Directiva junto con el bloque o bucle al que se aplica. Una región de cómputo (*compute construct*) especifica código que se ejecutará en el acelerador.

**Definición (cláusula).** Opción que modifica una directiva: por ejemplo, `copyin(a[0:n])`, `reduction(+:s)` o `vector_length(32)`.

```text
#pragma acc parallel loop copyin(a[0:n]) copyout(b[0:n])
            └─────┬─────┘ └────────┬────────┘
          cómputo + reparto       cláusulas
for (int i=0; i<n; i++) b[i]=2*a[i];
└──────────────────────────────────┘
          bucle asociado
```

#### Gang, worker y vector

**Definición.** OpenACC organiza el paralelismo en tres niveles:

| Nivel | Definición | Correspondencia NVIDIA orientativa |
|---|---|---|
| Gang | Grupo de trabajo independiente de otros gangs. | Block |
| Worker | Subgrupo de ejecución dentro de un gang. | Grupo de threads (no necesariamente un warp) |
| Vector lane | Cada posición individual del nivel vectorial dentro de un worker. | Thread CUDA |

Sean $G$ el número de gangs, $W$ el número de workers por gang y $V$ el número de vector lanes por worker. En el modelo lógico tenemos $G WV$ lanes en total. En un mapeo simple a NVIDIA, corresponden a $G$ blocks con $WV$ threads cada uno. La relación con [block, warp y thread](#93-thread-warp-block-y-grid) es orientativa: un worker no equivale necesariamente a un warp de 32 threads.

**Ejemplo de referencia para todo este apartado:** $G=2$, $W=2$, $V=2$. Tenemos 8 lanes, que representaremos como threads GPU para entender el reparto.

```text
                  Región paralela OpenACC
                           │
               ┌───────────┴───────────┐
             Gang 0                  Gang 1
               │                       │
          ┌────┴────┐             ┌────┴────┐
       Worker 0  Worker 1      Worker 0  Worker 1
          │          │             │          │
        T0 T1      T0 T1         T0 T1      T0 T1
```

Cada T0 o T1 es una lane **local a su worker**. Una lane queda identificada por la terna $(g,w,v)$, no sólo por su índice local $v$.

Los tamaños del ejemplo son didácticos: no se afirma que NVIDIA utilice físicamente esa geometría. El compilador puede escoger o ajustar los tamaños y el mapeo.

#### `parallel` no es `loop`

`parallel` establece una región de cálculo en el dispositivo. `loop` distribuye las iteraciones de un bucle dentro de dicha región. Las cláusulas `gang`, `worker` y `vector` indican **en qué niveles** se reparte el trabajo.

**Regla de ejecución:** al comienzo de una región `acc parallel`, cada gang ejecuta el código mediante una única lane de un único worker. Este modo inicial se denomina *gang-redundant*, *worker-single* y *vector-single*.

Supongamos que los arrays `a`, `b` y `c` tienen 16 elementos (`n=16`). En todos los ejemplos queremos calcular $c_i=a_i+b_i$, con `a`, `b` y `c` arrays distintos y $i=0,\ldots,15$.

**Caso 0 — `parallel` sin `loop`.** El fragmento siguiente no es una implementación correcta del reparto: los gangs repetirían el cálculo y podrían escribir concurrentemente en las mismas posiciones de `c`.

```c
#pragma acc parallel copyin(a[0:n], b[0:n]) copyout(c[0:n])
{
    for (int i = 0; i < n; i++)
        c[i] = a[i] + b[i];
}
```

En nuestro modelo de dos gangs, dos workers y dos lanes:

```text
                       Gang 0                 Gang 1
                  Worker 0  Worker 1     Worker 0  Worker 1
                   T0  T1    T0  T1       T0  T1    T0  T1
                   ↓   ·     ·   ·        ↓   ·     ·   ·
                 0,...,15               0,...,15
                 (todo el for)          (todo el for)
```

`·` indica una lane que no participa en el cálculo mostrado. **No son los ocho threads ejecutando ocho veces el bucle:** en el modelo inicial una lane por gang ejecuta todo el bucle. En cambio, `omp parallel` ejecuta el bloque completo en cada thread del equipo (véase [6.3](#63-work-sharing)).

Para distribuir las iteraciones, añadimos `loop`. Veamos qué sucede en cada nivel.

#### Cómo se reparten las iteraciones entre gangs, workers y vector lanes

En los cuatro casos siguientes suponemos $n=16$, $G=W=V=2$. Cada número de los diagramas es un índice `i` del `for`, no un valor del array. Se muestra **un posible reparto**, no una política exacta garantizada por OpenACC.

**Caso A — Reparto sólo entre gangs (`gang`).**

```c
#pragma acc parallel loop gang copyin(a[0:n], b[0:n]) copyout(c[0:n])
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];
```

```text
Gang 0
├─ Worker 0
│  ├─ T0: 0 → 1 → 2 → 3 → 4 → 5 → 6 → 7
│  └─ T1: ·
└─ Worker 1
   ├─ T0: ·
   └─ T1: ·

Gang 1
├─ Worker 0
│  ├─ T0: 8 → 9 → 10 → 11 → 12 → 13 → 14 → 15
│  └─ T1: ·
└─ Worker 1
   ├─ T0: ·
   └─ T1: ·
```

El bucle se divide entre los dos gangs, pero no se reparte entre workers ni entre lanes de un mismo gang. Una lane por gang realiza ocho iteraciones secuencialmente. Dos lanes realizan trabajo útil.

**Caso B — Reparto entre gangs y workers (`gang worker`).**

```c
#pragma acc parallel loop gang worker copyin(a[0:n], b[0:n]) copyout(c[0:n])
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];
```

```text
Gang 0
├─ Worker 0
│  ├─ T0: 0 → 1 → 2 → 3
│  └─ T1: ·
└─ Worker 1
   ├─ T0: 4 → 5 → 6 → 7
   └─ T1: ·

Gang 1
├─ Worker 0
│  ├─ T0: 8 → 9 → 10 → 11
│  └─ T1: ·
└─ Worker 1
   ├─ T0: 12 → 13 → 14 → 15
   └─ T1: ·
```

Ahora también distribuimos las iteraciones entre los workers de cada gang. Dentro de cada worker todavía se utiliza una sola lane. Cuatro lanes realizan cuatro iteraciones cada una.

**Caso C — Reparto entre gangs y vector lanes (`gang vector`).**

```c
#pragma acc parallel loop gang vector copyin(a[0:n], b[0:n]) copyout(c[0:n])
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];
```

```text
Gang 0
├─ Worker 0
│  ├─ T0: 0 → 2 → 4 → 6
│  └─ T1: 1 → 3 → 5 → 7
└─ Worker 1
   ├─ T0: ·
   └─ T1: ·

Gang 1
├─ Worker 0
│  ├─ T0: 8 → 10 → 12 → 14
│  └─ T1: 9 → 11 → 13 → 15
└─ Worker 1
   ├─ T0: ·
   └─ T1: ·
```

Repartimos entre gangs y entre las lanes de un worker de cada gang, sin utilizar el nivel worker para repartir el bucle. Cuatro lanes realizan cuatro iteraciones cada una. Es habitual que en NVIDIA se utilice `gang vector` con un único worker por gang.

**Caso D — Reparto en los tres niveles (`gang worker vector`).**

```c
#pragma acc parallel loop gang worker vector copyin(a[0:n], b[0:n]) copyout(c[0:n])
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];
```

```text
Gang 0
├─ Worker 0
│  ├─ T0: 0 → 2
│  └─ T1: 1 → 3
└─ Worker 1
   ├─ T0: 4 → 6
   └─ T1: 5 → 7

Gang 1
├─ Worker 0
│  ├─ T0: 8 → 10
│  └─ T1: 9 → 11
└─ Worker 1
   ├─ T0: 12 → 14
   └─ T1: 13 → 15
```

Ahora utilizamos los tres niveles. Ocho lanes realizan dos iteraciones cada una. Cada fila es una secuencia de iteraciones ejecutadas por una lane; las filas pueden progresar en paralelo, sin exigir que todas se ejecuten simultáneamente.

**Caso E — Reparto sólo entre workers (`worker`).**

```c
#pragma acc parallel loop worker num_gangs(1) \
    copyin(a[0:n], b[0:n]) copyout(c[0:n])
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];
```

Utilizamos un único gang y distribuimos las iteraciones entre sus workers, sin distribuirlas entre las vector lanes de cada worker.

Para $W=V=2$:

```text
Gang 0
├─ Worker 0
│  ├─ T0: 0 → 1 → 2 → 3 → 4 → 5 → 6 → 7
│  └─ T1: ·
└─ Worker 1
   ├─ T0: 8 → 9 → 10 → 11 → 12 → 13 → 14 → 15
   └─ T1: ·
```

Dos lanes realizan ocho iteraciones cada una.

**Caso F — Reparto sólo entre vector lanes (`vector`).**

```c
#pragma acc parallel loop vector num_gangs(1) \
    copyin(a[0:n], b[0:n]) copyout(c[0:n])
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];
```

Utilizamos un único gang y repartimos las iteraciones entre las vector lanes de un único worker.

```text
Gang 0
├─ Worker 0
│  ├─ T0: 0 → 2 → 4 → 6 → 8 → 10 → 12 → 14
│  └─ T1: 1 → 3 → 5 → 7 → 9 → 11 → 13 → 15
└─ Worker 1
   ├─ T0: ·
   └─ T1: ·
```

Dos lanes realizan ocho iteraciones cada una.

**¿Por qué hemos añadido `num_gangs(1)` en los casos E y F?**

Porque, si tenemos varios gangs y no existe reparto a nivel gang, cada gang puede ejecutar redundantemente todo el bucle.

Por ejemplo, con dos gangs y reparto exclusivamente vectorial:

```text
Gang 0
├─ Worker 0
│  ├─ T0: 0 → 2 → 4 → ... → 14
│  └─ T1: 1 → 3 → 5 → ... → 15
└─ Worker 1
   ├─ T0: ·
   └─ T1: ·

Gang 1
├─ Worker 0
│  ├─ T0: 0 → 2 → 4 → ... → 14
│  └─ T1: 1 → 3 → 5 → ... → 15
└─ Worker 1
   ├─ T0: ·
   └─ T1: ·
```

Cada gang estaría calculando los 16 elementos. No hemos dividido el problema entre gangs, sino únicamente dentro de ellos.

Esto puede producir escrituras concurrentes sobre las mismas posiciones de memoria. Para evitarlo, en estos ejemplos solicitamos un único gang.

En cambio, si ya estamos dentro de un bucle exterior repartido mediante `gang`, podemos utilizar `worker` o `vector` en los bucles interiores sin duplicar el trabajo.

**Caso G — Sin especificar ningún nivel (`parallel loop`).**

```c
#pragma acc parallel loop \
    copyin(a[0:n], b[0:n]) copyout(c[0:n])
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];
```

En este caso no estamos renunciando a ningún nivel de paralelismo: estamos delegando su elección al compilador.

```text
              parallel loop
                    │
                    ▼
              COMPILADOR
                    │
          Selecciona los niveles
                    │
        ┌───────────┼───────────┐
        ▼           ▼           ▼
      gang        worker      vector
        │           │           │
        └───────────┴───────────┘
                    │
             Reparte el for
```

En GPU NVIDIA es habitual que el compilador seleccione `gang vector`, pero puede utilizar otras configuraciones.

No confundir:

- `parallel`: región paralela sin reparto explícito del bucle.
- `parallel loop`: región paralela con reparto del bucle, dejando al compilador elegir los niveles.
- `parallel loop gang`: región paralela con reparto solicitado a nivel gang.

**Comparación matemática ampliada.**

| Cláusulas de reparto | Lanes utilizadas por gang | Lanes totales utilizadas |
|---|---:|---:|
| `gang` | $1$ | $G$ |
| `gang worker` | $W$ | $GW$ |
| `gang vector` | $V$ | $GV$ |
| `gang worker vector` | $WV$ | $GWV$ |
| `worker` | $W$ | $GW$ |
| `vector` | $V$ | $GV$ |
| `worker vector` | $WV$ | $GWV$ |
| Sin especificar | Automático | Automático |

**Atención:** en las tres combinaciones sin `gang`, el trabajo se distribuye dentro de cada gang, pero no necesariamente entre gangs. Si no existe un reparto exterior a nivel gang, el cálculo puede repetirse.

Las cantidades anteriores representan el modelo lógico idealizado, suponiendo que se utilizan los tamaños indicados y existe suficiente trabajo.

**Comparación matemática.** En este modelo de reparto equilibrado, sea $p$ el número de lanes utilizadas para distribuir el bucle:

| Cláusulas | Lanes utilizadas $p$ | Ejemplo $G=W=V=2$ | Iteraciones por lane ($n=16$) |
|---|---:|---:|---:|
| `gang` | $G$ | 2 | 8 |
| `gang worker` | $GW$ | 4 | 4 |
| `gang vector` | $GV$ | 4 | 4 |
| `gang worker vector` | $GWV$ | 8 | 2 |

La tabla supone que se utilizan los tamaños elegidos y hay trabajo suficiente. Si $n$ no es múltiplo de $p$, un reparto equilibrado asignaría $\lfloor n/p\rfloor$ o $\lceil n/p\rceil$ iteraciones a cada lane. Si $n<p$, algunas lanes no tienen trabajo. Si $n>p$, algunas realizan varias iteraciones. No se garantiza esa política concreta; la condición fundamental es que cada iteración del bucle paralelo se ejecute una vez. Véase [9.2.4](#924-y-si-el-vector-tiene-más-de-cuatro-elementos).

**¿Para qué sirve la jerarquía? Bucles anidados.** Podemos utilizar un nivel diferente para cada índice de una matriz tridimensional. Supongamos que `A` es un array 3D de dimensiones conocidas, presente en GPU, y que todas las escrituras son independientes.

```c
#pragma acc parallel
{
    #pragma acc loop gang
    for (int i = 0; i < 2; i++) {
        #pragma acc loop worker
        for (int j = 0; j < 2; j++) {
            #pragma acc loop vector
            for (int k = 0; k < 2; k++) {
                A[i][j][k] = 4*i + 2*j + k;
            }
        }
    }
}
```

```text
Gang 0 → i=0                    Gang 1 → i=1
├─ Worker 0 → j=0               ├─ Worker 0 → j=0
│  ├─ T0 → A[0][0][0]=0         │  ├─ T0 → A[1][0][0]=4
│  └─ T1 → A[0][0][1]=1         │  └─ T1 → A[1][0][1]=5
└─ Worker 1 → j=1               └─ Worker 1 → j=1
   ├─ T0 → A[0][1][0]=2            ├─ T0 → A[1][1][0]=6
   └─ T1 → A[0][1][1]=3            └─ T1 → A[1][1][1]=7
```

Aquí, gang reparte el índice `i`, worker reparte `j` dentro del trabajo de cada gang y vector reparte `k` dentro del trabajo de cada worker. Si las dimensiones son mayores, cada nivel puede recibir varios índices. No es obligatorio escribir tres bucles: como vimos en los casos anteriores, un único bucle también puede distribuirse en varios niveles.

#### Qué ocurre si escribimos simplemente `parallel loop`

```c
#pragma acc parallel loop copyin(a[0:n], b[0:n]) copyout(c[0:n])
for (int i = 0; i < n; i++)
    c[i] = a[i] + b[i];
```

Sin indicar los niveles explícitamente, el compilador selecciona el reparto. En NVIDIA es habitual utilizar `gang vector`. No hay que indicar un número de threads igual al número de iteraciones: el compilador genera el código necesario para distribuir todo el bucle.

También podemos escribir `parallel` y `loop` por separado:

```c
#pragma acc parallel copyin(a[0:n], b[0:n]) copyout(c[0:n])
{
    #pragma acc loop
    for (int i = 0; i < n; i++) c[i] = a[i] + b[i];
}
```

Para controlar la configuración, se pueden solicitar tamaños mediante las cláusulas `num_gangs`, `num_workers` y `vector_length`:

```c
#pragma acc parallel loop gang vector num_gangs(4) num_workers(1) \
    vector_length(32) copyin(a[0:n], b[0:n]) copyout(c[0:n])
for (int i = 0; i < n; i++) c[i] = a[i] + b[i];
```

En un mapeo NVIDIA simple: cuatro gangs, un worker por gang y 32 lanes por worker equivalen aproximadamente a cuatro blocks de 32 threads. Si $n=1000$, las 128 lanes deben repartirse las 1000 iteraciones; no se calculan sólo las primeras 128. Los tamaños efectivos dependen del compilador y del dispositivo.

**Cómo comprobar el reparto elegido:** compilar `suma.c` (véase [10.1](#101-modelo-de-programación)) con:

```bash
nvc -acc=gpu -Minfo=all suma.c -o suma
```

El informe permite identificar los niveles de paralelismo generados y, cuando se muestran, sus tamaños. No ajustar los parámetros hasta que la versión básica funcione correctamente. Véase [10.5](#105-compilación-y-verificación).

**Resumen:** `parallel` establece la región de cálculo; `loop` reparte iteraciones; `gang`, `worker` y `vector` indican a qué niveles se reparte el trabajo. Una lane existente no necesariamente realiza trabajo útil. Si se necesita una región completamente secuencial en GPU, OpenACC dispone de `acc serial` (un gang, un worker y una vector lane).

*Referencia técnica complementaria: [OpenACC API 3.3](https://openacc.org/sites/default/files/inline-images/Specification/OpenACC-3.3-final.pdf), secciones 1.2, 2.5.1, 2.5.2 y 2.9. Los tamaños y repartos dibujados son ejemplos didácticos, no resultados medidos del compilador.*

#### `kernels`: dejar que el compilador analice

El mismo cálculo puede expresarse con `kernels`, que solicita al compilador analizar la región y generar uno o varios kernels. El compilador decide qué bucles puede paralelizar.

```c
#include <stdio.h>
int main(void) {
    int n = 4;
    int a[4] = {1, 2, 3, 4}, b[4];
    #pragma acc kernels copyin(a[0:n]) copyout(b[0:n])
    {
        for (int i = 0; i < n; i++) b[i] = 2 * a[i];
    }
    for (int i = 0; i < n; i++) printf("%d ", b[i]);
    printf("\n");
    return 0;
}
```

Resultado esperado: `2 4 6 8`.

| Constructo | Quién decide si el bucle admite paralelismo | Consecuencia |
|---|---|---|
| `parallel loop` | Programador | Debe asegurar que el reparto conserva el algoritmo. |
| `kernels` | Compilador, mediante análisis | Puede no paralelizar un bucle si detecta o no puede descartar dependencias. |

No confundir la directiva `kernels` con un kernel ([9.2](#92-host-y-device)): ambos constructos generan código para la GPU. Consultar `-Minfo=all` para saber qué ocurrió.

**Contraejemplo:** $x_i=x_{i-1}+1$ para $i=1,\ldots,n-1$.

```c
// Correcto secuencial; no añadir parallel loop directamente.
for (int i = 1; i < n; i++) x[i] = x[i-1] + 1;
```

```text
x[0] → x[1] → x[2] → x[3]
         RAW: cada iteración necesita la anterior
```

Es una [dependencia RAW](#51-dependencias-dentro-y-entre-iteraciones). `independent` afirma que las iteraciones son independientes; no elimina dependencias reales. `seq` solicita ejecución secuencial del bucle en su contexto, no necesariamente ejecución en CPU.

#### Ejemplo 2D: `collapse(2)`

Sea $A\in\mathbb{R}^{2\times3}$ y $B=2A$. Almacenamos las matrices como arrays lineales en [row-major](#24-arrays-matrices-y-strings).

```c
#include <stdio.h>
int main(void) {
    int n = 2, m = 3;
    int a[6] = {1, 2, 3, 4, 5, 6}, b[6];
    #pragma acc parallel loop collapse(2) copyin(a[0:n*m]) copyout(b[0:n*m])
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            b[i*m+j] = 2*a[i*m+j];
    for (int k = 0; k < n*m; k++) printf("%d ", b[k]);
    printf("\n");
    return 0;
}
```

Resultado: `2 4 6 8 10 12`.

```text
Sin collapse: bucle exterior i tiene 2 iteraciones
              i=0 → (0,0) (0,1) (0,2)
              i=1 → (1,0) (1,1) (1,2)

Con collapse(2): espacio de iteración combinado, 6 pares
     k=0    k=1    k=2    k=3    k=4    k=5
     (0,0)  (0,1)  (0,2)  (1,0)  (1,1)  (1,2)
```

Para bucles rectangulares: $k=im+j$, $i=\lfloor k/m\rfloor$, $j=k\bmod m$. `collapse(2)` permite distribuir los $nm$ pares como un único espacio lógico. Sin `collapse`, el compilador también podría paralelizar ambos niveles por separado; no implica automáticamente que el interno sea secuencial. En [Laplace](#132-ecuación-de-laplace-bidimensional), la independencia de las celdas de una misma iteración hace útil esta transformación.

Otras cláusulas (consultar cuando se necesiten):

| Cláusula | Función |
|---|---|
| `auto` | Solicita análisis y decisión del compilador para el bucle. |
| `independent` | Afirma independencia de iteraciones. |
| `seq` | Ejecuta el bucle secuencialmente en su contexto. |
| `tile(...)` | Divide el espacio de iteraciones en subbloques. |
| `private(x)` | Copias privadas de `x` al nivel de paralelismo correspondiente, sin inicializar con el valor exterior. |
| `firstprivate(x)` | Copia privada inicializada con el valor exterior al entrar en la región. |
| `if(cond)` | Si la condición es falsa, ejecuta la región en host. |
| `self` | Permite solicitar ejecución en host. |
| `device_type` | Particulariza cláusulas según el dispositivo. |
| `default(none)` | Exige atributos de datos explícitos cuando no están predeterminados. |
| `default(present)` | Supone que los datos no escalares no especificados están presentes en el device. |

### 10.3. Gestión de datos

> **Conecta con:** [9.2 host/device](#92-host-y-device) · [9.4 global memory](#94-jerarquía-de-memoria-de-gpu) · [2.3 punteros](#23-punteros-y-paso-de-parámetros) · [4.2 coste de comunicación](#42-granularidad-balance-y-comunicación) · [11.3 gestión explícita CUDA](#113-reserva-y-transferencia-de-memoria) · [13.4 Laplace](#134-paralelizar-laplace) · [↑ Índice](#índice)

#### Dos copias de un mismo array

En el modelo de memoria separada, distinguimos $a_H$ (array en RAM) y $a_D$ (array en memoria GPU). La notación de C `a` se conserva en las directivas; el runtime mantiene una asociación (*mapping*) entre la dirección host y la reserva device. No significa que ambos arrays compartan físicamente los mismos bytes.

**Definición (sección de array).** En una cláusula OpenACC, `a[s:l]` designa los $l$ elementos consecutivos a partir del índice $s$:

$$a[s:l]=(a_s,a_{s+1},\ldots,a_{s+l-1}).$$

Por ejemplo, `a[2:3]` corresponde a `a[2]`, `a[3]`, `a[4]`, no sólo a los índices 2 y 3. `a[0:n]` designa todo un vector de $n$ elementos.

#### Qué hace cada cláusula

Caso habitual: el array aún no está reservado en GPU cuando entramos en la región.

| Cláusula | Entrada (host → GPU) | Salida (GPU → host) | Ejemplo de uso |
|---|---|---|---|
| `copy(a[0:n])` | Reservar y copiar | Copiar y liberar | Modificar un vector existente |
| `copyin(a[0:n])` | Reservar y copiar | Liberar sin copiar | Entrada de sólo lectura |
| `copyout(a[0:n])` | Reservar sin copiar | Copiar y liberar | Resultado calculado desde cero |
| `create(a[0:n])` | Reservar sin copiar | Liberar sin copiar | Temporal que sólo se usa en GPU |
| `present(a[0:n])` | Utilizar reserva existente | No copia ni libera por sí sola | Reutilizar datos en otro kernel |

```text
                 ENTRADA             GPU            SALIDA
copy       RAM ────────→ [ a_D ] ────────→ RAM
copyin     RAM ────────→ [ a_D ] ──X       (no devuelve datos)
copyout    RAM    X───→ [ a_D ] ────────→ RAM
create     RAM    X───→ [ a_D ] ──X
present                  [ a_D ya existente ]
```

`X` = no se realiza esa copia. En `copyout` y `create`, el contenido inicial de la reserva no está definido; hay que escribirlo antes de leerlo. `copyin` no convierte el dato en constante: se puede modificar en device, pero no se copia de vuelta automáticamente. Si el dato ya estaba presente en una región exterior, las reglas de vida útil evitan normalmente repetir las reservas/copias. Aquí se estudia el caso simple.

#### Ejemplo: modificar un vector (`copy`)

```c
#include <stdio.h>
int main(void) {
    int n = 4;
    int a[4] = {1, 2, 3, 4};
    #pragma acc parallel loop copy(a[0:n])
    for (int i = 0; i < n; i++) a[i] += 10;
    for (int i = 0; i < n; i++) printf("%d ", a[i]);
    printf("\n");
    return 0;
}
```

```text
RAM:  [1 2 3 4]  ── H→D ─→  GPU: [1 2 3 4]
                                        +10
RAM:  [11 12 13 14] ← D→H ─ GPU: [11 12 13 14]
```

Si usáramos sólo `copyin`, el cálculo modificaría la copia GPU, pero no recuperaría el resultado en la RAM en el modelo de memorias separadas. El modo host de GCC no reproduce esta separación física; no sirve para demostrar ese efecto.

#### Regiones de datos: dos kernels sin copias intermedias

**Definición (región `data`).** Bloque de código que controla la vida útil de reservas en GPU; no es una orden de ejecutar código en GPU. Dentro del bloque puede haber código CPU y regiones de cómputo GPU.

Problema: $c=a+b$ y después $c\leftarrow2c$.

```c
#include <stdio.h>
int main(void) {
    int n = 4;
    float a[4] = {2, 3, 1, 4};
    float b[4] = {5, 1, 6, 2};
    float c[4];

    #pragma acc data copyin(a[0:n], b[0:n]) copyout(c[0:n])
    {
        #pragma acc parallel loop present(a[0:n], b[0:n], c[0:n])
        for (int i = 0; i < n; i++) c[i] = a[i] + b[i];

        #pragma acc parallel loop present(c[0:n])
        for (int i = 0; i < n; i++) c[i] *= 2.0f;
    }
    for (int i = 0; i < n; i++) printf("%g ", c[i]);
    printf("\n");
    return 0;
}
```

| Momento | RAM | GPU |
|---|---|---|
| Antes de `data` | `a`, `b` inicializados; `c` sin inicializar | Sin reservas |
| Entrada a `data` | Sin cambios | Copias de `a`, `b`; reserva para `c` |
| Fin del primer bucle | `c` aún sin actualizar | `c = [7,4,7,6]` |
| Fin del segundo bucle | `c` aún sin actualizar | `c = [14,8,14,12]` |
| Salida de `data` | `c = [14,8,14,12]` | Reservas liberadas |

```text
Sin región data exterior (si copiamos c en ambas etapas):
CPU   a,b ───────→ | GPU kernel 1 | ──c──→ CPU ──c──→ | GPU kernel 2 | ──c──→ CPU

Con región data exterior:
CPU   a,b ───────→ | GPU kernel 1 | ──c en GPU──→ | GPU kernel 2 | ──c──→ CPU
                   └──────────────── región data ────────────────┘
```

Para $n$ floats de 4 bytes, en el primer esquema transferimos $5(4n)=20n$ bytes (dos entradas, dos copias intermedias y una salida). En el segundo, $3(4n)=12n$ bytes. Ahorro: $8n$ bytes, sin cambiar el algoritmo. Este es un cálculo ideal de tráfico explícito, no una medición.

#### `enter data`, `exit data` y `update`

`data { ... }` delimita la vida útil mediante llaves. `enter data` y `exit data` permiten reservar y liberar en lugares distintos del programa, incluso funciones diferentes.

```c
#include <stdio.h>
int main(void) {
    int n = 4;
    int a[4] = {1, 2, 3, 4};
    int b[4];
    #pragma acc enter data copyin(a[0:n]) create(b[0:n])

    #pragma acc parallel loop present(a[0:n], b[0:n])
    for (int i = 0; i < n; i++) b[i] = 2*a[i];

    #pragma acc update host(b[0:n])
    printf("Primer resultado: %d\n", b[0]);  // 2

    a[0] = 10;  // modificación de la copia CPU
    #pragma acc update device(a[0:1])

    #pragma acc parallel loop present(a[0:n], b[0:n])
    for (int i = 0; i < n; i++) b[i] = 2*a[i];

    #pragma acc exit data copyout(b[0:n]) delete(a[0:n])
    for (int i = 0; i < n; i++) printf("%d ", b[i]);
    printf("\n");
    return 0;
}

```

| Momento | RAM (Host) | GPU (Device) |
|---|---|---|
| Antes de `enter data` | `a = [1,2,3,4]` <br> `b = [?,?,?,?]` | Sin reservas |
| `enter data copyin(a) create(b)` | Sin cambios | `a = [1,2,3,4]` <br> `b = [?,?,?,?]` |
| Fin del primer bucle | Sin cambios | `a = [1,2,3,4]` <br> **`b = [2,4,6,8]`** |
| `update host(b)` | `a = [1,2,3,4]` <br> **`b = [2,4,6,8]`** | Sin cambios |
| `a[0] = 10` (CPU) | **`a = [10,2,3,4]`** <br> `b = [2,4,6,8]` | `a = [1,2,3,4]` <br> `b = [2,4,6,8]` |
| `update device(a[0:1])` | Sin cambios | **`a = [10,2,3,4]`** <br> `b = [2,4,6,8]` |
| Fin del segundo bucle | `a = [10,2,3,4]` <br> `b = [2,4,6,8]` | `a = [10,2,3,4]` <br> **`b = [20,4,6,8]`** |
| `exit data copyout(b) delete(a)` | `a = [10,2,3,4]` <br> **`b = [20,4,6,8]`** | Reservas liberadas |

`?` indica memoria reservada pero no inicializada. La negrita indica los arrays cuyo contenido cambia en cada paso.

En el modelo de memorias separadas, modificar un array en host no modifica su copia en device, ni viceversa. Las directivas `update host` y `update device` permiten sincronizar sus contenidos sin liberar las reservas de memoria.

Resultado final: `20 4 6 8`.

```text
enter data  → reservar a_D, b_D; copiar a_H a a_D
kernel 1    → b_D = 2*a_D
update host → b_H ← b_D, sin liberar b_D
CPU         → a_H[0] = 10
update device → a_D[0] ← a_H[0], sin nueva reserva
kernel 2    → b_D = 2*a_D
exit data   → b_H ← b_D; liberar b_D y a_D
```

`delete` libera el mapping cuando corresponde sin copiar de vuelta. No confundir `update` con una reserva nueva: actualiza una asociación existente.

### 10.4. Atomic, reduction y async

> **Conecta con:** [5.4 carreras](#54-arrays-auxiliares-y-última-iteración) · [6.4 atomic](#64-sincronización) · [4.4 reducción](#44-reducción-y-prefijos-paralelos) · [7.5 operaciones no bloqueantes](#75-comunicación-no-bloqueante) · [10.3 gestión de datos](#103-gestión-de-datos) · [↑ Índice](#índice)

#### Reducción (`reduction`)

**Definición.** Una reducción combina $n$ elementos mediante un operador asociativo $\star$ para obtener un único resultado:

$$r=a_0\star a_1\star\cdots\star a_{n-1}.$$

La asociatividad permite calcular resultados parciales independientemente y combinarlos después. Véase [4.4. Árbol de reducción](#44-reducción-y-prefijos-paralelos).

| Operación | Expresión | Cláusula OpenACC | Elemento neutro matemático |
|---|---|---|---|
| Suma | $\sum_i a_i$ | `reduction(+:s)` | $0$ |
| Producto | $\prod_i a_i$ | `reduction(*:p)` | $1$ |
| Máximo | $\max_i a_i$ | `reduction(max:m)` | $-\infty$ |
| Mínimo | $\min_i a_i$ | `reduction(min:m)` | $+\infty$ |

**Ejemplo:** calcular la suma de los elementos de un vector.

```c
#include <stdio.h>

int main(void) {
    int n = 4;
    int a[4] = {3, 1, 7, 0};
    int s = 0;

    #pragma acc parallel loop copyin(a[0:n]) reduction(+:s)
    for (int i = 0; i < n; i++)
        s += a[i];

    printf("%d\n", s);
    return 0;
}
```

Resultado: `11`.

La cláusula `reduction(+:s)` permite utilizar acumuladores privados, inicializados a cero, y combinar sus valores al finalizar el bucle.

Supongamos que utilizamos cuatro threads:

```text
                    a = [3, 1, 7, 0]
                         │  │  │  │
                         ▼  ▼  ▼  ▼

FASE 1: ACUMULACIÓN PRIVADA

       Thread 0    Thread 1    Thread 2    Thread 3
      ┌────────┐  ┌────────┐  ┌────────┐  ┌────────┐
      │ s₀ = 0 │  │ s₁ = 0 │  │ s₂ = 0 │  │ s₃ = 0 │
      │    +3  │  │    +1  │  │    +7  │  │    +0  │
      │    ↓   │  │    ↓   │  │    ↓   │  │    ↓   │
      │ s₀ = 3 │  │ s₁ = 1 │  │ s₂ = 7 │  │ s₃ = 0 │
      └────┬───┘  └────┬───┘  └────┬───┘  └────┬───┘
           │           │           │           │
FASE 2: COMBINACIÓN DE PARCIALES
           │           │           │           │
           └─────┬─────┘           └─────┬─────┘
                 ▼                       ▼
           ┌───────────┐           ┌───────────┐
           │ 3 + 1 = 4 │           │ 7 + 0 = 7 │
           └─────┬─────┘           └─────┬─────┘
                 │                       │
                 └───────────┬───────────┘
                             ▼
                      ┌────────────┐
                      │ 4 + 7 = 11 │
                      └──────┬─────┘
                             │
                      GPU → CPU
                             ▼
                          s = 11
```

El árbol representa una posible estrategia de combinación; OpenACC se encarga de implementarla automáticamente.

**¿Y si hay más elementos que threads?**

Cada thread puede acumular varias contribuciones antes de la combinación final. Por ejemplo, con ocho elementos y cuatro threads:

```text
a = [3, 1, 7, 0, 4, 1, 6, 3]

Thread 0:  s₀ = 0 → 3 → 7  ──┐
Thread 1:  s₁ = 0 → 1 → 2  ──┴─→  9 ──┐
                                        ├──→ 25
Thread 2:  s₂ = 0 → 7 → 13 ──┬─→ 16 ──┘
Thread 3:  s₃ = 0 → 0 → 3  ──┘
```

**¿Por qué necesitamos `reduction`?** Sin esta cláusula, no se garantiza que los acumuladores privados se combinen correctamente. Si utilizáramos un único acumulador compartido, además, podrían producirse [race conditions](#54-arrays-auxiliares-y-última-iteración).

**Ventaja matemática.** Para $n=2^k$ elementos:

| | Reducción secuencial | Reducción en árbol |
|---|---:|---:|
| Operaciones totales | $n-1$ | $n-1$ |
| Profundidad | $O(n)$ | $O(\log n)$ |

No reducimos el número de operaciones necesarias para combinar los elementos, sino el número de etapas dependientes.

**Observación:** en coma flotante, el cambio de orden de las operaciones puede producir diferencias de redondeo respecto de la versión secuencial.
#### Atomic (`atomic`)

**Definición.** Una operación atómica es una operación sobre una posición de memoria que se realiza de forma indivisible respecto de otras operaciones atómicas sobre esa misma posición.

Veamos primero qué problema resuelve.

##### Ejemplo: contar las apariciones de cada elemento

Sea el vector $a=(0,1,0,0)$. Queremos construir un histograma $h$:

$$h_j=\#\{i:a_i=j\}.$$

Es decir, `h[0]` cuenta cuántos ceros hay y `h[1]` cuántos unos hay.

```text
             a = [ 0   1   0   0 ]
                   │   │   │   │
                   │   │   │   │
                   ▼   │   ▼   ▼
                  ┌┴───│───┴───┴┐
                  │    │        │
                  ▼    ▼        │
               ┌─────┬─────┐    │
               │  3  │  1  │◄───┘
               └─────┴─────┘
                 h[0]  h[1]
```

En C secuencial:

```c
int a[4] = {0, 1, 0, 0};
int h[2] = {0, 0};

for (int i = 0; i < 4; i++)
    h[a[i]]++;
```

| Iteración | `a[i]` | Operación | Estado de `h` |
|---|---:|---|---|
| Inicial | — | — | `[0,0]` |
| `i=0` | 0 | `h[0]++` | `[1,0]` |
| `i=1` | 1 | `h[1]++` | `[1,1]` |
| `i=2` | 0 | `h[0]++` | `[2,1]` |
| `i=3` | 0 | `h[0]++` | `[3,1]` |

##### ¿Qué problema aparece al paralelizar?

Supongamos que asignamos una iteración a cada thread.

```text
Thread 0: i=0 → a[0]=0 → h[0]++
Thread 1: i=1 → a[1]=1 → h[1]++
Thread 2: i=2 → a[2]=0 → h[0]++
Thread 3: i=3 → a[3]=0 → h[0]++
```

Los threads 0, 2 y 3 quieren modificar la misma posición de memoria: `h[0]`.

Aunque `h[0]++` sea una única instrucción en C, conceptualmente requiere tres operaciones:

1. Leer `h[0]`.
2. Sumarle 1.
3. Escribir el nuevo valor de `h[0]`.

Si estas operaciones se intercalan entre threads, pueden perderse incrementos.

```text
SIN ATOMIC

Tiempo ↓     Thread 0       Thread 2       Thread 3
             ────────       ────────       ────────

Lectura      lee 0          lee 0          lee 0
                │              │              │
Cálculo       0+1=1          0+1=1          0+1=1
                │              │              │
Escritura    escribe 1      escribe 1      escribe 1

                    Resultado posible:
                         h[0] = 1

                    Resultado esperado:
                         h[0] = 3
```

Tenemos una [race condition](#54-arrays-auxiliares-y-última-iteración).

##### Solución: `atomic update`

```c
#include <stdio.h>

int main(void) {
    int n = 4;
    int a[4] = {0, 1, 0, 0};
    int h[2] = {0, 0};

    #pragma acc parallel loop copyin(a[0:n]) copy(h[0:2])
    for (int i = 0; i < n; i++) {

        #pragma acc atomic update
        h[a[i]]++;
    }

    printf("%d %d\n", h[0], h[1]);
    return 0;
}
```

Resultado: `3 1`.

La directiva `atomic update` garantiza que cada incremento sea indivisible respecto de los demás incrementos atómicos sobre esa misma posición.

Un posible orden de ejecución es:

```text
CON ATOMIC

               h[0] = 0                   h[1] = 0
                   │                          │
                   ▼                          ▼
            ┌──────────────┐           ┌──────────────┐
 Thread 0   │ leer 0       │  Thread 1 │ leer 0       │
            │ sumar 1      │           │ sumar 1      │
            │ escribir 1   │           │ escribir 1   │
            └──────┬───────┘           └──────┬───────┘
                   │                          │
                   ▼                          ▼
            ┌──────────────┐               h[1] = 1
 Thread 2   │ leer 1       │
            │ sumar 1      │
            │ escribir 2   │
            └──────┬───────┘
                   │
                   ▼
            ┌──────────────┐
 Thread 3   │ leer 2       │
            │ sumar 1      │
            │ escribir 3   │
            └──────┬───────┘
                   │
                   ▼
                h[0] = 3

             RESULTADO: h = [3,1]
```

**Importante:** no estamos serializando todo el bucle. Únicamente garantizamos que las actualizaciones sobre una misma posición sean indivisibles.

El thread 1 puede actualizar `h[1]` mientras otro thread actualiza `h[0]`. Tampoco se garantiza el orden en que se realizan los incrementos sobre `h[0]`.

##### Diferencia entre `atomic` y `reduction`

```text
ATOMIC                        REDUCTION

 T0   T1   T2   T3             T0   T1   T2   T3
  │    │    │    │              │    │    │    │
  └────┴─┬──┴────┘             s₀   s₁   s₂   s₃
         ▼                      │    │    │    │
   ┌───────────┐                └────┴─┬──┴────┘
   │ Variable  │                       ▼
   │ compartida│                Combinar parciales
   └───────────┘                       │
                                       ▼
                                  Resultado final
```

| | `atomic` | `reduction` |
|---|---|---|
| Acumuladores | Compartidos | Privados durante el cálculo |
| Actualización | En cada iteración | Combinación de parciales al final |
| Competencia por memoria | Puede ser elevada | Menor durante la acumulación |
| Ejemplo típico | Histograma | Suma global, máximo, mínimo |

Si muchos threads necesitan actualizar una misma posición, `atomic` puede convertirse en un cuello de botella. Para una suma global, normalmente es preferible `reduction`.

##### Variantes de `atomic`

| Directiva | Operación protegida |
|---|---|
| `atomic update` | Actualización de una variable |
| `atomic read` | Lectura |
| `atomic write` | Escritura |
| `atomic capture` | Actualización y obtención del valor anterior o posterior |

Una operación atómica no constituye una barrera: los demás threads no tienen que esperar a que todos alcancen ese punto.
#### Async y wait

**Definición (ejecución asíncrona).** El host puede continuar ejecutando instrucciones antes de que termine una operación enviada al dispositivo. Una cola (*queue*) ordena operaciones enviadas con el mismo identificador; colas distintas pueden permitir solapamiento, no lo garantizan.

Por defecto, las regiones anteriores son síncronas con respecto a CPU. Con `async(1)`, la CPU puede realizar trabajo independiente y sincronizarse posteriormente mediante `wait(1)`.

```c
#include <stdio.h>
int main(void) {
    int n = 4;
    int a[4] = {1, 2, 3, 4};
    int b[4];
    #pragma acc data copyin(a[0:n]) create(b[0:n])
    {
        #pragma acc parallel loop present(a[0:n], b[0:n]) async(1)
        for (int i = 0; i < n; i++) b[i] = 2*a[i];

        #pragma acc update host(b[0:n]) async(1)
        printf("CPU: trabajo independiente\n");
        #pragma acc wait(1)
        printf("Resultado: %d\n", b[0]);
    }
    return 0;
}
```

```text
Tiempo →
CPU:  lanzar kernel ─ encolar copia ─ printf independiente ─ wait(1) ─ leer b_H
             │              │                                  ↑
GPU:         └─ [ kernel ] ─┴─ [ copia GPU→RAM ] ───────────────┘
                   operaciones ordenadas en cola 1
```

`wait(1)` garantiza que las operaciones previas de esa cola han terminado antes de leer `b`. `wait` sin argumentos espera todas las colas pertinentes. El ejemplo no pretende medir solapamiento; muestra la relación de dependencias. No introducir `async` hasta que la versión síncrona funcione correctamente.

### 10.5. Compilación y verificación

> **Conecta con:** [10.1 primer programa](#101-modelo-de-programación) · [10.2 directivas](#102-compute-constructs-parallel-y-kernels) · [10.3 transferencias](#103-gestión-de-datos) · [14.1 acceso remoto](#141-acceso-remoto-y-recursos) · [14.2 comandos SLURM](#142-comandos-principales) · [14.6 ejemplo GPU](#146-ejemplo-gpu) · [3.5 medir](#35-medición-experimental) · [↑ Índice](#índice)

#### Ejecución real en Aolin (UAB), de principio a fin

**1. Desde tu ordenador:** conéctate a la VPN XPV de la UAB. Abre Bash en la carpeta local de `suma.c`. Usa tu usuario institucional real en lugar del texto `TU_USUARIO`.

```bash
ssh -p 54022 TU_USUARIO@aolin-login.uab.es
```

Ahora el terminal ejecuta los comandos en el login node, no en tu ordenador. Crea una carpeta remota:

```bash
mkdir -p ~/openacc
exit
```

De vuelta en Bash local, sube el archivo (`scp` utiliza `-P` mayúscula para el puerto):

```bash
scp -P 54022 suma.c TU_USUARIO@aolin-login.uab.es:~/openacc/
ssh -p 54022 TU_USUARIO@aolin-login.uab.es
cd ~/openacc
ls
```

**2. En el login node:** crea `run.sh` (por ejemplo con `nano run.sh`) con este contenido. Se conserva la configuración de GPU y módulos del script entregado para Laplace, añadiendo una task explícita y comprobaciones básicas.

```bash
#!/bin/bash
#SBATCH --job-name=acc_suma
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --partition=cuda-ext.q
#SBATCH --gres=gpu:GeForceRTX5070:1
#SBATCH --output=slurm-%j.out

set -e
module load cuda
module load nvhpc

hostname
nvidia-smi
nvc --version
nvc -O2 -acc=gpu -Minfo=all suma.c -o suma
./suma
```

| Línea | Qué significa |
|---|---|
| `-N 1` | Un nodo de cálculo (un ordenador). |
| `-n 1` | Una task de CPU; nuestro programa tiene un proceso host. |
| `--partition=cuda-ext.q` | Cola GPU accesible remotamente. |
| `--gres=gpu:GeForceRTX5070:1` | Reserva una GPU de ese modelo, según `run.sh` de la práctica. |
| `--output=slurm-%j.out` | Archivo de salida del job; `%j` se sustituye por su identificador. |
| `set -e` | Si una orden falla, el script se detiene. |
| `module load cuda`, `module load nvhpc` | Configuran las herramientas instaladas en el clúster para esa sesión. |
| `nvidia-smi` | Identifica la GPU visible y su estado. |
| `nvc ...` | Compila C y las regiones OpenACC para GPU. |
| `./suma` | Ejecuta el programa en el nodo asignado. |

La guía de SLURM también permite `--gres=gpu:1` si no es obligatorio un modelo concreto. No modificar manualmente `CUDA_VISIBLE_DEVICES`: SLURM gestiona los dispositivos visibles. La disponibilidad actual de nodos, modelos y módulos debe comprobarse en Aolin (`sinfo`, `module avail`); el script reproduce los requisitos del material, no una prueba en vivo.

**3. Enviar el trabajo y consultar resultados:**

```bash
sbatch run.sh
squeue -u "$USER"
```

Si `sbatch` responde, por ejemplo, `Submitted batch job 12345`, consultar una vez creado el archivo:

```bash
cat slurm-12345.out
```

El identificador real será distinto. `sbatch` envía el script a SLURM y retorna; no ejecuta el cálculo directamente en el login node. `bash run.sh` no sustituye a `sbatch run.sh`: Bash ignoraría las líneas `#SBATCH` como comentarios.

```text
Terminal local       Login node          SLURM             Nodo con GPU
ssh ────────────────→ sbatch run.sh ────→ cola
                                         │ reserva
                                         └────────────────→ module load
                                                            nvc suma.c
                                                            ./suma
                                                              │ CPU
                                                              └──→ GPU kernel
cat slurm-ID.out ←── archivo de salida ←─────────────────── printf
```

Para recuperar el archivo en tu ordenador, desde la terminal local:

```bash
scp -P 54022 TU_USUARIO@aolin-login.uab.es:~/openacc/slurm-12345.out .
```

#### Cómo saber si realmente se ha paralelizado

Hay dos comprobaciones distintas: compilación y ejecución.

| Comprobación | Qué buscamos |
|---|---|
| `nvc -acc=gpu -Minfo=all ...` | Informe: código GPU generado, reparto gang/vector, reducciones, transferencias implícitas, dependencias. |
| `nvidia-smi` en el nodo reservado | GPU disponible para el job. Por sí solo no demuestra que el programa la use. |
| Ejecución con `NVCOMPILER_ACC_NOTIFY=3 ./suma` | En NVIDIA HPC SDK, informa de lanzamientos de kernels y transferencias (ampliación práctica de diagnóstico). |
| Resultados | Coinciden con la versión secuencial. |

Ejemplo **esquemático**, no salida exacta de una compilación real:

```text
suma.c: ... Generating NVIDIA GPU code
        ... loop gang, vector(...)
        ... Generating copyin(...)
        ... Generating copyout(...)
7 4 7 6
```

Si el compilador informa de una dependencia que impide paralelizar, estudiar primero el bucle ([5.1](#51-dependencias-dentro-y-entre-iteraciones)), no añadir `independent` a ciegas. `-Minfo=accel` limita la información a aceleración; `-Minfo=all` incluye otras optimizaciones.

#### De los ejemplos a Laplace

En [Jacobi](#133-jacobi-error-y-dependencias), la iteración $k+1$ depende de la $k$, pero las actualizaciones de las celdas interiores dentro de una iteración son independientes si se lee `A` y se escribe `Anew`. Por ello se paralelizan los bucles espaciales, no el `while` de convergencia.

```text
CPU: while (error > tol && iter < iter_max)
         │
         ├─ GPU: actualizar celdas de Anew desde A (parallel loop collapse(2))
         ├─ GPU: calcular error máximo (reduction(max:error))
         ├─ GPU: copiar Anew a A o gestionar intercambio de buffers
         └─ CPU: comprobar condición de parada
         ↺
```

La región de datos debe abarcar las iteraciones para evitar copiar matrices completas en cada paso. Si el control de convergencia está en CPU, sólo necesitamos recuperar el escalar del error en cada vuelta. La estrategia exacta de buffers y error debe conservar las condiciones de contorno y el criterio del código base. Ver [13.3](#133-jacobi-error-y-dependencias) y [13.4](#134-paralelizar-laplace).

Para la práctica, el `run.sh` original compila `laplace.c` con `nvc -acc=gpu laplace.c -Minfo=all -o main` y ejecuta `time ./main 5000 5000`. Sustituir las dimensiones para pruebas pequeñas si el programa admite esos argumentos; usar el mismo tamaño, tolerancia y versión de optimización al comparar rendimiento. Para las pruebas de rendimiento desactivar los diagnósticos verbosos.

**Resumen operacional:** escribir C correcto → elegir bucle independiente → `parallel loop` → declarar entradas y salidas → compilar con `nvc -acc=gpu` → reservar GPU si es remota → ejecutar → validar resultados → medir y optimizar transferencias.

---

## 11. CUDA

[↑ Índice](#índice) · [11.1 Modelo](#111-modelo) · [11.2 Identificar el trabajo de cada thread](#112-identificar-el-trabajo-de-cada-thread) · [11.3 Reserva y transferencia de memoria](#113-reserva-y-transferencia-de-memoria) · [11.4 Cooperación y sincronización](#114-cooperación-y-sincronización) · [11.5 Reducción en CUDA](#115-reducción-en-cuda) · [11.6 El algoritmo importa](#116-el-algoritmo-importa)

*Fuentes de partida: `07gpu/CUDA.pdf`, pp. 4–34; `07gpu/Laplace - recommendations.pdf`, pp. 6–7; `07gpu/fire-gpu/Assignment_CUDA_firesim.pdf`, según el capítulo original. Los ejemplos desarrollados, las explicaciones de sintaxis y los diagramas adicionales son elaboraciones didácticas.*

En el capítulo anterior vimos que, con OpenACC, podíamos tomar un bucle escrito en C y pedirle al compilador que lo ejecutara en la GPU. CUDA nos permite realizar el mismo cálculo, pero tomando nosotros las decisiones que antes delegábamos: qué código se ejecuta en GPU, cuántos threads lanzamos, qué elemento calcula cada uno, dónde se almacenan los datos y cómo se coordinan los threads cuando necesitan cooperar.

Para entenderlo vamos a construir progresivamente un programa. Primero sumaremos dos vectores, un problema en el que cada elemento de salida se puede calcular de manera independiente. Después intentaremos sumar los elementos del vector resultante. Este segundo problema nos obligará a entender la memoria compartida, la sincronización y la reducción entre bloques. Finalmente veremos por qué la elección del algoritmo condiciona el rendimiento de la GPU.

### 11.1. Modelo

> **Conecta con:** [9.2 host y device](#92-host-y-device) · [9.3 jerarquía de ejecución](#93-thread-warp-block-y-grid) · [9.4 espacios de memoria](#94-jerarquía-de-memoria-de-gpu) · [10.1 contraste con OpenACC](#101-modelo-de-programación) · [↑ Índice](#índice)

#### Del bucle de C al kernel de CUDA

CUDA (*Compute Unified Device Architecture*) es la plataforma y modelo de programación de NVIDIA para realizar cálculos en GPU. Utilizaremos CUDA C++, es decir, C++ con extensiones específicas para programar el dispositivo. Muchas de las construcciones de C que ya conocemos, como `for`, `if`, punteros y arrays, siguen siendo válidas.

Supongamos que queremos calcular, dados dos vectores $a,b\in\mathbb{R}^n$,

$$c_i=a_i+b_i,\qquad i=0,\ldots,n-1.$$

En C secuencial escribiríamos:

```c
for (int i = 0; i < n; i++) {
    c[i] = a[i] + b[i];
}
```

La CPU va recorriendo el vector y calculando cada componente. En OpenACC añadíamos `#pragma acc parallel loop` delante del mismo bucle para que el compilador generara el código de GPU y repartiera las iteraciones. En CUDA cambiamos de perspectiva: en vez de escribir lo que hace el programa al recorrer todo el vector, escribimos qué tiene que hacer **un thread individual**.

Por ahora supongamos que tenemos cuatro elementos y que utilizaremos un único bloque de cuatro threads:

```cuda
__global__ void sumar(const float *a, const float *b, float *c) {
    int i = threadIdx.x;
    c[i] = a[i] + b[i];
}
```

Si estamos acostumbrados a C, esta función plantea varias preguntas: ¿qué es `__global__`?, ¿de dónde sale `threadIdx.x`?, ¿por qué ya no hay un `for`? Empecemos por la primera, porque es la que determina dónde se ejecuta todo lo demás.

#### Qué significa exactamente `__global__`

En un programa C ordinario, cuando `main()` llama a una función, esa función se ejecuta en la CPU. En CUDA necesitamos distinguir funciones que ejecuta la CPU de funciones que ejecuta la GPU. Para ello se utilizan **calificadores de funciones** (*function execution space specifiers*), que el compilador CUDA reconoce.

| Calificador | Quién puede invocar la función en el modelo básico | Dónde se ejecuta |
|---|---|---|
| `__host__` | CPU | CPU |
| `__device__` | Un thread GPU | GPU |
| `__global__` | CPU, mediante un lanzamiento | GPU, como kernel |
| `__host__ __device__` | CPU o un thread GPU | En el procesador desde el que se llama, con versiones compiladas para ambos |

Si no escribimos ningún calificador, una función ordinaria es `__host__` por defecto. Un kernel `__global__` debe tener tipo de retorno `void`. Existen mecanismos avanzados que permiten lanzar kernels desde GPU (*dynamic parallelism*), pero aquí estudiaremos el modelo habitual: el host lanza kernels al device.

Volvamos a la declaración:

```cuda
__global__ void sumar(const float *a, const float *b, float *c)
```

Podemos leerla de izquierda a derecha. `__global__` le dice al compilador que `sumar` es un kernel ejecutable en GPU. `void` indica que no devuelve un valor mediante `return`. `sumar` es el nombre que hemos elegido. Los argumentos son punteros a los arrays; `const float *a` indica que no modificaremos los elementos a través de ese puntero, mientras que `float *c` permite escribir en el array de salida.

**Un kernel es una función cuyo código se ejecuta una vez por cada thread lanzado.** Al declarar la función todavía no hemos creado ni lanzado ningún thread. Tampoco hemos reservado memoria de GPU. Sólo hemos definido qué instrucciones tendrá que ejecutar cada thread cuando se produzca el lanzamiento.

La declaración `__global__` no debe confundirse con otros usos de la palabra *global*:

- Una **variable global en C** se declara fuera de las funciones. Es una cuestión de ámbito y duración de una variable del lenguaje.
- La **global memory** de CUDA es un espacio de memoria de GPU accesible por todos los bloques. Es una cuestión de almacenamiento y acceso a los datos.
- El **índice global de un thread** es un número que construiremos para identificarlo dentro de todo el grid. Es una cuestión de reparto del trabajo.
- `__global__` delante de una función indica que es un **kernel**. No indica dónde se almacenan sus variables, ni convierte los datos en variables globales, ni sincroniza a todos los threads.

Son cuatro conceptos diferentes. En particular, podemos tener un kernel `__global__` con variables privadas por thread y con variables compartidas sólo dentro de un bloque.

#### Cómo se lanza un kernel: `<<<...>>>`

Desde `main()`, que sigue ejecutándose en CPU, escribimos:

```cuda
sumar<<<1, 4>>>(d_a, d_b, d_c);
```

La sintaxis tiene dos partes. Entre `<<<` y `>>>` especificamos la configuración de ejecución: aquí solicitamos un bloque con cuatro threads. Entre los paréntesis ordinarios pasamos los argumentos de la función. Los nombres `d_a`, `d_b` y `d_c` representan punteros a memoria de GPU; en [11.3](#113-reserva-y-transferencia-de-memoria) veremos cómo obtenerlos.

La CPU no ejecuta el cuerpo de `sumar`. Ordena a la GPU que lance cuatro instancias de ejecución del mismo código. Cada thread tiene su propio estado y evalúa `threadIdx.x`, que CUDA proporciona automáticamente, con un valor distinto.

```text
                  HOST: CPU
             main() ejecuta la orden
             sumar<<<1,4>>>(...)
                        │
                        ▼
                  DEVICE: GPU
              Block 0 (4 threads)
        ┌────────┬────────┬────────┬────────┐
        │ T0     │ T1     │ T2     │ T3     │
        │ i = 0  │ i = 1  │ i = 2  │ i = 3  │  variables privadas
        └───┬────┴───┬────┴───┬────┴───┬────┘
            ↓        ↓        ↓        ↓
  a:      [ 2 ]    [ 3 ]    [ 1 ]    [ 4 ]
            +        +        +        +
  b:      [ 5 ]    [ 1 ]    [ 6 ]    [ 2 ]
            ↓        ↓        ↓        ↓
  c:      [ 7 ]    [ 4 ]    [ 7 ]    [ 6 ]
           └──── arrays en global memory ───┘
```

Ahí está la razón por la que desaparece el `for`: las cuatro iteraciones que antes recorría la CPU ahora están representadas por cuatro threads. Todos ejecutan `c[i] = a[i] + b[i]`, pero cada uno tiene un `i` diferente. No son cuatro copias de los arrays; las direcciones que reciben apuntan a las mismas reservas de GPU.

#### `__device__`: una función auxiliar utilizada dentro de un kernel

Si quisiéramos separar la operación aritmética en otra función, podríamos escribir:

```cuda
__device__ float sumar_dos(float x, float y) {
    return x + y;
}

__global__ void sumar(const float *a, const float *b, float *c) {
    int i = threadIdx.x;
    c[i] = sumar_dos(a[i], b[i]);
}
```

A diferencia de `sumar`, `sumar_dos` no es un kernel. Es una función auxiliar que cada thread GPU llama de manera ordinaria y que puede devolver un `float`. No lanza más threads ni necesita `<<<...>>>`.

```text
CPU: main() ── sumar<<<1,4>>>(...) ──→ GPU
                                         ├─ T0: sumar_dos(a[0], b[0])
                                         ├─ T1: sumar_dos(a[1], b[1])
                                         ├─ T2: sumar_dos(a[2], b[2])
                                         └─ T3: sumar_dos(a[3], b[3])
```

Un kernel no devuelve el vector mediante `return`. En cambio, escribe el resultado en una zona de memoria de GPU que la CPU podrá recuperar posteriormente. Esto explica por qué los punteros son tan importantes en CUDA.

Hasta ahora hemos supuesto un único bloque. Para trabajar con vectores grandes necesitaremos varios bloques, y aparece un problema: `threadIdx.x` sólo identifica al thread dentro de su propio bloque.

### 11.2. Identificar el trabajo de cada thread

> **Conecta con:** [9.3 thread, warp, block, grid](#93-thread-warp-block-y-grid) · [2.4 índice row-major](#24-arrays-matrices-y-strings) · [5.1 iteraciones independientes](#51-dependencias-dentro-y-entre-iteraciones) · [12.2 coalescencia](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

#### Del índice local al índice global

Recordemos que un grid es el conjunto de bloques de un lanzamiento, y que un bloque es un grupo de threads que pueden cooperar. Supongamos que ahora tenemos 10 elementos y queremos lanzar 3 bloques de 4 threads:

```cuda
sumar<<<3, 4>>>(/* argumentos */);
```

Son 12 threads lanzados. Sin embargo, dentro de **cada** bloque, `threadIdx.x` vuelve a empezar en cero. Si conserváramos `int i = threadIdx.x`, los tres bloques intentarían calcular las mismas cuatro posiciones del vector y dejarían las otras seis sin calcular.

CUDA proporciona cuatro variables especiales, disponibles dentro del código GPU. No tenemos que declararlas ni pasarlas como argumentos:

| Variable | Qué representa | En el lanzamiento `<<<3,4>>>` |
|---|---|---|
| `threadIdx.x` | Posición del thread dentro de su bloque | 0, 1, 2 o 3 |
| `blockIdx.x` | Posición del bloque dentro del grid | 0, 1 o 2 |
| `blockDim.x` | Número de threads por bloque en x | 4 |
| `gridDim.x` | Número de bloques del grid en x | 3 |

`Idx` viene de *index* (posición); `Dim`, de *dimension* (tamaño). `.x` selecciona la componente x. CUDA también permite componentes `.y` y `.z` para geometrías de dos y tres dimensiones.

El truco consiste en asignar al bloque 0 las posiciones 0 a 3, al bloque 1 las posiciones 4 a 7 y al bloque 2 las posiciones 8 a 11. Si el bloque tiene $B$ threads, hay $bB$ posiciones antes del bloque de índice $b$. Sumando la posición local $t$ obtenemos:

$$i=bB+t.$$

En CUDA:

```cuda
int i = blockIdx.x * blockDim.x + threadIdx.x;
```

```text
                    GRID: 3 blocks × 4 threads
                   Block 0       Block 1       Block 2
blockIdx.x             0             1             2
threadIdx.x        0 1 2 3       0 1 2 3       0 1  2  3
b * B              0 0 0 0       4 4 4 4       8 8  8  8
índice global i    0 1 2 3       4 5 6 7       8 9 10 11
```

Por ejemplo, el thread de índice local 2 del bloque 1 obtiene `i = 1*4+2 = 6`. El thread de índice local 2 del bloque 2 obtiene `i = 2*4+2 = 10`. Aunque ambos tengan `threadIdx.x = 2`, son threads distintos.

**CUDA no proporciona una variable llamada `globalIdx` para esta numeración.** `i` es una variable ordinaria, privada de cada thread, que calculamos nosotros. El significado de *global* aquí es que identifica una posición en todo el grid de este lanzamiento, no en la memoria ni entre distintos lanzamientos.

#### Cuántos bloques necesitamos y por qué aparece `if (i < n)`

En el ejemplo tenemos 10 elementos, pero hemos lanzado 12 threads. Los threads 10 y 11 no tienen un elemento válido. Si escribieran `c[10]` o `c[11]`, accederían fuera del array. Añadimos una condición:

```cuda
__global__ void sumar(int n, const float *a, const float *b, float *c) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        c[i] = a[i] + b[i];
    }
}
```

Los 12 threads ejecutan el cálculo de `i` y evalúan la condición, pero sólo los primeros 10 acceden a los vectores.

Si queremos asignar un elemento a cada thread, elegimos primero el tamaño del bloque $B$ y después calculamos el número de bloques $G$ necesario:

$$G=\left\lceil\frac{n}{B}\right\rceil.$$

En C, la división entre enteros trunca el resultado. Para enteros positivos podemos obtener el redondeo hacia arriba mediante `(n+B-1)/B` (suponiendo que la suma no desborde el tipo entero).

```cuda
int B = 4;
int G = (n + B - 1) / B;
sumar<<<G, B>>>(n, d_a, d_b, d_c);
```

Con `n=10`, obtenemos `G=13/4=3`. Con `n=1000` y `B=256`, necesitamos 4 bloques, es decir, 1024 threads. En los dos ejemplos el `if` protege los elementos sobrantes. En la práctica, tamaños como 128 o 256 son puntos de partida habituales; cuatro threads por bloque se utilizan aquí para poder visualizar el reparto. Un bloque no puede superar los límites del dispositivo (habitualmente 1024 threads en total), y un múltiplo del tamaño de warp, 32, suele aprovechar mejor las posiciones de ejecución. La configuración óptima debe medirse.

Obsérvese que hemos definido cuántos threads **lanzamos**, no cuántos cores tiene la GPU. Podemos lanzar muchos más threads que unidades físicas de cálculo; el hardware va asignando los bloques a los recursos disponibles, como vimos en [9.3](#93-thread-warp-block-y-grid).

#### Un thread también puede procesar varios elementos

La fórmula anterior presupone un elemento por thread, pero no es una obligación de CUDA. Podemos conservar la misma identificación global y utilizar un bucle dentro del kernel. Es lo que llamábamos *grid-stride loop* en [9.2.4](#924-y-si-el-vector-tiene-más-de-cuatro-elementos).

```cuda
__global__ void sumar_stride(int n, const float *a,
                             const float *b, float *c) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    int salto = gridDim.x * blockDim.x;
    for (int j = i; j < n; j += salto) {
        c[j] = a[j] + b[j];
    }
}
```

Si lanzamos sólo 4 threads para 10 elementos, el salto vale 4:

```text
T0: c[0] → c[4] → c[8]
T1: c[1] → c[5] → c[9]
T2: c[2] → c[6]
T3: c[3] → c[7]
```

El bucle de cada thread es secuencial, pero los distintos threads pueden avanzar en paralelo. Todos los índices se cubren exactamente una vez. Así, en CUDA, el reparto del trabajo está determinado conjuntamente por la configuración de lanzamiento y por el código que escribimos dentro del kernel.

#### De un vector a una matriz: grids y bloques bidimensionales

Esta misma idea sirve para la matriz de Laplace. En lugar de identificar un elemento con un único índice `i`, resulta natural utilizar una fila y una columna. Podemos organizar tanto los bloques como sus threads en dos dimensiones.

```cuda
__global__ void duplicar_matriz(int n, int m,
                                const float *in, float *out) {
    int col = blockIdx.x * blockDim.x + threadIdx.x;
    int row = blockIdx.y * blockDim.y + threadIdx.y;
    if (row < n && col < m) {
        out[row*m + col] = 2.0f * in[row*m + col];
    }
}
```

En el host elegimos la geometría con `dim3`, un tipo de CUDA que almacena hasta tres dimensiones; las componentes que no especificamos valen 1:

```cuda
dim3 block(16, 16);  // 16 columnas × 16 filas = 256 threads por bloque
dim3 grid((m + 15) / 16, (n + 15) / 16);
duplicar_matriz<<<grid, block>>>(n, m, d_in, d_out);
```

En este ejemplo, cada bloque cubre un rectángulo de la matriz. `blockIdx.x` selecciona el rectángulo horizontalmente, `blockIdx.y` verticalmente, y `threadIdx.x`, `threadIdx.y` seleccionan la posición dentro del rectángulo. Hemos elegido x para las columnas e y para las filas; es una convención de nuestro código, no una obligación de CUDA.

Para visualizarlo usemos bloques de `dim3(3,2)` y una matriz de 5 filas y 7 columnas. Se necesitan `dim3(3,3)` bloques:

```text
           columnas →  0 1 2 | 3 4 5 | 6 · ·
       filas
         0             B(0,0) | B(1,0) | B(2,0)
         1             B(0,0) | B(1,0) | B(2,0)
                       -------+--------+-------
         2             B(0,1) | B(1,1) | B(2,1)
         3             B(0,1) | B(1,1) | B(2,1)
                       -------+--------+-------
         4             B(0,2) | B(1,2) | B(2,2)
         ·                ·   |    ·   |   ·

B(x,y): bloque responsable de la región.
·: posición fuera de la matriz, que se descarta con el if.
```

Por ejemplo, el thread `(threadIdx.x,threadIdx.y)=(2,1)` del bloque `(1,0)` calcula `col=1*3+2=5` y `row=0*2+1=1`. Su índice lineal es `1*7+5=12`.

¿Por qué `row*m+col` si hemos definido una geometría bidimensional? Porque `in` y `out` siguen siendo punteros a arrays lineales. El grid y los bloques organizan la **ejecución**; no transforman físicamente el almacenamiento de los datos. Como vimos en [2.4](#24-arrays-matrices-y-strings), una matriz de C almacenada por filas (*row-major*) sitúa los elementos consecutivos de una fila uno al lado del otro. Elegir x para las columnas también facilita los accesos contiguos de threads vecinos, cuestión que retomaremos al estudiar la coalescencia.

Ya sabemos qué hará cada thread y cómo lanzar los suficientes. Falta resolver un detalle esencial: ¿de dónde vienen los punteros `d_a`, `d_b` y `d_c`?

### 11.3. Reserva y transferencia de memoria

> **Conecta con:** [2.3 punteros](#23-punteros-y-paso-de-parámetros) · [2.4 malloc y tamaños en bytes](#24-arrays-matrices-y-strings) · [9.2 memoria host/device](#92-host-y-device) · [9.4 global memory](#94-jerarquía-de-memoria-de-gpu) · [10.3 copyin y copyout](#103-gestión-de-datos) · [7.5 finalización asíncrona](#75-comunicación-no-bloqueante) · [↑ Índice](#índice)

#### Dos memorias y dos conjuntos de punteros

En el modelo de GPU discreta estudiado en la asignatura, la CPU y la GPU disponen de memorias físicamente distintas. Si en `main()` declaramos `float a[10]`, hemos creado un array en RAM del host. No hemos creado automáticamente una copia en GPU. Con el modelo de reservas y copias explícitas que estamos utilizando, necesitamos reservar espacio en GPU y transferir los valores antes de lanzar el kernel.

```cuda
float a[10];   // Array en RAM de CPU
float *d_a;    // Variable puntero en CPU; todavía no apunta a una reserva válida
```

`d_` es únicamente una convención de nombres para indicar *device*. No es una palabra reservada de CUDA. Aunque `d_a` sea una variable declarada en CPU, después de reservar memoria contendrá una dirección de GPU. Distinguir el puntero de la región a la que apunta es el mismo principio que vimos en [2.3](#23-punteros-y-paso-de-parámetros).

Para reservar los diez floats en GPU usamos:

```cuda
size_t bytes = 10 * sizeof(float);
cudaMalloc((void **)&d_a, bytes);
```

`sizeof(float)` suele valer 4 bytes, por lo que estamos solicitando 40 bytes. `size_t` es el tipo empleado para expresar tamaños de objetos en bytes. El primer argumento parece más extraño: `&d_a` es la dirección de la variable puntero, no la dirección a la que apunta. `cudaMalloc` necesita modificar esa variable para escribir en ella la dirección de la reserva que acaba de crear. El cast `(void **)` adapta el argumento a la interfaz genérica de la función. La dirección del puntero es de tipo `float **` antes del cast.

```text
ANTES de cudaMalloc:
CPU RAM:  d_a [ sin dirección válida ]      GPU: sin reserva

DESPUÉS de cudaMalloc((void **)&d_a,40):
CPU RAM:  d_a [ dirección D ] ────────────→ GPU: [ ? ? ... ? ]
                                                    40 bytes
```

`cudaMalloc` devuelve un código de estado (`cudaError_t`); no devuelve el puntero como lo hace `malloc` de C. El puntero se obtiene a través de `&d_a`. Además, la reserva no inicializa el contenido. Para copiar los datos usamos:

```cuda
cudaMemcpy(d_a, a, bytes, cudaMemcpyHostToDevice);
```

Los argumentos son, en ese orden, destino, origen, número de bytes y dirección de transferencia. La operación conserva el array original de CPU. Si posteriormente modificamos la copia de GPU, la de CPU no se actualiza por sí sola en este modelo.

```cuda
cudaMemcpy(a, d_a, bytes, cudaMemcpyDeviceToHost);  // GPU → CPU
cudaMemcpy(d_b, d_a, bytes, cudaMemcpyDeviceToDevice); // GPU → GPU
cudaFree(d_a); // libera la reserva de GPU; no el array a de CPU
```

En el segundo ejemplo se presupone que `d_b` ya apunta a una reserva válida con capacidad suficiente. No debemos desreferenciar en CPU un puntero devuelto por `cudaMalloc` como si apuntara a RAM ordinaria; utilizamos las funciones CUDA para copiar sus datos. Existen otros modelos, como la memoria gestionada (*managed memory*), pero no son necesarios para entender estas prácticas.

#### Entonces, ¿dónde aparece realmente la global memory?

La reserva realizada con `cudaMalloc` es memoria global del dispositivo. En el modelo físico de [9.4](#94-jerarquía-de-memoria-de-gpu) está respaldada por la VRAM de GPU, aunque los accesos pueden servirse desde las cachés. Todos los bloques que reciben el puntero pueden acceder a la misma reserva. Eso permite que el bloque 0 escriba las primeras posiciones de `d_c`, el bloque 1 las siguientes y así sucesivamente.

Podemos distinguir tres conceptos observando un mismo kernel:

```cuda
__global__ void ejemplo(int n, float *a) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        float x = a[i];
        a[i] = 2.0f * x;
    }
}
```

`__global__` califica la **función**. `i` es el índice **global** calculado por cada thread y, como `x`, es una variable privada, normalmente almacenada en registros si el compilador así lo decide. `a[i]` representa un elemento de **global memory**, suponiendo que `a` apunta a una reserva de `cudaMalloc`. El parámetro puntero `a` es pasado por valor; compartir la dirección de un array no significa que las variables privadas de los threads se vuelvan compartidas.

También es posible declarar directamente variables de GPU con calificadores especiales:

| Declaración | Significado |
|---|---|
| `float x;` dentro de un kernel | Variable privada por thread, normalmente en registros (puede acabar en local memory). |
| `__shared__ float s[256];` dentro de un kernel | Un array por bloque, compartido por los threads de ese bloque. |
| `__device__ float total;` a nivel de archivo | Variable residente en global memory de GPU, accesible desde código device. |
| `__constant__ float coef;` a nivel de archivo | Variable en el espacio de memoria constante, de sólo lectura desde kernels. |

Las dos últimas son ejemplos de símbolos de GPU; el host puede inicializarlos mediante funciones apropiadas, como `cudaMemcpyToSymbol`. No hacen falta para nuestros arrays dinámicos, que ya están en global memory gracias a `cudaMalloc`. Nótese que `__device__` tiene un significado diferente según aparezca delante de una función o en una declaración de variable.

#### Programa completo: seguir la suma desde `main()` hasta la GPU

Ya podemos reunir todo lo anterior. Guardamos el siguiente programa como `suma.cu`:

```cuda
#include <stdio.h>
#include <stdlib.h>
#include <cuda_runtime.h>

// Auxiliar de CPU: comprueba el estado devuelto por una llamada CUDA.
void comprobar(cudaError_t estado) {
    if (estado != cudaSuccess) {
        fprintf(stderr, "Error CUDA: %s\n", cudaGetErrorString(estado));
        exit(EXIT_FAILURE);
    }
}

// GPU: cada thread calcula una componente del vector.
__global__ void sumar(int n, const float *a, const float *b, float *c) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) c[i] = a[i] + b[i];
}

// CPU: prepara datos, lanza el kernel y recoge el resultado.
int main(void) {
    const int n = 10;
    float a[10], b[10], c[10];
    for (int i = 0; i < n; i++) {
        a[i] = (float)i;
        b[i] = 2.0f * i;
    }

    float *d_a, *d_b, *d_c;
    size_t bytes = (size_t)n * sizeof(float);

    comprobar(cudaMalloc((void **)&d_a, bytes));
    comprobar(cudaMalloc((void **)&d_b, bytes));
    comprobar(cudaMalloc((void **)&d_c, bytes));

    comprobar(cudaMemcpy(d_a, a, bytes, cudaMemcpyHostToDevice));
    comprobar(cudaMemcpy(d_b, b, bytes, cudaMemcpyHostToDevice));

    int B = 4;
    int G = (n + B - 1) / B;
    sumar<<<G, B>>>(n, d_a, d_b, d_c);
    comprobar(cudaGetLastError());
    comprobar(cudaDeviceSynchronize());

    comprobar(cudaMemcpy(c, d_c, bytes, cudaMemcpyDeviceToHost));
    for (int i = 0; i < n; i++) printf("%g ", c[i]);
    printf("\n");

    comprobar(cudaFree(d_a));
    comprobar(cudaFree(d_b));
    comprobar(cudaFree(d_c));
    return 0;
}
```

Sigamos el flujo. Al entrar en `main()` la CPU inicializa `a` y `b`. A continuación obtiene tres reservas en la GPU. Sólo copia `a` y `b` porque son las entradas; el kernel sobrescribirá completamente `d_c`, así que no hay razón para copiar el contenido inicial de `c`.

La CPU calcula `G=3`, lanza el kernel con 12 threads, comprueba los errores de lanzamiento y espera a que termine. Los primeros diez threads escriben en `d_c`. Finalmente copia los 40 bytes del resultado a RAM, imprime `c` y libera las reservas de GPU. El resultado esperado es `0 3 6 9 12 15 18 21 24 27`.

```text
CPU (RAM)                         GPU (global memory)
 a = [0,1,...,9]    ── H2D ──→     d_a = [0,1,...,9]
 b = [0,2,...,18]   ── H2D ──→     d_b = [0,2,...,18]
 c = [?,?,...]                     d_c = [?,?,...]  ← sólo reserva
                                       │
 sumar<<<3,4>>>(...) ──────────→        │  12 threads (10 útiles)
                                       ▼
 cudaDeviceSynchronize()           d_c = [0,3,...,27]
 c = [0,3,...,27]   ←─ D2H ────────┘
 printf(c[i])                      cudaFree: libera los tres arrays
```

Para compilar desde Bash en un entorno con CUDA Toolkit, driver y GPU NVIDIA compatibles:

```bash
nvcc suma.cu -o suma
./suma
```

`nvcc` reconoce los calificadores `__global__`, `__device__` y la sintaxis `<<<...>>>` y prepara código de host y device. Un compilador C ordinario como `gcc` no reconoce esas extensiones. En Aolin se debe ejecutar en un nodo con GPU reservada, como se explica en [14.6](#146-ejemplo-gpu). El resultado indicado es el esperado por cálculo, no una medición de ejecución del ejemplo.

#### Qué significa que el lanzamiento sea asíncrono

Cuando el host ejecuta `sumar<<<G,B>>>(...)`, normalmente recupera el control sin esperar a que los threads GPU terminen. El lanzamiento encola trabajo en un *stream* (una secuencia de operaciones del dispositivo). La CPU puede continuar ejecutando otras instrucciones independientes.

En el ejemplo usamos `cudaGetLastError()` inmediatamente después del lanzamiento para detectar posibles errores de configuración, y `cudaDeviceSynchronize()` para esperar el trabajo previo del dispositivo y detectar errores de ejecución. No son la misma operación. Una copia bloqueante de device a host, correctamente ordenada respecto del kernel, ya espera los datos necesarios; por eso la sincronización explícita anterior a la copia se incluye aquí para enseñar la diferencia y facilitar la comprobación de errores.

La configuración completa de lanzamiento tiene esta forma:

```cuda
kernel<<<grid, block, bytes_shared, stream>>>(argumentos);
```

Los dos últimos parámetros son opcionales: `bytes_shared` especifica memoria compartida dinámica **por bloque**, y `stream` determina en qué secuencia de operaciones se encola el kernel. Si se omiten, se utilizan cero bytes de shared dinámica y el stream por defecto. Veremos el tercer argumento en la reducción de [11.5](#115-reducción-en-cuda).

La correspondencia con OpenACC es ahora más clara:

| OpenACC | CUDA explícito |
|---|---|
| `copyin` | `cudaMalloc` + copia host → device |
| `create` | `cudaMalloc`, sin copia inicial |
| `copyout` | Reserva, copia device → host al final y liberación |
| `copy` | Reserva, copia de entrada, copia de salida y liberación |
| `parallel loop` | Definir un kernel, elegir su geometría y programar el reparto |
| Región `data` persistente | Mantener las reservas de GPU vivas durante varios lanzamientos |

La tabla describe la correspondencia conceptual cuando no existen asociaciones previas en OpenACC. Al igual que en [10.3](#103-gestión-de-datos), interesa no copiar de vuelta los arrays si otro kernel va a consumirlos inmediatamente. Podemos lanzar varios kernels consecutivos sobre `d_c` y recuperar sólo el resultado final. Dos kernels en el mismo stream se ejecutan en orden, de modo que el segundo puede consumir los resultados del primero sin que la CPU tenga que copiar los arrays o esperar explícitamente entre ambos.

Hasta aquí hemos trabajado con threads independientes. Pero ¿qué ocurre cuando todos necesitan colaborar para obtener un único resultado, como la suma de un vector o el error de convergencia de Laplace?

### 11.4. Cooperación y sincronización

> **Conecta con:** [9.3 bloque y warp](#93-thread-warp-block-y-grid) · [9.4 shared frente a global](#94-jerarquía-de-memoria-de-gpu) · [5.4 race condition](#54-arrays-auxiliares-y-última-iteración) · [6.4 barrera y atomic](#64-sincronización) · [10.4 atomic OpenACC](#104-atomic-reduction-y-async) · [↑ Índice](#índice)

#### Cuando los threads dejan de ser independientes

En la suma de vectores cada thread escribía una posición distinta de `c`. No importaba cuál terminaba primero: ningún thread necesitaba un resultado producido por otro. Por eso no utilizamos barreras ni operaciones atómicas.

Ahora queremos calcular un único escalar a partir del vector resultante:

$$S=\sum_{i=0}^{n-1} c_i.$$

Una primera idea sería reservar un `float` en la GPU, inicializarlo a cero y pedir a cada thread que sume su elemento. El siguiente kernel, sin embargo, es incorrecto:

```cuda
__global__ void sumar_mal(int n, const float *c, float *total) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) *total += c[i];  // ERROR: carrera de datos
}
```

Todos los threads pueden acceder a `*total` porque está en global memory. Pero poder acceder a un dato no significa poder modificarlo simultáneamente sin coordinación. La operación `*total += c[i]` comprende conceptualmente una lectura, una suma y una escritura. Dos threads podrían leer el mismo valor inicial y perder una de las contribuciones.

#### Primera solución: operaciones atómicas

CUDA proporciona `atomicAdd`, que realiza una actualización atómica sobre la dirección especificada:

```cuda
__global__ void sumar_atomic(int n, const float *c, float *total) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) atomicAdd(total, c[i]);
}
```

`total` ya es un puntero. Si quisiéramos actualizar la posición `j` de un array `v`, utilizaríamos `atomicAdd(&v[j], x)`. Como las actualizaciones atómicas se coordinan incluso entre bloques cuando operan sobre la misma dirección de global memory, ya no se pierden sumas (aunque el orden y el redondeo en coma flotante pueden variar).

Antes de lanzar el kernel, el host tendría que reservar e inicializar el escalar:

```cuda
float *d_total;
cudaMalloc((void **)&d_total, sizeof(float));
cudaMemset(d_total, 0, sizeof(float)); // pone a cero los bytes de la reserva
sumar_atomic<<<G, B>>>(n, d_c, d_total);
```

`cudaMemset` escribe un patrón de bytes; aquí todos los bytes a cero representan el `float` 0.0. No sirve en general para inicializar un array de floats a un valor numérico arbitrario. Se omiten las comprobaciones de errores en estos fragmentos para centrarnos en el mecanismo.

La solución atómica es correcta para nuestro propósito, pero si miles de threads intentan actualizar la misma dirección, las actualizaciones compiten entre sí. Podemos reducir esa contención si cada grupo calcula primero una suma parcial. Para ello necesitamos que los threads de cada bloque puedan compartir datos y esperar a los demás.

#### `__shared__`: memoria compartida dentro de un bloque

En [9.4](#94-jerarquía-de-memoria-de-gpu) distinguíamos la global memory, accesible desde todos los bloques, de la shared memory, que pertenece a un bloque. CUDA permite declarar esta última mediante `__shared__`.

```cuda
__global__ void ejemplo_shared(const float *a, float *partial) {
    __shared__ float s[4];
    int t = threadIdx.x;
    int i = blockIdx.x * blockDim.x + t;

    s[t] = a[i];
    __syncthreads();

    if (t == 0) {
        partial[blockIdx.x] = s[0] + s[1] + s[2] + s[3];
    }
}
```

Este ejemplo presupone exactamente 4 threads por bloque y un array de entrada con tantos elementos como threads lanzados. Supongamos que lanzamos `ejemplo_shared<<<2,4>>>(d_a,d_partial)` sobre ocho elementos. `d_partial` debe tener espacio para dos floats.

Al admitir cada bloque para ejecución, la GPU le asigna su propia región de shared memory. Por tanto, la declaración `__shared__ float s[4]` no crea un único array para todo el grid ni un array por thread. Crea **un array por bloque**, que dura mientras ese bloque se ejecuta. El thread de índice local 0 del bloque 0 escribe su `s[0]`; el thread de índice local 0 del bloque 1 escribe otro `s[0]` físicamente distinto. No se pisan entre sí.

```text
                  GLOBAL MEMORY: a
                  [3 1 7 0 | 4 1 6 3]
                   ↓ ↓ ↓ ↓   ↓ ↓ ↓ ↓
Block 0            T0 T1 T2 T3       Block 1: T0 T1 T2 T3
                   ↓ ↓ ↓ ↓                    ↓ ↓ ↓ ↓
Shared del B0:      [3 1 7 0]       Shared del B1: [4 1 6 3]
                    --------                      --------
                    barrera                       barrera
                    ↓                             ↓
                    T0 suma                       T0 suma
                    ↓                             ↓
GLOBAL: partial[0] = 11             partial[1] = 14
```

Hemos utilizado `t`, el índice local, para acceder a `s`, e `i`, el índice global, para acceder a `a`. Si usáramos `s[i]`, el bloque 1 intentaría acceder a posiciones 4 a 7 de un array que sólo tiene cuatro elementos. Esta distinción entre ambos índices es fundamental cuando introducimos shared memory.

#### `__syncthreads()`: por qué no basta con compartir memoria

¿Qué pasaría si elimináramos `__syncthreads()` del kernel anterior? El thread 0 podría empezar a sumar `s[0] + s[1] + s[2] + s[3]` antes de que los demás threads hubieran escrito sus valores. Tendríamos una dependencia RAW (*read after write*) sin resolver.

`__syncthreads()` es una barrera de bloque. Los threads esperan a que los demás threads participantes del mismo bloque alcancen la barrera; las escrituras previas en shared y global memory quedan visibles para los threads del bloque al continuar. No copia los datos a otra memoria ni devuelve un valor.

```text
Tiempo →
T0: escribe s[0] ──────┐
T1: escribe s[1] ──────┤
T2: escribe s[2] ──────┼─ __syncthreads() ──→ T0 puede leer los 4 valores
T3: escribe s[3] ──────┘
```

En este ejemplo todos los threads llegan a la barrera. Sería incorrecto colocarla únicamente dentro de `if (t == 0)`, porque los demás no participarían. En general, si una barrera está dentro de una condición, ésta debe evaluarse de manera uniforme en el bloque cuando los threads correspondientes deben alcanzarla. En las reducciones que estudiaremos, las barreras quedan fuera de las condiciones que seleccionan qué threads suman.

#### ¿Y cómo sincronizamos bloques distintos?

Aquí aparece una limitación importante del modelo habitual de CUDA: `__syncthreads()` no es una barrera del grid. El bloque 0 no espera al bloque 1, ni puede acceder a su shared memory. Incluso pueden ejecutarse en momentos diferentes si no caben simultáneamente en los recursos físicos disponibles.

Supongamos que el bloque 0 termina de calcular `partial[0]` y pretende leer inmediatamente `partial[1]`. Aunque ambos valores estén en global memory, no tenemos garantía de que el bloque 1 haya terminado. La accesibilidad de la memoria y la sincronización son problemas distintos.

La solución habitual es dividir el cálculo en etapas:

```text
Kernel 1:              Block 0 → partial[0]
                       Block 1 → partial[1]
                                │
                     FIN de todos los bloques
                                │
Kernel 2:             leer partial[0] y partial[1]
                                │
                                ▼
                            resultado
```

Si ambos kernels se lanzan en el mismo stream, CUDA garantiza que el segundo no empieza antes de que termine el primero. No es necesario insertar `cudaDeviceSynchronize()` entre ambos únicamente para respetar esa dependencia. La CPU sí deberá esperar cuando necesite leer el resultado. Existen mecanismos especiales de sincronización de grid, como los lanzamientos cooperativos, pero no los utilizamos aquí.

Conviene distinguir las siguientes operaciones:

| Operación | Alcance | Qué garantiza |
|---|---|---|
| `__syncthreads()` | Threads de un bloque | Barrera y visibilidad de accesos previos dentro del bloque |
| `atomicAdd()` | Una dirección de memoria | Actualización indivisible; no espera a todos los threads |
| Finalización de un kernel antes del siguiente, en el mismo stream | Todos los bloques del kernel anterior | Orden entre las dos etapas de cálculo |
| `cudaDeviceSynchronize()` | Host respecto al dispositivo | La CPU espera a que se complete el trabajo previo del dispositivo |

Ya hemos conseguido que cada bloque produzca un resultado parcial. Sin embargo, el thread 0 todavía suma los cuatro elementos secuencialmente. Si el bloque tiene 256 threads, estaríamos desaprovechando 255 durante esa fase. La idea de la reducción en árbol es distribuir también esas sumas.

### 11.5. Reducción en CUDA

> **Conecta con:** [4.4 árbol de reducción](#44-reducción-y-prefijos-paralelos) · [5.2 acumuladores privados](#52-reducción) · [9.4 shared memory](#94-jerarquía-de-memoria-de-gpu) · [11.2 índices y bloques](#112-identificar-el-trabajo-de-cada-thread) · [11.4 syncthreads](#114-cooperación-y-sincronización) · [12.2 divergencia y accesos a memoria](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

#### De una suma secuencial a un árbol paralelo

Queremos que varios threads colaboren para sumar un conjunto de elementos. La suma admite reagrupar las operaciones (matemáticamente es asociativa; la coma flotante introduce diferencias de redondeo). En lugar de que un thread acumule todos los valores, hacemos que distintos threads sumen parejas y después parejas de sumas parciales, tal como vimos en [4.4](#44-reducción-y-prefijos-paralelos).

Para un bloque de ocho threads y ocho valores, una estrategia es sumar primero los elementos separados por cuatro posiciones, después por dos y finalmente por una:

```text
Inicio:    [ 3  1  7  0  4  1  6  3 ]
             │  │  │  │  │  │  │  │
stride=4:    3+4  1+1  7+6  0+3     (T0,T1,T2,T3)
           [ 7  2 13  3  ·  ·  ·  · ]
                 ─── barrera ───
stride=2:    7+13  2+3               (T0,T1)
           [20  5  ·  ·  ·  ·  ·  · ]
                 ─── barrera ───
stride=1:    20+5                    (T0)
           [25  ·  ·  ·  ·  ·  ·  · ]
```

El punto indica un valor que ya no se utiliza, no una posición que se borra. En total hacemos siete sumas, pero distribuidas en tres etapas. Para un bloque de $B=2^k$ threads, la profundidad del árbol es $k=\log_2 B$ y se realizan $B-1$ sumas. Es la profundidad del cálculo, no una garantía de que el tiempo real sea proporcional únicamente a $\log_2 B$: también hay costes de memoria, barreras y ejecución.

#### Implementación del kernel, línea por línea

Utilizaremos este kernel para producir un parcial por bloque. Presupone un tamaño de bloque potencia de dos, un dato de entrada como máximo por thread y un grid suficientemente grande para cubrir los $n$ elementos:

```cuda
__global__ void reduce_sum(const float *a, float *partial, int n) {
    extern __shared__ float s[];
    unsigned int tid = threadIdx.x;
    unsigned int i = blockIdx.x * blockDim.x + tid;

    s[tid] = (i < n) ? a[i] : 0.0f;
    __syncthreads();

    for (unsigned int stride = blockDim.x / 2;
         stride > 0;
         stride >>= 1) {
        if (tid < stride) {
            s[tid] += s[tid + stride];
        }
        __syncthreads();
    }

    if (tid == 0) partial[blockIdx.x] = s[0];
}
```

**Primero: `extern __shared__ float s[];`.** Anteriormente declaramos `__shared__ float s[4]`, con tamaño fijado al compilar. Ahora queremos poder variar `B` sin cambiar el código del kernel. Esta declaración indica que el tamaño de shared memory se determinará al lanzar el kernel. No significa que el array sea global ni que se comparta entre bloques.

Desde la CPU escribimos:

```cuda
int B = 256;
int G = (n + B - 1) / B;
reduce_sum<<<G, B, B * sizeof(float)>>>(d_a, d_partial, n);
```

Ese tercer argumento reserva `B * sizeof(float)` bytes de shared dinámica para **cada bloque**, además de cualquier shared estática que utilice el kernel. Para `B=256` son 1024 bytes por bloque. El runtime de GPU gestiona esa memoria; no se utiliza `cudaMalloc` ni `cudaFree` para ella. En cambio, `d_a` y `d_partial` sí son reservas de global memory que prepara el host. `d_partial` debe tener capacidad para `G` floats.

**Segundo: `tid` e `i`.** `tid` identifica la posición del thread dentro del bloque y permite acceder a `s[tid]`. `i` identifica la posición en el conjunto de datos y permite acceder a `a[i]`. Los dos índices son privados de cada thread.

**Tercero: cargar los datos.** La expresión `condición ? valor_si_cierta : valor_si_falsa` es el operador condicional de C. Si `i<n`, leemos el elemento correspondiente de global memory y lo copiamos a shared memory. En caso contrario escribimos cero, el elemento neutro de la suma. Esto permite que todos los threads del último bloque participen, aun cuando algunos no tengan un dato de entrada válido.

```cuda
s[tid] = (i < n) ? a[i] : 0.0f;
__syncthreads();
```

No sería adecuado hacer `if (i >= n) return;` en este esquema y dejar que los otros threads redujeran posiciones de shared sin inicializar. Además, queremos que todos los threads del bloque participen en las barreras de la reducción.

**Cuarto: el bucle de reducción.** `stride` es la distancia entre las dos posiciones que combinamos. Comienza en `B/2`. La instrucción `stride >>= 1` desplaza los bits de un entero sin signo una posición hacia la derecha; aquí equivale a dividirlo por dos mediante división entera. Para `B=8`, los valores sucesivos son 4, 2, 1 y, por último, 0 (fin del bucle).

En cada etapa sólo los threads con `tid < stride` realizan una suma. Sin embargo, **todos ejecutan la barrera** posterior, incluso los que no han sumado. De ese modo la siguiente etapa puede leer las contribuciones que se acaban de escribir. Aunque haya cada vez menos threads realizando sumas útiles, todos siguen el bucle de control hasta que termina.

**Quinto: guardar el resultado.** Después de la última etapa, `s[0]` contiene la suma de los elementos asignados a ese bloque. Sólo el thread local 0 la escribe en `partial[blockIdx.x]`. Cada bloque utiliza una posición diferente de `partial`, así que no hay carrera entre bloques y no necesitamos `atomicAdd` para esta escritura.

#### Un parcial por bloque no es todavía la suma de todo el vector

Volvamos al ejemplo de ocho valores, ahora con dos bloques de cuatro threads:

```text
                  Block 0                    Block 1
Entrada global:   [3 1 7 0]                  [4 1 6 3]
                       ↓                          ↓
Shared inicial:   [3 1 7 0]                  [4 1 6 3]
stride=2:         [10 1 · ·]                 [10 4 · ·]
                       ↓ barrera                  ↓ barrera
stride=1:         [11 · · ·]                 [14 · · ·]
                       ↓                          ↓
Global partial:         [11,                 14]
```

Al terminar el kernel tenemos dos números, no uno. La shared memory de cada bloque deja de existir cuando termina su ejecución, pero los valores 11 y 14 permanecen en la global memory de `d_partial`. Podemos consumirlos de tres formas:

- Copiar el array de parciales a CPU y terminar allí la suma. Es sencillo si quedan muy pocos parciales.
- Lanzar otra reducción en GPU sobre `d_partial`, escribiendo en otra reserva. Repetir hasta obtener un único valor. Evitamos mover los parciales a CPU.
- Sustituir la escritura final por `atomicAdd(total, s[0])` sobre un escalar de GPU previamente inicializado a cero. Hay una actualización atómica por bloque, en lugar de una por elemento.

Por ejemplo, con `n=1000` y `B=256`, el primer kernel produce 4 parciales; un segundo kernel con un único bloque de 256 threads puede reducir esos 4 valores (los otros 252 threads cargan ceros):

```cuda
int B = 256;
int G = (n + B - 1) / B;  // 4 cuando n=1000
float *d_partial, *d_total;
cudaMalloc((void **)&d_partial, G * sizeof(float));
cudaMalloc((void **)&d_total, sizeof(float));

reduce_sum<<<G, B, B * sizeof(float)>>>(d_a, d_partial, n);
reduce_sum<<<1, B, B * sizeof(float)>>>(d_partial, d_total, G);

float total;
cudaMemcpy(&total, d_total, sizeof(float), cudaMemcpyDeviceToHost);
cudaFree(d_partial);
cudaFree(d_total);
```

El segundo lanzamiento con un único bloque es suficiente sólo si `G <= B`. Para más parciales necesitaríamos etapas adicionales, utilizando buffers separados. En el ejemplo los kernels están en el mismo stream por defecto, de modo que el segundo puede leer los parciales escritos por el primero. No hace falta inicializar `d_total` porque el segundo kernel sobrescribe su único elemento. La copia de retorno espera el resultado. Por claridad se omiten aquí las comprobaciones de errores, mostradas en el programa completo de [11.3](#113-reserva-y-transferencia-de-memoria).

La misma estructura sirve para el error máximo de Laplace. En lugar de sumar dos valores utilizamos el máximo; los threads sin dato válido cargan la identidad adecuada. Para diferencias absolutas, que son no negativas, podemos utilizar cero; para el máximo de datos que pueden ser negativos, necesitamos un valor inicial apropiado, como menos infinito.

La relación con los modelos anteriores es directa: en OpenMP y OpenACC escribíamos `reduction(+:s)` o `reduction(max:error)` y delegábamos la implementación. En CUDA estamos construyendo explícitamente una posible implementación de esa reducción.

#### Por qué las diapositivas muestran varias versiones de la reducción

Todas las variantes de las pp. 23–30 persiguen esencialmente el mismo resultado. Lo que cambia es la forma de asignar las operaciones y acceder a los datos.

Una primera estrategia (*interleaved addressing*) combina primero vecinos inmediatos. Con ocho elementos, los threads 0, 2, 4 y 6 suman las parejas de la primera etapa. En la siguiente suman los threads 0 y 4; finalmente el 0. Para determinar los participantes se utiliza `tid % (2*stride) == 0`. El operador `%` calcula el resto. Además de introducir esa operación, el patrón alterna threads que trabajan y threads que no trabajan dentro de un warp.

La segunda versión calcula `index = 2*stride*tid`. Ahora pueden realizar las sumas threads consecutivos, aunque accedan a posiciones separadas de shared memory. Disminuye la divergencia del patrón anterior, pero ciertas separaciones pueden provocar *bank conflicts*: varios accesos diferentes del mismo warp se dirigen al mismo banco de shared memory y deben atenderse en varias fases.

La tercera versión es la que hemos programado arriba, *sequential addressing*: empieza con `stride=B/2` y utiliza `tid < stride`. Los threads activos son consecutivos y, en cada instrucción de memoria del patrón presentado, acceden a posiciones contiguas de shared. Esto minimiza los conflictos de bancos del esquema de las slides.

```text
Ejemplo B=8, primera etapa (A = thread que suma, · = no suma)

Interleaved, módulo:     A · A · A · A ·   (parejas vecinas)
Interleaved, índice:     A A A A · · · ·   (parejas vecinas)
Sequential addressing:  A A A A · · · ·   (parejas separadas por B/2)
```

Las etapas finales siguen teniendo pocos threads activos; cambiar el patrón no elimina todas las limitaciones. Las diapositivas también presentan optimizaciones como cargar varios datos por thread, usar un *grid-stride loop* y desenrollar etapas especializadas. La fase final dentro de un warp requiere especial cuidado con la sincronización en arquitecturas actuales; no debe asumirse que cualquier dependencia entre threads del mismo warp queda resuelta automáticamente. Por eso mantenemos las barreras de bloque en el ejemplo didáctico.

El benchmark ilustrativo de la p. 29 pasa de 8.054 ms a 3.456 ms y 1.722 ms en las tres primeras variantes, una aceleración acumulada de aproximadamente $8.054/1.722=4.68$. Son resultados de ese experimento, no una aceleración garantizada para cualquier GPU.

Este ejemplo introduce la última idea del capítulo: no basta con trasladar el algoritmo a la GPU. Dos kernels que calculan matemáticamente lo mismo pueden tener rendimientos muy distintos por cómo distribuyen las escrituras y los accesos a memoria.

### 11.6. El algoritmo importa

> **Conecta con:** [4.5 matrices y productos escalares](#45-multiplicación-de-matrices) · [2.4 row-major](#24-arrays-matrices-y-strings) · [5.4 escrituras compartidas](#54-arrays-auxiliares-y-última-iteración) · [11.4 atomic](#114-cooperación-y-sincronización) · [12.2 coalescencia](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

#### Dos formas de repartir una multiplicación matriz-vector

Dados $A\in\mathbb R^{n\times m}$ y $x\in\mathbb R^m$, queremos calcular $y=Ax$, es decir,

$$y_i=\sum_{j=0}^{m-1} A_{ij}x_j.$$

Podemos repartir el trabajo por columnas: un thread se encarga de multiplicar todos los elementos de la columna $j$ por $x_j$. El problema es que cada columna aporta una contribución a todas las posiciones de $y$. Por tanto, varios threads actualizarán simultáneamente cada salida.

```cuda
// Un thread por columna; y debe estar inicializado a cero.
__global__ void por_columnas(int n, int m, const float *A,
                             const float *x, float *y) {
    int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j < m) {
        for (int i = 0; i < n; i++) {
            atomicAdd(&y[i], A[i*m + j] * x[j]);
        }
    }
}
```

La estrategia anterior resuelve la carrera con `atomicAdd`, como en [11.4](#114-cooperación-y-sincronización). Pero podemos cambiar el algoritmo de reparto: en lugar de dar una columna a cada thread, asignamos una fila completa. Así cada thread calcula una única salida mediante un acumulador privado.

```cuda
// Un thread por fila; no necesita inicializar y previamente.
__global__ void por_filas(int n, int m, const float *A,
                          const float *x, float *y) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        float suma = 0.0f;
        for (int j = 0; j < m; j++) {
            suma += A[i*m + j] * x[j];
        }
        y[i] = suma;
    }
}
```

```text
Reparto por columnas                 Reparto por filas
T0 ─┐                                T0: suma fila 0 ──→ y[0]
T1 ─┼─→ todos actualizan y[0]        T1: suma fila 1 ──→ y[1]
T2 ─┘                                T2: suma fila 2 ──→ y[2]
  ... también y[1], y[2], ...            cada salida tiene un propietario
```

En el segundo código hemos evitado las actualizaciones atómicas sin cambiar la operación matemática. Pero no podemos concluir automáticamente que sea más rápido: cuando los threads vecinos de un warp procesan filas distintas, para un mismo `j` acceden a `A[i*m+j]` con un salto de `m` elementos. En almacenamiento row-major, las lecturas pueden ser menos favorables que en la versión por columnas, donde threads vecinos acceden a columnas contiguas de la misma fila. Eliminar atomics y conseguir accesos coalescentes son dos objetivos diferentes, y a veces compiten.

También podríamos asignar una fila a un grupo de threads, calcular productos en paralelo y reducirlos dentro del grupo. En matrices dispersas, el formato de almacenamiento (por ejemplo, CSC por columnas o un formato por filas) cambia igualmente qué reparto resulta natural. Es el contraste que presentan las slides. La mejor elección depende de la estructura de la matriz, los tamaños y los costes medidos.

#### Conexión con Laplace y con el capítulo siguiente

En Jacobi, cada celda de la matriz nueva depende de varias celdas de la matriz anterior. Podemos asignar un thread a cada celda interior, igual que en el ejemplo bidimensional de [11.2](#112-identificar-el-trabajo-de-cada-thread). Si conservamos el estado anterior en una matriz distinta, los threads pueden calcular la nueva matriz de forma independiente, sin operaciones atómicas para esas escrituras.

Sin embargo, para decidir si el método ha convergido, necesitamos conocer el error máximo de todas las celdas. Ese cálculo es una reducción global y puede organizarse en varias etapas, como en [11.5](#115-reducción-en-cuda). Además, una iteración de Jacobi debe completarse antes de que la siguiente pueda utilizar sus resultados. Podemos expresar ese orden mediante lanzamientos consecutivos en el mismo stream, manteniendo las matrices en global memory para evitar transferencias innecesarias. El algoritmo completo se desarrolla en [13.3](#133-jacobi-error-y-dependencias) y [13.4](#134-paralelizar-laplace).

Con esto tenemos las piezas fundamentales de CUDA. Podemos leer un programa preguntándonos, en orden: qué código ejecuta la CPU y qué código la GPU; cuántos bloques y threads se lanzan; qué dato procesa cada thread; dónde están los datos y quién puede acceder a ellos; si los threads deben sincronizarse; y, finalmente, si el reparto aprovecha el hardware.

El siguiente capítulo, [12. Análisis de rendimiento en GPU](#12-análisis-de-rendimiento-en-gpu), nos permitirá pasar de esas preguntas cualitativas a medidas concretas: ocupación, divergencia, coalescencia, tráfico de memoria y Roofline. Así podremos utilizar Nsight para comprobar si nuestras decisiones de programación realmente mejoran el rendimiento.

---

## 12. Análisis de rendimiento en GPU

[↑ Índice](#índice) · [12.1 Modelo Roofline](#121-modelo-roofline) · [12.2 Métricas que conviene examinar](#122-métricas-que-conviene-examinar) · [12.3 Nsight](#123-nsight)


*Fuente: `06tools/Nvidia Profiling Tools.pdf`, pp. 2–13; `07gpu/GPU-OpenACC.pdf`, pp. 65–66.*

### 12.1. Modelo Roofline

> **Conecta con:** [8.4 FLOP/s y contadores](#84-contadores-hardware-papi-y-perf) · [3.1 rendimiento](#31-de-qué-depende-el-rendimiento) · [4.2 ancho de banda](#42-granularidad-balance-y-comunicación) · [9.4 jerarquía de memoria](#94-jerarquía-de-memoria-de-gpu) · [2.6 reutilización de datos](#26-optimización-secuencial-y-localidad) · [↑ Índice](#índice)

**Esquema visual — Ejemplo numérico ilustrativo de Roofline: B=100 GB/s, pico=1000 GFLOP/s.**

```text
Intensidad I=2 FLOP/byte:   B*I=200 GFLOP/s → techo 200 (memoria)
Intensidad I=10:            B*I=1000        → transición
Intensidad I=20:            B*I=2000        → techo 1000 (cómputo)

FLOP/s (esquemático)
1000 │                 ●════════════════ techo pico
     │              ／
     │          ／
     │      ／
 200 │  ●／
   0 └──────────────────────────────────→ I
        2             10                20
El techo es un límite, no una predicción del rendimiento medido.
```


Roofline es una representación del rendimiento alcanzable en función de la intensidad aritmética. Distingue los límites impuestos por las operaciones de cálculo y por la transferencia de datos.

$$I=\frac{\mathrm{FLOPs}}{\mathrm{bytes\ transferidos}},\qquad P_{\rm alcanzable}\le\min(P_{\rm pico},\ B_{\rm memoria}\,I).$$

$P$ se mide en FLOP/s; $B$ en byte/s; $I$ en FLOP/byte. El límite por memoria es una recta en escala lineal (pendiente +1 en log-log); el límite de cómputo es horizontal. El punto de transición es $I_*=P_{\rm pico}/B_{\rm memoria}$.

```text
log rendimiento
  ^                         techo de cálculo
  |                    ┌─────────────────
  |                  /
  |                /        compute-bound
  |              /  límite de ancho de banda
  |            /    memory-bound
  +-------------------------------------> log intensidad aritmética
```

Un kernel muy por debajo del techo puede estar limitado por sincronización, divergencia, poco paralelismo u otros factores, aunque tenga una intensidad determinada. La métrica depende de qué nivel de memoria se utiliza para contabilizar los bytes; las slides usan ejemplos de Nsight.

### 12.2. Métricas que conviene examinar

> **Conecta con:** [9.3 warps y bloques](#93-thread-warp-block-y-grid) · [9.4 registros y memoria shared/global](#94-jerarquía-de-memoria-de-gpu) · [2.4 matrices row-major](#24-arrays-matrices-y-strings) · [8.4 cache misses](#84-contadores-hardware-papi-y-perf) · [11.5 reducción CUDA](#115-reducción-en-cuda) · [12.1 techo Roofline](#121-modelo-roofline) · [↑ Índice](#índice)

**Esquema visual — Coalescencia y divergencia son problemas distintos.**

```text
Coalescencia (direcciones de elementos):
 T0→a[0]   T1→a[1]   T2→a[2]   T3→a[3]   contiguo
 T0→a[0]   T1→a[32]  T2→a[64]  T3→a[96]  disperso

Divergencia (ejemplo de 4 lanes de un warp de 32):
                  T0 T1 T2 T3
if condición      sí no sí no
camino A          ●  ·  ●  ·
camino B          ·  ●  ·  ●
                  ● lane activo, · lane inactivo en ese camino
Accesos a memoria y flujo de control requieren métricas diferentes.
```


- **Arithmetic/memory utilization:** porcentaje de uso de recursos; uso bajo de ambos puede sugerir insuficiente paralelismo o esperas.
- **Cache hit rate:** proporción de accesos satisfechos por caché. Si es alta, una baja velocidad podría no deberse a fallos de caché, pero se necesitan otras métricas para descartar memoria como cuello de botella.
- **Thread divergence:** distintos threads de un warp siguen ramas distintas; aumenta el número de instrucciones/caminos necesarios para completar el trabajo.
- **Workload distribution:** el número de bloques y tamaño del bloque influyen en ocupación, warps parcialmente activos y balance.
- **Registers per thread:** demasiados registros por thread pueden limitar cuántos bloques/warps residen simultáneamente. Reducir variables, dividir kernels o reformular cálculos puede ayudar, pero forzar menos registros puede empeorar por spills.
- **Coalesced memory:** threads vecinos que acceden a direcciones próximas/contiguas pueden agrupar transacciones a global memory. Accesos dispersos aumentan tráfico. En matrices row-major suele interesar que threads consecutivos avancen por columnas de la misma fila.
- **Source metrics:** asociar instrucciones, accesos no coalescentes u otras métricas a líneas específicas para localizar el cuello de botella real.

Los porcentajes concretos (p. ej. potencial de mejora de divergencia o tamaño del bloque) de `Nvidia Profiling Tools.pdf` corresponden a su caso de estudio de un solver de química. No deben extrapolarse a Laplace o Fire Simulator sin medir.

### 12.3. Nsight

> **Conecta con:** [8.3 profiling y tracing](#83-profiling-vs-tracing) · [8.4 contadores](#84-contadores-hardware-papi-y-perf) · [9.2 transferencias](#92-host-y-device) · [12.1 Roofline](#121-modelo-roofline) · [12.2 interpretar métricas](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Esquema visual — Dos herramientas, dos escalas de análisis.**

```text
Nsight Systems: línea temporal
CPU: [launch] .... [launch] .... [copy]
GPU:     [kernel A]    [kernel B] [D2H]
                 ↓ identificar kernel costoso
Nsight Compute: kernel B
   ├─ roofline
   ├─ memoria / registros
   └─ divergencia / líneas de código
```


Nsight Compute (`ncu`) permite analizar kernels, contadores, roofline y métricas por código. Nsight Systems (`nsys`) permite observar una línea temporal de CPU/GPU, lanzamientos, transferencias y solapamiento. Las slides muestran, entre otros comandos:

```bash
ncu --target-processes application-only --set full -f -o profile.ncu-rep ./main 100 100
nsys nvprof --print-gpu-trace ./main
```

El segundo comando se reproduce como referencia al material; puede depender de la versión instalada. Los flags de debug (`-g` y especialmente `-G` en CUDA) pueden alterar rendimiento; no utilizar resultados de una build de depuración como benchmark definitivo. Comprobar mensajes del compilador y contrastar tiempos de kernel con tiempo global.

---
## 13. Aplicaciones numéricas de las prácticas

[↑ Índice](#índice) · [13.1 Diferencias finitas de la ecuación de ondas](#131-diferencias-finitas-de-la-ecuación-de-ondas) · [13.2 Ecuación de Laplace bidimensional](#132-ecuación-de-laplace-bidimensional) · [13.3 Jacobi, error y dependencias](#133-jacobi-error-y-dependencias) · [13.4 Paralelizar Laplace](#134-paralelizar-laplace) · [13.5 Fire Simulator: modelo y fases](#135-fire-simulator-modelo-y-fases) · [13.6 Dependencias y estrategias en Fire Simulator](#136-dependencias-y-estrategias-en-fire-simulator) · [13.7 Fire Simulator con MPI y GPU](#137-fire-simulator-con-mpi-y-gpu)


*Fuentes: `02c/Program Examples (1).pdf`, pp. 2–4; `02c/example_finite_differences (1).c`; enunciados Laplace y Fire Simulator de C, OpenMP, MPI, OpenACC y CUDA; códigos base `laplace.c`, `extinguishing.c`; `05mpi/fire-mpi/MPI_FireSim_Student_Guide.pdf`.*

### 13.1. Diferencias finitas de la ecuación de ondas

> **Conecta con:** [2.4 arrays y matrices](#24-arrays-matrices-y-strings) · [5.1 dependencias entre iteraciones](#51-dependencias-dentro-y-entre-iteraciones) · [5.4 buffers auxiliares](#54-arrays-auxiliares-y-última-iteración) · [13.2 stencil espacial](#132-ecuación-de-laplace-bidimensional) · [↑ Índice](#índice)

**Esquema visual — Dependencias espacio-temporales de la onda.**

```text
Espacio x →        i-1     i     i+1
Tiempo t-1                  ●
                            │
Tiempo t            ●       ●       ●
                     \      │      /
Tiempo t+1                  ◎  nuevo valor
Los puntos de t+1 se pueden actualizar en paralelo;
no se calcula t+2 hasta disponer de los valores necesarios de t+1.
```


El ejemplo de la cuerda discretiza el espacio en $X+1$ puntos ($x=0,\ldots,X$), con extremos fijos, y avanza mediante niveles temporales discretos. Se conocen dos estados iniciales:

$$U_{x,0}=\sin\left(\frac{\pi x}{X}\right),\quad U_{x,1}=U_{x,0}\cos\left(\frac{\pi}{T}\right),$$
$$U_{0,t}=U_{X,t}=0.$$

La recurrencia usada por el código base es

$$U_{x,t+1}=2(1-L)U_{x,t}+L(U_{x-1,t}+U_{x+1,t})-U_{x,t-1},$$

con $L=0.345678$ en el ejercicio. Proviene de un esquema de diferencias finitas para la propagación de ondas. La implementación almacena `U[X+1][T+2]`, itera $t=1,\ldots,T$ y comprueba la suma (*checksum*) de $U_{x,T+1}$.

Cada punto interior a tiempo $t+1$ depende de los vecinos a tiempo $t$ y del mismo punto a tiempo $t-1$. El bucle espacial puede paralelizarse; el avance temporal tiene dependencia. Si sólo interesa la solución final, tres buffers de longitud $X+1$ bastan para mantener los niveles anterior, actual y siguiente. La memoria puede pasar de $O(XT)$ a $O(X)$ mientras el número de actualizaciones sigue siendo $O(XT)$. Esta optimización es una consecuencia de la recurrencia, no una exigencia de almacenar toda la trayectoria.

### 13.2. Ecuación de Laplace bidimensional

> **Conecta con:** [2.4 índices matriciales](#24-arrays-matrices-y-strings) · [4.1 descomposición de dominio](#41-metodología-de-foster-pcam) · [5.1 dependencias](#51-dependencias-dentro-y-entre-iteraciones) · [13.3 Jacobi y error](#133-jacobi-error-y-dependencias) · [7.7 halos](#77-descomposición-de-dominio-y-halos) · [↑ Índice](#índice)

**Esquema visual — Frontera fija y celdas que se actualizan.**

```text
         j=0                     j=m-1
 i=0      B  B  B  B  B  B  B  B
          B  ·  ·  ·  ·  ·  ·  B
          B  ·  ·  N  ·  ·  ·  B
          B  ·  W  X  E  ·  ·  B
          B  ·  ·  S  ·  ·  ·  B
 i=n-1    B  B  B  B  B  B  B  B
B = frontera fija; · = interior
X nuevo = (N + S + W + E)/4 usando valores del paso anterior.
```


La ecuación de Laplace es una EDP elíptica:

$$\nabla^2 u=\frac{\partial^2u}{\partial x^2}+\frac{\partial^2u}{\partial y^2}=0.$$

En una malla uniforme con el mismo paso $h$ en ambas dimensiones, usando diferencias centrales,

$$\frac{u_{i-1,j}+u_{i+1,j}+u_{i,j-1}+u_{i,j+1}-4u_{i,j}}{h^2}=0.$$

Por tanto, el sistema discreto satisface que cada valor interior es el promedio de sus cuatro vecinos. Jacobi propone aproximarlo iterativamente:

$$u^{(k+1)}_{i,j}=\frac{u^{(k)}_{i-1,j}+u^{(k)}_{i+1,j}+u^{(k)}_{i,j-1}+u^{(k)}_{i,j+1}}4.$$

```text
                  A[i-1,j]
                     |
     A[i,j-1] ── A[i,j] ── A[i,j+1]
                     |
                  A[i+1,j]

Nuevo Anew[i,j] = media de los cuatro vecinos de A.
```

La práctica fija bordes superior e inferior a 0 y laterales según seno:

$$A_{0,j}=A_{n-1,j}=0,$$
$$A_{i,0}=\sin\left(\frac{\pi i}{n-1}\right),\quad A_{i,m-1}=e^{-\pi}\sin\left(\frac{\pi i}{n-1}\right).$$

El interior comienza a cero. Las fronteras se conservan; no forman parte del stencil de actualización. Las posiciones se recorren con $1\le i<n-1$, $1\le j<m-1$.

### 13.3. Jacobi, error y dependencias

> **Conecta con:** [5.4 anti-dependencias y doble buffer](#54-arrays-auxiliares-y-última-iteración) · [2.3 intercambio de punteros](#23-punteros-y-paso-de-parámetros) · [4.4 reducción max](#44-reducción-y-prefijos-paralelos) · [6.4 barreras](#64-sincronización) · [7.6 Allreduce](#76-comunicaciones-colectivas) · [13.2 stencil](#132-ecuación-de-laplace-bidimensional) · [↑ Índice](#índice)

**Esquema visual — Doble buffer: cambia qué matriz es la antigua, sin copiar todos los valores.**

```text
Iteración k:
 A ───→ [buffer 0: estado k]  ── leer ──┐
 Anew → [buffer 1: destino ]  ← escribir ┘  stencil
                  ↓ reducción max de |nuevo-viejo|
                  ↓ swap de punteros
Iteración k+1:
 A ───→ [buffer 1: estado k+1]  ── leer ──┐
 Anew → [buffer 0: destino  ]   ← escribir ┘
Las fronteras deben estar inicializadas en ambos buffers.
```


Se utiliza `A` como estado anterior y `Anew` como nuevo. Actualizar directamente `A[i][j]` modifica el dato que necesita otro punto para calcular su nuevo valor. La actualización in-place no implementa el mismo esquema Jacobi: en orden secuencial puede corresponder a otro método iterativo; en paralelo puede causar carreras y resultados dependientes del orden.

El bucle externo es secuencial en las iteraciones de convergencia. Los puntos interiores dentro de cada iteración se pueden calcular simultáneamente. Después debe obtenerse el máximo cambio global y pasar al nuevo estado.

**Importante: dos criterios de error presentes en las fuentes.** El código docente `07gpu/laplace.c` usa

$$e_k=\max_{i,j}\sqrt{|Anew_{ij}-A_{ij}|}.$$

La variante habitual con norma infinito de la diferencia es

$$d_k=\|Anew-A\|_\infty=\max_{i,j}|Anew_{ij}-A_{ij}|.$$

Aquí se interpreta la matriz como vector de celdas (norma máxima por elemento, no norma matricial inducida por suma de filas). Como la raíz es creciente, $e_k=\sqrt{d_k}$. Calcular primero el máximo y aplicar la raíz una única vez es equivalente al primer criterio. Si se elimina la raíz, para conservar el mismo criterio se debe comparar $d_k$ con $\text{tol}^2$, no con la misma tolerancia. No mezclar versiones en un análisis de rendimiento sin igualar el criterio de parada.

El código base usa como ejemplo `tol=1e-3`, `iter_max=100`; imprime cada diez iteraciones. No se debe confundir este cambio entre iteraciones con el error exacto respecto a la solución analítica. La práctica mide un criterio de convergencia iterativa.

```text
Inicializar A y condiciones de contorno
while error > tol y k < iter_max:
    Anew = stencil(A) en puntos interiores
    error = máximo de diferencias
    A ← Anew (copia o intercambio de buffers)
    k ← k+1
```

Coste: $O(nm)$ por iteración y $O(nm)$ memoria, con dos matrices. Para $K$ iteraciones, $O(Knm)$. Se puede fusionar cálculo del [stencil](#132-ecuación-de-laplace-bidimensional) y cálculo del error en el mismo recorrido cuando cada actualización usa exclusivamente el estado anterior. El [intercambio de punteros](#26-optimización-secuencial-y-localidad) evita una copia completa, siempre que ambos buffers tengan fronteras correctas y se recupere el buffer final correcto.

### 13.4. Paralelizar Laplace

> **Conecta con:** [13.3 orden y criterio de parada](#133-jacobi-error-y-dependencias) · [6.7 región OpenMP persistente](#67-runtime-y-regiones-persistentes) · [7.7 halos MPI](#77-descomposición-de-dominio-y-halos) · [10.3 datos persistentes](#103-gestión-de-datos) · [11.5 reducción CUDA](#115-reducción-en-cuda) · [3.5 comparar tiempos](#35-medición-experimental) · [↑ Índice](#índice)

**Esquema visual — Mismo algoritmo, distintas implementaciones de comunicación y reducción.**

```text
                       Jacobi: estado viejo → stencil → error → swap
                                     │
     ┌──────────────────────┬─────────┴─────────┬─────────────────┐
 OpenMP                  MPI                OpenACC             CUDA
 filas por thread       filas por rank      parallel loop       threads por celda
 shared A/Anew          halo exchange       data region         buffers GPU
 reduction(max)         Allreduce(MAX)      reduction(max)      reduce parciales
 barreras               vecinos + global    kernels ordenados   etapas de kernels
```


| Modelo | Estrategia | Sincronización principal |
|---|---|---|
| OpenMP | repartir filas/celdas; `reduction(max:error)` | barreras entre pasos, `single` para el cambio de buffers |
| MPI | cada rank posee un subdominio con halos | intercambio de halos, `MPI_Allreduce(MPI_MAX)` |
| OpenACC | `parallel loop`/`kernels`, reducción y región de datos persistente | terminar cada actualización antes de consumirla; error en host cuando se necesita |
| CUDA | threads asociados a celdas, kernels de actualización y reducción | barreras de bloque y etapas separadas de kernel |

MPI sólo necesita intercambiar las filas adyacentes, no toda la matriz en cada iteración. Al usar OpenACC/CUDA es importante no copiar matrices completas a CPU para calcular la convergencia: se puede reducir en GPU y recuperar sólo el escalar necesario. Para estudiar rendimiento, primero validar contra la implementación secuencial con el mismo problema y número de iteraciones/criterio de parada.

### 13.5. Fire Simulator: modelo y fases

> **Conecta con:** [2.5 struct](#25-entradasalida-argumentos-y-estructuras) · [13.2 stencil](#132-ecuación-de-laplace-bidimensional) · [13.3 doble buffer y residual](#133-jacobi-error-y-dependencias) · [4.1 fases y descomposición](#41-metodología-de-foster-pcam) · [↑ Índice](#índice)

**Esquema visual — Orden de las fases en una iteración externa de Fire Simulator.**

```text
Activar focos / contar desactivados
                  │
                  ▼
       ┌─────────────────────────┐
       │ imponer calor de focos   │
       │ stencil en toda la malla │ × 10 pasos
       │ residual máximo          │
       └─────────────────────────┘
                  │
      evaluar condición de estabilidad
                  │
         mover equipos → acciones
                  │
           siguiente iteración (si corresponde)
```


El programa simula una superficie rectangular de temperaturas con focos de ignición y equipos de extinción. Las entradas incluyen número de filas/columnas, máximo de iteraciones, posición/tipo de equipos y posición, instante de activación y temperatura de focos. El estado se representa mediante dos arrays de temperaturas y estructuras para equipos/focos. Los estados de foco en el código base son 0 (inactivo aún), 1 (activo) y 2 (desactivado).

El bucle de simulación ejecuta:

1. **4.1 Activar focos:** activar los que comienzan en esa iteración, contar los desactivados.
2. **4.2 Propagar calor:** diez pasos por cada movimiento de los equipos. En cada paso se impone el calor de los focos activos, se conserva el estado necesario, se calcula el [stencil](#132-ecuación-de-laplace-bidimensional) de cuatro vecinos y se obtiene el residual máximo absoluto.
3. **4.3 Mover equipos:** cada equipo busca el foco activo más cercano por distancia euclídea y actualiza su posición de acuerdo con su tipo (diagonal, horizontal primero o vertical primero).
4. **4.4 Acciones:** al alcanzar el foco objetivo se lo desactiva; se reduce el calor de los puntos dentro del círculo de influencia del equipo, excluyendo los bordes.

La fase de propagación usa la misma estructura de actualización por vecinos que [Jacobi](#133-jacobi-error-y-dependencias):

$$H_{i,j}^{\mathrm{new}}=\tfrac14(H_{i-1,j}^{\mathrm{old}}+H_{i+1,j}^{\mathrm{old}}+H_{i,j-1}^{\mathrm{old}}+H_{i,j+1}^{\mathrm{old}}).$$

Residual del paso:

$$R=\max_{i,j}|H_{i,j}^{\mathrm{new}}-H_{i,j}^{\mathrm{old}}|.$$

En el **código secuencial suministrado**, la condición de estabilidad es `num_deactivated == num_focal && global_residual < THRESHOLD` tras los diez pasos (no basta apagar los focos o lograr un residual bajo por separado); también se detiene al alcanzar `max_iter`. El recuento de desactivados se actualiza al principio de la iteración, de modo que no se debe cambiar inadvertidamente el momento de evaluar la condición. La salida `Result` contiene el número de iteraciones y el calor residual en los focos. Esta descripción se basa en `extinguishing.c`, que es más precisa que algunas frases del enunciado.

### 13.6. Dependencias y estrategias en Fire Simulator

> **Conecta con:** [5.1 dependencias RAW/WAR/WAW](#51-dependencias-dentro-y-entre-iteraciones) · [5.4 race conditions](#54-arrays-auxiliares-y-última-iteración) · [6.4 atomic](#64-sincronización) · [11.4 atomic CUDA](#114-cooperación-y-sincronización) · [13.5 orden de fases](#135-fire-simulator-modelo-y-fases) · [8.1 medir cuello de botella](#81-ciclo-de-optimización) · [↑ Índice](#índice)

**Esquema visual — Dos radios de enfriamiento se superponen.**

```text
      zona equipo A           zona equipo B
           ( · · · · )
             ( · X X · )
                 ( X X · · )
                   ( · · · )
X = celdas afectadas por ambos equipos
H → 0.75 H → 0.75² H (dos contribuciones)
Si A y B escriben el mismo H sin coordinación, puede perderse un factor.
```


Las actualizaciones del [stencil](#132-ecuación-de-laplace-bidimensional) sobre dos buffers son paralelizables. Activación y lectura de focos deben coordinarse antes de propagar calor. Los diez pasos tienen [dependencias](#51-dependencias-dentro-y-entre-iteraciones) temporales. Los equipos pueden calcular sus objetivos y movimientos independientemente si los focos se mantienen estables durante esa fase. La desactivación de focos compartidos y la [reducción](#44-reducción-y-prefijos-paralelos) de calor con áreas superpuestas requieren atención especial.

Cada equipo aplica el factor $1-0.25=0.75$ a las celdas dentro de su radio. Si $k$ equipos afectan una misma celda, matemáticamente el resultado es $H\cdot0.75^k$ (el orden de operaciones flotantes puede influir en el redondeo). No se pueden escribir concurrentemente esas celdas sin protección. Alternativas: atomic donde sea válido, repartir propiedad por celdas, o procesar las contribuciones de forma que preserve los resultados. Eliminar una carrera no basta si el algoritmo cambia cuándo se actualizan los focos y equipos.

El coste de propagación es aproximadamente $O(10nm)$ por iteración externa, la búsqueda de objetivos $O(N_{\rm teams}N_{\rm focal})$ y las acciones $O(\sum_t r_t^2)$ para círculos de radio $r_t$ (sin contar los bordes). El cuello de botella depende del tamaño de superficie, cantidad de equipos/focos y distribución; medir antes de decidir.

### 13.7. Fire Simulator con MPI y GPU

> **Conecta con:** [7.7 halos](#77-descomposición-de-dominio-y-halos) · [7.4 Sendrecv](#74-deadlock) · [7.6 Allreduce](#76-comunicaciones-colectivas) · [13.6 acciones superpuestas](#136-dependencias-y-estrategias-en-fire-simulator) · [10.3 mantener datos en device](#103-gestión-de-datos) · [11.5 reducción GPU](#115-reducción-en-cuda) · [8.3 perfil y traza](#83-profiling-vs-tracing) · [↑ Índice](#índice)

**Esquema visual — Stencil distribuido: renovar halos antes de usar vecinos del estado anterior.**

```text
Focos activos → imponer calor en filas propias
                               ↓
 P0: [interior][borde] ↔ halos ↔ [borde][interior] :P1
                               ↓
    stencil sobre el estado anterior en cada rank
                               ↓
       error local P0 ──────┬────── error local P1
                            ↓
                     Allreduce(MAX)
                 misma decisión de parada
En GPU, se mantiene la superficie residente y se separan las fases
que necesitan resultados completos de las fases anteriores.
```


La guía MPI propone descomponer por filas, con dos [halos](#77-descomposición-de-dominio-y-halos), actualizar sólo focos/celdas correspondientes a filas propias y mantener información coherente de equipos y focos. Los intercambios deben producirse en el orden que garantice que el [stencil](#132-ecuación-de-laplace-bidimensional) lee los valores del estado anterior correctos, incluidos los cambios de focos en el borde de un subdominio. `MPI_Sendrecv` facilita el intercambio bidireccional. Todos los ranks deben participar en el `MPI_Allreduce` del residual cuando sea necesario para decidir la parada global.

Los equipos pueden mantenerse replicados si todos los ranks ejecutan una lógica determinista equivalente; cada rank aplica el enfriamiento a su propia porción de superficie. Al final se recoge la superficie o los datos necesarios para los resultados en el root. La guía enfatiza comparar resultados, medir por separado cálculo, halo exchange y [reducción](#44-reducción-y-prefijos-paralelos) global, y analizar máximos/promedios de los tiempos por proceso.

En GPU se busca conservar la superficie en memoria del [device](#92-host-y-device), distribuir las actualizaciones de celdas en kernels y minimizar copias CPU-GPU. Es conveniente paralelizar primero la propagación de calor, comprobar corrección y después investigar otras fases, especialmente las que tienen escrituras concurrentes. La lógica de control de equipos/focos y las reducciones deben mantener el orden de fases del código de referencia.

---

## 14. Entorno HPC y SLURM

[↑ Índice](#índice) · [14.1 Acceso remoto y recursos](#141-acceso-remoto-y-recursos) · [14.2 Comandos principales](#142-comandos-principales) · [14.3 Tasks, CPUs y nodos](#143-tasks-cpus-y-nodos) · [14.4 Ejemplo CPU/OpenMP](#144-ejemplo-cpuopenmp) · [14.5 Ejemplo MPI](#145-ejemplo-mpi) · [14.6 Ejemplo GPU](#146-ejemplo-gpu)


*Fuentes: `01information/SLURM Simple.pdf`, pp. 1–3; `SLURM Advanced.pdf`, pp. 1–12; `Cluster Wilma.pdf`, `Remote LAB connection.pdf`, scripts y notas del laboratorio.*

### 14.1. Acceso remoto y recursos

> **Conecta con:** [1.2 jerarquía del clúster](#12-recursos-físicos-y-unidades-de-ejecución) · [1.3 modelos de memoria](#13-modelos-de-memoria) · [3.5 medidas en nodos de cálculo](#35-medición-experimental) · [↑ Índice](#índice)

**Esquema visual — Login, gestor de colas y nodos de cálculo.**

```text
Tu ordenador ── ssh ── login node ── sbatch ── SLURM
                                                │
                                  ┌─────────────┴──────────┐
                                nodo CPU                nodo GPU
                               ejecuta job             ejecuta job
El login node es para preparar/enviar trabajos, no para cálculos largos.
```


Se utiliza un nodo de acceso (*login/frontend*) para editar, compilar, lanzar trabajos y recuperar resultados. Los cálculos de rendimiento deben realizarse en compute nodes reservados. SSH abre una sesión remota; SCP/SFTP permite transferir archivos. La autenticación por claves puede evitar introducir la contraseña cada vez. Las aplicaciones gráficas remotas requieren un entorno apropiado (p. ej., X forwarding si está disponible).

SLURM (*Simple Linux Utility for Resource Management*) administra recursos mediante particiones/colas y programa trabajos batch. Distinguir recursos asignados de recursos efectivamente utilizados por el programa. Una reserva de diez cores no paraleliza un código secuencial.

Las particiones descritas en `SLURM Advanced.pdf` (información del material, no consulta en vivo):

| Partición | Uso |
|---|---|
| `aolin.q` | nodos de laboratorio CPU; 6 cores físicos y 2 threads/core por nodo en la configuración descrita |
| `test.q` | pruebas breves, nodo compartido, sin CUDA |
| `nodo.q` (Wilma) | nodos CPU, 2 sockets × 6 cores en la configuración descrita |
| `new-nodo.q` | nodos adicionales de mayor capacidad según el documento avanzado |
| `cuda-int.q` | GPU para acceso desde laboratorio |
| `cuda-ext.q` | GPU para acceso remoto |

Consultar `sinfo`, `scontrol show node` y `lscpu` para conocer recursos reales antes de ejecutar. La guía avanzada especifica horarios y máximos de ejecución distintos por partición; pueden cambiar y no se reproducen aquí como reglas actuales.

### 14.2. Comandos principales

> **Conecta con:** [14.1 login y nodos de cálculo](#141-acceso-remoto-y-recursos) · [14.3 recursos solicitados](#143-tasks-cpus-y-nodos) · [↑ Índice](#índice)


| Comando | Función |
|---|---|
| `sbatch job.sh` | enviar script a la cola |
| `squeue` / `squeue -u usuario` | consultar estado de jobs |
| `sinfo` | consultar particiones y nodos |
| `scancel JOBID` | cancelar job |
| `scontrol show job JOBID` | consultar información de una reserva/trabajo |

Los scripts contienen una cabecera `#!/bin/bash` y directivas `#SBATCH`; el resto son órdenes que se ejecutarán en el nodo asignado. `%j` en el nombre del archivo de salida representa el job id. Si se especifica un parámetro en la línea de comandos de `sbatch`, puede sobrescribir lo definido en el script.

### 14.3. Tasks, CPUs y nodos

> **Conecta con:** [1.2 core, thread, nodo](#12-recursos-físicos-y-unidades-de-ejecución) · [6.1 equipo OpenMP](#61-modelo-forkjoin) · [7.1 ranks MPI](#71-message-passing-interface) · [9.3 threads GPU no son CPUs SLURM](#93-thread-warp-block-y-grid) · [↑ Índice](#índice)

**Esquema visual — Diferencia entre tasks, CPUs por task y nodos.**

```text
OpenMP: -N 1 -n 1 -c 4
Nodo 0: [task 0 → CPU CPU CPU CPU]  un proceso, hasta 4 threads asignados

MPI: -N 2 -n 4 --ntasks-per-node=2
Nodo 0: [rank 0] [rank 1]   Nodo 1: [rank 2] [rank 3]

GPU: -N 1 -n 1 --gres=gpu:1
Nodo 0: [task host] → [GPU: grid de bloques]
Los threads del kernel no son tasks de SLURM.
```


| Opción | Significado |
|---|---|
| `-N`, `--nodes` | número de nodos |
| `-n`, `--ntasks` | número total de tasks (habitualmente ranks en MPI) |
| `-c`, `--cpus-per-task` | CPUs asignadas a cada task (p. ej. threads OpenMP de un proceso) |
| `--ntasks-per-node` | límite/distribución de tasks por nodo |
| `--ntasks-per-core`, `--ntasks-per-socket` | control del mapping de tasks |
| `--threads-per-core`, `--hint=nomultithread` | selección de recursos hardware |
| `--exclusive` | evitar compartir nodos asignados con otros jobs |
| `-p`, `--partition` | partición |
| `--gres=gpu:1` | solicitar un recurso GPU (la sintaxis puede incluir el tipo) |
| `--nodelist`, `--exclude`, `--constraint` | restringir selección de nodos |
| `--distribution` | distribución de tasks, por ejemplo block/cyclic |
| `--overcommit`, `--oversubscribe` | permitir configuraciones de sobreasignación o compartición, según el contexto |
| `--output`, `--error`, `--time` | salida, errores, límite de duración |

No confundir `-n 12` (tasks) con `-c 12` (CPUs por task). El significado de CPU asignada puede depender de la configuración de SLURM y de si se contabilizan threads hardware o cores físicos.

### 14.4. Ejemplo CPU/OpenMP

> **Conecta con:** [14.3 CPUs por task](#143-tasks-cpus-y-nodos) · [6.1 OMP_NUM_THREADS](#61-modelo-forkjoin) · [3.2 calcular speedup](#32-speedup-y-eficiencia) · [3.5 baseline](#35-medición-experimental) · [↑ Índice](#índice)

**Esquema visual — Reutilizar la misma reserva para medir varios números de threads.**

```text
Reserva: 1 nodo, 1 task, 6 CPUs
   ├─ ejecución con OMP_NUM_THREADS=1 → T1
   ├─ ejecución con OMP_NUM_THREADS=2 → T2
   ├─ ejecución con OMP_NUM_THREADS=4 → T4
   └─ ejecución con OMP_NUM_THREADS=6 → T6
Comparar con la misma entrada y criterio de parada.
```


```bash
#!/bin/bash
#SBATCH --job-name=laplace_omp
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 6
#SBATCH --exclusive
#SBATCH --partition=aolin.q
#SBATCH --output=out_%j.txt

module add gcc
gcc -O2 -fopenmp laplace.c -o laplace -lm
for t in 1 2 4 6; do
    OMP_NUM_THREADS=$t ./laplace 4096 4096
done
```

Un único proceso utiliza hasta los threads asignados, manteniendo el mismo nodo y entradas. Los tiempos se comparan con el mejor código secuencial. Para experimentos con hyperthreading indicar que se están usando threads hardware adicionales y no más cores físicos.

### 14.5. Ejemplo MPI

> **Conecta con:** [14.3 tasks y nodos](#143-tasks-cpus-y-nodos) · [7.1 ranks MPI](#71-message-passing-interface) · [7.8 timers MPI](#78-timers-y-rendimiento-mpi) · [4.2 comunicación entre nodos](#42-granularidad-balance-y-comunicación) · [↑ Índice](#índice)

**Esquema visual — Distribución ilustrativa de 20 ranks en 2 nodos.**

```text
SLURM: reserva 2 nodos y 20 tasks
mpirun: crea 20 procesos MPI
Nodo A: ranks 0–9   ← red →   Nodo B: ranks 10–19
         ↑ comunicación local           ↑ comunicación local
El mapping real depende del launcher y de los parámetros de binding.
```


```bash
#!/bin/bash
#SBATCH --job-name=laplace_mpi
#SBATCH -N 2
#SBATCH -n 20
#SBATCH --ntasks-per-node=10
#SBATCH --exclusive
#SBATCH --partition=nodo.q
#SBATCH --output=mpi_%j.out
#SBATCH --error=mpi_%j.err

module load openmpi/4.1.1
mpicc -O2 laplace_mpi.c -o laplace_mpi -lm
mpirun -np 20 ./laplace_mpi 1200 1200 100
```

SLURM asigna los recursos y MPI lanza los procesos en esa asignación. `mpirun` puede tener parámetros de mapping/binding (p. ej., repartir ranks por nodo o por core); deben ser compatibles con los recursos reservados. El objetivo es no sobrecargar un nodo inadvertidamente ni comparar configuraciones de red distintas como si fueran idénticas.

### 14.6. Ejemplo GPU

> **Conecta con:** [14.3 reserva GPU](#143-tasks-cpus-y-nodos) · [9.2 host/device](#92-host-y-device) · [10.5 compilar OpenACC](#105-compilación-y-verificación) · [11.3 compilar CUDA](#113-reserva-y-transferencia-de-memoria) · [12.3 profiling GPU](#123-nsight) · [↑ Índice](#índice)

**Esquema visual — La GPU asignada al job es un recurso, no el número de threads.**

```text
SLURM job ── reserva GPU ── CUDA_VISIBLE_DEVICES
                       │
CPU (un proceso) ── launch ── GPU visible
                                  └─ grid → blocks → warps → threads
```


```bash
#!/bin/bash
#SBATCH --job-name=laplace_gpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --partition=cuda-ext.q
#SBATCH --gres=gpu:1
#SBATCH --output=gpu_%j.out

module add nvidia-hpc-sdk
nvc -O2 -acc=gpu -Minfo=all lapACC.c -o lapACC -lm
./lapACC 4096 4096
```

Para CUDA usar la compilación con `nvcc` que corresponda. En el laboratorio, SLURM gestiona `CUDA_VISIBLE_DEVICES`; el material indica que no debe asignarse manualmente en el script. Se pueden usar `nvidia-smi` o `pgaccelinfo` para conocer dispositivos asignados. Estos scripts ilustran conceptos de reserva; no se han ejecutado ni verificado contra la configuración actual del laboratorio.

---

## 15. Comparación de modelos y formulario

[↑ Índice](#índice) · [15.1 Elegir la estrategia según la arquitectura](#151-elegir-la-estrategia-según-la-arquitectura) · [15.2 Fórmulas principales](#152-fórmulas-principales) · [15.3 Método general para paralelizar correctamente](#153-método-general-para-paralelizar-correctamente)


### 15.1. Elegir la estrategia según la arquitectura

> **Conecta con:** [6.1 OpenMP](#61-modelo-forkjoin) · [7.1 MPI](#71-message-passing-interface) · [10.1 OpenACC](#101-modelo-de-programación) · [11.1 CUDA](#111-modelo) · [1.3 modelos de memoria](#13-modelos-de-memoria) · [4.1 Foster](#41-metodología-de-foster-pcam) · [↑ Índice](#índice)

**Esquema visual — Mapa de decisión conceptual, no regla universal.**

```text
¿Dónde vive y se procesa el problema?
 ├─ CPU y memoria compartida → OpenMP
 ├─ varios procesos/subdominios → MPI (incluso en un nodo)
 └─ GPU
      ├─ directivas de compilador → OpenACC
      └─ kernels explícitos      → CUDA
Se pueden combinar modelos: por ejemplo MPI entre nodos y GPU dentro.
```


| | OpenMP | MPI | OpenACC | CUDA |
|---|---|---|---|---|
| Recursos | cores/threads de CPU | procesos en uno o varios nodos | GPU/accelerator, host CPU | GPU NVIDIA y host CPU |
| Memoria | compartida entre threads | privada por proceso | host/device, gestión declarativa | host/device, gestión explícita |
| Unidad de trabajo | thread y work-sharing | proceso/rank | gang/worker/vector | grid/block/warp/thread |
| Intercambio de datos | memoria compartida | mensajes | cláusulas data/update | cudaMemcpy y espacios de memoria |
| Sincronización | barrier, single, locks/atomic/critical | p2p, wait, collectives | wait, atomic, reductions | syncthreads, kernels, atomics |
| Reducción | `reduction` | `Reduce`/`Allreduce` | `reduction` | reducción por bloques y global |
| Programación | pragmas | biblioteca | pragmas | kernels explícitos |
| Problemas frecuentes | carreras, scheduling, exceso de barreras | deadlock, carga, comunicación | dependencias, copias implícitas, mapping | índices, transferencias, divergencia, accesos a memoria |

La decisión no es simplemente elegir la tecnología más rápida. Depende de dónde están los datos, qué [dependencias](#51-dependencias-dentro-y-entre-iteraciones) existen, cuánto trabajo se puede distribuir y qué costes introduce el modelo. OpenMP simplifica memoria compartida CPU; MPI permite repartir almacenamiento y cálculo entre nodos; OpenACC simplifica la descarga de cálculo a GPU; CUDA ofrece control más fino de los recursos GPU.

### 15.2. Fórmulas principales

> **Conecta con:** [3.2 speedup](#32-speedup-y-eficiencia) · [3.3 Amdahl](#33-fracción-secuencial-y-overhead) · [4.2 latencia y ancho de banda](#42-granularidad-balance-y-comunicación) · [13.3 criterios de error](#133-jacobi-error-y-dependencias) · [11.2 índice CUDA](#112-identificar-el-trabajo-de-cada-thread) · [12.1 Roofline](#121-modelo-roofline) · [8.4 IPC](#84-contadores-hardware-papi-y-perf) · [↑ Índice](#índice)


| Concepto | Expresión |
|---|---|
| Rendimiento | $P=1/T$ |
| Speedup | $S(p)=T_1/T_p$ |
| Eficiencia | $E(p)=S(p)/p$ |
| Tiempo con fracción secuencial | $T_p=fT_1+(1-f)T_1/p+T_{overhead}$ |
| Límite de Amdahl ideal | $S_{\max}=1/f$ |
| Weak scaling | $W/p$ constante |
| Coste aproximado de mensaje | $T_{msg}\approx\alpha+B/\beta$ |
| Índice lineal de matriz | $i m+j$ |
| Jacobi | $u^{k+1}_{ij}=(u^k_{i-1,j}+u^k_{i+1,j}+u^k_{i,j-1}+u^k_{i,j+1})/4$ |
| Norma máxima de cambio | $\max_{ij}|Anew_{ij}-A_{ij}|$ |
| Error del código Laplace docente | $\sqrt{\max_{ij}|Anew_{ij}-A_{ij}|}$ |
| Identificador CUDA 1D | `blockIdx.x * blockDim.x + threadIdx.x` |
| Bloques necesarios | $\lceil n/t\rceil$ |
| Intensidad aritmética | $I=\mathrm{FLOPs}/\mathrm{bytes}$ |
| Roofline | $P\le\min(P_{peak}, B_{mem}I)$ |
| Instrucciones por ciclo | $IPC=\mathrm{instructions}/\mathrm{cycles}$ |

### 15.3. Método general para paralelizar correctamente

> **Conecta con:** [8.1 medir primero](#81-ciclo-de-optimización) · [5.1 dependencias](#51-dependencias-dentro-y-entre-iteraciones) · [4.1 PCAM](#41-metodología-de-foster-pcam) · [3.5 benchmark](#35-medición-experimental) · [12.2 cuellos de botella GPU](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)


```text
Código secuencial correcto
       ↓
Identificar fases costosas con medidas
       ↓
Identificar dependencias y acceso a datos
       ↓
Particionar cálculo y dominio (Foster)
       ↓
Decidir comunicación, granularidad y mapping
       ↓
Implementar y comprobar resultados
       ↓
Medir tiempos, speedup y eficiencia
       ↓
Perf / TAU / Nsight → localizar cuello de botella
       ↓
Optimizar y volver a comprobar
```

Preguntas esenciales al examinar cualquier bucle: ¿las iteraciones leen datos que otras escriben? ¿cada iteración escribe una ubicación propia? ¿hay una acumulación? ¿pueden eliminarse [dependencias](#51-dependencias-dentro-y-entre-iteraciones) con buffers? ¿qué datos son privados/compartidos? ¿es necesario el resultado en todos los recursos? ¿qué sincronización asegura la corrección? ¿qué proporción del tiempo se consume en cómputo, transferencias y esperas? Estas preguntas conectan los cuatro modelos del curso.

---

## 16. Correspondencia con las fuentes

[↑ Índice](#índice)


Inventario docente utilizado, agrupado según las carpetas originales. El nombre `04paralellism` conserva la grafía del ZIP. No se reproducen duplicados de los mismos PDFs.

| Carpeta | Archivos de referencia | Capítulos de estos apuntes |
|---|---|---|
| `01information` | `PP26-27_Presentation.pdf` (22 pp.); `Cluster Wilma.pdf` (3); `SLURM Simple.pdf` (3); `SLURM Advanced.pdf` (12); `Remote LAB connection.pdf` (4) | 1, 14 |
| `02c` | `Introduction to C programming.pdf` (77); `Program Examples (1).pdf` (4); `example_finite_differences (1).c`; `laplace/Assignment_1_pract_C.pdf` (4); `fire/Assignment 2 pract C.pdf` (5); códigos base | 2, 13 |
| `03omp` | `OpenMP-PP-2026-2027.pdf` (33); `OpenMP Basics.pdf` (8); `laplace-omp/Assignment_OpenMP_Laplace.pdf` (3); `fire-omp/Assignment_OpenMP_FireSimulator.pdf` (2) | 3, 5, 6, 13 |
| `04paralellism` | `Parallelism.pdf` (61) | 1, 3, 4 |
| `05mpi` | `MPI-Intro-26_27_Part1.pdf` (44); `MPI-Intro-25_26_Part2.pdf` (28); `MPI-Exercises-Solutions-Part1.pdf` (13); `laplace-mpi/lab-laplace-files/Laplace-MPI-Lab.pdf` (1); `Laplace_Recommendations.pdf` (5); `fire-mpi/MPI_FireSim_Student_Guide.pdf` (11) | 7, 13, 14 |
| `06tools` | `Tools.pdf` (45); `TAU_in_Lab-25_26.pdf` (4); `Nvidia Profiling Tools.pdf` (13) | 8, 12 |
| `07gpu` | `GPU-OpenACC.pdf` (67); `CUDA.pdf` (35); `Dependencies.pdf` (20); `Assignment_OpenACC_Laplace.pdf` (5); `Laplace - recommendations.pdf` (7); `fire-gpu/Assignment_CUDA_firesim.pdf` (3); códigos base | 5, 9–13 |

**Nota de la edición visual:** los diagramas de texto y los enlaces internos son añadidos didácticos elaborados a partir de la síntesis original; no son figuras copiadas de las diapositivas. Los ejemplos numéricos añadidos se identifican como ilustrativos. No se ha revisado de nuevo la exactitud de cada PDF ni ejecutado los ejemplos de código.

**Alcance y limitaciones:** apuntes integrados, no transcripción literal de cada diapositiva. Se han extraído los textos de los PDFs y consultado diagramas clave (arquitectura GPU, UMA/NUMA, speedup, prefijos y reducciones CUDA). Las imágenes restantes de carácter ilustrativo no se reproducen. Las entregas, archivos de resultados, test files y scripts específicos se excluyen como fuentes de teoría general, salvo los esquemas necesarios para entender las prácticas. No se ha ejecutado código ni consultado documentación web externa; las aclaraciones técnicas, las deducciones matemáticas y ejemplos simplificados se han añadido para facilitar el estudio. Las versiones de herramientas, flags y configuración del clúster corresponden al material docente, no a una comprobación actual de disponibilidad. Consultar el PDF de origen cuando se necesite el detalle literal de una diapositiva, ejemplo o enunciado.
