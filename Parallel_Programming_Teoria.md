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

**Esquema visual — Recursos físicos frente a unidades lógicas (ejemplo).**

```text
Nodo
└─ CPU / socket
   ├─ Core 0 ── hardware thread 0, hardware thread 1
   └─ Core 1 ── hardware thread 0, hardware thread 1

Proceso P:     T0  T1  T2  T3     ← threads del programa
                │   │   │   │
            planificador / recursos hardware
No hay una equivalencia universal 1 thread de software = 1 core.
```


Un nodo es un ordenador del clúster. Puede contener uno o varios sockets (procesadores físicos), cada uno con varios cores. Un core puede ofrecer más de un thread hardware. Los threads de software son unidades de ejecución del programa, mientras que los cores son recursos físicos. Un proceso tiene su propio espacio de direcciones; sus threads comparten parte de ese espacio.

```text
Clúster
├── Nodo 0 ── socket ── cores ── threads hardware
│            └── memoria del nodo
├── Nodo 1 ── socket ── cores ── threads hardware
│            └── memoria del nodo
└── Red de interconexión entre nodos
```

La jerarquía importa porque la velocidad, capacidad y coste de acceso a memoria no son uniformes en todos los niveles.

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


*Fuentes: `07gpu/GPU-OpenACC.pdf`, pp. 3–40; `07gpu/CUDA.pdf`, pp. 2–8, 17–20.*

### 9.1. CPU vs GPU

> **Conecta con:** [1.1 paralelismo y localidad](#11-motivación) · [1.2 core y thread](#12-recursos-físicos-y-unidades-de-ejecución) · [3.3 overhead](#33-fracción-secuencial-y-overhead) · [9.3 paralelismo lógico GPU](#93-thread-warp-block-y-grid) · [↑ Índice](#índice)

**Esquema visual — Esquema conceptual: CPU orientada a latencia, GPU a throughput.**

```text
CPU                              GPU
┌─────────┬─────────┐             ┌────────────────────────┐
│ control │ control │             │ · · · · · · · · · · · │
│ cálculo │ cálculo │             │ · · · · · · · · · · · │
├─────────┴─────────┤             │ · · · · · · · · · · · │
│    caché amplia  │             ├────────────────────────┤
└───────────────────┘             │ recursos de memoria    │
                                  └────────────────────────┘
Representación cualitativa: no es un recuento de cores. RED: MEJORAR ESTE DIBUJO, HACERLO MAS SIMILAR A LAS SLIDS. 
```


Una CPU tiene relativamente pocos cores complejos, control sofisticado y cachés grandes; está orientada a baja [latencia](#42-granularidad-balance-y-comunicación) y trabajo general. Una GPU dispone de numerosos recursos de cálculo relativamente simples y está orientada a throughput RED: YA DEFINISTE ESTO? y paralelismo masivo. La CPU es adecuada para código secuencial/control; la GPU para numerosas operaciones similares independientes. RED A QUE SE REFIERE CON INDEPENDINETE?

No toda aplicación acelera por pasarla a GPU: se necesita suficiente paralelismo, transferir datos, minimizar sincronización y aprovechar la arquitectura de memoria. Una operación pequeña puede no compensar el coste de lanzamiento y transferencias.

### 9.2. Host y device

> **Conecta con:** [1.3 computación heterogénea](#13-modelos-de-memoria) · [2.3 direcciones de memoria](#23-punteros-y-paso-de-parámetros) · [10.3 regiones de datos](#103-gestión-de-datos) · [11.3 cudaMemcpy](#113-reserva-y-transferencia-de-memoria) · [↑ Índice](#índice)

**Esquema visual — Una ejecución con transferencias frente a datos residentes.**

```text
CPU RAM → GPU DRAM → kernel 1 → CPU RAM → GPU DRAM → kernel 2 → CPU
                         ↑ copias intermedias evitables ↑

CPU RAM → GPU DRAM → kernel 1 → kernel 2 → CPU RAM
                    └─ datos permanecen en device ─┘

NO SE ENTIENDE ESTE DIBUJO, HACERLO MEJOR
```


El host es la CPU y su memoria; el device, la GPU y su memoria. En una aplicación heterogénea (QUE QUIERES DECIR CON HETEROGEENERA), el host inicializa datos y coordina operaciones, y el device ejecuta regiones paralelas llamadas kernels (MMM POCO CLARO A QUE TE REFIERES CON KERNEL...).

```text
HOST (CPU + RAM)                 DEVICE (GPU + memoria)
 inicialización
       ├──────── datos ───────────────→ memoria GPU
       ├──────── lanzar kernel ───────→ miles de threads
       │                                cálculo
       ←──────── resultado ────────────┤
 continuar código de CPU
```

La estrategia básica es reservar/transferir datos de entrada, ejecutar cálculo, recuperar resultados y liberar memoria. RED: POCO CLARA LA ESTRATEGIA BASICA. Si hay muchos pasos de cálculo sobre los mismos datos, se procura mantenerlos en el device para evitar transferencias repetidas. CÓMO? METE ALGUN EJEMPLO DE LOS QUE HABIA EN LAS SLIDES.

### 9.3. Thread, warp, block y grid

> **Conecta con:** [1.2 thread lógico frente a recurso físico](#12-recursos-físicos-y-unidades-de-ejecución) · [9.1 CPU vs GPU](#91-cpu-vs-gpu) · [9.4 alcance de shared memory](#94-jerarquía-de-memoria-de-gpu) · [11.2 índices de grid y block](#112-identificar-el-trabajo-de-cada-thread) · [12.2 divergencia](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Esquema visual — Grid de 3 bloques, 64 threads por bloque, 2 warps por bloque.**

```text
Grid de un kernel (192 threads lógicos)
┌────────────────────┬────────────────────┬────────────────────┐
│ Block 0            │ Block 1            │ Block 2            │
│ Warp 0: T0...T31   │ Warp 0: T0...T31   │ Warp 0: T0...T31   │
│ Warp 1: T32...T63  │ Warp 1: T32...T63  │ Warp 1: T32...T63  │
└────────────────────┴────────────────────┴────────────────────┘
Índices globales: 0–63           64–127             128–191
El hardware puede ejecutar bloques en distintos momentos.
```


- **Thread:** unidad lógica que ejecuta el kernel sobre una parte de los datos. No equivale a un core físico.
- **Warp:** conjunto de 32 threads en las GPU NVIDIA estudiadas. Ejecutan instrucciones en grupos (modelo SIMT RED: EH? ESTO ESTA EN LAS SLIDES?); si el control diverge (RED QUE QUIERES DECIR CON EL CONTROL QUE DIVERJA? PONE EJEMPLO), se ejecutan los caminos necesarios para distintos subconjuntos.
- **Block:** grupo de threads que pueden cooperar mediante shared memory y barreras de bloque. Puede contener múltiples warps.
- **Grid:** conjunto de bloques lanzados por una invocación de kernel. Puede contener muchos más threads que los simultáneamente residentes en el hardware.

```text
Grid
├── Block 0: warp 0 (threads 0–31), warp 1 (32–63), ...
├── Block 1: warp 0 (threads 0–31), warp 1 (32–63), ...
└── ...
```

Las dimensiones de blocks/grids pueden ser 1D, 2D o 3D. Las slides presentan hasta 1024 threads por bloque como límite típico de NVIDIA. Conviene usar múltiplos de 32 para aprovechar warps completos; no es una obligación de sintaxis o ejecución. No confundir threads lanzados con threads concurrentes (CUAL ES LA DIFERENCIA). El ejemplo H100 de `GPU-OpenACC.pdf`, p. 26, señala 294 912 threads concurrentes, no un máximo general de tamaño del grid. Los límites reales dependen del dispositivo y de los recursos requeridos por el kernel.

### 9.4. Jerarquía de memoria de GPU

> **Conecta con:** [9.2 RAM host vs memoria device](#92-host-y-device) · [9.3 warp y block](#93-thread-warp-block-y-grid) · [2.6 localidad](#26-optimización-secuencial-y-localidad) · [11.4 sincronización de bloque](#114-cooperación-y-sincronización) · [12.2 coalescencia](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Esquema visual — Alcance lógico de cada memoria; no representa tamaños ni posiciones físicas exactas.**

```text
HOST: CPU + RAM
        │ transferencias host/device
DEVICE: GPU
 ┌──────────────────────┐     ┌──────────────────────┐
 │ Block 0              │     │ Block 1              │
 │ T0 [reg] T1 [reg]    │     │ T0 [reg] T1 [reg]    │
 │     ↕      ↕         │     │     ↕      ↕         │
 │  [ shared de B0 ]    │     │  [ shared de B1 ]    │
 └───────────┬──────────┘     └───────────┬──────────┘
             └─────────────┬─────────────┘
                     [ GLOBAL DRAM ]
       Cada bloque tiene su shared durante su ejecución;
       global es accesible por todos los bloques.

RED ESTE DIBUJO DEBE SER MUCHO MAS GRANDE Y DESCRIPTIVO
```

RED: ACLARA UN POQUITO MAS QUE ES EL  ALCANCE LOGICCO... NO ENTIENDO LA JERRAR QUIA DE ESTA TABLA QUE HAS HEHCO... A DONDE SE UBICA FISICAMENTE CADA MEMORIA? LOCAL Y CONSTANT NO RECUERDO HABERLAS VISTO EN LAS DIAPOSITIVAS... PERO A VER QUE ME DECIS. 

| Memoria | Alcance lógico | Función |
|---|---|---|
| Registers | thread | valores privados de acceso rápido; cantidad limitada |
| Shared memory | block | memoria rápida en el chip GPU, compartida por los threads del mismo bloque |
| Global memory (DRAM) | device | almacena arrays y datos accesibles por todos los bloques; mayor capacidad/latencia |
| Constant memory | device, lectura desde threads | datos constantes durante ejecución de kernel |
| Local memory | thread | espacio privado lógico; puede estar respaldado por memoria del dispositivo, no necesariamente registros |

La shared memory no es RAM del [host](#92-host-y-device) ni memoria exclusiva de un [warp](#93-thread-warp-block-y-grid). Cada bloque dispone de su región de shared memory durante su ejecución, y los bloques no comparten esa región. Las slides ilustran que shared memory es mucho más rápida que global memory; la cifra concreta de 500× de la p. 30 es orientativa del material, no una relación universal.

Los threads dentro de un bloque pueden intercambiar datos y sincronizarse mediante barrera de bloque. Entre bloques se puede escribir en memoria global y utilizar operaciones atómicas, pero no asumir un orden de ejecución o una barrera global ordinaria dentro de un kernel. Una estrategia común es finalizar el kernel y lanzar otro para la siguiente etapa.

---

## 10. OpenACC

[↑ Índice](#índice) · [10.1 Modelo de programación](#101-modelo-de-programación) · [10.2 Compute constructs: parallel y kernels](#102-compute-constructs-parallel-y-kernels) · [10.3 Gestión de datos](#103-gestión-de-datos) · [10.4 Atomic, reduction y async](#104-atomic-reduction-y-async) · [10.5 Compilación y verificación](#105-compilación-y-verificación)


*Fuente: `07gpu/GPU-OpenACC.pdf`, pp. 37–66; `07gpu/Laplace - recommendations.pdf`, pp. 2–5.*

### 10.1. Modelo de programación

> **Conecta con:** [6.1 directivas OpenMP](#61-modelo-forkjoin) · [9.2 host y device](#92-host-y-device) · [9.3 grid, block y warp](#93-thread-warp-block-y-grid) · [11.1 CUDA explícito](#111-modelo) · [↑ Índice](#índice)

**Esquema visual — El paralelismo de OpenACC es abstracto; correspondencia CUDA orientativa.**

```text
OpenACC             CUDA (mapeo orientativo del material)
 gang       ─────→  block
   worker   ─────→    grupo de ejecución (p. ej. warp)
     vector ─────→      threads

Bucle C + pragma → compilador → kernels GPU
No es una equivalencia universal de tamaños ni de recursos.
```


OpenACC es una API de directivas para C/C++ y Fortran, no un lenguaje GPU. Permite expresar paralelismo y gestión de datos a un compilador, con un grado de abstracción y portabilidad superior a CUDA. El coste es que ciertas optimizaciones dependientes de arquitectura no se expresan tan directamente.

Tres niveles de paralelismo descritos en el material: **gang**, **worker**, **vector**. En las slides se relacionan orientativamente con block, [warp](#93-thread-warp-block-y-grid) y thread CUDA respectivamente; el mapeo exacto depende del compilador/dispositivo. Se pueden elegir `num_gangs`, `num_workers` y `vector_length`.

### 10.2. Compute constructs: parallel y kernels

> **Conecta con:** [5.1 dependencias de iteraciones](#51-dependencias-dentro-y-entre-iteraciones) · [5.3 transformar dependencias](#53-loop-skewing-e-inducción) · [6.3 work-sharing](#63-work-sharing) · [9.3 jerarquía GPU](#93-thread-warp-block-y-grid) · [2.4 recorrido matricial](#24-arrays-matrices-y-strings) · [↑ Índice](#índice)

**Esquema visual — collapse(2): combinar espacios de iteración.**

```text
i=0: (0,0) (0,1) (0,2)
i=1: (1,0) (1,1) (1,2)
          ↓ collapse(2)
     (0,0) (0,1) (0,2) (1,0) (1,1) (1,2)
        0     1     2     3     4     5  ← espacio lógico combinado
Sólo es válido si los bucles y dependencias permiten el reparto.
```


`#pragma acc parallel` crea una región de ejecución paralela, pero sin reparto de trabajo explícito los gangs pueden ejecutar el mismo bucle redundante. `loop` indica cómo distribuir iteraciones. Se suelen combinar:

```c
#pragma acc parallel loop
for (int i=0;i<n;i++) c[i]=a[i]+b[i];
```

`#pragma acc kernels` pide al compilador analizar la región y generar kernels donde detecte paralelismo. No garantiza que todos los bucles se paralelicen: revisar los mensajes del compilador. `parallel` expresa una decisión del programador; `kernels` delega más análisis al compilador.

| Cláusula | Significado |
|---|---|
| `collapse(n)` | combinar los n bucles anidados asociados en un espacio de iteraciones |
| `independent` | afirmar que las iteraciones no presentan dependencias incompatibles |
| `seq` | ejecutar un bucle secuencialmente |
| `auto` | dejar al compilador elegir el paralelismo |
| `tile(...)` | dividir iteraciones en bloques/tiles |
| `gang`, `worker`, `vector` | indicar nivel de distribución |
| `private`, `firstprivate` | especificar atributos de datos privados |
| `reduction(op:vars)` | combinar contribuciones parciales |
| `if(cond)` / `self` | decidir dónde ejecutar según condición/modelo |
| `device_type` | particularizar directivas para dispositivos |
| `default(none/present)` | control explícito de atributos/mapeos de datos |

Forzar `independent` sin verificar el algoritmo puede causar resultados erróneos. Conviene resolver primero las [dependencias](#51-dependencias-dentro-y-entre-iteraciones) y después optimizar la distribución. `collapse(2)` puede aumentar el paralelismo disponible al recorrer una matriz, si ambos bucles son adecuados.

### 10.3. Gestión de datos

> **Conecta con:** [9.2 host/device](#92-host-y-device) · [9.4 global memory](#94-jerarquía-de-memoria-de-gpu) · [2.3 punteros y reserva](#23-punteros-y-paso-de-parámetros) · [3.3 overhead](#33-fracción-secuencial-y-overhead) · [11.3 equivalente explícito CUDA](#113-reserva-y-transferencia-de-memoria) · [13.4 región persistente en Laplace](#134-paralelizar-laplace) · [↑ Índice](#índice)

**Esquema visual — Ciclo de vida de un array en una región data.**

```text
HOST a             GPU a       HOST b           GPU b
  │ copyin ─────────→│             │               │ create
  │                  │──── kernel ───────────────→│
  │                  │──── kernel ───────────────→│
  │                  │             │←── copyout ──│
  │                  X liberar     │               X liberar
  └── a original                   └── b actualizado
present: exige el mapping existente; no equivale a copiar.
```


El coste dominante de una mala implementación puede ser transferir arrays entre CPU y GPU repetidamente. Una región `data` especifica su vida útil en el dispositivo. Para arrays C, `a[inicio:longitud]` indica la sección de memoria, no índice final.

| Cláusula | Entrada a región | Salida |
|---|---|---|
| `copy(a[0:n])` | reservar y copiar host → device | copiar device → host y liberar mapping cuando corresponda |
| `copyin` | reservar y copiar host → device | liberar sin copiar resultado |
| `copyout` | reservar sin copiar entrada | copiar device → host |
| `create` | reservar sin copiar | liberar sin copiar |
| `present` | exige que el dato esté ya presente | no efectúa una transferencia por sí misma |
| `delete` | — | elimina el mapping cuando corresponda (p. ej., `exit data`) |

```c
#pragma acc data copyin(a[0:n],b[0:n]) copyout(c[0:n])
{
    #pragma acc parallel loop
    for(int i=0;i<n;i++) c[i]=a[i]+b[i];
    #pragma acc parallel loop
    for(int i=0;i<n;i++) c[i]*=2.0f;
}
```

Así se transfieren las entradas al principio y la salida al final, no entre cada cálculo. Con `enter data` y `exit data` se puede controlar una vida útil no ligada a un bloque léxico, incluso entre funciones/archivos. Por ejemplo:

```c
#pragma acc enter data copyin(a[0:n]) create(b[0:n])
#pragma acc parallel loop present(a[0:n],b[0:n])
for(int i=0;i<n;i++) b[i]=2*a[i];
#pragma acc exit data copyout(b[0:n]) delete(a[0:n])
```

`update device(a[0:n])` actualiza la copia GPU tras cambios en CPU; `update host(a[0:n])` recupera los cambios de GPU para usarlos en CPU sin terminar la región de datos. No asumir coherencia automática entre ambas copias. Estas explicaciones describen el caso normal cuando no existe ya un mapping; las reglas completas incluyen recuentos de referencias.

### 10.4. Atomic, reduction y async

> **Conecta con:** [5.4 race condition](#54-arrays-auxiliares-y-última-iteración) · [6.4 atomic](#64-sincronización) · [4.4 reducción](#44-reducción-y-prefijos-paralelos) · [7.5 asincronía y solapamiento](#75-comunicación-no-bloqueante) · [10.3 coherencia de copias](#103-gestión-de-datos) · [↑ Índice](#índice)

**Esquema visual — Async y wait: dependencia entre cálculo y lectura.**

```text
CPU  lanzar async(1) ── trabajo independiente ── wait(1) ── usar resultado
          │                                        ↑
GPU       └─ [ kernel ] ── [ update host async(1) ]─┘
          └───── operaciones en la cola 1 ────────┘
Sin wait (o sincronización equivalente), leer el dato puede ser prematuro.
```


`atomic update` protege una actualización read-modify-write, `atomic read`/`write` protegen lecturas/escrituras admitidas, `atomic capture` guarda el valor asociado a la operación. Para agregaciones, preferir una [reducción](#44-reducción-y-prefijos-paralelos) si es aplicable, pues evita que todas las contribuciones compitan por una única ubicación.

`async` permite encolar trabajo en GPU y continuar ejecutando CPU; distintas colas pueden permitir solapamiento si hay recursos y las tareas son independientes. `wait` sincroniza respecto a una o varias colas. Antes de leer una copia CPU actualizada asíncronamente, asegurar que la transferencia terminó.

### 10.5. Compilación y verificación

> **Conecta con:** [10.2 kernels y parallel](#102-compute-constructs-parallel-y-kernels) · [10.3 transferencias](#103-gestión-de-datos) · [3.5 validación y medidas](#35-medición-experimental) · [14.6 SLURM GPU](#146-ejemplo-gpu) · [↑ Índice](#índice)

**Esquema visual — Comprobar el resultado y también lo que hizo el compilador.**

```text
lapACC.c ── nvc -acc=gpu -Minfo=all ──┬─ ejecutable
                                     └─ informe del compilador
                                                ↓
             ¿kernel? ¿reducción? ¿copias implícitas? ¿dependencias?
                        ↓
                   validar y medir
```


Las slides muestran NVIDIA HPC SDK y compilador `nvc`:

```bash
module add nvidia-hpc-sdk
pgaccelinfo
nvc -O2 -acc=gpu -Minfo=all lapACC.c -o lapACC -lm
```

El material también incluye `-ta=tesla` en ejemplos de flags de la época. `-Minfo=accel` muestra información sobre aceleración; `-Minfo=all`, más optimizaciones. Buscar mensajes de kernels generados, [dependencias](#51-dependencias-dentro-y-entre-iteraciones) que impiden paralelizar, [reducciones](#44-reducción-y-prefijos-paralelos) reconocidas y transferencias implícitas. No basta con que compile: comparar resultados con la versión secuencial y medir ejecución global, incluidas transferencias.

---

## 11. CUDA

[↑ Índice](#índice) · [11.1 Modelo](#111-modelo) · [11.2 Identificar el trabajo de cada thread](#112-identificar-el-trabajo-de-cada-thread) · [11.3 Reserva y transferencia de memoria](#113-reserva-y-transferencia-de-memoria) · [11.4 Cooperación y sincronización](#114-cooperación-y-sincronización) · [11.5 Reducción en CUDA](#115-reducción-en-cuda) · [11.6 El algoritmo importa](#116-el-algoritmo-importa)


*Fuente: `07gpu/CUDA.pdf`, pp. 4–34; `07gpu/Laplace - recommendations.pdf`, pp. 6–7; `07gpu/fire-gpu/Assignment_CUDA_firesim.pdf`.*

### 11.1. Modelo

> **Conecta con:** [9.2 host y device](#92-host-y-device) · [9.3 jerarquía de ejecución](#93-thread-warp-block-y-grid) · [9.4 espacios de memoria](#94-jerarquía-de-memoria-de-gpu) · [10.1 contraste con OpenACC](#101-modelo-de-programación) · [↑ Índice](#índice)

**Esquema visual — Quién invoca y quién ejecuta las funciones CUDA.**

```text
HOST (CPU)                     DEVICE (GPU)
main / __host__ ── <<<grid,block>>> ──→ __global__ kernel
                                          │ cada thread
                                          └─→ __device__ auxiliar
                     retorno al host / sincronización cuando corresponda
```


CUDA (*Compute Unified [Device](#92-host-y-device) Architecture*) define un modelo de computación heterogénea, estructura de ejecución/memoria e interfaz de programación para GPU NVIDIA. En lugar de depender de una directiva que transforme un bucle, el programador escribe explícitamente el kernel y la configuración de lanzamiento.

| Calificador de función | Llamada habitual | Ejecución |
|---|---|---|
| `__global__` | host, lanzamiento con `<<<...>>>` | device |
| `__device__` | device | device |
| `__host__` | host | host |

`__global__` es un kernel, normalmente con retorno `void`. Los calificadores de variables `__device__`, `__shared__`, `__constant__` indican su espacio de memoria/alcance. Los parámetros de lanzamiento especifican número de bloques, threads por bloque y opcionalmente memoria shared dinámica y stream.

### 11.2. Identificar el trabajo de cada thread

> **Conecta con:** [9.3 thread, warp, block, grid](#93-thread-warp-block-y-grid) · [2.4 índice row-major](#24-arrays-matrices-y-strings) · [5.1 iteraciones independientes](#51-dependencias-dentro-y-entre-iteraciones) · [12.2 coalescencia](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Esquema visual — Lanzamiento para n=10 elementos con 4 threads por bloque.**

```text
gridDim.x=3, blockDim.x=4, n=10
               Block 0       Block 1       Block 2
threadIdx.x    0 1 2 3       0 1 2 3       0 1  2  3
índice i       0 1 2 3       4 5 6 7       8 9 10 11
if (i<n)       ✓ ✓ ✓ ✓       ✓ ✓ ✓ ✓       ✓ ✓  ×  ×

Caso 2D: blockIdx elige un tile; threadIdx elige la celda del tile.
row = by*dy+ty, col = bx*dx+tx; index = row*m+col.
```


En una dimensión:

$$i=\texttt{blockIdx.x}\,\texttt{blockDim.x}+\texttt{threadIdx.x}.$$

`gridDim` da el número de bloques en cada dimensión; `blockDim`, threads por bloque; `blockIdx` y `threadIdx`, los índices dentro de grid y block respectivamente.

```text
blockDim.x = 4, gridDim.x = 3
Block 0        Block 1        Block 2
local 0 1 2 3  local 0 1 2 3  local 0 1 2 3
global0 1 2 3  global4 5 6 7  global8 9 10 11
```

```cuda
__global__ void fill(int n, float x, float *a) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) a[i]=x;
}
```

Para lanzar suficiente trabajo:

$$n_{\rm blocks}=\left\lceil\frac{n}{n_{\rm threads/block}}\right\rceil.$$

En C/CUDA con enteros positivos: `(n+threads-1)/threads`. El `if(i<n)` evita acceso fuera del array cuando hay threads sobrantes. El ejemplo de vector de las slides no muestra siempre esta protección, necesaria para tamaños arbitrarios.

Para una matriz de $n$ filas y $m$ columnas:

```cuda
int row=blockIdx.y*blockDim.y+threadIdx.y;
int col=blockIdx.x*blockDim.x+threadIdx.x;
if(row<n && col<m) out[row*m+col]=2*in[row*m+col];
```

```cuda
dim3 block(16,16);
dim3 grid((m+15)/16,(n+15)/16);
kernel<<<grid,block>>>(/* argumentos */);
```

### 11.3. Reserva y transferencia de memoria

> **Conecta con:** [2.3 punteros](#23-punteros-y-paso-de-parámetros) · [2.4 malloc y tamaños en bytes](#24-arrays-matrices-y-strings) · [9.2 memoria host/device](#92-host-y-device) · [9.4 global memory](#94-jerarquía-de-memoria-de-gpu) · [10.3 copyin y copyout](#103-gestión-de-datos) · [7.5 finalización asíncrona](#75-comunicación-no-bloqueante) · [↑ Índice](#índice)

**Esquema visual — Flujo de una operación CUDA sobre un array.**

```text
CPU: float *a                        GPU: float *d_a
[ datos host ] ── cudaMemcpy H2D ──→ [ datos GPU ] ← cudaMalloc
                                         │
                                    kernel<<<...>>>
                                         │
[ resultado ] ←─ cudaMemcpy D2H ─── [ resultado ]
                                         X cudaFree
 a y d_a son punteros a espacios distintos.
```


```cuda
float *d_a;
size_t bytes=(size_t)n*sizeof(float);
cudaMalloc((void**)&d_a,bytes);
cudaMemcpy(d_a,a,bytes,cudaMemcpyHostToDevice);
fill<<<(n+255)/256,256>>>(n,2.0f,d_a);
cudaMemcpy(a,d_a,bytes,cudaMemcpyDeviceToHost);
cudaFree(d_a);
```

`cudaMalloc` reserva memoria de [device](#92-host-y-device); `cudaMemcpy` transfiere un número de bytes y requiere dirección/tipo correctos (`HostToDevice`, `DeviceToHost`, `DeviceToDevice`). `cudaFree` libera memoria. Un puntero GPU no se desreferencia normalmente en código CPU. El lanzamiento del kernel es habitualmente asíncrono respecto al host; para medir/leer resultados es necesario esperar la finalización cuando corresponda (`cudaDeviceSynchronize` o las operaciones de sincronización/transferencia adecuadas). Comprobar errores CUDA de reserva, lanzamiento y ejecución. Compilación con `nvcc` para archivos `.cu`.

### 11.4. Cooperación y sincronización

> **Conecta con:** [9.3 bloque y warp](#93-thread-warp-block-y-grid) · [9.4 shared frente a global](#94-jerarquía-de-memoria-de-gpu) · [5.4 race condition](#54-arrays-auxiliares-y-última-iteración) · [6.4 barrera y atomic](#64-sincronización) · [10.4 atomic OpenACC](#104-atomic-reduction-y-async) · [↑ Índice](#índice)

**Esquema visual — Barrera local, no global.**

```text
Block 0: T0 escribe s[0] ─┐
         T1 escribe s[1] ─┼─ __syncthreads() → leer s[0], s[1]
         T2 escribe s[2] ─┘

Block 1: T0 ... T1 ... ────────── (su propio ritmo)

Una barrera de Block 0 no espera al Block 1.
Kernel 1 ── finalización ordenada ── Kernel 2: siguiente etapa global.
```


Los threads de un mismo bloque pueden utilizar `__shared__` y `__syncthreads()`. La barrera hace esperar a los threads del bloque y permite usar con seguridad resultados previos en memoria compartida. Debe ser alcanzada de manera compatible por los threads participantes; no colocarla en una rama divergente que excluya algunos threads.

`atomicAdd(&v[i], x)` realiza una actualización atómica; es útil cuando varios threads contribuyen al mismo destino, incluso desde bloques distintos usando memoria global. El acceso a una dirección muy disputada puede serializar. Atomic no constituye una barrera global. Si cada thread tiene su propia salida, no se necesita protegerla con una operación atómica.

### 11.5. Reducción en CUDA

> **Conecta con:** [4.4 árbol de reducción](#44-reducción-y-prefijos-paralelos) · [5.2 acumuladores privados](#52-reducción) · [9.4 shared memory](#94-jerarquía-de-memoria-de-gpu) · [11.2 índices y bloques](#112-identificar-el-trabajo-de-cada-thread) · [11.4 syncthreads](#114-cooperación-y-sincronización) · [12.2 divergencia y accesos a memoria](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Esquema visual — Reducción por bloques y reducción de parciales.**

```text
GLOBAL a:     [ 3 1 7 0 ]     [ 4 1 6 3 ]
                  ↓ Block 0       ↓ Block 1
SHARED:       [ 3 1 7 0 ]     [ 4 1 6 3 ]
stride=2:     [10 1 . . ]     [10 4 . . ]
                 ↓ barrera       ↓ barrera
stride=1:     [11 . . . ]     [14 . . . ]
                  ↓                 ↓
GLOBAL partial: [11, 14] → nueva etapa de reducción → 25
. = valor ya no utilizado; ambos bloques deben terminar antes de
consumir sus parciales en otra etapa.
```


El PDF presenta [reducción](#44-reducción-y-prefijos-paralelos) en árbol utilizando [shared memory](#94-jerarquía-de-memoria-de-gpu). Cada bloque carga valores desde global, reduce sus contribuciones y guarda un valor parcial. Para reducir todo el grid se requiere otra etapa (otro kernel, operación atómica o reducción posterior apropiada).

Ejemplo esquemático para número de threads por bloque potencia de 2, con un dato por thread y relleno con 0 fuera de rango:

```cuda
__global__ void reduce_sum(const float *a,float *partial,int n) {
    extern __shared__ float s[];
    unsigned int tid=threadIdx.x;
    unsigned int i=blockIdx.x*blockDim.x+tid;
    s[tid]=(i<n)?a[i]:0.0f;
    __syncthreads();
    for(unsigned int stride=blockDim.x/2;stride>0;stride>>=1) {
        if(tid<stride) s[tid]+=s[tid+stride];
        __syncthreads();
    }
    if(tid==0) partial[blockIdx.x]=s[0];
}
// Lanzar con threads*sizeof(float) bytes de shared dinámica.
```

El ejemplo produce un parcial por bloque, no la suma global. Para máximo se utiliza el operador max y una identidad adecuada. Para tamaños arbitrarios hay que evitar lecturas fuera de rango y tratar elementos sobrantes, con relleno o un esquema de reducción compatible. No confundir ser múltiplo de 32 con ser potencia de 2.

**Evolución de la reducción en las slides (pp. 23–30):**

1. Interleaved addressing con `tid % (2*s) == 0`: ramas divergentes y módulo dentro del bucle.
2. Índice calculado como `2*s*tid`: reduce la divergencia, pero puede introducir conflictos entre bancos de shared memory.
3. Sequential addressing con stride decreciente y `tid < stride`: minimiza los conflictos del esquema presentado y mejora [eficiencia](#32-speedup-y-eficiencia).
4. Optimizaciones adicionales: cargar más de un elemento por thread, recorrer datos por grid-stride y desenrollar etapas especializadas. La última fase dentro de un [warp](#93-thread-warp-block-y-grid) exige cuidado con la sincronización en arquitecturas actuales; la versión esquemática anterior conserva las [barreras](#64-sincronización).

El benchmark ilustrativo de la p. 29 pasa de 8.054 ms a 3.456 ms y 1.722 ms en las tres primeras variantes; aceleración acumulada 4.68× para ese ejemplo concreto, no un resultado general.

### 11.6. El algoritmo importa

> **Conecta con:** [4.5 matrices y productos escalares](#45-multiplicación-de-matrices) · [2.4 row-major](#24-arrays-matrices-y-strings) · [5.4 escrituras compartidas](#54-arrays-auxiliares-y-última-iteración) · [11.4 atomic](#114-cooperación-y-sincronización) · [12.2 coalescencia](#122-métricas-que-conviene-examinar) · [↑ Índice](#índice)

**Esquema visual — Matriz-vector: propiedad de la salida.**

```text
Por columnas:                         Por filas:
A[:,0] * x[0] ─┐                      Thread 0 → suma fila 0 → y[0]
A[:,1] * x[1] ─┼─→ todos actualizan y  Thread 1 → suma fila 1 → y[1]
A[:,2] * x[2] ─┘                      Thread 2 → suma fila 2 → y[2]
Necesita combinar contribuciones.      Una salida por propietario.
El patrón de memoria también importa: no basta evitar atomic.
```


Para multiplicación matriz-vector, $y_i=\sum_j A_{ij}x_j$, el reparto por columnas genera contribuciones a las mismas salidas, que deben combinarse (por ejemplo mediante `atomicAdd`). Repartir por filas permite asignar cada salida a un thread/grupo independiente, evitando atomics globales si cada resultado tiene un único propietario. Las slides contrastan formatos CSC y procesamiento por filas; además del número de operaciones, la estructura de almacenamiento y el patrón de accesos determinan el coste.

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
