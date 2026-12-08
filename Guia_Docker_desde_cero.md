# Docker desde cero

**Guía teórico-práctica de contenedores para proyectos de programación y simulación científica**  
*MSc Modelling for Science and Engineering — Natural Hazards / RI*

El objetivo de esta guía es entender Docker, no memorizar una colección de comandos. Al terminar deberíamos poder tomar un programa propio o ajeno, definir su entorno de ejecución, construir una imagen, ejecutar contenedores y recuperar los resultados en nuestro ordenador. Utilizaremos FARSITE4 y el caso Caranguejeira como aplicación concreta, pero los mismos principios se trasladan a Python, machine learning, C/C++ y otros proyectos.

> **Alcance:** la práctica realizada fue el Level 1: contenerizar y ejecutar FARSITE. El Level 2 (Burn Probability Map) no se implementó en nuestro trabajo. El Dockerfile de esta guía se reconstruye a partir de las conversaciones anteriores; no se dispone del repositorio final completo. El ZIP de Caranguejeira contiene los datos de entrada y una plantilla de configuración, no el código fuente del simulador ni el Dockerfile definitivo. Los ejemplos generales son material didáctico adicional; no representan tareas realizadas en la práctica. No se han vuelto a ejecutar los comandos en esta sesión.

## Índice

1. [El problema que resuelve Docker](#1-el-problema-que-resuelve-docker)
2. [Host, sistema operativo, kernel y máquinas virtuales](#2-host-sistema-operativo-kernel-y-máquinas-virtuales)
3. [Qué es Docker y cómo funciona](#3-qué-es-docker-y-cómo-funciona)
4. [Dockerfile, imagen y contenedor](#4-dockerfile-imagen-y-contenedor)
5. [Primer contacto con Docker](#5-primer-contacto-con-docker)
6. [Construir nuestra primera imagen](#6-construir-nuestra-primera-imagen)
7. [Instrucciones de un Dockerfile](#7-instrucciones-de-un-dockerfile)
8. [Capas, contexto de construcción y caché](#8-capas-contexto-de-construcción-y-caché)
9. [Ciclo de vida de un contenedor](#9-ciclo-de-vida-de-un-contenedor)
10. [Persistencia: bind mounts y volúmenes](#10-persistencia-bind-mounts-y-volúmenes)
11. [Rutas y permisos](#11-rutas-y-permisos)
12. [Multi-stage builds](#12-multi-stage-builds)
13. [Nuestro proyecto: FARSITE4](#13-nuestro-proyecto-farsite4)
14. [Portabilidad y cloud computing](#14-portabilidad-y-cloud-computing)
15. [Extensiones útiles para otros proyectos](#15-extensiones-útiles-para-otros-proyectos)
16. [Errores habituales y diagnóstico](#16-errores-habituales-y-diagnóstico)
17. [Resumen y comandos de referencia](#17-resumen-y-comandos-de-referencia)
18. [Fuentes](#18-fuentes)

---

## 1. El problema que resuelve Docker

Supongamos que desarrollamos un programa en nuestro ordenador y funciona perfectamente. Se lo enviamos a un compañero y, al intentar ejecutarlo, falla. El código es idéntico, pero el entorno puede no serlo.

Un programa no es solamente su código. Para ejecutarlo puede necesitar:

- un sistema operativo y determinadas bibliotecas del sistema;
- un intérprete, como Python, o un ejecutable previamente compilado;
- paquetes de terceros, como NumPy o scikit-learn;
- un compilador, como `g++`, y herramientas de construcción, como `make`;
- archivos de configuración, datos de entrada y determinadas rutas;
- permisos y variables de entorno adecuados.

Por ejemplo, una aplicación compilada en Linux puede depender de una biblioteca dinámica que existe en el ordenador donde se compiló pero que no existe en el ordenador de nuestro compañero. Un proyecto Python puede haberse entrenado con una versión de scikit-learn diferente de la que se encuentra instalada en otra máquina.

```text
                  MISMO CÓDIGO
                       |
        +--------------+---------------+
        |                              |
   Ordenador A                    Ordenador B
   Python + libs A                Python + libs B
   Configuración A                Configuración B
        |                              |
     Funciona                        Error
```

La alternativa manual consiste en enviar instrucciones de instalación y pedir a cada persona que reproduzca el entorno. Esto puede funcionar, pero es difícil de mantener y verificar.

Docker permite **empaquetar la aplicación junto con buena parte del entorno de software que necesita**, de forma que podamos ejecutar ese mismo paquete en máquinas compatibles.

```text
               Aplicación + dependencias
                           |
                    IMAGEN DOCKER
                           |
             +-------------+-------------+
             |                           |
       Contenedor A                Contenedor B
       Ordenador A                 Ordenador B
```

No copiamos el ordenador entero. Definimos el entorno de software de la aplicación y sus condiciones de ejecución. El hardware, el kernel, los datos externos y los recursos asignados siguen siendo relevantes.

### 1.1. ¿Es lo mismo que un entorno virtual de Python?

No. Un `venv` aísla principalmente el intérprete seleccionado y los paquetes Python de un proyecto respecto de otros entornos Python; normalmente depende de componentes del sistema anfitrión. Docker puede incluir también bibliotecas del sistema, comandos Linux, binarios compilados y otros runtimes, y aísla procesos y su visión de recursos.

| Herramienta | Qué resuelve principalmente |
|---|---|
| `requirements.txt` | Lista de dependencias Python para instalar. |
| `venv` | Entorno Python separado de otros proyectos. |
| Conda | Gestión de entornos y dependencias, incluidas muchas bibliotecas no Python. |
| Docker | Empaquetado y ejecución aislada de una aplicación y su entorno de usuario. |
| Máquina virtual | Ejecución de un sistema operativo invitado con su propio kernel. |

Se pueden combinar. Una imagen Docker puede, por ejemplo, instalar paquetes desde un `requirements.txt`. En un contenedor dedicado a una sola aplicación Python, un `venv` adicional suele ser opcional.

---

## 2. Host, sistema operativo, kernel y máquinas virtuales

### 2.1. El host y el kernel

El **host** (anfitrión) es la máquina donde se ejecuta Docker Engine. En nuestro entorno local, es el ordenador con Ubuntu. En un entorno remoto puede ser una máquina virtual en un servidor.

El **kernel** es el núcleo del sistema operativo. Es el componente que gestiona memoria, procesos, acceso a archivos y dispositivos, y que permite a los programas solicitar recursos del hardware mediante llamadas al sistema.

```text
Aplicaciones (Python, FARSITE, navegador...)
                     |
Bibliotecas y herramientas del sistema
                     |
                   KERNEL
                     |
          CPU / RAM / disco / red
```

Una distribución como Ubuntu reúne el kernel Linux, bibliotecas y herramientas de espacio de usuario, gestores de paquetes y otros componentes. El kernel y una distribución no son exactamente lo mismo.

### 2.2. Docker frente a una máquina virtual (VM)

Una VM virtualiza hardware y ejecuta un sistema operativo invitado completo. Un contenedor Linux, en cambio, comparte el kernel Linux de la máquina que lo ejecuta.

```text
        MÁQUINAS VIRTUALES                     CONTENEDORES LINUX

    +-----------+-----------+              +-----------+-----------+
    | Programa A| Programa B|              | Programa A| Programa B|
    | Librerías | Librerías |              | Librerías | Librerías |
    | SO guest A| SO guest B|              | Conten. A | Conten. B |
    | Kernel A  | Kernel B  |              +-----------+-----------+
    +-----------+-----------+              |    Docker / runtime   |
    |      Hipervisor        |              |    Kernel del host    |
    |      Host / hardware   |              |    Host / hardware    |
    +------------------------+              +------------------------+
```

Por eso un contenedor suele arrancar rápidamente y consumir menos recursos que una VM comparable. No necesita iniciar un kernel independiente por cada aplicación.

Si nuestra imagen parte de `ubuntu:20.04` y nuestro ordenador utiliza otra versión de Ubuntu, el programa puede utilizar las bibliotecas de Ubuntu 20.04 incluidas en la imagen, pero las llamadas al sistema son atendidas por el kernel Linux del host. No estamos arrancando un Ubuntu 20.04 completo como en una VM.

En Windows y macOS, Docker Desktop normalmente proporciona una VM Linux para ejecutar contenedores Linux. En ese caso, los contenedores comparten el kernel de esa VM. La distinción no desaparece: hay una VM que aloja varios contenedores.

### 2.3. ¿Cómo se consigue el aislamiento?

En Linux, los **namespaces** permiten que los procesos tengan vistas separadas de recursos como procesos, red y montajes de archivos. Los **cgroups** permiten contabilizar y limitar recursos como CPU y memoria. El runtime combina estos mecanismos con permisos y otros controles de seguridad.

Esto no equivale a aislamiento absoluto. Un contenedor comparte el kernel, y al concederle privilegios elevados o acceso a carpetas sensibles podemos reducir mucho la separación respecto del host.

---

## 3. Qué es Docker y cómo funciona

Docker es una plataforma para construir, distribuir y ejecutar aplicaciones en contenedores. Docker no es un contenedor: administra contenedores.

Los componentes más importantes para comenzar son:

- **Docker CLI:** el programa `docker` que invocamos desde la terminal.
- **Docker Engine:** sistema que gestiona imágenes, contenedores, redes y almacenamiento. Incluye el daemon `dockerd`.
- **Builder:** componente que construye imágenes a partir de instrucciones; Docker utiliza habitualmente BuildKit para ello.
- **Registry:** repositorio remoto de imágenes, por ejemplo Docker Hub.

```text
Terminal de VS Code / Bash
         |
         | docker build / docker run / docker ps
         v
       Docker CLI
         |
         v
    Docker Engine  <-------->  Registry (Docker Hub...)
         |
         +-- Imágenes locales
         +-- Contenedores
         +-- Redes
         +-- Volúmenes
```

La terminal de VS Code no es Docker. VS Code es el editor; Bash es el intérprete de comandos; Docker CLI es un programa ejecutado por Bash. Docker Engine es quien realiza el trabajo.

Normalmente no necesitamos conectarnos a Internet para ejecutar una imagen ya almacenada localmente, salvo que la propia aplicación necesite servicios externos. La primera descarga de una imagen o la instalación de dependencias durante el build sí suele requerir red.

---

## 4. Dockerfile, imagen y contenedor

Estos son los tres conceptos fundamentales.

| Concepto | Qué es | Analogía |
|---|---|---|
| `Dockerfile` | Archivo de texto con instrucciones para construir una imagen. | Receta / definición de una clase. |
| Imagen | Artefacto de software con archivos y configuración, utilizado como plantilla. | Molde preparado. |
| Contenedor | Instancia de una imagen con su propia configuración y capa escribible; puede estar ejecutándose o detenido. | Instancia de una clase. |

```text
Código fuente + dependencias declaradas + Dockerfile
                         |
                    docker build
                         |
                         v
                       IMAGEN
                         |
              +----------+----------+
              |          |          |
          docker run docker run docker run
              |          |          |
              v          v          v
          Cont. A     Cont. B     Cont. C
```

Una imagen no es un proceso que esté ejecutándose. Podemos tenerla en disco y no tener ningún contenedor activo. Podemos crear varios contenedores desde una misma imagen, cada uno con sus propios argumentos y datos.

La imagen es inmutable en el sentido de que sus capas no se modifican al ejecutar un contenedor. Si un proceso crea un archivo, este normalmente se escribe en la capa del contenedor o en almacenamiento montado desde fuera. No se modifica la imagen original.

Si editamos el Dockerfile o el código en el host, la imagen previamente construida tampoco cambia automáticamente. Debemos reconstruirla, salvo que el archivo editado esté siendo montado directamente durante la ejecución.

**La diferencia clave:**

```bash
docker build -t mi-programa .  # Construye una imagen
docker run mi-programa         # Crea y ejecuta un contenedor
```

---

## 5. Primer contacto con Docker

### 5.1. Instalación y comprobación

En las diapositivas se propone instalar el paquete `docker.io` de Ubuntu. En una instalación nueva que no tenga Docker configurado se puede usar esa vía:

```bash
sudo apt update
sudo apt install docker.io
sudo systemctl enable --now docker
```

Son comandos para Ubuntu con systemd. `apt update` actualiza el índice de paquetes; `apt install` instala Docker; `systemctl` habilita y arranca el servicio. No mezclar esta instalación con Docker CE o Docker Desktop sin comprobar antes la configuración existente. Si ya tenemos Docker funcionando, no hace falta reinstalarlo. Para versiones y procedimientos específicos conviene consultar la documentación oficial de instalación.

```bash
docker --version       # Versión del cliente
sudo docker version    # Información del cliente y del servidor
sudo docker info       # Estado y configuración general del Engine
```

En los ejemplos siguientes omitiremos `sudo` por legibilidad. Si nuestro Docker Engine requiere privilegios, añadir `sudo` delante de `docker`, como hicimos en la práctica. Pertenecer al grupo `docker` suele conceder privilegios equivalentes a root sobre el host: no es una modificación inocua.

### 5.2. Hello world

```bash
docker run hello-world
```

Si la imagen no está disponible localmente, Docker la descarga de Docker Hub (con la política de pull habitual). Después crea un contenedor, ejecuta el programa de prueba, muestra su salida y termina. No estamos instalando manualmente `hello-world` como programa del host.

```bash
docker image ls   # Imágenes disponibles
docker ps         # Contenedores ejecutándose
docker ps -a      # Todos los contenedores, también los detenidos
```

Es normal que `docker ps` esté vacío tras el ejemplo. El proceso de prueba ya finalizó. En cambio, `docker ps -a` mostrará el contenedor detenido, si no se eliminó.

### 5.3. Entrar en un entorno Ubuntu aislado

```bash
docker run --rm -it ubuntu:20.04 bash
```

- `ubuntu:20.04`: imagen y etiqueta (tag).
- `-i`: mantiene abierta la entrada estándar.
- `-t`: asigna una pseudoterminal.
- `bash`: programa que queremos ejecutar dentro del contenedor.
- `--rm`: elimina automáticamente el contenedor cuando termina.

Una vez dentro podemos ejecutar:

```bash
cat /etc/os-release
pwd
ls /
whoami
exit
```

Estos comandos ven el entorno del contenedor. Si creamos un archivo allí y salimos, se perderá al eliminar el contenedor, salvo que esté en un montaje persistente. El Ubuntu anfitrión no se reemplaza.

---

## 6. Construir nuestra primera imagen

Vamos a construir un ejemplo que no depende de FARSITE, para entender la mecánica antes de pasar al caso real.

### 6.1. Estructura de archivos

Crear una carpeta `docker-demo` con estos dos archivos:

```text
docker-demo/
├── Dockerfile
└── main.py
```

`main.py`:

```python
import sys

nombre = sys.argv[1] if len(sys.argv) > 1 else "mundo"
print(f"Hola, {nombre}, desde Docker")
```

`Dockerfile` (sin extensión):

```dockerfile
FROM python:3.12-slim
WORKDIR /app
COPY main.py .
ENTRYPOINT ["python", "main.py"]
CMD ["mundo"]
```

La imagen base ya contiene Python. No necesita que Python 3.12 esté instalado en el host. Hemos elegido una etiqueta explícita como ejemplo, no una versión de producción garantizada eternamente.

### 6.2. Build

Desde el directorio `docker-demo`:

```bash
docker build -t demo-python:1.0 .
```

Descomposición:

```text
docker    build    -t    demo-python:1.0    .
  |         |       |           |           |
  CLI    construir  tag     nombre:tag      contexto de build
```

El punto significa el directorio actual. Docker obtiene la imagen base, prepara `/app`, copia `main.py` dentro de la imagen y guarda la configuración de arranque. No ejecuta `main.py` en este momento.

```bash
docker image ls
```

### 6.3. Run

```bash
docker run --rm demo-python:1.0
# Resultado esperado: Hola, mundo, desde Docker

docker run --rm demo-python:1.0 Agustin
# Resultado esperado: Hola, Agustin, desde Docker
```

El segundo comando sustituye los argumentos predeterminados de `CMD`. No hemos cambiado ni reconstruido la imagen. Solo hemos creado un nuevo contenedor con otros argumentos.

Si modificamos `main.py`, deberemos ejecutar de nuevo `docker build` para incorporar la versión nueva a la imagen.

---

## 7. Instrucciones de un Dockerfile

Un Dockerfile no es un script Bash, aunque algunas instrucciones ejecuten comandos mediante un shell. Cada instrucción pertenece a la sintaxis de Docker.

### 7.1. `FROM`: imagen base

```dockerfile
FROM ubuntu:20.04
```

Establece la base de una etapa de construcción. En este ejemplo tenemos herramientas básicas y bibliotecas de Ubuntu 20.04 en espacio de usuario. No contiene necesariamente el compilador ni todos los paquetes de un Ubuntu de escritorio.

El formato de una referencia suele ser `repositorio:tag`. Si no ponemos tag, Docker utiliza normalmente `latest`. `latest` es un nombre de etiqueta, no una garantía de que sea la versión más nueva.

### 7.2. `RUN`: ejecutar durante el build

```dockerfile
RUN apt-get update && apt-get install -y --no-install-recommends g++ make
```

Ejecuta comandos durante la construcción de la imagen. Las modificaciones de archivos producidas pasan a formar parte de las capas resultantes.

`&&` es sintaxis del shell: ejecuta el segundo comando solo si el primero terminó correctamente. `-y` responde afirmativamente a las preguntas de instalación; `--no-install-recommends` evita instalar paquetes recomendados no imprescindibles. Se suele limpiar `/var/lib/apt/lists/*` al final de la misma instrucción para reducir espacio en esa capa.

Si escribimos `RUN python main.py`, el script se ejecutaría durante el build, no cada vez que iniciamos el contenedor. Para un simulador, normalmente queremos compilar durante el build y simular durante el run.

### 7.3. `WORKDIR`: directorio de trabajo dentro de la imagen

```dockerfile
WORKDIR /app
```

Establece el directorio de trabajo para las instrucciones siguientes y, por defecto, para el proceso al ejecutar el contenedor. Si no existe, Docker lo crea. No cambia nuestro directorio de trabajo en la terminal del host.

A diferencia de `RUN cd /app`, que solo afecta a ese comando de construcción, `WORKDIR` establece el directorio para las instrucciones posteriores.

### 7.4. `COPY`: introducir archivos en la imagen

```dockerfile
WORKDIR /app
COPY main.py .
```

El origen `main.py` se busca en el **contexto de build**. El destino `.` corresponde al directorio de trabajo de la imagen (`/app`).

```text
Host: docker-demo/main.py  -- COPY -->  Imagen: /app/main.py
```

No es una sincronización de archivos. Es una copia incorporada al construir la imagen. Si se edita el original después del build, la copia de la imagen no se actualiza.

`ADD` también introduce contenido y tiene capacidades adicionales, como extraer determinados archivos tar locales; para una copia ordinaria es preferible `COPY` por claridad.

### 7.5. `ENTRYPOINT` y `CMD`: qué se ejecutará al arrancar

Podemos definir solo `CMD`:

```dockerfile
CMD ["python", "main.py"]
```

O separar el ejecutable de sus argumentos:

```dockerfile
ENTRYPOINT ["python", "main.py"]
CMD ["mundo"]
```

En este segundo caso, el comando efectivo por defecto será `python main.py mundo`. Al hacer `docker run imagen otro`, Docker sustituye los argumentos de `CMD` y conserva `ENTRYPOINT`, de modo que ejecutará `python main.py otro`.

| Configuración de la imagen | Comando de ejecución | Resultado |
|---|---|---|
| `CMD ["python", "main.py"]` | `docker run imagen` | `python main.py` |
| Igual | `docker run imagen bash` | `bash` (reemplaza CMD) |
| `ENTRYPOINT ["python", "main.py"]` + `CMD ["mundo"]` | `docker run imagen` | `python main.py mundo` |
| Igual | `docker run imagen Ana` | `python main.py Ana` |

Se recomienda la forma JSON con comillas dobles (exec form) cuando queremos ejecutar directamente un programa y evitar un shell intermedio. No expande variables del shell ni procesa tuberías automáticamente. Si queremos un shell de diagnóstico en una imagen que tiene `ENTRYPOINT` fijo, debemos sustituirlo:

```bash
docker run --rm -it --entrypoint /bin/bash imagen
```

### 7.6. Otras instrucciones

| Instrucción | Función | Ejemplo |
|---|---|---|
| `ENV` | Variable de entorno disponible en instrucciones posteriores y en runtime. | `ENV OMP_NUM_THREADS=4` |
| `ARG` | Parámetro de construcción, no variable de runtime automática. | `ARG VERSION=1.0` |
| `USER` | Usuario para las instrucciones siguientes y la ejecución por defecto. | `USER 1000:1000` |
| `EXPOSE` | Documenta el puerto que espera utilizar la aplicación; no lo publica. | `EXPOSE 8000` |
| `LABEL` | Metadatos de la imagen. | `LABEL version="1.0"` |

Ni `ARG` ni `ENV` son mecanismos adecuados para guardar contraseñas o claves privadas en una imagen.

---

## 8. Capas, contexto de construcción y caché

### 8.1. Las capas (layers)

Una imagen se compone de capas de filesystem de solo lectura y metadatos de configuración. Las capas representan cambios acumulados. Al construir, Docker puede reutilizar capas ya existentes.

```text
IMAGEN
+----------------------------------+
| Código de nuestra aplicación     | <- COPY
+----------------------------------+
| Dependencias instaladas          | <- RUN
+----------------------------------+
| Capas de la imagen base          | <- FROM
+----------------------------------+

CONTENEDOR
+----------------------------------+
| Capa escribible del contenedor   | <- Cambios durante el run
+----------------------------------+
| Capas de imagen compartidas (RO) |
+----------------------------------+
```

Dos contenedores pueden compartir las mismas capas de imagen y tener capas escribibles independientes. No es necesario duplicar completamente todos los archivos de la imagen para cada ejecución.

No todas las instrucciones añaden archivos: algunas, como `CMD`, principalmente configuran metadatos.

### 8.2. Caché del build

Docker puede reutilizar el resultado de instrucciones de construcción cuando no cambian sus entradas relevantes. Si cambiamos una instrucción o un archivo copiado, los pasos dependientes pueden tener que reconstruirse.

En Python, suele ser mejor escribir:

```dockerfile
FROM python:3.12-slim
WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY main.py .
CMD ["python", "main.py"]
```

Así, modificar `main.py` no obliga normalmente a reinstalar todas las dependencias, porque ese `COPY` se encuentra después de la instalación.

```bash
docker build -t mi-app .
docker build --no-cache -t mi-app .  # No reutilizar la caché de build
docker build --pull -t mi-app .      # Comprobar si existe una base actualizada
```

`--no-cache` no garantiza por sí solo que se actualice la imagen base; `--pull` cumple otra función.

### 8.3. Contexto de build y `.dockerignore`

El contexto es el conjunto de archivos que el builder tiene disponible para operaciones como `COPY`. En `docker build -t mi-app .`, el contexto es el directorio actual, sujeto a exclusiones.

Si nuestro proyecto contiene un dataset de 20 GB y no lo necesitamos en la imagen, no queremos incluirlo en el contexto. Creamos un archivo `.dockerignore` en la raíz:

```gitignore
.git/
.venv/
__pycache__/
*.pyc
.env
Output/
```

No confundir con `.gitignore`: uno controla qué archivos se incluyen en el contexto de Docker y el otro qué archivos no rastreados ignora Git. Un archivo excluido por `.dockerignore` tampoco estará disponible para un `COPY` normal.

El Dockerfile puede estar en otro sitio mediante `-f`, pero el contexto sigue siendo el argumento final:

```bash
docker build -f docker/Dockerfile -t mi-app .
```

---

## 9. Ciclo de vida de un contenedor

Un contenedor tiene un proceso principal. Cuando este termina, normalmente el contenedor pasa a estar detenido. Para aplicaciones por lotes (simulaciones, scripts de análisis) eso es lo esperado; para un servidor web esperamos que continúe activo mientras ofrece el servicio.

```text
           docker create
IMAGEN --------------------> CREADO
                                |
                           docker start
                                v
                            EJECUTANDO
                                |
                     termina / docker stop
                                v
                             DETENIDO
                                |
                            docker rm
                                v
                             ELIMINADO

docker run = crear + arrancar (y, si corresponde, descargar la imagen)
```

### 9.1. Identidad: nombre del contenedor vs nombre de la imagen

```bash
docker run --name ejemplo demo-python:1.0
```

`ejemplo` es el nombre del contenedor. `demo-python:1.0` es la imagen. `docker logs ejemplo` recibe un nombre de contenedor; `docker image inspect demo-python:1.0` recibe el nombre de la imagen.

```bash
docker ps -a
docker logs ejemplo
docker start -a ejemplo  # Reinicia ese mismo contenedor, adjuntando la salida
docker rm ejemplo        # Lo elimina cuando está detenido
```

`docker start` no crea otro contenedor ni incorpora cambios de una imagen reconstruida; reutiliza la configuración y capa escribible del contenedor anterior. `docker run` crea una instancia nueva.

### 9.2. Foreground, background e inspección

Para experimentar con un contenedor que permanezca activo:

```bash
docker run -d --name laboratorio ubuntu:20.04 sleep 600
docker ps
docker exec -it laboratorio bash
```

`-d` (detached) deja el contenedor ejecutándose en segundo plano. `docker exec` inicia un proceso adicional en un contenedor que ya está activo; no sirve para entrar en un contenedor que ha terminado. Salir de la sesión iniciada por `exec` no detiene necesariamente el proceso principal (`sleep`).

```bash
docker logs laboratorio
docker inspect laboratorio
docker stats --no-stream laboratorio
docker stop laboratorio
docker rm laboratorio
```

`docker stop` solicita la terminación del proceso y, si no termina en el plazo configurado, puede forzarla. `docker logs` recupera lo que ha llegado a los streams de salida gestionados por Docker; no muestra automáticamente cualquier archivo de log interno.

### 9.3. El significado de `--rm`

```bash
docker run --rm demo-python:1.0
```

Elimina el contenedor cuando finaliza, no la imagen. Es práctico para cálculos de una sola ejecución. Si estamos depurando un fallo, podemos omitirlo para conservar el contenedor, examinar el código de salida, consultar logs o copiar archivos. No usar `--rm` como estrategia de conservación de resultados: para ello necesitamos montajes.

---

## 10. Persistencia: bind mounts y volúmenes

Este fue uno de los conceptos centrales de nuestra práctica. Si un programa ejecutado dentro de Docker produce archivos, ¿dónde quedan?

### 10.1. Sin almacenamiento externo

Supongamos que el programa escribe `/app/output.csv`. Por defecto, se crea en la capa escribible del contenedor. No aparece automáticamente en nuestro directorio del host.

Si paramos y arrancamos el mismo contenedor, el archivo sigue allí. Si eliminamos el contenedor, su capa escribible se pierde. En un trabajo científico esto es un problema: no queremos perder los resultados al limpiar contenedores.

### 10.2. Bind mount: montar una carpeta del host

Un bind mount permite que una ruta del contenedor apunte a un archivo o directorio del host.

```bash
mkdir -p Output

docker run --rm \
    -v "$PWD/Output:/results" \
    ubuntu:20.04 \
    sh -c 'echo "Resultado de la simulacion" > /results/result.txt'

cat Output/result.txt
```

`$PWD` es una variable de Bash con el directorio actual del host. Las comillas dobles permiten expandirla y conservar rutas con espacios. La barra inversa `\` al final de una línea permite continuar el mismo comando en la línea siguiente.

```text
HOST                                   CONTENEDOR
/home/user/proyecto/Output   <------>   /results
          result.txt                     result.txt

       Es el mismo almacenamiento visto desde dos rutas.
```

El formato de `-v` es:

```text
-v origen_en_el_host:destino_en_el_contenedor[:opciones]
```

El montaje se realiza al crear el contenedor, no durante el build. Los cambios escritos por el programa en `/results` son visibles en `Output` del host; al eliminar el contenedor, los datos siguen en el host.

Con `--mount` la misma operación puede escribirse de forma más explícita:

```bash
docker run --rm \
    --mount "type=bind,source=$PWD/Output,target=/results" \
    ubuntu:20.04 ls /results
```

Con esta forma, normalmente el directorio de origen debe existir previamente. Con `-v`, Docker puede crear como directorio una ruta de origen inexistente, algo que puede ocultar un error tipográfico o generar problemas de permisos. Por eso creamos `Output` con `mkdir -p` antes de montar.

### 10.3. Datos de entrada de solo lectura

```bash
mkdir -p Input Output

docker run --rm \
    -v "$PWD/Input:/data:ro" \
    -v "$PWD/Output:/results" \
    ubuntu:20.04 ls /data
```

`ro` significa read-only. El contenedor puede leer los datos de entrada, pero no modificarlos a través de ese montaje. El montaje de salida, por defecto, permite leer y escribir según los permisos del filesystem.

Un montaje sobre un directorio ya existente dentro de la imagen oculta los contenidos originales de ese directorio mientras el montaje esté activo; no los borra de la imagen. Por ejemplo, si montamos una carpeta vacía sobre `/app`, podríamos ocultar `main.py` y provocar un error.

### 10.4. Volumen administrado por Docker

Aunque en clase se utilizó el término «shared volume» para el montaje de directorios locales, Docker distingue entre bind mounts y volúmenes administrados.

```bash
docker volume create datos-demo

docker run --rm -v datos-demo:/data ubuntu:20.04 \
    sh -c 'echo persistente > /data/test.txt'

docker run --rm -v datos-demo:/data ubuntu:20.04 cat /data/test.txt

docker volume ls
docker volume inspect datos-demo
```

`datos-demo` es un volumen con nombre, gestionado por Docker, no una ruta absoluta a nuestra carpeta del proyecto. Los dos contenedores pueden acceder a los datos del mismo volumen, incluso después de que el primero haya sido eliminado.

| Alternativa | Ubicación y uso típico | Persiste al eliminar el contenedor |
|---|---|---|
| Capa escribible | Archivos temporales internos | No |
| Bind mount | Directorio o archivo conocido del host; datasets y resultados | Sí |
| Volumen con nombre | Almacenamiento gestionado por Docker; bases de datos | Sí, hasta eliminar el volumen |
| `tmpfs` | Almacenamiento temporal respaldado por memoria del host | No |

Para nuestra práctica, el bind mount fue la elección natural: queríamos acceder directamente a los resultados desde VS Code y el sistema de archivos local. No necesitábamos crear un volumen con nombre.

### 10.5. Copiar un archivo después de ejecutar

También existe `docker cp`:

```bash
docker cp nombre-contenedor:/ruta/resultado.csv ./resultado.csv
```

Puede usarse incluso con un contenedor detenido que todavía exista. Para una simulación repetible, un montaje de salida desde el principio resulta más cómodo que recuperar archivos manualmente cada vez.

---

## 11. Rutas y permisos

### 11.1. Hay dos sistemas de rutas

```text
HOST                                  CONTENEDOR
/home/user/proyecto/                  /simulation/
├── Dockerfile                        ├── Input/
├── Caranguejeira/                    ├── Settings_simulacio.txt
└── Output/                           └── Output/
       ^                                     |
       +----------- bind mount --------------+
```

Una ruta absoluta válida en el host no tiene por qué existir dentro del contenedor. Si el programa lee `/home/user/proyecto/Input`, encontrará un error salvo que hayamos creado o montado esa ruta dentro del contenedor.

Por eso las rutas de archivos en la configuración de FARSITE deben ser las que ve el programa: las de dentro del contenedor. Docker no interpreta ni corrige automáticamente las rutas escritas en los archivos `.txt`.

`WORKDIR /simulation/Output` determina desde dónde se resuelven rutas relativas como `Settings.txt`. No cambia las rutas absolutas, como `/simulation/Settings_simulacio.txt`.

### 11.2. Permisos en Linux: UID y GID

Linux utiliza identificadores numéricos de usuario (UID) y de grupo (GID). Podemos consultar los nuestros con:

```bash
id
id -u
id -g
```

Si el proceso del contenedor se ejecuta como root (UID 0) en un Docker Engine convencional sin remapeo, puede crear archivos propiedad de root en una carpeta montada del host. Después, nuestro usuario puede no ser capaz de modificarlos normalmente.

En la práctica se utilizó esta opción:

```bash
--user "$(id -u):$(id -g)"
```

Bash evalúa las dos expresiones `$(...)` antes de lanzar Docker. Por ejemplo, si ambos identificadores valen 1000, el argumento resultante es `--user 1000:1000`.

Así, en un Docker Engine Linux convencional, el proceso utiliza el UID/GID del usuario del host, incluso aunque no exista una cuenta con ese nombre dentro de la imagen. Los archivos que escribe en un bind mount suelen quedar bajo esa identidad. Debemos asegurarnos de que las rutas internas y la carpeta de salida sean accesibles para ese usuario; Docker no cambia automáticamente sus permisos.

No es lo mismo que `sudo docker run`: `sudo` controla cómo invocamos el cliente Docker en el host; `--user` controla la identidad del proceso dentro del contenedor. Podemos utilizar ambas opciones simultáneamente.

```bash
mkdir -p Output
sudo docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$PWD/Output:/results" \
    ubuntu:20.04 sh -c 'touch /results/prueba.txt'
ls -ln Output
```

En configuraciones rootless, con user namespaces o con Docker Desktop en otros sistemas operativos, la correspondencia de permisos puede funcionar de otra manera. La expresión anterior es para nuestra terminal Bash de Linux, no para copiarla literalmente a PowerShell.

---
## 12. Multi-stage builds

### 12.1. Construir un programa no es lo mismo que ejecutarlo

En un programa compilado, como FARSITE, distinguimos dos fases:

```text
Código fuente C/C++
        |
        | g++, make, cabeceras, bibliotecas de desarrollo
        v
    Ejecutable
        |
        | bibliotecas dinámicas de ejecución, datos y parámetros
        v
    Resultados
```

Para compilar necesitamos herramientas que no son necesarias para ejecutar el binario. Si usamos una única etapa, todas esas herramientas pueden quedar instaladas en la imagen final aunque no volvamos a utilizarlas.

Un **multi-stage build** permite dividir el Dockerfile en varias etapas, cada una iniciada por `FROM`. Podemos copiar solamente los artefactos que necesitamos de una etapa a otra.

```text
  ETAPA 1: builder                     ETAPA 2: runtime
  +----------------------+             +----------------------+
  | Ubuntu base          |             | Ubuntu base          |
  | Compilador + make    |             | Librerías runtime    |
  | Código fuente        |             | Ejecutable           |
  |                      |             | Datos/configuración  |
  | make -> ejecutable   | --- COPY -> | ENTRYPOINT/CMD       |
  +----------------------+             +----------------------+
                                               |
                                         IMAGEN FINAL
                                               |
                                           docker run
```

El builder no forma parte necesariamente de la imagen final. Puede quedar almacenado en la caché de construcción, pero sus archivos no pasan a la segunda etapa excepto los que copiemos explícitamente o los que la etapa herede de su propia base.

### 12.2. Ejemplo mínimo con C++

Archivo `main.cpp`:

```cpp
#include <iostream>

int main() {
    std::cout << "Hola desde C++ dentro de Docker\n";
    return 0;
}
```

Dockerfile:

```dockerfile
FROM ubuntu:20.04 AS builder
RUN apt-get update && apt-get install -y --no-install-recommends g++ \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY main.cpp .
RUN g++ -O2 main.cpp -o programa

FROM ubuntu:20.04 AS runtime
RUN apt-get update && apt-get install -y --no-install-recommends libstdc++6 \
    && rm -rf /var/lib/apt/lists/*
COPY --from=builder /src/programa /usr/local/bin/programa
ENTRYPOINT ["programa"]
```

`AS builder` asigna un nombre a la primera etapa. `COPY --from=builder` toma el archivo desde el filesystem de esa etapa, no desde el directorio del host. La segunda etapa empieza de nuevo desde una imagen base Ubuntu y no hereda automáticamente el compilador.

```bash
docker build -t demo-cpp .
docker run --rm demo-cpp
```

Esta es la misma estrategia que usamos con FARSITE. La diferencia es que nuestro simulador requería más archivos, un Makefile y bibliotecas específicas.

### 12.3. Bibliotecas de desarrollo frente a bibliotecas de ejecución

Un paquete de desarrollo suele contener cabeceras y archivos necesarios para compilar y enlazar un programa. El paquete de ejecución contiene, entre otros archivos, bibliotecas compartidas (`.so`) que puede necesitar el binario al arrancar.

Por ejemplo, `libncurses-dev` permite compilar aplicaciones que utilizan ncurses (biblioteca de interfaces de terminal); `libncurses6` suministra una biblioteca de ejecución. `libstdc++6` corresponde a la biblioteca estándar de C++ en runtime y `libgomp1` al soporte de ejecución de OpenMP de GCC. `libtinfo6` aporta funciones relacionadas con capacidades del terminal.

Para inspeccionar las dependencias dinámicas de un binario de confianza:

```bash
ldd /usr/local/bin/programa
```

Si vemos `not found`, puede faltar una biblioteca en la imagen runtime. Usar bases compatibles en ambas etapas reduce el riesgo de incompatibilidad entre versiones de bibliotecas o ABI. No basta con copiar un binario si este depende de bibliotecas que no están disponibles en destino.

---

## 13. Nuestro proyecto: FARSITE4

### 13.1. Qué pretendíamos resolver

FARSITE es un simulador de propagación de incendios forestales. Para una simulación necesita información del terreno, humedad del combustible, meteorología, viento, ignición y parámetros temporales, entre otros. Produce archivos de resultados, como perímetros y tiempos de llegada del fuego.

El Level 1 de la práctica consistía en preparar un Dockerfile y ejecutar el simulador para el caso asignado. El ejercicio de las diapositivas (p. 105 de `RI-Exercices-2627.pdf`) distingue este objetivo de un Level 2 basado en múltiples simulaciones y mapas de probabilidad. Solo realizamos el primero.

Comenzamos utilizando OpenNebula como entorno remoto y después trasladamos el trabajo a Ubuntu local, utilizando VS Code. El propósito era no depender de que FARSITE estuviera instalado previamente en el ordenador: la imagen debía contener el entorno y el ejecutable construido desde el código fuente.

```text
HOST: PROYECTO FARSITE
  |
  +-- Dockerfile
  +-- ORIGINAL/core/          código C/C++ y Makefile
  +-- Caranguejeira/Input/    datos de entrada
  +-- Caranguejeira/Settings_simulacio.txt
  |
  | docker build
  v
  IMAGEN: farsite4-caranguejeira
  +-- Ejecutable farsite4P
  +-- Bibliotecas necesarias
  +-- Datos y configuración
  |
  | docker run + montaje de salida
  v
  CONTENEDOR: ejecuta farsite4P -i /simulation/Settings_simulacio.txt
  |
  | escribe en /simulation/Output
  v
  HOST: Output/               resultados persistentes
```

### 13.2. Estructura del proyecto

Reconstrucción de la estructura relevante, omitiendo archivos auxiliares:

```text
FARSITE4_Caranguejeira_Docker/
├── Dockerfile
├── ORIGINAL/
│   └── core/
│       ├── Makefile
│       └── ...                  fuentes del simulador
├── Caranguejeira/
│   ├── Input/
│   │   ├── ASCII_files/
│   │   └── GIS_themes/
│   └── Settings_simulacio.txt
└── Output/                      carpeta local de resultados
```

El ZIP original (`10-Caranguejeira.zip`) contiene una carpeta llamada `01-Caranguejeira`, no `Caranguejeira`. La estructura anterior corresponde a las rutas del Dockerfile recuperado. Si se parte del ZIP, habrá que adaptar el nombre del directorio o las instrucciones `COPY`. El código `ORIGINAL/core` debe obtenerse por separado del material original de FARSITE.

Al inspeccionar el ZIP se observan archivos `.lcp` (paisaje), `.fms` (humedad), `.adj` (ajustes), `.wtr` (meteorología), `.wnd` (viento), `.shp` y archivos asociados a los shapefiles. También hay un `Settings_simulacio.txt` con rutas incompletas, horas y fechas sin rellenar y `timestep = 0m`. Es una plantilla, no la configuración definitiva de nuestra simulación.

### 13.3. Dockerfile multietapa del proyecto

Esta es una **reconstrucción didáctica** del Dockerfile recordado. Mantiene sus decisiones esenciales: Ubuntu 20.04, compilación mediante `make normal`, instalación de bibliotecas de runtime, copia del caso, directorio de trabajo de salida, `ENTRYPOINT` y ruta absoluta en `CMD`. Las opciones de reducción de tamaño y los comentarios se presentan de forma normalizada para facilitar su estudio.

```dockerfile
# ============================================================
# ETAPA 1: BUILD — compilar el simulador
# ============================================================
FROM ubuntu:20.04 AS builder

# Herramientas y bibliotecas de desarrollo
RUN apt-get update && apt-get install -y --no-install-recommends \
    g++ \
    make \
    libncurses-dev \
    && rm -rf /var/lib/apt/lists/*

# Directorio de compilación interno
WORKDIR /src

# Incorporar el código fuente y el Makefile desde el host
COPY ORIGINAL/core/ .

# Ejecutar el objetivo normal del Makefile de FARSITE
RUN make normal

# ============================================================
# ETAPA 2: RUNTIME — ejecutar el simulador
# ============================================================
FROM ubuntu:20.04 AS runtime

# Instalar únicamente las bibliotecas de ejecución identificadas
RUN apt-get update && apt-get install -y --no-install-recommends \
    libncurses6 \
    libtinfo6 \
    libgomp1 \
    libstdc++6 \
    && rm -rf /var/lib/apt/lists/*

# Transferir el ejecutable desde la etapa builder
COPY --from=builder /src/farsite4P /usr/local/bin/farsite4P

# Incorporar los datos del caso y su configuración
WORKDIR /simulation
COPY Caranguejeira/Input/ /simulation/Input/
COPY Caranguejeira/Settings_simulacio.txt /simulation/Settings_simulacio.txt

# Preparar el directorio de resultados
RUN mkdir -p /simulation/Output
WORKDIR /simulation/Output

# Programa principal y argumentos por defecto
ENTRYPOINT ["farsite4P"]
CMD ["-i", "/simulation/Settings_simulacio.txt"]
```

#### Etapa 1: ¿qué sucede exactamente?

1. `FROM` establece el entorno de compilación.
2. Instalamos `g++`, `make` y `libncurses-dev` dentro de esa etapa. No necesitamos instalar esas herramientas en el host para compilar con Docker.
3. `WORKDIR /src` establece el directorio interno de compilación.
4. `COPY ORIGINAL/core/ .` transfiere los fuentes del contexto a `/src`.
5. `RUN make normal` ejecuta la construcción indicada por el Makefile; se espera que produzca `/src/farsite4P`. El objetivo `normal` pertenece a ese Makefile, no a Docker.

#### Etapa 2: ¿qué sucede exactamente?

1. Empezamos desde otra base Ubuntu.
2. Instalamos las bibliotecas dinámicas necesarias para ejecutar el simulador.
3. Copiamos el binario resultante de la etapa anterior. `/usr/local/bin` forma parte habitualmente del `PATH`, por eso podemos invocar `farsite4P` sin anteponer `./` ni escribir la ruta absoluta.
4. Copiamos los datos de entrada y el archivo de parámetros.
5. Preparamos la carpeta de resultados y la convertimos en directorio de trabajo.
6. Definimos el comando de inicio del contenedor.

Docker no ejecuta la simulación al construir esta imagen. Solamente deja preparada la aplicación con todo lo necesario para que se ejecute después.

La elección histórica de Ubuntu 20.04 ayudaba a mantener un entorno compatible con el código legado. No implica que sea la mejor base para proyectos nuevos; hay que revisar el soporte de seguridad y comprobar compatibilidad antes de actualizar la distribución.

### 13.4. Configuración de FARSITE: adaptar las rutas

El programa recibe un archivo de configuración mediante `-i`. No es una opción de Docker: es una opción del programa FARSITE.

Por ejemplo, estas rutas internas son coherentes con el Dockerfile anterior y con los nombres de archivos presentes en el ZIP:

```ini
landscapeFile = /simulation/Input/ASCII_files/Caranguejeira_13_07_2022_2300.lcp
fuelmoisturefile = /simulation/Input/GIS_themes/fmoistures.fms
adjustmentFile = /simulation/Input/GIS_themes/ashley.adj
weatherFile0 = /simulation/Input/GIS_themes/Caranguejeira_weather.wtr
windFile0 = /simulation/Input/GIS_themes/Caranguejeira_wind.wnd
ignitionFile = /simulation/Input/GIS_themes/Caranguejeira_12_07_2022_2300.shp
ignitionFileType = polygon

RasterFileName = /simulation/Output/raster
VectorFileName = /simulation/Output/vector.VCT
shapefile = /simulation/Output/shape.shp
```

Este fragmento es **ilustrativo**, no una reproducción de nuestro archivo final ni una selección validada de parámetros de simulación. Aún hay que rellenar y comprobar los parámetros temporales, `timestep`, resoluciones y opciones de salida a partir del caso. No conviene inventar los valores si el objetivo es reproducir exactamente el incendio estudiado.

Lo importante para Docker es que todas las rutas existan **dentro del contenedor**, y que las salidas apunten a una ubicación escribible y persistente.

### 13.5. Construir y comprobar la imagen

Desde la carpeta del proyecto que contiene el Dockerfile y los archivos requeridos:

```bash
sudo docker build -t farsite4-caranguejeira .
sudo docker image ls
```

Una sola orden `docker build` procesa las dos etapas. No tenemos que construir manualmente una imagen por etapa ni iniciar primero un contenedor builder. El resultado habitual es la imagen de la última etapa con la etiqueta indicada.

Si queremos comprobar el contenido de la imagen antes de ejecutar la simulación:

```bash
sudo docker run --rm -it \
    --entrypoint /bin/bash farsite4-caranguejeira
```

Dentro del contenedor:

```bash
pwd
ls -l /simulation
ls -l /simulation/Input
ls -l /usr/local/bin/farsite4P
ldd /usr/local/bin/farsite4P
exit
```

Hemos sustituido `ENTRYPOINT` para que arranque Bash en lugar del simulador. Esta sesión es temporal y, al salir, Docker elimina el contenedor. No estamos cambiando la imagen.

### 13.6. Ejecutar el caso y recuperar los resultados

El comando de ejecución que quedó recogido en nuestro trabajo fue:

```bash
mkdir -p Output

sudo docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$PWD/Output:/simulation/Output" \
    farsite4-caranguejeira
```

| Parte | Qué hace |
|---|---|
| `sudo docker run` | Solicita a Docker la creación y ejecución de un contenedor. |
| `--rm` | Elimina el contenedor una vez que termine. |
| `--user "$(id -u):$(id -g)"` | Ejecuta el proceso con el UID/GID del usuario del host. |
| `-v "$PWD/Output:/simulation/Output"` | Monta nuestro directorio local de resultados en el contenedor. |
| `farsite4-caranguejeira` | Imagen desde la que se crea el contenedor. |

Como no añadimos argumentos después del nombre de la imagen, se utilizan `ENTRYPOINT` y `CMD`. El comando efectivo dentro del contenedor es:

```bash
farsite4P -i /simulation/Settings_simulacio.txt
```

Los archivos producidos se guardan en la carpeta local `Output`. Según el registro de la práctica, se obtuvieron archivos de perímetros (`.shp`, `.shx`, `.dbf`), resultados de tiempo de llegada (`.toa`), archivos `.VCT`, `.LGR`, `.LGS`, `.LGV` y `Settings.txt`. No se dispone de esos resultados originales para volver a inspeccionarlos aquí.

```text
                          IMAGEN
                 farsite4-caranguejeira
                              |
                         docker run
                              v
   HOST              CONTENEDOR (proceso FARSITE)
   Output/ <-------- /simulation/Output
      |                   ^
      |                   | escribe resultados
      |                   |
      |            farsite4P -i /simulation/Settings_simulacio.txt
      |                   |
      |             /simulation/Input
      |
   Resultados disponibles después de eliminar el contenedor
```

### 13.7. El problema que tuvimos con los permisos y las rutas

Durante el desarrollo aparecieron errores relacionados con archivos de configuración y escritura de `Settings.txt`. Son dos problemas distintos que ilustran por qué conocer Docker es más importante que copiar comandos.

**Problema 1: directorio de trabajo y rutas relativas.** Si establecemos:

```dockerfile
WORKDIR /simulation/Output
ENTRYPOINT ["farsite4P"]
CMD ["-i", "Settings_simulacio.txt"]
```

el programa buscará el archivo relativo al directorio de trabajo (si interpreta la ruta de la manera habitual). Pero lo hemos copiado a `/simulation/Settings_simulacio.txt`, no a `/simulation/Output/Settings_simulacio.txt`.

Por eso la configuración coherente es:

```dockerfile
WORKDIR /simulation/Output
ENTRYPOINT ["farsite4P"]
CMD ["-i", "/simulation/Settings_simulacio.txt"]
```

El archivo de entrada se encuentra mediante una ruta absoluta. El directorio actual queda reservado para las salidas relativas que el programa pueda generar.

**Problema 2: permisos.** Ejecutar como usuario normal del host permite que los resultados del montaje no queden bajo propiedad de root, pero ese usuario también debe poder escribir en el directorio de trabajo. Por tanto, combinamos un `WORKDIR` de salida, un bind mount de `Output` y `--user` con los identificadores del host.

El historial contiene varios intentos de corrección y constancia de una ejecución con resultados, pero no conserva el último Dockerfile completo ni una ejecución posterior que permita certificar cada línea de la reconstrucción. La solución anterior expresa el diseño coherente que buscábamos.

### 13.8. ¿Cuándo debemos volver a construir la imagen?

| Cambio | ¿Requiere `docker build` de nuevo? |
|---|---|
| Modificar el código fuente del simulador incorporado con `COPY` | Sí |
| Cambiar las bibliotecas o la base del Dockerfile | Sí |
| Cambiar `Settings_simulacio.txt` copiado en la imagen | Sí |
| Modificar un archivo de entrada copiado en la imagen | Sí |
| Cambiar los archivos en una carpeta montada en runtime | No |
| Cambiar los argumentos de ejecución | No |
| Cambiar la carpeta del host donde guardamos los resultados | No |

El diseño de nuestra práctica empaquetaba un caso concreto en la imagen. Si se quisiera reutilizar el mismo simulador para numerosos casos, se podría hacer una variante que monte las entradas y la configuración como datos externos. Esto permitiría construir una vez y ejecutar muchas veces. No es necesario para el Level 1 y no constituye una implementación del Level 2.

---

## 14. Portabilidad y cloud computing

### 14.1. Docker y OpenNebula son cosas diferentes

OpenNebula gestiona infraestructura cloud, incluidas máquinas virtuales. Docker gestiona el empaquetado y la ejecución de aplicaciones en contenedores. Podemos utilizar Docker dentro de una máquina virtual de OpenNebula, pero no necesitamos OpenNebula para usar Docker localmente.

```text
     INFRAESTRUCTURA REMOTA                     ORDENADOR LOCAL
     OpenNebula                                Ubuntu
         |                                        |
     VM Linux                                  Docker Engine
         |                                        |
     Docker Engine                              Contenedor
         |                                        |
     Contenedor FARSITE                         Resultados
```

Las diapositivas introducen los contenedores tras explicar la necesidad de ejecutar numerosas simulaciones y el cloud computing (pp. 86–93). La idea general es que podemos desplegar el entorno de ejecución en máquinas compatibles sin reinstalar manualmente cada dependencia.

Docker por sí solo no alquila máquinas remotas, distribuye automáticamente tareas entre servidores ni paraleliza un algoritmo. Para ello necesitamos infraestructura, un planificador/orquestador o código adicional.

### 14.2. Compartir la imagen

Hay dos formas comunes de trasladar nuestro trabajo a otro ordenador:

**A. Compartir el proyecto fuente y el Dockerfile** (por ejemplo, con Git). La otra persona construye la imagen con `docker build`. Conviene conservar las instrucciones de ejecución, especificar las dependencias y compartir los datos necesarios si su licencia lo permite.

**B. Compartir una imagen ya construida.** Podemos hacerlo mediante un archivo o un registry.

Exportar una imagen a un tar:

```bash
docker save -o farsite-image.tar farsite4-caranguejeira
```

En otra máquina compatible, después de transferir el archivo:

```bash
docker load -i farsite-image.tar
docker image ls
```

O publicar en un registry como Docker Hub (ejemplo genérico; no fue un paso acreditado del proyecto):

```bash
docker login
docker tag farsite4-caranguejeira MI_USUARIO/farsite4-caranguejeira:1.0
docker push MI_USUARIO/farsite4-caranguejeira:1.0
```

En destino:

```bash
docker pull MI_USUARIO/farsite4-caranguejeira:1.0
```

Sustituir `MI_USUARIO` por una cuenta real y comprobar antes que se puede distribuir el software y los datos. En un registry público, los archivos copiados a la imagen pueden quedar accesibles a terceros. Los montajes de salida del host no se incluyen en `docker save` ni en `docker push`.

### 14.3. ¿La imagen funciona en cualquier máquina?

No sin condiciones. Hay que considerar:

- **Arquitectura de CPU:** una imagen `linux/amd64` no se ejecuta nativamente en `linux/arm64` sin una variante adecuada o emulación. Un registry puede ofrecer un índice de imágenes para varias plataformas.
- **Kernel y sistema operativo:** los binarios Linux necesitan un entorno compatible; Windows/macOS suelen usar la VM de Docker Desktop para Linux.
- **Recursos:** la aplicación puede necesitar más CPU, RAM o disco de los que tiene el host.
- **Montajes:** las carpetas y archivos externos tienen que existir en el host del daemon. En una conexión remota, `$PWD` de nuestro ordenador no apunta automáticamente a un directorio de la máquina remota.
- **Hardware especial:** el uso de GPU requiere acceso y configuración adicionales, como drivers del host y un runtime compatible.

### 14.4. Reproducibilidad científica

Docker reduce una fuente importante de variabilidad: el entorno de software. No garantiza por sí solo la reproducibilidad completa de una simulación o un entrenamiento.

Conviene conservar el Dockerfile y el código versionado, las versiones de dependencias, la configuración, los datos de entrada o su versión, las semillas aleatorias y el comando de ejecución. Para máxima estabilidad, una imagen base puede fijarse mediante un digest (`@sha256:...`), ya que una etiqueta como `ubuntu:20.04` puede apuntar a contenido actualizado en el tiempo. También deben controlarse las versiones de los paquetes instalados durante el build.

La aritmética de coma flotante, el hardware y el paralelismo pueden introducir diferencias incluso con una misma imagen. La reproducibilidad numérica requiere controles adicionales.

---

## 15. Extensiones útiles para otros proyectos

Los apartados siguientes son conceptos transferibles, no pasos que hayamos realizado en FARSITE.

### 15.1. Docker para machine learning

Podríamos empaquetar un proyecto Python con una versión de intérprete y un archivo de dependencias, dejando los datasets y resultados fuera de la imagen.

```dockerfile
FROM python:3.12-slim
WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY train.py .
ENTRYPOINT ["python", "train.py"]
```

Si `train.py` está diseñado para admitir argumentos `--data` y `--output`:

```bash
mkdir -p results

docker build -t ml-training .
docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$PWD/data:/data:ro" \
    -v "$PWD/results:/results" \
    ml-training --data /data --output /results
```

El patrón es el mismo que en FARSITE. Cambia la aplicación, no la lógica del despliegue. Los modelos y resultados deberían persistirse fuera de la capa temporal del contenedor.

### 15.2. Variables de entorno y límites de recursos

```bash
docker run --rm --cpus=2 --memory=2g \
    -e OMP_NUM_THREADS=2 \
    ubuntu:20.04 printenv OMP_NUM_THREADS
```

`--cpus` y `--memory` limitan los recursos del contenedor; no reservan automáticamente hardware exclusivo. `-e` pasa una variable de entorno. `OMP_NUM_THREADS` puede influir en el número de threads de regiones paralelas OpenMP si el programa utiliza ese runtime y no lo configura de otro modo. En un programa que no usa OpenMP, esa variable no lo paraleliza.

### 15.3. Redes y puertos

FARSITE es una aplicación de línea de comandos que no necesita publicar puertos para generar archivos. Otros programas (Jupyter, APIs, servidores web) escuchan conexiones de red.

Ejemplo que no requiere FARSITE:

```bash
docker run --rm -p 127.0.0.1:8080:8000 \
    python:3.12-slim python -m http.server 8000 --bind 0.0.0.0
```

El servidor escucha en el puerto 8000 del contenedor y Docker publica ese puerto como 8080 en el loopback del host. Desde el navegador del host se accede a `http://localhost:8080`. El mapeo tiene forma `puerto_host:puerto_contenedor`; indicar `127.0.0.1` restringe el acceso al propio host en la configuración habitual. No se recomienda este servidor de ejemplo para producción.

`EXPOSE` en el Dockerfile documenta un puerto, pero no lo publica. `-p` hace el mapeo de puertos.

### 15.4. Docker Compose

Cuando una aplicación tiene varios servicios (por ejemplo API y base de datos), ejecutar manualmente múltiples comandos Docker puede volverse incómodo. Docker Compose permite declarar servicios, imágenes, redes y montajes en un archivo YAML y gestionarlos juntos.

```yaml
# compose.yaml — ejemplo sencillo de un servicio de prueba
services:
  web:
    image: python:3.12-slim
    command: ["python", "-m", "http.server", "8000", "--bind", "0.0.0.0"]
    ports:
      - "127.0.0.1:8080:8000"
```

Con el plugin Compose instalado:

```bash
docker compose up -d
docker compose logs
docker compose down
```

Para un simulador aislado como FARSITE, `docker build` y `docker run` eran suficientes. Compose no era un requisito.

---

## 16. Errores habituales y diagnóstico

En lugar de reconstruir indiscriminadamente una imagen cada vez que algo falla, primero debemos identificar en qué fase se encuentra el problema.

| Síntoma | Causa posible | Cómo comprobarlo |
|---|---|---|
| `Cannot connect to the Docker daemon` | Engine no arrancado o contexto incorrecto | `docker info`, `docker context ls`, `systemctl status docker` en Linux con Engine del sistema |
| `permission denied` al conectar con Docker | Permisos sobre el socket del daemon | Probar `sudo docker info` si es un Engine convencional local |
| Error en `COPY` | Archivo ausente del contexto, nombre incorrecto o exclusión | `pwd`, `ls`, revisar `.dockerignore` y el último argumento del build |
| Error durante `RUN make normal` | Fuentes o dependencias de compilación incorrectos | Revisar mensajes del build y Makefile; comprobar la etapa builder |
| `error while loading shared libraries` | Dependencias runtime ausentes | `ldd` sobre el ejecutable dentro de la imagen |
| `No such file or directory` al leer datos | Ruta interna incorrecta | Entrar con `--entrypoint /bin/bash`; comprobar `pwd`, `ls` y configuración |
| `Permission denied` escribiendo resultados | UID/GID o permisos del directorio incorrectos | `id`, `ls -ln Output`, revisar bind mount y directorio de trabajo |
| La simulación termina y `docker ps` está vacío | Proceso principal finalizado | `docker ps -a` si no usamos `--rm`; revisar código de salida |
| Resultados no aparecen en el host | Montaje ausente o programa escribe en otra ruta | `docker inspect`, configuración de salida y `WORKDIR` |
| Nombre del contenedor ya en uso | Existe un contenedor con ese nombre | `docker ps -a`; eliminarlo si ya no se necesita o elegir otro nombre |
| El cambio de código no aparece | La imagen contiene una copia anterior | Reconstruir la imagen y crear un nuevo contenedor |
| `exec format error` | Posible incompatibilidad de arquitectura o ejecutable inválido | `docker image inspect` y `uname -m` en el host adecuado |

### 16.1. Depurar un build

```bash
sudo docker build --progress=plain -t farsite4-caranguejeira .
```

`--progress=plain` muestra la salida de construcción en texto más fácil de seguir. Si queremos inspeccionar únicamente la etapa de compilación del Dockerfile multietapa:

```bash
sudo docker build --target builder -t farsite-builder-debug .
sudo docker run --rm -it --entrypoint /bin/bash farsite-builder-debug
```

Dentro podremos comprobar `/src`, el ejecutable y herramientas de compilación sin tener que incorporarlas a la imagen final.

### 16.2. Depurar una ejecución

Podemos omitir `--rm` temporalmente para conservar el contenedor si se detiene:

```bash
mkdir -p Output
sudo docker run --name farsite-debug \
    --user "$(id -u):$(id -g)" \
    -v "$PWD/Output:/simulation/Output" \
    farsite4-caranguejeira

sudo docker ps -a
sudo docker logs farsite-debug
sudo docker inspect --format '{{.State.ExitCode}}' farsite-debug
sudo docker inspect --format '{{json .Mounts}}' farsite-debug
```

Un código de salida 0 significa normalmente que el programa declaró una terminación exitosa; un valor diferente indica generalmente un error. No garantiza la calidad científica de la simulación: también hay que revisar los resultados.

Si queremos comprobar manualmente las rutas usando la misma identidad y los mismos montajes que utiliza la ejecución normal:

```bash
sudo docker run --rm -it \
    --user "$(id -u):$(id -g)" \
    -v "$PWD/Output:/simulation/Output" \
    --entrypoint /bin/bash farsite4-caranguejeira
```

Dentro:

```bash
id
pwd
ls -l /simulation/Settings_simulacio.txt
ls -ld /simulation/Output
ls -l /simulation/Input/GIS_themes
# Prueba de escritura (crea y elimina un archivo de prueba propio)
touch /simulation/Output/.docker-write-test && rm /simulation/Output/.docker-write-test
exit
```

Después del diagnóstico, si el contenedor `farsite-debug` está detenido y no necesitamos conservarlo:

```bash
sudo docker rm farsite-debug
```

### 16.3. Limpieza del espacio en disco

```bash
docker system df
docker image ls
docker ps -a
docker volume ls
```

Estos comandos permiten ver qué recursos existen antes de eliminar nada. `docker image rm imagen:tag` elimina una referencia de imagen y las capas que dejen de ser necesarias, sujeto a las referencias de otros contenedores e imágenes. `docker container prune` elimina todos los contenedores detenidos, no solo los del proyecto actual. `docker builder prune` limpia caché de construcción no utilizada. Conviene evitar `docker system prune -a --volumes` sin comprender su alcance: puede eliminar recursos de otros proyectos, caché útil y determinados volúmenes no utilizados.

Un contenedor eliminado no se recupera simplemente descargando su imagen; la capa escribible del contenedor y sus cambios no forman parte de ella.

---

## 17. Resumen y comandos de referencia

### 17.1. Modelo mental completo

```text
FASE DE CONSTRUCCIÓN (normalmente una vez por versión)

  Dockerfile + fuentes + dependencias
                   |
               docker build
                   |
          IMAGEN VERSIONADA
                   |
                   |       FASE DE EJECUCIÓN (tantas veces como queramos)
                   |
                   +----------> docker run <--------- argumentos
                                      |              variables de entorno
                                      |              límites de CPU/RAM
                                      v
                              CONTENEDOR
                             proceso principal
                            /                 \
                     entradas                  resultados
                        ^                         |
                        |                         v
                    host / imagen             host / volumen
                                                  |
                                        persisten tras --rm
```

### 17.2. Qué comando utilizar en cada situación

| Quiero... | Comando |
|---|---|
| Comprobar Docker | `docker version` |
| Descargar una imagen | `docker pull ubuntu:20.04` |
| Construir una imagen | `docker build -t mi-imagen .` |
| Ver imágenes | `docker image ls` |
| Crear y ejecutar un contenedor | `docker run mi-imagen` |
| Ejecutar y eliminar automáticamente | `docker run --rm mi-imagen` |
| Dar nombre al contenedor | `docker run --name mi-contenedor mi-imagen` |
| Ejecutar en segundo plano | `docker run -d mi-imagen` |
| Ejecutar una shell interactiva | `docker run --rm -it --entrypoint bash mi-imagen` |
| Ver contenedores activos | `docker ps` |
| Ver también los detenidos | `docker ps -a` |
| Entrar en uno activo | `docker exec -it mi-contenedor bash` |
| Ver logs | `docker logs mi-contenedor` |
| Inspeccionar configuración | `docker inspect mi-contenedor` |
| Ver consumo de recursos | `docker stats` |
| Detener | `docker stop mi-contenedor` |
| Reiniciar uno detenido | `docker start mi-contenedor` |
| Eliminar uno detenido | `docker rm mi-contenedor` |
| Montar resultados | `docker run -v "$PWD/Output:/results" mi-imagen` |
| Crear un volumen | `docker volume create mi-volumen` |
| Eliminar una imagen | `docker image rm mi-imagen` |
| Consultar uso de disco | `docker system df` |
| Consultar opciones | `docker run --help` |

### 17.3. Las distinciones que no hay que olvidar

- **Dockerfile vs imagen vs contenedor:** instrucciones de construcción, artefacto construido e instancia de ejecución.
- **Build vs run:** preparar software frente a ejecutar el programa.
- **RUN vs CMD/ENTRYPOINT:** instrucciones ejecutadas durante el build frente a configuración del proceso de inicio.
- **COPY vs bind mount:** copia integrada en la imagen frente a acceso a almacenamiento externo en runtime.
- **WORKDIR vs directorio del host:** son dos espacios de rutas independientes.
- **Builder vs runtime:** entorno de compilación frente a entorno de ejecución.
- **Imagen vs contenedor detenido:** borrar un contenedor no borra automáticamente la imagen y no debemos confundir sus nombres.
- **Docker vs cloud:** Docker empaqueta aplicaciones; el cloud proporciona infraestructura y servicios donde pueden ejecutarse.

### 17.4. Ejercicio mental de repaso

Tenemos una imagen ya construida que contiene un simulador. Queremos ejecutar diez simulaciones con archivos de entrada diferentes, pero sin volver a compilar el programa. ¿Cómo lo organizaríamos?

Construiríamos una imagen con el ejecutable y sus bibliotecas. Prepararíamos cada configuración externamente, montaríamos los datos de cada caso (preferentemente en solo lectura si no deben cambiar), asignaríamos a cada ejecución su propio directorio de resultados y lanzaríamos un contenedor por caso. Si quisiéramos ejecutar varios a la vez, controlaríamos los recursos disponibles para no saturar CPU o RAM. La imagen sería la misma para todas las ejecuciones.

Docker facilita este diseño, pero el código que genera parámetros, organiza ejecuciones y agrega resultados sigue siendo responsabilidad nuestra.

---

## 18. Fuentes

### Material de la asignatura y del proyecto

- `RI-Exercices-2627.pdf`, Carles Carrillo: pp. 86–93 (simulaciones, cloud y contenedores), 94–104 (instalación, Dockerfile, comandos y montajes), p. 105 (niveles del ejercicio), pp. 106 y siguientes (OpenNebula). La p. 99 distingue explícitamente el nombre de la imagen del nombre del contenedor. Se ha reorganizado este material para explicar primero el modelo mental y luego los comandos.
- `RI-Natural-Hazards-2627.pdf`, Ana Cortés y Carles Carrillo: pp. 28–30, descripción general de FARSITE, sus datos de entrada y resultados.
- `10-Caranguejeira.zip`: inspección directa del contenido del caso y de la plantilla original `Settings_simulacio.txt`.
- Conversaciones de desarrollo del proyecto de noviembre de 2026 y repaso de diciembre de 2026: estructura multietapa, ejecución en Ubuntu local, montaje de salida y problemas de permisos. La reconstrucción no reemplaza los archivos definitivos del repositorio.

### Documentación oficial de Docker (ampliación)

- [Introducción a Docker](https://docs.docker.com/get-started/)
- [Dockerfile: visión general](https://docs.docker.com/build/concepts/dockerfile/)
- [Referencia de Dockerfile](https://docs.docker.com/reference/dockerfile/)
- [Construcciones multietapa](https://docs.docker.com/build/building/multi-stage/)
- [Bind mounts](https://docs.docker.com/engine/storage/bind-mounts/)
- [Volumes](https://docs.docker.com/engine/storage/volumes/)
- [Referencia de la CLI](https://docs.docker.com/reference/cli/docker/)
- [Instalación](https://docs.docker.com/engine/install/)
- [Docker Compose](https://docs.docker.com/compose/)

