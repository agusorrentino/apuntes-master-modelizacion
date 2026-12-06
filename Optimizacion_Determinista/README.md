# Optimización determinista — tercera edición autocontenida

Abre `Apuntes.md` en VS Code con `Ctrl+Shift+V` o en Obsidian. Conserva las rutas relativas a `figures/` y `matlab/`. Las ecuaciones requieren un visor compatible con LaTeX/MathJax.

## Contenido

- `Apuntes.md`: teoría organizada por prerrequisitos, definiciones, teoremas, demostraciones, cálculos y ejemplos.
- `figures/`: 65 imágenes SVG vectoriales; los números de figura siguen el orden de lectura, no necesariamente el nombre del archivo.
- `matlab/`: cinco scripts temáticos y tres funciones auxiliares.
- `generate_figures.py` y `generate_extra_figures.py`: código reproducible para las gráficas.

## MATLAB

Ejecuta las secciones de los scripts `01_modelos.m` a `05_solvers.m` desde la carpeta `matlab/`. Las rutinas propias de descenso y Newton no necesitan Optimization Toolbox; los ejemplos que usan `fminunc`, `linprog` o `fmincon` sí. La práctica simbólica necesita Symbolic Math Toolbox. Se recomienda una versión moderna de MATLAB; algunas opciones varían por versión. Los resultados numéricos de referencia fueron calculados analíticamente o mediante Python. No se han ejecutado los scripts en MATLAB en el entorno de elaboración.

## Regenerar gráficas

```bash
python -m pip install -r requirements.txt
python generate_figures.py
python generate_extra_figures.py
```

Los SVG ya están incluidos; no es necesario ejecutar Python para leer los apuntes.
