# Optimización determinista

El manual completo se encuentra en `Apuntes.md`. Abrirlo con un visor Markdown compatible con matemáticas LaTeX (por ejemplo, Obsidian o la vista previa de VS Code). Mantener las carpetas `figures/` y `matlab/` junto al Markdown para que funcionen las figuras y los enlaces.

Los ejemplos de cálculo se desarrollan en el manual y los scripts permiten repetirlos. Para `fminunc`, `linprog` y `fmincon` se necesita Optimization Toolbox; el cálculo simbólico requiere Symbolic Math Toolbox. Los algoritmos propios y `fminsearch`/`fminbnd` no requieren esas cajas de herramientas.

Las figuras están incluidas y no es necesario regenerarlas. Para hacerlo opcionalmente: `python -m pip install -r requirements.txt`, `python generate_figures.py` y `python generate_extra_figures.py`.

Actualizado con la clase del 09/12/2026: dualidad fuerte, Slater, max-min y condiciones KKT (apartados 7.16 y 7.18). Para regenerar las dos figuras nuevas, ejecutar `python generate_kkt_figures.py`.
