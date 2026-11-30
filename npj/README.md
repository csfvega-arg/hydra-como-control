# Versión para npj Systems Biology and Applications

Borrador del artículo reescrito para npj, con todos los resultados numéricos y las figuras regenerados desde un único código.

| Archivo | Contenido |
|---|---|
| `manuscript.tex` / `manuscript.pdf` | Texto principal: Abstract, Introduction, Results, Discussion, Methods, disponibilidad de datos y código, referencias. |
| `supplementary.tex` / `supplementary.pdf` | Supplementary Information: todas las pruebas (Notes 1–6, incluida la ausencia de arcos singulares) y los detalles numéricos (Note 7). |
| `figures/` | Fig. 1 (esquema, extraído del PDF original) y Figs. 2–5 (PDF vectorial y PNG de vista previa). |
| `code/hydra.py` | Modelo, equilibrio, criterio de Hydra y cálculo del control óptimo (método directo y refinamiento de los tiempos de conmutación). |
| `code/compute.py` | Calcula los resultados de las Figs. 3–5 y la Tabla S1 → `code/results.json`. |
| `code/compute_periodic.py` | Esquemas periódicos y horizonte largo cerca del umbral → `code/results_periodic.json`. |
| `code/make_figures.py` | Dibuja las Figs. 2–5 a partir de los JSON. |

## Cómo reproducir

```bash
cd npj/code
python3 compute.py            # ~5 min
python3 compute_periodic.py   # ~15 min (4 núcleos)
python3 make_figures.py
cd ..
pdflatex manuscript.tex && pdflatex manuscript.tex
pdflatex supplementary.tex && pdflatex supplementary.tex
```

Requiere Python 3 con numpy, scipy y matplotlib, y una distribución de LaTeX. La verificación simbólica de la prueba sobre arcos singulares está en `../verificacion/arcos_singulares.py`.

## Pendientes para los autores

Están marcados en el código fuente con `% TODO` y `% CHECK`:
- correo del autor de contacto, afiliaciones, agradecimientos, financiación y contribuciones;
- límites actuales de npj (palabras del abstract y del texto, cantidad de figuras) y, si la revista lo exige, la plantilla de Springer Nature;
- verificar las referencias nuevas (senolíticos; Kelley–Kopp–Moyer, Robbins, Krener) y completar las marcadas;
- elegir el encuadre biológico (ecológico, celular o ambos).
