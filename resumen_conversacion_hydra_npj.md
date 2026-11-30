# Resumen de la conversación: manuscrito "Hydra effect / optimal control" para npj Systems Biology

Fecha: 30 de noviembre de 2026

## 1. Contexto

Manuscrito en colaboración (Moreno, Julian, Ventura, Sánchez de la Vega) sobre el efecto Hydra en un modelo consumidor–recurso estructurado por etapas (juveniles J, adultos A, seniors S, recurso R). La mortalidad de los seniors, µS(t), actúa como control. Se resuelve un problema de control óptimo con el Principio del Máximo de Pontryagin (PMP). El objetivo inicial era enviarlo a npj Systems Biology and Applications.

Resultados principales del manuscrito:
- Buena posición del modelo controlado: soluciones únicas, positivas y con cota uniforme en el control (Teorema 2.1).
- Equilibrio positivo único y criterio explícito para el efecto Hydra: κS > (κJ J* + κA A*)/(J* + A*) (Teorema 3.2).
- Estabilidad local para µS grande (Teorema 3.3).
- Existencia de control óptimo (Teorema 3.4).
- Control bang–bang fuera de arcos singulares, y arco terminal en µmin ("coda") en todo control óptimo (Teorema 3.6).
- Observación numérica: estructura turnpike (µmax la mayor parte del horizonte, luego un arco final en µmin).

## 2. Primera revisión (adecuación a npj y correcciones)

### Adecuación a la revista
- Encaje débil tal como estaba: el texto es de matemática aplicada (teoremas, lemas, plantilla WSPC), sin datos empíricos ni calibración, y con un único conjunto de parámetros.
- Sugerencia para mejorar el encaje: conectar los "seniors" con células senescentes (senolíticos, dosificación intermitente) o con el trabajo previo sobre cáncer en mamíferos (ref. 17).
- Alternativas más naturales: J. Math. Biol., Bull. Math. Biol., Math. Biosci., J. Theor. Biol., Theor. Ecol.; dentro de Nature Portfolio, Scientific Reports.

### Problemas conceptuales señalados
1. Dirección causal: el control óptimo *aprovecha* el efecto Hydra (ya presente por el criterio 3.10), no lo explica. Reformular título y abstract.
2. "Fitness" = N no justifica el lenguaje evolutivo ("natural selection").
3. Falta el caso contrario (κS por debajo del criterio) y un diagrama de fases.
4. El "coda" es un efecto de horizonte finito.
5. Magnitud del efecto pequeña (~4 % en N*); falta comparar con µS ≡ µmax constante.
6. Robustez del modelo (respuesta funcional lineal, semi-quimiostato).
7. Plausibilidad biológica de κS grande y del cambio abrupto de mortalidad; no hay costo de control.
8. Aclarar solapamiento con la ref. 17.

### Problemas matemáticos señalados
- "Necesariamente bang–bang" no es correcto mientras no se excluyan arcos singulares.
- Obs. 4.5 (unicidad) circular; la promesa de unicidad del abstract no estaba probada.
- Obs. 4.4: la independencia de ε respecto de x₀ era heurística.
- Teorema 4.3: ∆₃ no es un polinomio en µS (los aᵢⱼ dependen de E*); notación µ̄S vs µ*_S.
- Lema A.1: cota de F válida solo sobre compactos.
- Teorema 4.4 y B.1 duplicados.
- Obs. 2.1 cita (2.3b) donde debía ser (2.3a).

### Numérica, figuras y formato
- Validar forward–backward sweep (delicado en bang–bang) con otro método.
- Inconsistencias entre Tabla 1 (T = 8, µmax = 3.6) y Figs. 3–4 (parecen usar T = 10, ejes hasta 5).
- Condición inicial de la Fig. 3, (R₀,1,0,0), viola (H2).
- Figuras 3c, 3d y 4 poco legibles; "Figures 5" inexistente.
- Referencias fuera de orden, incompletas (refs. 20, 22, 23, 26), citas rotas ("?", "Theorem 4.20").
- Faltan Data/Code availability, Author contributions, Competing interests; el agradecimiento a "los revisores" no corresponde.
- Typos varios en la Sección 5.

## 3. Versión corregida en LaTeX (formato npj)

Se entregó un `.tex` completo, sin agregar resultados nuevos ni alargar el texto:
- Estructura: Abstract corto → Introduction → Results → Discussion → Methods → Data/Code availability → References → Supplementary Information (con todas las pruebas).
- Título nuevo: *Optimal control exploits the Hydra effect in stage-structured populations*.
- Afirmaciones suavizadas: "bang–bang fuera de arcos singulares", sin promesa de unicidad, sin lenguaje evolutivo, turnpike y "a lo sumo dos switches" marcados como observaciones numéricas.
- Correcciones matemáticas: Lema A.4 (identidad multiplicando (4.7) por γκJ), cota de Carathéodory sobre compactos, ∆₃ no tratado como polinomio, normalidad del PMP no circular, teorema de existencia sin duplicar, referencias renumeradas.

### Pendientes marcados en el código (`% CHECK` / `% TODO`)
1. Parámetros por figura (T, µmax) no coherentes con la Tabla S1.
2. Condición inicial correcta de la Fig. 3.
3. Exportar figuras a mayor resolución (fig1–fig4.pdf).
4. Completar referencias (Wan 2010, Wang 2012, Wörsdörfer 2008, Sierra 2025) y verificar Abrams 2002.
5. Verificar simbólicamente (sympy) la expresión de c₃ (A.23).
6. Completar correo de contacto, Data/Code availability, contribuciones, conflictos de interés, financiación.
7. Pasar a la plantilla Springer Nature (`sn-jnl`) y confirmar límites actuales de npj.

Sobre las notas internas del manuscrito ("Definir si dejar lo que está desde Remark 4.1…"): se dejó en el cuerpo el enunciado del criterio, la observación de que R* no depende de µS y la lectura biológica, y la prueba pasó al Suplementario.

## 4. Revistas y cuartiles (Scimago)

No hay acceso a Scimago desde la conversación; la tabla es de memoria y debe verificarse en scimagojr.com (por categoría y año).

| Revista | Mejor cuartil probable | Confianza |
|---|---|---|
| J. Math. Biol. | Q1 | alta |
| Bull. Math. Biol. | Q1 | media-alta |
| Math. Biosci. | Q1 o Q2 | media |
| J. Theor. Biol. | Q1 o Q2 | media |
| Theor. Ecol. | Q2 o Q3 | media |
| Sci. Rep. | Q1 (Multidisciplinary) | alta |
| npj Syst. Biol. Appl. | Q1 | media |

Recomendación: si se busca una Q1 con buen encaje tal como está el trabajo, J. Math. Biol. o Bull. Math. Biol.

## 5. Última versión del manuscrito (PDF del 30/11/2026)

Es la versión con plantilla WSPC (numeración 2.x, 3.x, 4.x, 5.x), todavía con las notas internas y sin las correcciones de la versión LaTeX para npj. A pedido, se propuso reescribir la subsección 2.4 para destacar la consistencia biológica del modelo (soluciones positivas), pensando en el público de npj.

### Títulos propuestos para la subsección 2.4
1. **Biological consistency of the controlled model: positivity and boundedness** (recomendado)
2. Biologically meaningful dynamics under any admissible mortality profile
3. The controlled model respects biological constraints

### Párrafo introductorio propuesto

> A mechanistic population model is only meaningful if its solutions respect basic biological constraints: the amounts of resource and the densities of every life stage must remain positive, and no population can grow without bound over a finite time horizon when the resource supply is finite. For a constant mortality rate these properties follow from classical ODE theory. In the control setting, however, the senior mortality µS(t) may be any measurable function with values in [µmin, µmax], including the abrupt switches that, as we show below, characterize optimal strategies. We therefore verify that, for every admissible mortality profile, the model has a unique solution that stays positive and bounded, with a bound that does not depend on the chosen profile. This guarantees that all strategies compared in the optimization correspond to biologically admissible trajectories, and it provides the compactness needed to prove that an optimal strategy exists (Section 3.4). Readers primarily interested in the biological results may skip the technical details, which are given in Appendix A.

### Cambios opcionales para mantener la coherencia
- Renombrar el Teorema 2.1 a "Well-posedness and biological consistency" (o "Biological consistency, uniform in the control").
- Reformular la viñeta de la introducción para decir que el modelo controlado es biológicamente consistente (soluciones únicas, positivas y acotadas, con cota uniforme en el control), dejando Carathéodory solo en la Remark 2.2.
- Precisión: la cota νT crece exponencialmente con T. Garantiza población finita en horizontes finitos, pero no es una cota ajustada ni una "capacidad de carga".

## 6. Próximos pasos sugeridos

1. Decidir la revista y el enfoque biológico (npj con reencuadre vs. revista de biología matemática).
2. Aplicar a la versión actual los cambios de título, abstract y afirmaciones (bang–bang condicional, sin unicidad, sin lenguaje evolutivo).
3. Resolver los pendientes de parámetros, figuras y referencias.
4. Si se mantiene npj: agregar caso no-Hydra, comparación de ganancia y alguna prueba de robustez (lo que se había señalado como mejoras, pero no se incluyó para no extender el texto).
5. Verificar cuartiles en Scimago y requisitos actuales de la revista elegida.
