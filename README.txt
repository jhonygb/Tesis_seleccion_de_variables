# Selección de variables mediante la identificación de la manta de Markov

Repositorio asociado a la tesis de Maestría en Matemáticas Aplicadas e Industriales.

## Descripción

Este repositorio contiene el código utilizado para realizar las simulaciones
computacionales y generar las figuras presentadas en la tesis.

El estudio compara diferentes métodos de selección de variables bajo distintos
escenarios de dimensión, correlación entre variables explicativas y proporción
de variables ordinales.

## Estructura del repositorio

### codigo/

Contiene el código principal utilizado para generar los datos simulados,
aplicar los métodos de selección de variables y calcular las métricas de
evaluación.

### graficas/

Contiene los scripts utilizados para generar las figuras presentadas en la
tesis.

## Métodos considerados

- LASSO
- SCAD
- Knockoff
- Selección hacia adelante mediante AIC
- Selección hacia adelante mediante BIC
- Selección hacia atrás mediante AIC
- Selección hacia atrás mediante BIC
- Métodos basados en valores p
- Bonferroni
- Holm
- Benjamini-Hochberg
- Benjamini-Yekutieli
- R² ajustada

## Escenarios de simulación

Los experimentos consideran diferentes valores del número de predictores,
la correlación entre las variables explicativas y la proporción de variables
ordinales.

Para el análisis de dimensionalidad se consideran los regímenes:

- Baja dimensión: p = 100, 200
- Alta dimensión: p = 300, 400, 500

## Software

El código fue desarrollado en R.

Los paquetes utilizados se especifican directamente en el código principal.

## Reproducibilidad

El repositorio contiene el código utilizado para realizar las simulaciones
y generar las figuras de la tesis. Los archivos con los resultados obtenidos
durante las simulaciones no se incluyen en este repositorio.