# Validación de la reorganización

Fecha de preparación: 2026-10-15.

## Comprobaciones completadas

- 15 archivos .m originales preservados byte por byte en legacy/original.
- 9 solvers activos y pdrule.m idénticos a sus versiones originales.
- 9 matrices MAT idénticas a las recibidas.
- Verificación SHA-256: PASS en las 34 rutas registradas.
- Inspección de los nueve MAT: A dispersa de 11089 x 11089 y b de 11089 x 1.
- Revisión estática de las nueve firmas: [xsol, lastcycle, time, logres].
- Revisión de los argumentos: orden y valores predeterminados conservados.
- El baseline deriva del master recibido; solo cambia la carga por ruta y
  omite limpieza del workspace y gráficos, añadiendo la captura de resultados.

## Comprobaciones pendientes

No hay ejecutable de GNU Octave en el entorno de preparación. No se ejecutaron
los algoritmos, la prueba de regresión ni la visualización. No se publican
resultados de convergencia ni tiempos inventados. Tampoco se verificó MATLAB.

Ejecutar desde la raíz en GNU Octave:

```octave
setup_paths();
diary('regression.log');
test_regression();
diary off;
```

El test compara soluciones e historiales completos, exige mismo lastcycle y
rechaza valores no finitos. Excluye tiempo. Usa la misma semilla inicial en
ambas corridas. Si falla, conservar el log y no ajustar tolerancias de la prueba
sin estudiar la diferencia. Se recomienda la misma versión de Octave y BLAS
para comparar ejecuciones; el uso interno de eigs también puede afectar la
reproducibilidad entre entornos.

## Alcance científico

Esta es una reorganización conservadora, no una auditoría de corrección de los
métodos. Se mantienen las reglas internas de parada, residuos y contadores.
El residuo verdadero añadido se calcula después de cada solver y se informa
separadamente. Un test de equivalencia aprobado no implica que todos los
solvers converjan ni demuestra la corrección matemática del algoritmo.
