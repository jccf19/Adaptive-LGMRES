# Experimentos PANAM — MATLAB / GNU Octave

Desde la raíz del ZIP descomprimido, abrir MATLAB u Octave y ejecutar:

```matlab
setup_paths();
test_panam();
out = run_panam(1, 1e2); % piloto: una matriz, una repetición
out = run_panam();       % definitivo: 9 matrices, 4 métodos, 5 repeticiones
```

No se necesitan paquetes adicionales salvo un backend gráfico funcional para exportar PDF/PNG. El estudio completo puede tardar horas. `out` identifica una carpeta nueva en results; no se mezclan resultados históricos. Si falla la exportación gráfica, tras corregir el backend ejecutar `setup_paths(); export_panam(out);` usando la ruta impresa o localizada en results. `checkpoint.mat` guarda avances, no implementa reanudación automática. Registrar manualmente CPU, RAM, sistema operativo y número de hilos BLAS; mantenerlos constantes. Evitar otras cargas durante el benchmark. Los tiempos incluyen el solver completo, no carga, condest, exportación ni verificación externa. El primer llamado puede incluir calentamiento/JIT; para publicación ejecutar un piloto antes y considerar controlar orden y calentamiento.

## Configuración
GMRES(30), LGMRES(28,2), PD-GMRES(30), PD-LGMRES(28,2); alpha=2, delta=0.8, tolerancia 1e-9, x0=0, sin precondicionamiento. Se conserva el límite histórico de 1000 entradas de historial (999 ciclos efectivos). Las dimensiones iniciales nominales son 30, pero el aumento se llena progresivamente. No se contabilizan iteraciones internas ni productos matriz-vector. No se ejecuta PD-ALGMRES. No se realiza sensibilidad a m inicial porque se solicitó una sola configuración; esa figura queda excluida deliberadamente.

## Salidas
- table1_properties.csv y table1.tex: ratio, n, nnz, condest (norma 1 estimada), no simetría Frobenius.
- table2.csv/tex: ciclos efectivos hasta convergencia.
- table3.csv/tex: tiempo medio ± desviación estándar muestral (segundos; con una repetición std=0 no estima variabilidad).
- raw_runs.csv: todos los tiempos, ciclos, estados y residuos, incluso fallos.
- figure1_condition: condición vs ratio.
- figure2_convergence_XX: historial por matriz, ciclo 0 incluido.
- figure3_relative: log10 de cocientes de ciclos.
- figure4_relative: log10 de cocientes de tiempos medios.
- figure5_restart_XX: evolución de m por ciclo, primera repetición.
- panam_results.mat: datos completos para regenerar tablas y figuras. PDF y PNG de cada figura.

NC: no converge en presupuesto; FAIL: fallo numérico; MIX: resultados de convergencia mixtos; VAR: ciclos distintos entre repeticiones convergentes. No se calculan cocientes para estos casos. Los gráficos de historia usan la primera repetición, incluso si no converge. Los tiempos de fallos se conservan únicamente en raw_runs.csv. Las curvas relativas pueden tener huecos por NC. No interpretar reducción de ciclos como aceleración temporal.

## Cambios y validación
Los cuatro solvers llaman a un núcleo común `panam_core.m`: conserva MGS, aumento con correcciones previas en orden inverso, y pdrule original; usa rotaciones locales, residuo verdadero por ciclo para todos, historial de m y tratamiento de breakdown exacto truncando el espacio. El límite de m se ajusta para que m+d<=n. La salida histórica lastcycle sigue incluyendo el residuo inicial; stats.cycles no. Las cuatro versiones previas están en legacy/pre_panam; los demás solvers se conservan. Las pruebas históricas de hash/regresión no certifican este núcleo modificado. Los resultados históricos no deben combinarse con los nuevos, pues el residuo de control de PD-GMRES y el cálculo temporal han cambiado. No se ha ejecutado MATLAB/Octave en el entorno de preparación: las pruebas suministradas deben ejecutarse localmente antes de publicar. No se garantiza equivalencia bit a bit. Revisar especialmente casos de alto contraste y memoria si m crece mucho. No se modificó pdrule ni se introdujo una nueva cota de memoria arbitraria. No se incluyen experimentos PETSc.

## Versión 2
No se modifica panam_core ni pdrule respecto a la versión corregida. No se agregan precondicionadores. Se ejecuta un calentamiento pequeño mediante test_panam antes del benchmark; el orden de los métodos rota determinísticamente entre matrices y repeticiones. Se registra información del sistema y variables de hilos en metadata.environment (variables vacías no certifican el número efectivo de hilos; documentarlo manualmente). La figura 2 incluye panel completo y ampliado; las figuras relativas incluyen PD-GMRES/PD-LGMRES; la figura 6 muestra estados de convergencia. Se puede usar export_panam con resultados v1 completos para regenerar figuras sin repetir cálculos. Ejecutar primero test_panam y run_panam(1,1e2), luego run_panam(5). No se ha ejecutado esta versión en MATLAB/Octave en el entorno de preparación. No se certifica equivalencia con los algoritmos históricos; se conserva el núcleo que produjo el piloto validado. La cota m<=n-1 y m+d<=n se mantiene; no se impone una cota nueva. Los tiempos pueden variar por orden y calentamiento. No mezclar tiempos de versiones distintas.
