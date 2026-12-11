# PD-LGMRES — experimentos PANAM en GNU Octave

Repositorio organizado a partir de la carpeta códigos_PANAM. El punto de
entrada continúa siendo **master_algoritmos.m**. Los nueve algoritmos activos
y pdrule.m se conservan **byte por byte**; se reorganiza la capa de ejecución.

## Ejecución

Desde la carpeta raíz, en GNU Octave:

```octave
master_algoritmos
```

Para ejecutar sin gráficos o elegir otro caso:

```octave
setup_paths();
cfg = default_config();
cfg.make_plot = false;
% cfg.data_file = fullfile(pwd, 'data', 'flow_benchmark_2d_case_1_Kf1e-06.mat');
results = run_benchmark(cfg);
print_summary(results);
output_directory = save_results(results, cfg);
```

Requiere GNU Octave con funciones estándar de álgebra lineal, archivos MAT y
`eigs`. La visualización requiere un backend gráfico. No se ha establecido
una versión mínima ni se ha validado compatibilidad con MATLAB: los originales
incluyen sintaxis propia de Octave. No agregue el repositorio con genpath.

## Organización

| Ruta | Contenido |
|---|---|
| master_algoritmos.m | Entrada principal |
| config/default_config.m | Matriz, tolerancia y parámetros de cada algoritmo |
| src/solvers/ | Nueve funciones numéricas originales |
| src/control/ | Regla PD utilizada por los algoritmos |
| experiments/ | Ejecución, resumen y exportación |
| visualization/ | Gráficos con parámetros reales |
| data/ | Nueve matrices originales |
| tests/ | Comparación numérica y verificación de integridad |
| legacy/original/ | Los quince archivos .m originales |
| docs/ | Cambios y estado de validación |
| results/ | Salidas generadas, excluidas de Git |

## Parámetros conservados

Caso Kf1e+06, itermax=1000, tolerancia=1e-9, alpha=2, delta=0.8,
epsilon=0.01. Las ejecuciones mantienen el orden del master original:

| Función | m | l | d |
|---|---:|---:|---:|
| gmres_m | 30 | — | — |
| lgmres | 28 | 2 | — |
| GMRES_E | 28 | — | 2 |
| LGMRES_E_v2 | 27 | 1 | 2 |
| Adaptive_PD_lgmres_e | 28 | 2 | 2 |
| Adaptive_lgmres_e_switch | 28 | 2 | 2 |
| PD_GMRES_m_1 | 30 | — | — |
| PD_ALGMRES | 28 | 2 | — |
| PD_LGMRES | 28 | 2 | — |

## Resultados y correcciones de presentación

El contrato de las nueve funciones es `[x, lastcycle, time, logres]`.
El master original intercambiaba tiempo y ciclos al recibirlos. La nueva
salida respeta el contrato y corrige las leyendas a los parámetros efectivos.
Esto cambia los rótulos y las columnas informativas, no las operaciones de
los solvers. `lastcycle` conserva la definición original: número de entradas
en logres, incluyendo el residuo inicial; no se rebautiza como número exacto
de ciclos completados. El eje horizontal conserva esos índices.

Se guardan soluciones completas, historiales, argumentos, estado RNG inicial
por método, versión de Octave, configuración y residuo verdadero calculado
como diagnóstico adicional. Este último no altera el criterio de parada.
No se cambia el estado aleatorio por defecto; cfg.seed permite fijarlo.
Los tiempos dependen del equipo y no son criterio de igualdad.

## Validación

**Verificado:** identidad de bytes de las funciones y matrices, estructura
de los datos y correspondencia estática de parámetros y argumentos.
**Pendiente:** ejecución numérica en Octave, ausente en el entorno de preparación.
No se afirma todavía que las nueve corridas hayan pasado la regresión.

En Octave, desde la raíz:

```octave
setup_paths();
test_regression();
```

La prueba ejecuta dos veces el caso original completo, con el mismo estado
aleatorio inicial: primero las llamadas originales con las funciones históricas,
luego el nuevo runner. Exige igualdad de lastcycle y compara cada componente
de x y logres con atol=1e-14 y rtol=1e-12. Rechaza NaN/Inf. Puede tardar
considerablemente. Los algoritmos y eigs conservan sus limitaciones originales.

Verificación independiente de bytes (Python 3, sin dependencias):

```bash
python3 tests/verify_integrity.py
```

Consulte [docs/VALIDACION.md](docs/VALIDACION.md) y
[docs/CAMBIOS.md](docs/CAMBIOS.md).

## Preparar GitHub

El paquete contiene el contenido del repositorio; no incluye un remoto ni se
ha publicado. Desde la raíz puede inicializar Git y revisar los archivos:

```bash
git init
git add .
git status
git commit -m "Organize PANAM Octave benchmark"
```

Complete autoría, referencia del trabajo y licencia antes de distribuirlo.
No se asignó una licencia ni se inventó una referencia bibliográfica.
