# Copia histórica
`original/` conserva todos los archivos .m recibidos, byte por byte.
Los datos originales se encuentran en `../data/` y no se duplican aquí.
No agregue esta carpeta mediante `addpath(genpath(...))`: contiene nombres
idénticos a los de producción y una variante pdrulee.m que declara pdrule.
pruebaALgmres, PD_full_Lgmres y lgmres_adaptativo_copia no eran llamados
por el master; se mantienen aquí para consulta.
El master histórico conserva el intercambio de tiempo/ciclos y las leyendas
originales. Para ejecutarlo literalmente, sitúese en original/ y agregue la
carpeta data al path. La prueba automatizada usa original_calls.m y omite los
gráficos y clear all, conservando sus llamadas numéricas.
