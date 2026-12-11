# Cambios realizados

- Se mantienen los nombres públicos y los bytes de los nueve solvers y pdrule.
- Se centralizan parámetros y selección de matriz sin alterar los valores.
- Se separan ejecución, visualización y exportación; se elimina clear all del
  punto de entrada para no borrar el espacio de trabajo del usuario.
- Se usan rutas relativas a la ubicación del proyecto.
- Se corrige la recepción de salidas: el segundo valor es lastcycle y el tercero
  es el tiempo. El master original hacía la asignación inversa en los nueve casos.
- Se generan leyendas a partir de la configuración: LGMRES_E_v2 usa m=27,
  los dos métodos E adaptativos usan l=2 y PD-GMRES usa m=30. Se evita la
  cadena de estilo ambigua `m.-:` y se crea una figura nueva por llamada.
- Se conservan las tres variantes no invocadas y pdrulee en legacy. pdrulee.m
  declara una función llamada pdrule; no se incorpora al path de producción.
- Se guardan resultados MAT y CSV en un directorio nuevo por corrida.
- No se activan ILU, otros precondicionadores ni criterios de parada nuevos.
- No se modifica ortogonalización, manejo de breakdown, deflación, actualización
  PD ni cómputo interno de residuos. Revisar esos aspectos exige otro cambio
  con validación científica; esta entrega se limita a la organización.
